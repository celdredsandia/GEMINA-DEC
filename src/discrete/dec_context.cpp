#include "gemina/discrete/dec_context.hpp"

#include <algorithm>

namespace gemina {

namespace {

template <int Dim>
std::shared_ptr<const declib::DiscreteManifold> build(MPI_Comm comm, const std::vector<PetscInt>& cells,
                                                      const std::vector<Real>& lengths,
                                                      const std::vector<Real>& origin,
                                                      const std::vector<bool>& periodic, int stencil_width,
                                                      declib::GridMapping mapping)
{
    typename declib::stag::Topology<Dim>::Options topt;
    typename declib::stag::RectilinearGeometry<Dim>::Options gopt;
    for (int a = 0; a < Dim; ++a) {
        topt.cells[a] = cells[a];
        topt.boundary[a] = periodic[a] ? declib::stag::Boundary::Periodic : declib::stag::Boundary::Ghosted;
        gopt.lengths[a] = lengths[a];
        gopt.origin[a] = origin[a];
    }
    topt.stencil_width = stencil_width;
    auto topo = declib::stag::Topology<Dim>::create(comm, topt);
    auto geom = declib::stag::RectilinearGeometry<Dim>::create(topo, gopt);
    return declib::DiscreteManifold::create(topo, geom, mapping);
}

template <class T>
std::vector<T> per_axis(const Config& mesh, const std::string& key, int dim, const T& fallback)
{
    if (!mesh.has(key)) {
        mesh.note_default(key, std::vector<T>(dim, fallback));
        return std::vector<T>(dim, fallback);
    }
    const Config c = mesh.child(key);
    if (!c.is_sequence()) return std::vector<T>(dim, c.as<T>());
    if (static_cast<int>(c.size()) != dim)
        throw ConfigError(c.path(), "expected " + std::to_string(dim) + " entries, one per axis");
    std::vector<T> out;
    for (std::size_t i = 0; i < c.size(); ++i) out.push_back(c.at(i).as<T>());
    return out;
}

} // namespace

std::shared_ptr<const DecContext> DecContext::create(MPI_Comm comm, const Config& mesh)
{
    mesh.expect_keys({"dim", "cells", "lengths", "origin", "periodic", "grid_mapping", "stencil_width", "boundaries"});
    auto ctx = std::shared_ptr<DecContext>(new DecContext());
    ctx->comm_ = comm;
    ctx->dim_ = mesh.get<int>("dim");
    if (ctx->dim_ < 1 || ctx->dim_ > 3) throw ConfigError(mesh.child("dim").path(), "must be 1, 2 or 3");
    const int n = ctx->dim_;
    (void)mesh.child("cells"); // required
    ctx->cells_ = per_axis<PetscInt>(mesh, "cells", n, 0);
    for (auto c : ctx->cells_)
        if (c < 1) throw ConfigError(mesh.child("cells").path(), "cell counts must be at least 1");
    ctx->lengths_ = per_axis<Real>(mesh, "lengths", n, 1.0);
    for (auto l : ctx->lengths_)
        if (!(l > 0)) throw ConfigError(mesh.child("lengths").path(), "lengths must be positive");
    ctx->origin_ = per_axis<Real>(mesh, "origin", n, 0.0);
    if (mesh.has("periodic")) {
        const Config c = mesh.child("periodic");
        if (c.is_sequence()) {
            if (static_cast<int>(c.size()) != n)
                throw ConfigError(c.path(), "expected " + std::to_string(n) + " entries, one per axis");
            for (std::size_t i = 0; i < c.size(); ++i) ctx->periodic_.push_back(c.at(i).as<bool>());
        } else {
            ctx->periodic_.assign(n, c.as<bool>());
        }
    } else {
        ctx->periodic_.assign(n, true);
        mesh.note_default("periodic", true);
    }
    // Boundary types per face, as segments.
    {
        const Config bc = mesh.child_or_empty("boundaries");
        std::vector<std::string> keys{"default"};
        for (int a = 0; a < n; ++a)
            for (int side = 0; side < 2; ++side) keys.push_back(face_name(a, side));
        if (!bc.is_null() && !bc.is_map()) throw ConfigError(bc.path(), "expected a map from faces to boundary types");
        if (!bc.is_null()) bc.expect_keys(keys);
        auto parse_type = [](const Config& c) {
            const auto s = c.as<std::string>();
            if (s == "slip-wall") return BoundaryType::SlipWall;
            if (s == "transmissive") return BoundaryType::Transmissive;
            if (s == "inflow") return BoundaryType::Inflow;
            throw ConfigError(c.path(), "unknown boundary type '" + s + "' (known: slip-wall, transmissive, inflow)");
        };
        static const char* axis_names[] = {"x", "y", "z"};
        // One segment from a type name or a map {type, x, y, z, state, moving}.
        auto parse_segment = [&](const Config& c, int a, int side) {
            BoundarySegment seg;
            seg.axis = a;
            seg.side = side;
            seg.path = c.path();
            if (!c.is_map()) {
                seg.type = parse_type(c);
                return seg;
            }
            std::vector<std::string> allowed{"type", "state", "moving"};
            for (int b = 0; b < n; ++b) allowed.push_back(axis_names[b]);
            c.expect_keys(allowed);
            seg.type = parse_type(c.child("type"));
            for (int b = 0; b < n; ++b) {
                if (!c.has(axis_names[b])) continue;
                const Config r = c.child(axis_names[b]);
                if (b == a)
                    throw ConfigError(r.path(), "the face is normal to " + std::string(axis_names[a]) +
                                                    "; give ranges of the tangential coordinates only");
                if (!r.is_sequence() || r.size() != 2) throw ConfigError(r.path(), "expected [lo, hi]");
                seg.lo[b] = r.at(0).as<Real>();
                seg.hi[b] = r.at(1).as<Real>();
                if (!(seg.lo[b] < seg.hi[b])) throw ConfigError(r.path(), "expected lo < hi");
                seg.bounded = true;
            }
            if (c.has("state") || c.has("moving")) {
                if (seg.type != BoundaryType::Inflow)
                    throw ConfigError(c.has("state") ? c.child("state").path() : c.child("moving").path(),
                                      "only inflow segments take a state");
                if (c.has("state")) {
                    seg.state = c.child("state");
                    if (!seg.state.is_map()) throw ConfigError(seg.state.path(), "expected an initial-conditions block {name, params}");
                    seg.state.expect_keys({"name", "params"});
                    (void)seg.state.child("name");
                }
                seg.moving = c.get<bool>("moving", false);
            }
            return seg;
        };
        auto parse_face = [&](const Config& c, int a, int side) {
            std::vector<BoundarySegment> out;
            if (c.is_sequence()) {
                if (c.size() == 0) throw ConfigError(c.path(), "expected at least one segment");
                for (std::size_t i = 0; i < c.size(); ++i) {
                    if (!c.at(i).is_map()) throw ConfigError(c.at(i).path(), "expected a segment {type, ...}");
                    out.push_back(parse_segment(c.at(i), a, side));
                }
            } else {
                out.push_back(parse_segment(c, a, side));
            }
            return out;
        };
        const bool have_default = !bc.is_null() && bc.has("default");
        if (have_default && (bc.child("default").is_map() || bc.child("default").is_sequence()))
            throw ConfigError(bc.child("default").path(), "expected a boundary type name (segments go on named faces)");
        bool open_axis = false;
        for (int a = 0; a < n; ++a) open_axis = open_axis || !ctx->periodic_[a];
        if (open_axis && !have_default) bc.note_default("default", std::string("slip-wall"));
        for (int a = 0; a < n; ++a)
            for (int side = 0; side < 2; ++side) {
                const std::string key = face_name(a, side);
                if (ctx->periodic_[a]) {
                    if (!bc.is_null() && bc.has(key))
                        throw ConfigError(bc.child(key).path(), "axis " + std::to_string(a) + " is periodic");
                    ctx->boundaries_.push_back(BoundaryType::Periodic);
                    continue;
                }
                std::vector<BoundarySegment> segs;
                if (!bc.is_null() && bc.has(key)) segs = parse_face(bc.child(key), a, side);
                else if (have_default) segs = parse_face(bc.child("default"), a, side);
                else segs.push_back(BoundarySegment{.axis = a, .side = side, .path = bc.path() + "." + key});
                // Uniform when every segment has the first one's type and one of them covers the face.
                BoundaryType t = segs.front().type;
                bool covered = false;
                for (const auto& sg : segs) {
                    if (sg.type != t) t = BoundaryType::Mixed;
                    covered = covered || !sg.bounded;
                }
                if (!covered && t != BoundaryType::SlipWall) t = BoundaryType::Mixed;
                ctx->boundaries_.push_back(t);
                for (auto& sg : segs) {
                    sg.index = ctx->segments_.size();
                    ctx->segments_.push_back(std::move(sg));
                }
            }
    }
    const int width = mesh.get<int>("stencil_width", 3);
    if (width < 1) throw ConfigError(mesh.child("stencil_width").path(), "must be at least 1");
    ctx->mapping_name_ = mesh.get<std::string>("grid_mapping", "twisted-on-primal");
    declib::GridMapping mapping = declib::GridMapping::twisted_on_primal();
    if (ctx->mapping_name_ == "straight-on-primal") mapping = declib::GridMapping::straight_on_primal();
    else if (ctx->mapping_name_ != "twisted-on-primal")
        throw ConfigError(mesh.child("grid_mapping").path(),
                          "unknown mapping '" + ctx->mapping_name_ + "' (known: twisted-on-primal, straight-on-primal)");
    try {
        switch (n) {
        case 1: ctx->manifold_ = build<1>(comm, ctx->cells_, ctx->lengths_, ctx->origin_, ctx->periodic_, width, mapping); break;
        case 2: ctx->manifold_ = build<2>(comm, ctx->cells_, ctx->lengths_, ctx->origin_, ctx->periodic_, width, mapping); break;
        default: ctx->manifold_ = build<3>(comm, ctx->cells_, ctx->lengths_, ctx->origin_, ctx->periodic_, width, mapping); break;
        }
    } catch (const declib::Error& e) {
        throw ConfigError(mesh.path().empty() ? "mesh" : mesh.path(), e.what());
    }
    return ctx;
}

std::string to_string(BoundaryType t)
{
    switch (t) {
    case BoundaryType::Periodic: return "periodic";
    case BoundaryType::SlipWall: return "slip-wall";
    case BoundaryType::Transmissive: return "transmissive";
    case BoundaryType::Inflow: return "inflow";
    case BoundaryType::Mixed: return "mixed";
    }
    return "?";
}

std::string DecContext::face_name(int axis, int side)
{
    static const char* names[] = {"x", "y", "z"};
    return std::string(names[axis]) + (side == 0 ? "-low" : "-high");
}

bool BoundarySegment::contains(std::span<const Real> x) const
{
    for (std::size_t b = 0; b < x.size() && b < 3; ++b)
        if (static_cast<int>(b) != axis && (x[b] < lo[b] || x[b] > hi[b])) return false;
    return true;
}

std::vector<const BoundarySegment*> DecContext::segments(int axis, int side) const
{
    std::vector<const BoundarySegment*> out;
    for (const auto& s : segments_)
        if (s.axis == axis && s.side == side) out.push_back(&s);
    return out;
}

bool DecContext::has_open_boundaries() const noexcept
{
    return std::any_of(segments_.begin(), segments_.end(), [](const BoundarySegment& s) {
        return s.type == BoundaryType::Transmissive || s.type == BoundaryType::Inflow;
    });
}

bool DecContext::has_inflow() const noexcept
{
    return std::any_of(segments_.begin(), segments_.end(),
                       [](const BoundarySegment& s) { return s.type == BoundaryType::Inflow; });
}

std::vector<declib::BoundaryRegion> DecContext::regions(BoundaryType t) const
{
    std::vector<declib::BoundaryRegion> out;
    for (int a = 0; a < dim_; ++a)
        for (int side = 0; side < 2; ++side)
            if (boundaries_[2 * a + side] == t)
                out.push_back(declib::BoundaryRegion::face(a, side == 0 ? declib::Side::Low : declib::Side::High));
    return out;
}

std::vector<declib::BoundaryRegion> DecContext::boundary_regions() const
{
    std::vector<declib::BoundaryRegion> out;
    for (int a = 0; a < dim_; ++a)
        if (!periodic_[a])
            for (int side = 0; side < 2; ++side)
                out.push_back(declib::BoundaryRegion::face(a, side == 0 ? declib::Side::Low : declib::Side::High));
    return out;
}

Real DecContext::min_spacing() const
{
    Real h = lengths_[0] / static_cast<Real>(cells_[0]);
    for (int a = 1; a < dim_; ++a) h = std::min(h, lengths_[a] / static_cast<Real>(cells_[a]));
    return h;
}

declib::Orientation parse_orientation(const Config& value)
{
    const auto s = value.as<std::string>();
    if (s == "straight") return declib::Orientation::Straight;
    if (s == "twisted") return declib::Orientation::Twisted;
    throw ConfigError(value.path(), "unknown orientation '" + s + "' (known: straight, twisted)");
}

} // namespace gemina
