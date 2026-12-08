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
    // Boundary types per face.
    {
        const Config bc = mesh.child_or_empty("boundaries");
        std::vector<std::string> keys{"default"};
        for (int a = 0; a < n; ++a)
            for (int side = 0; side < 2; ++side) keys.push_back(face_name(a, side));
        if (!bc.is_null() && !bc.is_map()) throw ConfigError(bc.path(), "expected a map from faces to boundary types");
        if (!bc.is_null()) bc.expect_keys(keys);
        auto parse = [](const Config& c) {
            const auto s = c.as<std::string>();
            if (s == "slip-wall") return BoundaryType::SlipWall;
            if (s == "transmissive") return BoundaryType::Transmissive;
            if (s == "inflow") return BoundaryType::Inflow;
            throw ConfigError(c.path(), "unknown boundary type '" + s + "' (known: slip-wall, transmissive, inflow)");
        };
        const BoundaryType fallback =
            !bc.is_null() && bc.has("default") ? parse(bc.child("default")) : BoundaryType::SlipWall;
        bool open_axis = false;
        for (int a = 0; a < n; ++a) open_axis = open_axis || !ctx->periodic_[a];
        if (open_axis && (bc.is_null() || !bc.has("default"))) bc.note_default("default", std::string("slip-wall"));
        for (int a = 0; a < n; ++a)
            for (int side = 0; side < 2; ++side) {
                const std::string key = face_name(a, side);
                if (ctx->periodic_[a]) {
                    if (!bc.is_null() && bc.has(key))
                        throw ConfigError(bc.child(key).path(), "axis " + std::to_string(a) + " is periodic");
                    ctx->boundaries_.push_back(BoundaryType::Periodic);
                } else {
                    ctx->boundaries_.push_back(!bc.is_null() && bc.has(key) ? parse(bc.child(key)) : fallback);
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
    }
    return "?";
}

std::string DecContext::face_name(int axis, int side)
{
    static const char* names[] = {"x", "y", "z"};
    return std::string(names[axis]) + (side == 0 ? "-low" : "-high");
}

bool DecContext::has_open_boundaries() const noexcept
{
    return std::any_of(boundaries_.begin(), boundaries_.end(),
                       [](BoundaryType t) { return t == BoundaryType::Transmissive || t == BoundaryType::Inflow; });
}

bool DecContext::has_inflow() const noexcept
{
    return std::any_of(boundaries_.begin(), boundaries_.end(), [](BoundaryType t) { return t == BoundaryType::Inflow; });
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
