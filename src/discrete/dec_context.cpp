#include "gemina/discrete/dec_context.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>

#include <declib/stag/analytic_geometry.hpp>
#include <declib/stag/polynomial_geometry.hpp>

namespace gemina {

namespace {

template <int Dim>
std::shared_ptr<const declib::DiscreteManifold> build(MPI_Comm comm, const std::vector<PetscInt>& cells,
                                                      const std::vector<Real>& lengths,
                                                      const std::vector<Real>& origin,
                                                      const std::vector<bool>& periodic, int stencil_width,
                                                      declib::GridMapping mapping, const MeshGeometry& mg,
                                                      const declib::Topology* reuse = nullptr)
{
    typename declib::stag::Topology<Dim>::Options topt;
    for (int a = 0; a < Dim; ++a) {
        topt.cells[a] = cells[a];
        topt.boundary[a] = periodic[a] ? declib::stag::Boundary::Periodic : declib::stag::Boundary::Ghosted;
    }
    topt.stencil_width = stencil_width;
    // A second geometry on an existing topology shares its layouts (the reference manifold).
    auto topo = reuse ? std::static_pointer_cast<const declib::stag::Topology<Dim>>(reuse->shared_from_this())
                      : declib::stag::Topology<Dim>::create(comm, topt);
    std::shared_ptr<const declib::Geometry> geom;
    if (mg.type == MeshGeometry::Type::Rectilinear) {
        typename declib::stag::RectilinearGeometry<Dim>::Options gopt;
        for (int a = 0; a < Dim; ++a) {
            gopt.lengths[a] = lengths[a];
            gopt.origin[a] = origin[a];
        }
        geom = declib::stag::RectilinearGeometry<Dim>::create(topo, gopt);
    } else if (mg.type == MeshGeometry::Type::Annulus) {
        typename declib::stag::AnalyticGeometry<Dim>::Options gopt;
        for (int a = 0; a < Dim; ++a) {
            gopt.lengths[a] = lengths[a];
            gopt.origin[a] = origin[a];
        }
        gopt.orthogonal = true;
        const MeshGeometry g = mg;
        const std::vector<Real> o = origin, L = lengths;
        // (xi_0, xi_1[, xi_2]) -> r = r0 + (r1 - r0) s_0, theta = a0 + (a1 - a0) s_1, s = (xi - o) / L.
        gopt.map = [g, o, L](std::span<const Real> in, std::span<Real> out) {
            const std::size_t P = in.size() / Dim;
            for (std::size_t p = 0; p < P; ++p) {
                const Real s0 = (in[p * Dim] - o[0]) / L[0], s1 = (in[p * Dim + 1] - o[1]) / L[1];
                const Real r = g.radii[0] + (g.radii[1] - g.radii[0]) * s0;
                const Real th = g.angles[0] + (g.angles[1] - g.angles[0]) * s1;
                out[p * Dim] = g.center[0] + r * std::cos(th);
                out[p * Dim + 1] = g.center[1] + r * std::sin(th);
                if constexpr (Dim == 3) out[p * Dim + 2] = in[p * Dim + 2];
            }
        };
        gopt.jacobian = [g, o, L](std::span<const Real> in, std::span<Real> out) {
            const std::size_t P = in.size() / Dim;
            const Real dr = (g.radii[1] - g.radii[0]) / L[0], dth = (g.angles[1] - g.angles[0]) / L[1];
            for (std::size_t p = 0; p < P; ++p) {
                const Real s0 = (in[p * Dim] - o[0]) / L[0], s1 = (in[p * Dim + 1] - o[1]) / L[1];
                const Real r = g.radii[0] + (g.radii[1] - g.radii[0]) * s0;
                const Real th = g.angles[0] + (g.angles[1] - g.angles[0]) * s1;
                Real* J = &out[p * Dim * Dim];
                for (int k = 0; k < Dim * Dim; ++k) J[k] = 0;
                J[0 * Dim + 0] = dr * std::cos(th);
                J[0 * Dim + 1] = -r * dth * std::sin(th);
                J[1 * Dim + 0] = dr * std::sin(th);
                J[1 * Dim + 1] = r * dth * std::cos(th);
                if constexpr (Dim == 3) J[2 * Dim + 2] = 1;
            }
        };
        geom = declib::stag::AnalyticGeometry<Dim>::create(topo, gopt);
    } else {
        // A rectilinear box whose vertices on one grid line (plane) are moved alternately by
        // +-amplitude h_axis along `axis` (Quirk's odd-even decoupling test).
        typename declib::stag::PolynomialGeometry<Dim>::Options gopt;
        gopt.degree = 1;
        for (int a = 0; a < Dim; ++a) {
            gopt.lengths[a] = lengths[a];
            gopt.origin[a] = origin[a];
        }
        const MeshGeometry g = mg;
        std::vector<Real> h(Dim);
        for (int a = 0; a < Dim; ++a) h[a] = lengths[a] / static_cast<Real>(cells[a]);
        const std::vector<Real> o = origin;
        auto map = [g, h, o](std::span<const Real> in, std::span<Real> out) {
            const std::size_t P = in.size() / Dim;
            const int ax = g.axis;
            for (std::size_t p = 0; p < P; ++p) {
                Real parity = 0;
                for (int b = 0; b < Dim; ++b) {
                    out[p * Dim + b] = in[p * Dim + b];
                    if (b != ax) parity += std::llround((in[p * Dim + b] - o[b]) / h[b]);
                }
                if (std::abs(in[p * Dim + ax] - g.position) < 1e-9 * h[ax])
                    out[p * Dim + ax] += (std::fmod(parity, 2.0) == 0 ? 1 : -1) * g.amplitude * h[ax];
            }
        };
        geom = declib::stag::PolynomialGeometry<Dim>::interpolate(topo, map, gopt);
    }
    return declib::DiscreteManifold::create(topo, geom, mapping);
}

/// Two numbers `[a, b]` at @p c.
std::array<Real, 2> pair(const Config& c)
{
    if (!c.is_sequence() || c.size() != 2) throw ConfigError(c.path(), "expected two numbers [a, b]");
    return {c.at(0).as<Real>(), c.at(1).as<Real>()};
}

/// The `mesh.geometry` key.
MeshGeometry parse_geometry(const Config& mesh, int n, const std::vector<PetscInt>& cells,
                            const std::vector<Real>& lengths, const std::vector<Real>& origin,
                            const std::vector<bool>& periodic)
{
    MeshGeometry g;
    if (!mesh.has("geometry")) return g;
    const Config c = mesh.child("geometry");
    const bool block = c.is_map();
    g.name = block ? c.get<std::string>("type") : c.as<std::string>();
    const std::string tpath = block ? c.child("type").path() : c.path();
    if (g.name == "rectilinear") {
        if (block) c.expect_keys({"type"});
        return g;
    }
    if (g.name == "annulus") {
        g.type = MeshGeometry::Type::Annulus;
        if (n < 2) throw ConfigError(tpath, "annulus needs dim 2 or 3");
        if (!block) throw ConfigError(c.path(), "annulus needs radii and angles: {type: annulus, radii: [r0, r1], angles: [a0, a1]}");
        c.expect_keys({"type", "radii", "angles", "center"});
        g.radii = pair(c.child("radii"));
        if (!(g.radii[0] > 0 && g.radii[1] > g.radii[0]))
            throw ConfigError(c.child("radii").path(), "needs 0 < r0 < r1 (the map is singular at r = 0)");
        const auto deg = pair(c.child("angles"));
        if (!(deg[1] > deg[0]) || deg[1] - deg[0] > 360)
            throw ConfigError(c.child("angles").path(), "needs a0 < a1 <= a0 + 360 (degrees)");
        if (periodic[1] && std::abs(deg[1] - deg[0] - 360) > 1e-12)
            throw ConfigError(c.child("angles").path(), "a periodic angle axis needs a1 = a0 + 360");
        if (!periodic[1] && std::abs(deg[1] - deg[0] - 360) <= 1e-12)
            throw ConfigError(c.child("angles").path(), "a full circle needs mesh.periodic true on axis 1");
        if (periodic[0]) throw ConfigError(mesh.path() + ".periodic", "the radial axis of an annulus cannot be periodic");
        for (int k = 0; k < 2; ++k) g.angles[k] = deg[k] * std::numbers::pi / 180;
        if (c.has("center")) g.center = pair(c.child("center"));
        return g;
    }
    if (g.name == "perturbed-line") {
        g.type = MeshGeometry::Type::PerturbedLine;
        if (n < 2) throw ConfigError(tpath, "perturbed-line needs dim 2 or 3");
        if (!block) throw ConfigError(c.path(), "perturbed-line needs an amplitude: {type: perturbed-line, amplitude: 1e-3}");
        c.expect_keys({"type", "axis", "position", "amplitude"});
        g.axis = c.get<int>("axis", 1);
        if (g.axis < 0 || g.axis >= n) throw ConfigError(c.child("axis").path(), "must be an axis of the mesh");
        const int a = g.axis;
        const Real h = lengths[a] / static_cast<Real>(cells[a]);
        g.position = c.get<Real>("position", origin[a] + h * static_cast<Real>(cells[a] / 2));
        const Real k = (g.position - origin[a]) / h;
        if (std::abs(k - std::round(k)) > 1e-9 || std::round(k) < 1 || std::round(k) > static_cast<Real>(cells[a] - 1))
            throw ConfigError(c.path() + ".position", "must be an interior vertex plane of axis " + std::to_string(a));
        g.position = origin[a] + h * std::round(k);
        g.amplitude = c.get<Real>("amplitude");
        if (!(std::abs(g.amplitude) < 0.5)) throw ConfigError(c.child("amplitude").path(), "needs |amplitude| < 0.5 (cell widths)");
        for (int b = 0; b < n; ++b)
            if (b != a && periodic[b] && cells[b] % 2 != 0)
                throw ConfigError(c.path(), "the alternating shift needs an even cell count on periodic axis " + std::to_string(b));
        return g;
    }
    throw ConfigError(tpath, "unknown geometry '" + g.name + "' (known: rectilinear, annulus, perturbed-line)");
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

std::shared_ptr<const DecContext> DecContext::create(MPI_Comm comm, const Config& mesh,
                                                     std::shared_ptr<const Scales> scales)
{
    mesh.expect_keys({"dim", "cells", "lengths", "origin", "periodic", "grid_mapping", "stencil_width", "boundaries",
                      "geometry"});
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
            if (s == "essential") return BoundaryType::Essential;
            if (s == "natural") return BoundaryType::Natural;
            throw ConfigError(c.path(), "unknown boundary type '" + s +
                                            "' (known: slip-wall, transmissive, inflow, essential, natural)");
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
        if (have_default) {
            // The default is a type name or one segment covering the face, {type, state, moving}.
            const Config d = bc.child("default");
            if (d.is_sequence())
                throw ConfigError(d.path(), "expected a boundary type name or one segment without ranges (segment "
                                            "lists go on named faces)");
            if (d.is_map()) d.expect_keys({"type", "state", "moving"});
        }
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
    ctx->stencil_width_ = width;
    ctx->mapping_name_ = mesh.get<std::string>("grid_mapping", "twisted-on-primal");
    if (ctx->mapping_name_ != "straight-on-primal" && ctx->mapping_name_ != "twisted-on-primal")
        throw ConfigError(mesh.child("grid_mapping").path(),
                          "unknown mapping '" + ctx->mapping_name_ + "' (known: twisted-on-primal, straight-on-primal)");
    ctx->geometry_ = parse_geometry(mesh, n, ctx->cells_, ctx->lengths_, ctx->origin_, ctx->periodic_);
    ctx->build_grid(mesh);
    if (!scales) return ctx;

    // The same mesh with every length over the length scale.
    auto out = std::shared_ptr<DecContext>(new DecContext(*ctx));
    out->configured_ = ctx;
    out->scales_ = std::move(scales);
    const Real L = out->scales_->size(Unit::length());
    for (Real& l : out->lengths_) l /= L;
    for (Real& o : out->origin_) o /= L;
    for (auto& seg : out->segments_)
        for (int a = 0; a < 3; ++a) {
            seg.lo[a] /= L;
            seg.hi[a] /= L;
        }
    for (Real& r : out->geometry_.radii) r /= L;
    for (Real& c : out->geometry_.center) c /= L;
    out->geometry_.position /= L;
    out->build_grid(mesh);
    return out;
}

void DecContext::build_grid(const Config& mesh)
{
    const int n = dim_, width = stencil_width_;
    const MPI_Comm comm = comm_;
    const declib::GridMapping mapping = mapping_name_ == "straight-on-primal" ? declib::GridMapping::straight_on_primal()
                                                                             : declib::GridMapping::twisted_on_primal();
    const auto& mg = geometry_;
    try {
        switch (n) {
        case 1: manifold_ = build<1>(comm, cells_, lengths_, origin_, periodic_, width, mapping, mg); break;
        case 2: manifold_ = build<2>(comm, cells_, lengths_, origin_, periodic_, width, mapping, mg); break;
        default: manifold_ = build<3>(comm, cells_, lengths_, origin_, periodic_, width, mapping, mg); break;
        }
    } catch (const declib::Error& e) {
        throw ConfigError(mesh.has("geometry") ? mesh.child("geometry").path() : (mesh.path().empty() ? "mesh" : mesh.path()),
                          e.what());
    }
    reference_ = manifold_;
    if (mapped()) {
        MeshGeometry box;
        switch (n) {
        case 2: reference_ = build<2>(comm, cells_, lengths_, origin_, periodic_, width, mapping, box, &manifold_->topology()); break;
        default: reference_ = build<3>(comm, cells_, lengths_, origin_, periodic_, width, mapping, box, &manifold_->topology()); break;
        }
    }
    const declib::FormType density{n, declib::Orientation::Twisted, declib::Bundle::scalar()};
    if (mapped()) {
        volumes_ = std::make_shared<const declib::Form>(
            manifold_->space(density)->from_function([](std::span<const Real>, std::span<Scalar> v) { v[0] = 1; }));
    } else {
        // The exact product of the widths (bitwise the volume the uniform code paths used).
        Real V = 1;
        for (int a = 0; a < n; ++a) V *= lengths_[a] / static_cast<Real>(cells_[a]);
        auto vol = std::make_shared<declib::Form>(manifold_->space(density)->zeros());
        vol->fill(V);
        volumes_ = vol;
    }
    min_spacing_ = lengths_[0] / static_cast<Real>(cells_[0]);
    for (int a = 1; a < n; ++a) min_spacing_ = std::min(min_spacing_, lengths_[a] / static_cast<Real>(cells_[a]));
    if (mg.type == MeshGeometry::Type::Annulus) {
        // The shortest primal edge: radial dr, or the arc r0 dtheta of the inner circle (or dz).
        const Real dr = (mg.radii[1] - mg.radii[0]) / static_cast<Real>(cells_[0]);
        const Real arc = mg.radii[0] * (mg.angles[1] - mg.angles[0]) / static_cast<Real>(cells_[1]);
        min_spacing_ = std::min(dr, arc);
        if (n == 3) min_spacing_ = std::min(min_spacing_, lengths_[2] / static_cast<Real>(cells_[2]));
    } else if (mg.type == MeshGeometry::Type::PerturbedLine) {
        // Edges across the moved plane are shortened by up to amplitude h_axis.
        const Real h = lengths_[mg.axis] / static_cast<Real>(cells_[mg.axis]);
        min_spacing_ = std::min(min_spacing_, (1 - std::abs(mg.amplitude)) * h);
    }
    {
        // Centroids (the cell integrals of x_k over the volumes) and widths.
        const auto space = manifold_->space(density);
        std::vector<declib::Form> centroids;
        for (int k = 0; k < n; ++k) {
            centroids.push_back(
                space->from_function([k](std::span<const Real> x, std::span<Scalar> v) { v[0] = x[k]; }));
            VecPointwiseDivide(centroids.back().global_vec(), centroids.back().global_vec(),
                               volumes_->global_vec());
        }
        declib::Form widths = declib::valuewise::constant(space, min_spacing_);
        if (mg.type == MeshGeometry::Type::Annulus) {
            const Real dr = (mg.radii[1] - mg.radii[0]) / static_cast<Real>(cells_[0]);
            const Real dth = (mg.angles[1] - mg.angles[0]) / static_cast<Real>(cells_[1]);
            const Real across = n == 3 ? std::min(dr, lengths_[2] / static_cast<Real>(cells_[2])) : dr;
            namespace vw = declib::valuewise;
            const declib::Form x = vw::plus(centroids[0], -mg.center[0]), y = vw::plus(centroids[1], -mg.center[1]);
            declib::Form r2 = vw::multiply(x, x);
            r2.axpy(1, vw::multiply(y, y));
            widths = vw::sqrt(r2);
            widths.scale(dth);
            widths = vw::min(widths, across);
        }
        centroids_ = std::make_shared<const std::vector<declib::Form>>(std::move(centroids));
        widths_ = std::make_shared<const declib::Form>(std::move(widths));
    }
}

std::string to_string(BoundaryType t)
{
    switch (t) {
    case BoundaryType::Periodic: return "periodic";
    case BoundaryType::SlipWall: return "slip-wall";
    case BoundaryType::Transmissive: return "transmissive";
    case BoundaryType::Inflow: return "inflow";
    case BoundaryType::Essential: return "essential";
    case BoundaryType::Natural: return "natural";
    case BoundaryType::Mixed: return "mixed";
    }
    return "?";
}

void DecContext::check_boundary_types(const std::vector<BoundaryType>& allowed, const std::string& who) const
{
    for (const auto& seg : segments_) {
        if (std::find(allowed.begin(), allowed.end(), seg.type) != allowed.end()) continue;
        std::string names;
        for (std::size_t i = 0; i < allowed.size(); ++i) names += (i ? ", " : "") + to_string(allowed[i]);
        throw ConfigError(seg.path, who + " does not take '" + to_string(seg.type) + "' boundaries (it takes " + names +
                                        ")");
    }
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

Real DecContext::min_spacing() const { return min_spacing_; }

DecContext::Extent DecContext::extent() const
{
    Extent e{origin_, lengths_, periodic_};
    if (geometry_.type == MeshGeometry::Type::Annulus)
        for (int a = 0; a < 2; ++a) {
            e.origin[a] = geometry_.center[a] - geometry_.radii[1];
            e.lengths[a] = 2 * geometry_.radii[1];
            e.periodic[a] = false;
        }
    return e;
}

void DecContext::face_point(int axis, int side, std::span<const Real> s, std::span<Real> x, std::span<Real> normal) const
{
    const auto at = [&](int a) { return a == axis ? static_cast<Real>(side) : s[a]; };
    for (int a = 0; a < dim_; ++a) {
        x[a] = origin_[a] + at(a) * lengths_[a];
        normal[a] = a == axis ? 1 : 0;
    }
    if (geometry_.type != MeshGeometry::Type::Annulus) return;
    const auto& g = geometry_;
    const Real r = g.radii[0] + at(0) * (g.radii[1] - g.radii[0]), th = g.angles[0] + at(1) * (g.angles[1] - g.angles[0]);
    x[0] = g.center[0] + r * std::cos(th);
    x[1] = g.center[1] + r * std::sin(th);
    if (axis > 1) return;
    normal[0] = axis == 0 ? std::cos(th) : -std::sin(th);
    normal[1] = axis == 0 ? std::sin(th) : std::cos(th);
}

void DecContext::beyond_face(int axis, int side, std::span<const Real> x, std::span<Real> y) const
{
    const Real sign = side == 0 ? -1 : 1;
    for (std::size_t b = 0; b < x.size(); ++b) y[b] = x[b];
    if (geometry_.type != MeshGeometry::Type::Annulus || axis > 1) {
        // The perturbed plane of a perturbed-line grid is interior: the boundary cells are rectilinear.
        y[axis] += sign * spacing(axis);
        return;
    }
    const auto& g = geometry_;
    const Real dx = x[0] - g.center[0], dy = x[1] - g.center[1];
    Real r = std::hypot(dx, dy), th = std::atan2(dy, dx);
    if (axis == 0) {
        r += sign * (g.radii[1] - g.radii[0]) / static_cast<Real>(cells_[0]);
    } else {
        th += sign * (g.angles[1] - g.angles[0]) / static_cast<Real>(cells_[1]);
    }
    y[0] = g.center[0] + r * std::cos(th);
    y[1] = g.center[1] + r * std::sin(th);
}

declib::Orientation parse_orientation(const Config& value)
{
    const auto s = value.as<std::string>();
    if (s == "straight") return declib::Orientation::Straight;
    if (s == "twisted") return declib::Orientation::Twisted;
    throw ConfigError(value.path(), "unknown orientation '" + s + "' (known: straight, twisted)");
}

} // namespace gemina
