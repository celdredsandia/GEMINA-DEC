#include "gemina/discrete/dec_context.hpp"

#include <algorithm>
#include <array>
#include <cmath>
#include <numbers>

#include <declib/stag/analytic_geometry.hpp>
#include <declib/stag/polynomial_geometry.hpp>

#include "box_maps.hpp"
#include "entry_formulas.hpp"

namespace gemina {

namespace {

/// The lengths, origin and layouts of @p box as the options of a DecLib++ geometry.
template <class Options, int Dim>
Options reference_options(const detail::ReferenceBox& box)
{
    Options o;
    for (int a = 0; a < Dim; ++a) {
        o.lengths[a] = box.lengths[a];
        o.origin[a] = box.origin[a];
        o.layout[a] = box.layout[a];
    }
    return o;
}

template <int Dim>
std::shared_ptr<const declib::DiscreteManifold> build(MPI_Comm comm, const detail::ReferenceBox& box, int stencil_width,
                                                      declib::GridMapping mapping, const MeshGeometry& mg,
                                                      const declib::Topology* reuse = nullptr)
{
    const auto& [cells, lengths, origin, periodic, layout] = box;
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
        const auto gopt = reference_options<typename declib::stag::RectilinearGeometry<Dim>::Options, Dim>(box);
        geom = declib::stag::RectilinearGeometry<Dim>::create(topo, gopt);
    } else if (mg.type == MeshGeometry::Type::Annulus) {
        auto gopt = reference_options<typename declib::stag::AnalyticGeometry<Dim>::Options, Dim>(box);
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
    } else if (mg.type == MeshGeometry::Type::Stretched) {
        std::array<typename declib::stag::AnalyticGeometry<Dim>::AxisMap, Dim> axes;
        for (int a = 0; a < Dim; ++a) {
            axes[a].f = [mg, box, a](Real x) { return detail::stretched(mg, box, a, x); };
            axes[a].derivative = [mg, box, a](Real x) { return detail::stretched_derivative(mg, box, a, x); };
        }
        geom = declib::stag::AnalyticGeometry<Dim>::separable(
            topo, axes, reference_options<typename declib::stag::AnalyticGeometry<Dim>::Options, Dim>(box));
    } else if (mg.type == MeshGeometry::Type::Wavy || mg.type == MeshGeometry::Type::Sheared) {
        auto gopt = reference_options<typename declib::stag::AnalyticGeometry<Dim>::Options, Dim>(box);
        gopt.map = [mg, box](std::span<const Real> in, std::span<Real> out) {
            for (std::size_t p = 0; p < in.size() / Dim; ++p)
                detail::box_map(mg, box, in.subspan(p * Dim, Dim), out.subspan(p * Dim, Dim));
        };
        gopt.jacobian = [mg, box](std::span<const Real> in, std::span<Real> out) {
            for (std::size_t p = 0; p < in.size() / Dim; ++p)
                detail::box_jacobian(mg, box, in.subspan(p * Dim, Dim), out.subspan(p * Dim * Dim, Dim * Dim));
        };
        geom = declib::stag::AnalyticGeometry<Dim>::create(topo, gopt);
    } else if (mg.type == MeshGeometry::Type::Rough) {
        auto gopt = reference_options<typename declib::stag::PolynomialGeometry<Dim>::Options, Dim>(box);
        gopt.degree = 1;
        geom = declib::stag::PolynomialGeometry<Dim>::create(topo, detail::rough_vertices(mg, box), gopt);
    } else {
        // A rectilinear box whose vertices on one grid line (plane) are moved alternately by
        // +-amplitude h_axis along `axis` (Quirk's odd-even decoupling test).
        auto gopt = reference_options<typename declib::stag::PolynomialGeometry<Dim>::Options, Dim>(box);
        gopt.degree = 1;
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
    // The maps of the box. Their bounds keep det J > 0 everywhere.
    constexpr Real pi = std::numbers::pi;
    auto below = [](const Config& at, Real a, Real bound, const std::string& formula) {
        if (!(std::abs(a) < bound))
            throw ConfigError(at.path(), "the grid folds: needs |amplitude| < " + formula + " = " + std::to_string(bound));
    };
    if (g.name == "stretched") {
        g.type = MeshGeometry::Type::Stretched;
        if (!block) throw ConfigError(c.path(), "stretched needs an amplitude: {type: stretched, amplitude: 0.1}");
        c.expect_keys({"type", "amplitude"});
        (void)c.child("amplitude"); // required
        const auto a = per_axis<Real>(c, "amplitude", n, 0);
        for (int b = 0; b < n; ++b) {
            below(c.child("amplitude"), a[b], 1 / (2 * pi), "1 / (2 pi)");
            g.amplitudes[b] = a[b];
        }
        return g;
    }
    if (g.name == "wavy") {
        g.type = MeshGeometry::Type::Wavy;
        if (n < 2) throw ConfigError(tpath, "wavy needs dim 2 or 3 (use stretched)");
        if (!block) throw ConfigError(c.path(), "wavy needs an amplitude: {type: wavy, amplitude: 0.05, shape: product}");
        c.expect_keys({"type", "amplitude", "shape"});
        g.amplitude = c.get<Real>("amplitude");
        const auto shape = c.get<std::string>("shape", "product");
        if (shape == "product") g.shape = MeshGeometry::Shape::Product;
        else if (shape == "transverse") g.shape = MeshGeometry::Shape::Transverse;
        else throw ConfigError(c.child("shape").path(), "unknown shape '" + shape + "' (known: product, transverse)");
        // det J = 1 + a sum_b d_b prod sin in 1 / (2 pi) units: at most 1 in 2D and 2 / sqrt(3) in 3D.
        if (n == 3 && g.shape == MeshGeometry::Shape::Product)
            below(c.child("amplitude"), g.amplitude, std::sqrt(Real(3)) / (4 * pi), "sqrt(3) / (4 pi)");
        else
            below(c.child("amplitude"), g.amplitude, 1 / (2 * pi), "1 / (2 pi)");
        return g;
    }
    if (g.name == "sheared") {
        g.type = MeshGeometry::Type::Sheared;
        if (n < 2) throw ConfigError(tpath, "sheared needs dim 2 or 3");
        if (!block) throw ConfigError(c.path(), "sheared needs a shear: {type: sheared, shear: 0.5}");
        c.expect_keys({"type", "shear"});
        g.shear = c.get<Real>("shear");
        if (!std::isfinite(g.shear)) throw ConfigError(c.child("shear").path(), "must be a number");
        if (!periodic[0] || !periodic[1]) throw ConfigError(tpath, "sheared needs periodic axes 0 and 1");
        return g;
    }
    if (g.name == "rough") {
        g.type = MeshGeometry::Type::Rough;
        if (!block) throw ConfigError(c.path(), "rough needs an amplitude: {type: rough, amplitude: 0.1, seed: 0}");
        c.expect_keys({"type", "amplitude", "seed"});
        g.amplitude = c.get<Real>("amplitude");
        // Edge vectors of a cell: 1 +- 2a along their axis and +-2a across it, so J is diagonally dominant below this.
        const Real bound = 1 / static_cast<Real>(2 * n);
        if (!(g.amplitude >= 0 && g.amplitude <= bound))
            throw ConfigError(c.child("amplitude").path(), "needs 0 <= amplitude <= 1 / (2 dim) = " + std::to_string(bound) +
                                                               " cell widths, or cells could fold");
        const auto seed = c.get<long long>("seed", 0);
        if (seed < 0) throw ConfigError(c.child("seed").path(), "must not be negative");
        g.seed = static_cast<std::uint64_t>(seed);
        return g;
    }
    throw ConfigError(tpath, "unknown geometry '" + g.name +
                                 "' (known: rectilinear, annulus, perturbed-line, stretched, wavy, sheared, rough)");
}

/// The `mesh.layout` key.
std::vector<declib::stag::AxisLayout> parse_layouts(const Config& mesh, int n, const std::vector<PetscInt>& cells,
                                                    const std::vector<bool>& periodic)
{
    using declib::stag::AxisLayout;
    std::vector<AxisLayout> out;
    const auto names = per_axis<std::string>(mesh, "layout", n, "uniform-primal");
    for (int a = 0; a < n; ++a) {
        const auto& s = names[static_cast<std::size_t>(a)];
        AxisLayout l = AxisLayout::UniformPrimal;
        if (s == "uniform-dual") l = AxisLayout::UniformDual;
        else if (s == "shifted-dual") l = AxisLayout::ShiftedDual;
        else if (s == "shifted-both") l = AxisLayout::ShiftedBoth;
        else if (s != "uniform-primal")
            throw ConfigError(mesh.child("layout").path(), "unknown layout '" + s + "' (known: uniform-primal, uniform-dual, "
                                                           "shifted-dual, shifted-both)");
        if (periodic[static_cast<std::size_t>(a)]) l = AxisLayout::UniformPrimal;
        if ((l == AxisLayout::ShiftedDual || l == AxisLayout::ShiftedBoth) &&
            cells[static_cast<std::size_t>(a)] < declib::stag::shifted_layout_min_cells)
            throw ConfigError(mesh.child("layout").path(), "the shifted layouts need at least " +
                                                               std::to_string(declib::stag::shifted_layout_min_cells) +
                                                               " cells on axis " + std::to_string(a));
        out.push_back(l);
    }
    return out;
}

} // namespace

std::shared_ptr<const DecContext> DecContext::create(MPI_Comm comm, const Config& mesh,
                                                     std::shared_ptr<const Scales> scales)
{
    mesh.expect_keys({"dim", "cells", "lengths", "origin", "periodic", "grid_mapping", "stencil_width", "boundaries",
                      "geometry", "layout"});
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
    ctx->layouts_ = parse_layouts(mesh, n, ctx->cells_, ctx->periodic_);
    if (ctx->geometry_.type == MeshGeometry::Type::PerturbedLine && !ctx->uniform_cells())
        throw ConfigError(mesh.child("layout").path(), "perturbed-line needs the layout uniform-primal");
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
    const detail::ReferenceBox box{cells_, lengths_, origin_, periodic_, layouts_};
    try {
        switch (n) {
        case 1: manifold_ = build<1>(comm, box, width, mapping, mg); break;
        case 2: manifold_ = build<2>(comm, box, width, mapping, mg); break;
        default: manifold_ = build<3>(comm, box, width, mapping, mg); break;
        }
    } catch (const declib::Error& e) {
        throw ConfigError(mesh.has("geometry") ? mesh.child("geometry").path() : (mesh.path().empty() ? "mesh" : mesh.path()),
                          e.what());
    }
    reference_ = manifold_;
    if (mapped()) {
        const MeshGeometry identity;
        const auto* topo = &manifold_->topology();
        switch (n) {
        case 1: reference_ = build<1>(comm, box, width, mapping, identity, topo); break;
        case 2: reference_ = build<2>(comm, box, width, mapping, identity, topo); break;
        default: reference_ = build<3>(comm, box, width, mapping, identity, topo); break;
        }
    }
    const declib::FormType density{n, declib::Orientation::Twisted, declib::Bundle::scalar()};
    if (mapped() || !uniform_cells()) {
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
    if (mg.type == MeshGeometry::Type::Stretched)
        for (int a = 0; a < n; ++a) {
            const auto x = vertex_planes(a);
            end_widths_[static_cast<std::size_t>(a)] = {x[1] - x[0], x[x.size() - 1] - x[x.size() - 2]};
        }
    const bool annulus = mg.type == MeshGeometry::Type::Annulus && uniform_cells();
    if (annulus) {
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
        if (annulus) {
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
        } else if (mg.type != MeshGeometry::Type::PerturbedLine && (mapped() || !uniform_cells())) {
            widths = measured_widths();
            VecMin(widths.global_vec(), nullptr, &min_spacing_);
        }
        centroids_ = std::make_shared<const std::vector<declib::Form>>(std::move(centroids));
        widths_ = std::make_shared<const declib::Form>(std::move(widths));
    }
}

declib::Form DecContext::measured_widths() const
{
    using declib::StencilValue;
    const int n = dim_;
    // The primal cells: those of the densities, or with the densities on the dual complex those they overlap.
    const declib::FormSpace& densities = volumes_->space();
    const bool primal = densities.cells().complex == declib::Complex::Primal;
    const auto host = primal == (densities.type().orientation == declib::Orientation::Twisted) ? declib::Orientation::Twisted
                                                                                              : declib::Orientation::Straight;
    auto volumes = volumes_;
    if (!primal)
        volumes = std::make_shared<const declib::Form>(
            manifold_->space({n, host, declib::Bundle::scalar()})->from_function([](std::span<const Real>, std::span<Scalar> v) {
                v[0] = 1;
            }));
    // The coordinates of the vertices as 0-forms, and what each of them grows by across a periodic axis.
    const auto vertices = manifold_->space({0, host, declib::Bundle::scalar()});
    std::vector<std::shared_ptr<const declib::Form>> x;
    for (int k = 0; k < n; ++k)
        x.push_back(std::make_shared<const declib::Form>(
            vertices->from_function([k](std::span<const Real> at, std::span<Scalar> v) { v[0] = at[k]; })));
    x.push_back(volumes);
    std::array<std::array<std::vector<Scalar>, 3>, 3> wrap; // [axis][coordinate], by element
    const std::vector<Real> first(origin_.begin(), origin_.begin() + n);
    std::vector<Real> from(first.size()), to(first.size());
    image(first, from);
    for (int a = 0; a < n; ++a) {
        if (!periodic_[a]) continue;
        auto last = first;
        last[a] += lengths_[a];
        image(last, to);
        for (int k = 0; k < n; ++k) {
            wrap[a][k].assign(static_cast<std::size_t>(cells_[a]), 0);
            wrap[a][k][0] = to[k] - from[k];
        }
    }
    declib::Form widths = volumes->space().zeros();
    declib::StencilOperator::create(
        {}, widths.space_ptr(),
        [n, wrap](declib::Stencil& s) {
            using Point = std::array<StencilValue, 3>;
            // The vertex at the cell's first corner plus `at`: the first vertex past the end of a periodic axis is
            // stored as that of element 0.
            auto vertex = [&](const std::array<int, 3>& at) {
                Point p;
                for (int k = 0; k < n; ++k) {
                    p[k] = s.coefficient(k, 0u, at);
                    for (int a = 0; a < n; ++a)
                        if (at[a] == 1 && !wrap[a][k].empty()) p[k] += s.table(a, wrap[a][k], 1);
                }
                return p;
            };
            // The area between the vertices of the face normal to `axis`: an edge in 2D, half the cross product of
            // the diagonals in 3D.
            auto area = [&](int axis, int side) {
                auto corner = [&](int first, int second) {
                    std::array<int, 3> at{0, 0, 0};
                    at[axis] = side;
                    at[(axis + 1) % n] = first;
                    if (n == 3) at[(axis + 2) % n] = second;
                    return vertex(at);
                };
                auto between = [&](const Point& p, const Point& q) {
                    Point d;
                    for (int k = 0; k < n; ++k) d[k] = q[k] - p[k];
                    return d;
                };
                StencilValue square = s.constant(0);
                if (n == 2) {
                    const Point d = between(corner(0, 0), corner(1, 0));
                    for (int k = 0; k < 2; ++k) square += d[k] * d[k];
                    return declib::stencil_math::sqrt(square);
                }
                const Point d = between(corner(0, 0), corner(1, 1)), e = between(corner(1, 0), corner(0, 1));
                for (int k = 0; k < 3; ++k) {
                    const int i = (k + 1) % 3, j = (k + 2) % 3;
                    const StencilValue c = d[i] * e[j] - d[j] * e[i];
                    square += c * c;
                }
                return 0.5 * declib::stencil_math::sqrt(square);
            };
            const unsigned cell = s.range_strata().at(0);
            StencilValue largest = s.constant(n == 1 ? 1 : 0);
            if (n > 1)
                for (int a = 0; a < n; ++a)
                    for (int side = 0; side < 2; ++side) largest = declib::stencil_math::max(largest, area(a, side));
            s.assign(cell, declib::stencil_math::abs(s.coefficient(n, cell)) / largest);
        },
        "widths of the cells", x, detail::at_setup())
        ->apply({}, widths);
    if (primal) return widths;
    declib::Form smallest = densities.zeros();
    declib::StencilOperator::create(
        {}, smallest.space_ptr(),
        [n](declib::Stencil& s) {
            const unsigned cell = s.coefficient_strata(0).at(0);
            StencilValue least = s.constant(PETSC_MAX_REAL);
            for (int c = 0; c < (1 << n); ++c) {
                std::array<int, 3> at{0, 0, 0};
                for (int a = 0; a < n; ++a) at[a] = -((c >> a) & 1);
                // Beyond a wall there is no cell, and the value is 0.
                const StencilValue w = s.coefficient(0, cell, at);
                least = declib::stencil_math::select(-w, least, declib::stencil_math::min(least, w));
            }
            s.assign(s.range_strata().at(0), least);
        },
        "smallest widths of the cells around a vertex", {std::make_shared<const declib::Form>(std::move(widths))},
        detail::at_setup())
        ->apply({}, smallest);
    return smallest;
}

bool DecContext::uniform_cells() const noexcept
{
    return std::all_of(layouts_.begin(), layouts_.end(), [](declib::stag::AxisLayout l) {
        return l == declib::stag::AxisLayout::UniformPrimal;
    });
}

bool DecContext::keeps_box() const noexcept
{
    switch (geometry_.type) {
    case MeshGeometry::Type::Annulus: return false;
    case MeshGeometry::Type::Sheared: return geometry_.shear == std::round(geometry_.shear);
    case MeshGeometry::Type::Wavy:
        return geometry_.shape == MeshGeometry::Shape::Product || geometry_.amplitude == 0 ||
               std::all_of(periodic_.begin(), periodic_.end(), [](bool p) { return p; });
    default: return true;
    }
}

void DecContext::image(std::span<const Real> xi, std::span<Real> x) const
{
    auto apply = [&]<int Dim>(std::integral_constant<int, Dim>) {
        if (const auto* g = dynamic_cast<const declib::stag::GridMappedGeometry<Dim>*>(&manifold_->geometry())) g->map(xi, x);
        else std::copy(xi.begin(), xi.end(), x.begin());
    };
    switch (dim_) {
    case 1: apply(std::integral_constant<int, 1>{}); break;
    case 2: apply(std::integral_constant<int, 2>{}); break;
    default: apply(std::integral_constant<int, 3>{}); break;
    }
}

void DecContext::preimage(std::span<const Real> x, std::span<Real> xi) const
{
    std::copy(x.begin(), x.end(), xi.begin());
    const detail::ReferenceBox box{cells_, lengths_, origin_, periodic_, layouts_};
    constexpr int steps = 50; // Newton's method; the maps are smooth and close to the identity
    switch (geometry_.type) {
    case MeshGeometry::Type::Annulus: {
        const auto& g = geometry_;
        const Real dx = x[0] - g.center[0], dy = x[1] - g.center[1];
        // The angle closest to the middle of the sector.
        const Real middle = (g.angles[0] + g.angles[1]) / 2, c = std::cos(middle), s = std::sin(middle);
        const Real th = middle + std::atan2(c * dy - s * dx, c * dx + s * dy);
        xi[0] = origin_[0] + lengths_[0] * (std::hypot(dx, dy) - g.radii[0]) / (g.radii[1] - g.radii[0]);
        xi[1] = origin_[1] + lengths_[1] * (th - g.angles[0]) / (g.angles[1] - g.angles[0]);
        break;
    }
    case MeshGeometry::Type::Stretched:
        for (int a = 0; a < dim_; ++a)
            for (int k = 0; k < steps; ++k) {
                const Real d = (detail::stretched(geometry_, box, a, xi[a]) - x[a]) / detail::stretched_derivative(geometry_, box, a, xi[a]);
                xi[a] -= d;
                if (std::abs(d) < 1e-14 * lengths_[a]) break;
            }
        break;
    case MeshGeometry::Type::Wavy:
    case MeshGeometry::Type::Sheared:
        for (int k = 0; k < steps; ++k) {
            std::array<Real, 3> r{};
            std::array<Real, 9> J{};
            const auto n = static_cast<std::size_t>(dim_);
            detail::box_map(geometry_, box, xi, std::span<Real>(r.data(), n));
            detail::box_jacobian(geometry_, box, xi, std::span<Real>(J.data(), n * n));
            for (std::size_t a = 0; a < n; ++a) r[a] -= x[a];
            // Gauss's elimination; the diagonal dominates.
            for (std::size_t c = 0; c < n; ++c)
                for (std::size_t b = 0; b < n; ++b) {
                    if (b == c) continue;
                    const Real f = J[b * n + c] / J[c * n + c];
                    for (std::size_t e = c; e < n; ++e) J[b * n + e] -= f * J[c * n + e];
                    r[b] -= f * r[c];
                }
            Real largest = 0;
            for (std::size_t a = 0; a < n; ++a) {
                const Real d = r[a] / J[a * n + a];
                xi[a] -= d;
                largest = std::max(largest, std::abs(d) / lengths_[a]);
            }
            if (largest < 1e-14) break;
        }
        break;
    default: break;
    }
}

std::vector<Real> DecContext::vertex_planes(int axis) const
{
    const detail::ReferenceBox box{cells_, lengths_, origin_, periodic_, layouts_};
    const auto grid = box.axis(axis);
    std::vector<Real> x;
    for (int i = 0; i <= grid.N; ++i) {
        x.push_back(grid.vertex(i));
        if (geometry_.type == MeshGeometry::Type::Stretched) x.back() = detail::stretched(geometry_, box, axis, x.back());
    }
    return x;
}

declib::Form DecContext::axis_widths(int axis) const
{
    if (mapped() && geometry_.type != MeshGeometry::Type::Stretched)
        throw Error("axis_widths: the cells of a '" + geometry_.name + "' grid are not boxes");
    const auto x = vertex_planes(axis);
    std::vector<Scalar> widths;
    for (std::size_t i = 0; i + 1 < x.size(); ++i) widths.push_back(x[i + 1] - x[i]);
    declib::Form out = volumes_->space().zeros();
    if (out.space().cells().complex != declib::Complex::Primal)
        throw Error("axis_widths: the densities are not on the primal cells of the mesh");
    declib::StencilOperator::create(
        {}, out.space_ptr(),
        [axis, widths](declib::Stencil& s) { s.assign(s.range_strata().at(0), s.table(axis, widths)); },
        "widths along an axis", {}, detail::at_setup())
        ->apply({}, out);
    return out;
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

void DecContext::check_inflow_grid(const std::string& who) const
{
    const auto t = geometry_.type;
    if (has_inflow() && (t == MeshGeometry::Type::Wavy || t == MeshGeometry::Type::Sheared || t == MeshGeometry::Type::Rough))
        throw ConfigError("mesh.geometry", who + " takes no inflow faces on '" + geometry_.name + "' grids");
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
        y[axis] += sign * (geometry_.type == MeshGeometry::Type::Stretched ? end_widths_[axis][side] : spacing(axis));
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

Real DecContext::turn_beyond_face(int axis, int side) const
{
    if (geometry_.type != MeshGeometry::Type::Annulus || axis != 1) return 0;
    return (side == 0 ? -1 : 1) * (geometry_.angles[1] - geometry_.angles[0]) / static_cast<Real>(cells_[1]);
}

bool DecContext::on_face(int axis, int side, std::span<const Real> x) const
{
    if (geometry_.type != MeshGeometry::Type::Annulus || axis > 1)
        return std::abs(x[axis] - origin_[axis] - side * lengths_[axis]) < 1e-6 * spacing(axis);
    const auto& g = geometry_;
    const Real dx = x[0] - g.center[0], dy = x[1] - g.center[1], r = std::hypot(dx, dy);
    if (axis == 0) return std::abs(r - g.radii[side]) < 1e-6 * (g.radii[1] - g.radii[0]) / static_cast<Real>(cells_[0]);
    // The angle to the face, in (-pi, pi].
    const Real c = std::cos(g.angles[side]), s = std::sin(g.angles[side]);
    return std::abs(std::atan2(c * dy - s * dx, c * dx + s * dy)) <
           1e-6 * std::abs(g.angles[1] - g.angles[0]) / static_cast<Real>(cells_[1]);
}

Real DecContext::distance_to_face(int axis, int side, std::span<const Real> x) const
{
    if (geometry_.type != MeshGeometry::Type::Annulus || axis > 1) return std::abs(x[axis] - origin_[axis] - side * lengths_[axis]);
    const auto& g = geometry_;
    const Real dx = x[0] - g.center[0], dy = x[1] - g.center[1], r = std::hypot(dx, dy);
    if (axis == 0) return std::abs(r - g.radii[side]);
    const Real c = std::cos(g.angles[side]), s = std::sin(g.angles[side]), into = side == 0 ? 1 : -1;
    Real angle = into * std::atan2(c * dy - s * dx, c * dx + s * dy);
    if (angle < -1e-9) angle += 2 * std::numbers::pi; // a sector of more than half a circle
    return r * std::abs(angle);
}

declib::Orientation parse_orientation(const Config& value)
{
    const auto s = value.as<std::string>();
    if (s == "straight") return declib::Orientation::Straight;
    if (s == "twisted") return declib::Orientation::Twisted;
    throw ConfigError(value.path(), "unknown orientation '" + s + "' (known: straight, twisted)");
}

} // namespace gemina
