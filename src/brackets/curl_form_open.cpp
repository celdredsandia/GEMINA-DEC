#include "curl_form_open.hpp"

#include <algorithm>
#include <cmath>
#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "../discrete/boundary_faces.hpp"
#include "shallow_water_metric.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;
using declib::Expr;
using declib::Form;

/// The speed of outgoing waves is taken as at least this part of c, which is reached where fluid enters at 0.9 c.
constexpr Real slowest = 0.1;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("curl-form: PETSc error");
}

Expr parameter(const std::shared_ptr<Form>& f, const char* name) { return Expr::parameter(std::shared_ptr<const Form>(f), name); }

std::unique_ptr<Form> own(Form f) { return std::make_unique<Form>(std::move(f)); }

/// 1 / f where f is not zero.
Form reciprocal(Form f)
{
    check(VecReciprocal(f.global_vec()));
    return f;
}

Form product(Form a, const Form& b)
{
    check(VecPointwiseMult(a.global_vec(), a.global_vec(), b.global_vec()));
    return a;
}

Form absolute(Form f)
{
    check(VecAbs(f.global_vec()));
    return f;
}

/// The straight 1-form of @p along times the unit vectors along the two axes of the mesh.
Form mesh_vector(const DecContext& ctx, const declib::SpacePtr& S1, std::array<Real, 2> along)
{
    const bool polar = ctx.geometry().type == MeshGeometry::Type::Annulus;
    return S1->from_function([polar, along, c = ctx.geometry().center](std::span<const Real> p, std::span<Scalar> out) {
        const Real x = p[0] - c[0], y = p[1] - c[1], r = polar ? std::hypot(x, y) : 1, e0 = polar ? x / r : 1, e1 = polar ? y / r : 0;
        out[0] = along[0] * e0 - along[1] * e1;
        out[1] = along[0] * e1 + along[1] * e0;
    }, declib::FieldKind::OneForm);
}

/// 1 on the entries of @p part that are those of @p all, 0 where they are 0 up to round-off.
Form indicator(Form part, const Form& all)
{
    Form out = absolute(product(std::move(part), reciprocal(all.copy())));
    check(VecFilter(out.global_vec(), 0.5));
    return out;
}

void add(Expr& sum, const Expr& e) { sum = sum ? sum + e : e; }

/// max(c + u, a part of c).
Expr outgoing_speed(const Expr& c, const Expr& u) { return vw::max(c + u, slowest * c); }

} // namespace

std::vector<declib::BoundaryRegion> CurlFormOpenBoundary::regions(const DecContext& ctx)
{
    std::vector<declib::BoundaryRegion> open;
    for (int axis = 0; axis < ctx.dim(); ++axis)
        for (int side = 0; side < 2; ++side) {
            const auto type = ctx.boundary(axis, side);
            if (type == BoundaryType::Transmissive || type == BoundaryType::Inflow || type == BoundaryType::Mixed)
                open.push_back(declib::BoundaryRegion::face(axis, side == 0 ? declib::Side::Low : declib::Side::High));
        }
    return open;
}

CurlFormOpenBoundary::CurlFormOpenBoundary(std::shared_ptr<const DecContext> ctx, const VariableSet& vars, Bracket bracket,
                                           std::string path)
    : ctx_(std::move(ctx)), path_(std::move(path)), b_(std::move(bracket))
{
    for (std::size_t i = 0; i < vars.size(); ++i) {
        state_spaces_.push_back(vars.space(vars[i].name));
        gradient_spaces_.push_back(vars.dual_space(vars[i].name));
    }
    S1_ = vars.space("v"), T1_ = vars.dual_space("v"), T2_ = vars.space("h"), S0_ = vars.dual_space("h");
    T0_ = declib::ExteriorDerivative::create(S1_)->range()->dual_space();
    star_ = declib::HodgeStar::create(S1_);
    dF_ = declib::ExteriorDerivative::create(T1_);
    dB_ = declib::ExteriorDerivative::create(S0_);
    to_cells_ = declib::layout_identity(S0_, T2_);
    to_centers_ = declib::layout_identity(T2_, S0_);
    to_straight_ = declib::layout_identity(T1_, S1_);
    to_twisted_ = declib::layout_identity(S1_, T1_);
    phi_ = declib::TriskPhi::create(S1_);
    mean_ = declib::transpose_right(phi_);
    one_ = own(ones(S1_));
    inverse_mean_ = own(reciprocal((*mean_)(*one_, ones(T2_))));
    inv_vol_ = own(reciprocal(declib::trisk_cell_measures(T2_)));
    edge_length_ = own(absolute(mesh_vector(*ctx_, S1_, {1, 1})));
    length_ = own(absolute((*star_)(mesh_vector(*ctx_, S1_, {1, 1}))));
    zero0_ = own(S0_->zeros()), zero1_ = own(T1_->zeros()), zeroq_ = own(T0_->zeros());
    const bool edges = b_.wall_values != nullptr;

    const auto open = regions(*ctx_);
    if (edges) {
        const auto closure = declib::TriskWallClosure::create(S1_, nullptr, open);
        open_values_ = closure->wall_bernoulli_node();
        circulation_ = closure->circulation_tendency_node();
        wall_d_ = declib::BoundaryExteriorDerivative::create(S0_);
    } else {
        const auto closure = declib::TriskOpenBoundary::create(T1_, open);
        open_pv_ = closure->open_pv_node();
        slot_flux_ = closure->slot_flux_node();
    }
    const Form unit_flux = (*star_)(mesh_vector(*ctx_, S1_, {1, 1}));
    unit_outward_ = {own(unit_flux.copy()), own(unit_flux.copy())};
    check(VecScale(unit_outward_[0]->global_vec(), -1));
    for (int axis = 0; axis < 2; ++axis)
        for (int side = 0; side < 2; ++side) {
            if (ctx_->periodic()[static_cast<std::size_t>(axis)]) continue;
            const auto type = ctx_->boundary(axis, side);
            const auto segments = ctx_->segments(axis, side);
            if (type == BoundaryType::SlipWall) continue;
            const bool parts = type == BoundaryType::Mixed || (type == BoundaryType::Inflow && segments.size() > 1);
            if (parts && !edges)
                throw ConfigError(segments.front()->path, "curl-form with straight-on-primal needs one boundary type and state for all of a face");
            for (std::size_t part = 0; part < (parts ? segments.size() : 1); ++part) {
                const BoundarySegment& segment = *segments[part];
                if (segment.type == BoundaryType::SlipWall) continue;
                Face f;
                f.segment = segment.index;
                f.axis = axis, f.side = side, f.inflow = segment.type == BoundaryType::Inflow;
                const auto region = declib::BoundaryRegion::face(axis, side == 0 ? declib::Side::Low : declib::Side::High);
                f.flux_mask = own(indicator((*star_)(mesh_vector(*ctx_, S1_, {axis == 0 ? 1.0 : 0.0, axis == 1 ? 1.0 : 0.0})), unit_flux));
                f.tangential = own((*to_straight_)(indicator((*star_)(mesh_vector(*ctx_, S1_, {axis == 1 ? 1.0 : 0.0, axis == 0 ? 1.0 : 0.0})), unit_flux)));
                const Real out = side == 0 ? -1 : 1;
                if (edges) {
                    const Form all = ones(T1_);
                    Form whole = all.copy();
                    whole.axpy(-1, (*declib::boundary_projection(T1_, {region}))(all));
                    f.mask = own(parts ? detail::segment_faces(*ctx_, T1_, segment) : whole.copy());
                    // The orientation of the edges is that of the flux of a unit velocity along the axis.
                    Form n = product(product(unit_flux.copy(), reciprocal(absolute(unit_flux.copy()))), *f.mask);
                    check(VecScale(n.global_vec(), out));
                    f.normal = own(std::move(n));
                    // The unit inward flux through the other edges: what it brings into the cell beside the face is its value there.
                    Form inner = all.copy();
                    inner.axpy(-1, whole);
                    inner = product(product(std::move(inner), *f.flux_mask), unit_flux);
                    check(VecScale(inner.global_vec(), -out));
                    f.last_edges = own(std::move(inner));
                    Form length = product((*mean_)(*one_, (*dF_)(*f.last_edges)), *inverse_mean_);
                    f.inverse_last = own(product(reciprocal(std::move(length)), *f.mask));
                } else {
                    // The flux of a unit outward velocity leaves the cells beside the face through no other side.
                    // On an annulus it diverges, hence the cells come from the signs of the flux.
                    const Form normal_flux = product(unit_flux.copy(), *f.flux_mask);
                    Form beside = (*dF_)(product(normal_flux.copy(), reciprocal(absolute(normal_flux.copy()))));
                    check(VecScale(beside.global_vec(), -out));
                    check(VecPointwiseMax(beside.global_vec(), beside.global_vec(), T2_->zeros().global_vec()));
                    check(VecFilter(beside.global_vec(), 0.5));
                    Form inside = product(absolute((*dF_)(normal_flux)), beside);
                    f.inverse_length = own(reciprocal(std::move(inside)));
                    f.closure = declib::TriskOpenBoundary::create(T1_, {region});
                    f.slot = f.closure->radiation_flux_node(1, 1);
                    const auto data = [&](const Form& X) { return slot_data(f, X, *zeroq_, *zero1_); };
                    f.offset = own(data(*zero0_));
                    Form one = data(ones(S0_));
                    one.axpy(-1, *f.offset);
                    f.inverse_slot = own(reciprocal(std::move(one)));
                }
                faces_.push_back(std::move(f));
            }
        }
    if (edges) {
        // The jump of a unit function at the faces, with zero outside: its wall values are those that make it constant.
        unit_jump_ = own((*dB_)(ones(S0_)));
        // The walls in the sides that are open in other parts.
        Form walls = ones(T1_);
        walls.axpy(-1, (*declib::boundary_projection(T1_, open))(ones(T1_)));
        for (const Face& f : faces_) walls.axpy(-1, *f.mask);
        if (walls.norm2() > 0.5) walls_ = own(std::move(walls));
        // A vertex between two exterior states takes the mean of their vorticities.
        Form sum = ones(T0_);
        for (Face& f : faces_)
            if (f.inflow) {
                f.vertices = boundary_mask(T0_, f);
                sum.axpy(1, *f.vertices);
            }
        sum.axpy(-1, ones(T0_));
        check(VecPointwiseMax(sum.global_vec(), sum.global_vec(), ones(T0_).global_vec()));
        for (Face& f : faces_)
            if (f.inflow) check(VecPointwiseDivide(f.vertices->global_vec(), f.vertices->global_vec(), sum.global_vec()));
    } else {
        Form flux = T1_->zeros();
        Form data = T1_->boundary_space()->zeros();
        for (const Face& f : faces_) data.axpy(1, reciprocal(f.inverse_slot->copy()));
        flux.set_boundary_values(data);
        outflow_ = own(std::move(flux));
    }
    for (Face& f : faces_)
        if (f.inflow) {
            f.exterior = std::make_unique<Exterior>();
            build_exterior(f);
        }
}

Expr CurlFormOpenBoundary::potential(const Expr& e) const { return ctx_->scales() ? ctx_->scales()->potential_factor() * e : e; }

Expr CurlFormOpenBoundary::cell(const Expr& B) const { return (*to_cells_)(B); }

Expr CurlFormOpenBoundary::at_edges(const Expr& c) const
{
    return vw::multiply(constant(*inverse_mean_, "1/mean"), (*mean_)(constant(*one_, "1"), c));
}

Expr CurlFormOpenBoundary::tangential_energy(const Face& f, const StateExprs& x) const
{
    const Expr& v = x.at(b_.v);
    const Expr K = (*phi_)(vw::multiply(constant(*f.tangential, "tangential"), v), (*star_)(v));
    return 0.5 * vw::multiply(K, constant(*inv_vol_, "1/|c|"));
}

Expr CurlFormOpenBoundary::extrapolated(const Expr& in_cell, const Expr& on_edge, const Expr& leaves) const
{
    const Expr size = vw::max(in_cell, -in_cell), limited = vw::max(vw::min(in_cell - on_edge, size), -size);
    return in_cell + (leaves ? vw::multiply(leaves, limited) : limited);
}

Expr CurlFormOpenBoundary::on_last_edge(const Face& f, const Expr& r) const
{
    if (!b_.wall_values) return outward(f, vw::multiply(constant(*unit_outward_[static_cast<std::size_t>(f.side)], "unit flux"), r));
    return vw::multiply(at_edges((*dF_)(vw::multiply(constant(*f.last_edges, "last edges"), r))), constant(*f.inverse_last, "1/|last edges|"));
}

Expr CurlFormOpenBoundary::outward(const Face& f, const Expr& flux) const
{
    return -vw::multiply(constant(*f.inverse_length, "1/|b|"), (*dF_)(vw::multiply(constant(*f.flux_mask, "normal"), flux)));
}

Expr CurlFormOpenBoundary::slots(const Face& f, const Expr& c) const
{
    return declib::boundary_values((*f.slot)({(*to_centers_)(c), constant(*zeroq_, "0"), constant(*zero1_, "0")})) -
           constant(*f.offset, "offset");
}

Expr CurlFormOpenBoundary::multiplier(const Expr& r) const
{
    return declib::boundary_values((*b_.wall_values)({r, constant(*zero0_, "0")}));
}

Expr CurlFormOpenBoundary::trace(const Expr& e) const
{
    return multiplier(vw::multiply(constant(*unit_jump_, "d 1"), (*to_straight_)(e)));
}

Form CurlFormOpenBoundary::slot_data(const Face& f, const Form& X, const Form& q, const Form& F) const
{
    Form out = T1_->zeros();
    f.slot->apply({&X, &q, &F}, out);
    return out.boundary_values();
}

Expr CurlFormOpenBoundary::inside(const Expr& q) const
{
    return open_pv_ ? declib::boundary_values((*open_pv_)({constant(*outflow_, "outflow"), q, q})) : Expr{};
}

std::vector<Expr> CurlFormOpenBoundary::expression(const StateExprs& x, const GradientExprs& g, const Expr& closed,
                                                   OpenFaceFluxes* fluxes) const
{
    return b_.wall_values ? through_edges(x, g, fluxes) : through_slots(x, g, closed, fluxes);
}

std::vector<Expr> CurlFormOpenBoundary::through_edges(const StateExprs& x, const GradientExprs& g, OpenFaceFluxes* fluxes) const
{
    // The values on the edges in the faces, as twisted 1-forms.
    std::vector<Expr> out(x.size());
    const Expr &h = x.at(b_.h), &S = x.at(b_.S), &F = g.at(b_.v);
    const Expr iv = constant(*inv_vol_, "1/|c|"), V = (*star_)(x.at(b_.v)), per_length = constant(reciprocal(length_->copy()), "1/|f|");
    const Expr h_c = at_edges(vw::multiply(h, iv)), s_c = at_edges(vw::divide(S, h));
    const Expr closed = (*b_.no_flux)(F), at_faces = F - closed, q = b_.potential_vorticity(x);
    const Expr Bh = at_edges(cell(g.at(b_.h))), BS = at_edges(cell(g.at(b_.S)));
    // The depth in F is that of the cell; depth is the ratio of the depth in the face to it.
    Expr depth = vw::plus(constant(*zero1_, "0"), 1), q_in, inside, head, passed, brought_in; // inside, passed: of QFo and QFc, on the faces that need them
    std::vector<Expr> ratios(b_.densities.size()), own_ratios(b_.densities.size()); // the second: of what leaves alone
    for (const Face& f : faces_) {
        const Expr mask = constant(*f.mask, "face"), u = vw::multiply(vw::multiply(constant(*f.normal, "outward"), V), per_length);
        const auto at_face = [&mask](const Expr& e) { return vw::multiply(mask, e); };
        const Expr own_depth = vw::divide(extrapolated(h_c, on_last_edge(f, h_c), {}), h_c);
        const auto own_ratio = [&](std::size_t k, const Expr& leaves) {
            return extrapolated(at_edges(vw::divide(x.at(b_.densities[k].index), h)), on_last_edge(f, b_.densities[k].ratio(x)), leaves);
        };
        // B_w keeps v_t at zero up to the term of the outgoing wave, u_t = -(c + u) d_n u.
        const auto transmitted = [&] {
            const Expr change = vw::multiply(at_edges((*dF_)(vw::multiply(constant(*f.flux_mask, "normal"), V))), per_length);
            const Expr c = vw::sqrt(potential(vw::multiply(s_c, h_c)));
            return vw::multiply(outgoing_speed(c, u - 0.5 * change), 0.5 * change);
        };
        if (!f.inflow) {
            add(head, at_face(transmitted()));
            add(inside, mask);
            for (std::size_t k = 0; k < b_.densities.size(); ++k) {
                add(ratios[k], at_face(own_ratio(k, vw::step(u))));
                add(own_ratios[k], at_face(own_ratio(k, vw::step(u))));
            }
            depth = depth + at_face(vw::multiply(vw::step(u), vw::plus(own_depth, -1)));
            continue;
        }
        const Exterior& e = *f.exterior;
        const Expr h_T = parameter(e.h, "h_T"), s_T = parameter(e.s, "s_T"), b_T = parameter(e.b, "b_T"), u_T = parameter(e.u, "u_T"),
                   K_n = parameter(e.normal_energy, "K_n"), K_t = parameter(e.tangential_energy, "K_t");
        // Faster than the waves: what enters brings its flux as well as its head, what leaves takes nothing from outside.
        const Expr all = parameter(e.enters_fast, "enters fast"), none = parameter(e.leaves_fast, "leaves fast");
        const auto unless = [](const Expr& fast, const Expr& r) { return vw::multiply(vw::plus(-fast, 1), r); };
        const Expr leaves = unless(all, vw::step(u)), enters = vw::plus(-leaves, 1);
        const auto side = [&](const Expr& in, const Expr& from) { return vw::multiply(leaves, in) + vw::multiply(enters, from); };
        // s h of the state with the buoyancy s and the pressure of the exterior state is h_T sqrt(s_T s).
        const Expr s = side(s_c, s_T), sh = potential(vw::multiply(h_T, vw::sqrt(vw::multiply(s_T, s))));
        const Expr K_in = at_edges(tangential_energy(f, x)) + parameter(e.tangential_step, "K_t,T - K_t,in");
        const Expr target = K_n + side(K_in, K_t) + sh + vw::multiply(s, b_T);
        // At the pressure of the cell the buoyancy that enters has the depth h_c sqrt(s_c / s_T).
        depth = depth + at_face(vw::plus(unless(all, side(own_depth, vw::multiply(parameter(e.pressure_step, "p_T/p_in"), vw::sqrt(vw::divide(s_c, s_T))))), -1));
        add(brought_in, vw::multiply(vw::multiply(all, constant(*f.normal, "outward")), vw::multiply(constant(*length_, "|f|"), vw::multiply(h_T, u_T))));
        const Expr c = vw::sqrt(sh), w = vw::max(outgoing_speed(c, u_T), -(c + u_T));
        const Expr D = target + vw::multiply(w, u - u_T) - Bh - vw::multiply(s, BS);
        add(head, at_face(unless(none, D) + vw::multiply(none, transmitted())));
        add(passed, unless(none, mask));
        add(inside, vw::multiply(none, mask));
        for (std::size_t k = 0; k < b_.densities.size(); ++k) {
            add(ratios[k], at_face(side(own_ratio(k, {}), parameter(e.ratios[k], "a/h_T"))));
            add(own_ratios[k], at_face(own_ratio(k, {})));
        }
        q_in = (q_in ? q_in : q) + vw::multiply(parameter(f.vertices, "vertices"), parameter(e.q, "q_T") - q);
    }
    if (walls_) add(inside, constant(*walls_, "walls")); // v_t = 0 there
    Expr through = vw::multiply(depth, at_faces);
    if (brought_in) through = through + brought_in;
    const Expr QFo = b_.vorticity_term(x, through, {}, through, {}), QFc = b_.vorticity_term(x, closed, {}, closed, {});
    if (fluxes) {
        Expr from_outside = constant(*zero1_, "0"); // 1 on the edges where the exterior state enters
        std::vector<Expr> brought(b_.densities.size(), from_outside);
        for (const Face& f : faces_) {
            if (!f.inflow) continue;
            const Expr mask = constant(*f.mask, "face"),
                       enters = vw::multiply(mask, vw::plus(-vw::step(vw::multiply(constant(*f.normal, "outward"), through)), 1));
            from_outside = from_outside + enters;
            for (std::size_t k = 0; k < b_.densities.size(); ++k)
                brought[k] = brought[k] + vw::multiply(enters, parameter(f.exterior->ratios[k], "a/h_T"));
        }
        fluxes->enters = -(*dF_)(vw::multiply(from_outside, through));
        const Expr leaving = vw::multiply(vw::plus(-from_outside, 1), through);
        fluxes->leaves = (*dF_)(leaving);
        for (std::size_t k = 0; k < b_.densities.size(); ++k) {
            fluxes->carried[b_.densities[k].index] = -(*dF_)(vw::multiply(brought[k], through));
            fluxes->left[b_.densities[k].index] = (*dF_)(vw::multiply(own_ratios[k], leaving));
        }
    } else {
        out[b_.h] = -(*dF_)(through);
        for (std::size_t k = 0; k < b_.densities.size(); ++k) out[b_.densities[k].index] = -(*dF_)(vw::multiply(ratios[k], through));
    }
    Expr data = trace(head);
    const auto masked = [this](const Expr& mask, const Expr& r) {
        return multiplier(vw::multiply((*to_straight_)(mask), r));
    };
    if (inside) data = data + masked(inside, QFo);
    if (passed) data = data - masked(passed, QFc);
    const Expr B = (*open_values_)({QFo, declib::with_boundary_values(constant(*zero0_, "0"), data)});
    out[b_.v] = -QFo - (*dB_)(B);
    if (b_.v_wall)
        out[*b_.v_wall] = declib::boundary_values((*circulation_)({constant(S1_->zeros(), "0"), B, q, closed + through, q_in ? q_in : q}));
    return out;
}

std::vector<Expr> CurlFormOpenBoundary::through_slots(const StateExprs& x, const GradientExprs& g, const Expr& closed,
                                                      OpenFaceFluxes* fluxes) const
{
    // The values in the half cells beside the faces, as densities.
    std::vector<Expr> out(x.size());
    const Expr &h = x.at(b_.h), &S = x.at(b_.S), &F = g.at(b_.v);
    const Expr h_c = vw::multiply(h, constant(*inv_vol_, "1/|c|")), s_c = vw::divide(S, h), V = (*star_)(x.at(b_.v));
    const Expr Bh = cell(g.at(b_.h)), BS = cell(g.at(b_.S)), q = b_.potential_vorticity(x);
    // What enters through a transmissive face has the velocity of the edges in it, thus no relative vorticity.
    const Expr q_f = b_.coriolis_part(x);
    Expr flux, q_in = inside(q_f), q_f_in = q_in;
    std::vector<Expr> density_flux(b_.densities.size());
    struct Column {
        const Face* face;
        Expr weight;
    };
    std::vector<Column> columns;
    std::vector<std::pair<Expr, Expr>> parts; // per face: its flux and the part of it that leaves
    std::vector<const Face*> order;
    for (const Face& f : faces_) {
        order.push_back(&f);
        if (!f.inflow) {
            // u = u_inside - (l / 2) v_t / (c + u) with the tendency of the last edge normal to the face.
            const Expr u = outward(f, V), c = vw::sqrt(potential(vw::multiply(s_c, h_c)));
            const Expr rate = outward(f, (*star_)(vw::multiply(constant(*edge_length_, "l"), closed)));
            const Expr Fb = slots(f, vw::multiply(h_c, u - 0.5 * vw::divide(rate, outgoing_speed(c, u))));
            parts.emplace_back(Fb, Expr{});
            add(flux, Fb);
            continue;
        }
        const Exterior& e = *f.exterior;
        const Expr h_T = parameter(e.h, "h_T"), s_T = parameter(e.s, "s_T"), b_T = parameter(e.b, "b_T"), u_T = parameter(e.u, "u_T"),
                   K_n = parameter(e.normal_energy, "K_n"), K_t = parameter(e.tangential_energy, "K_t"), F_T = parameter(e.flux, "F_T");
        const auto through = [&](const Expr& s, const Expr& K, const Expr& scale) {
            const Expr sh = potential(vw::multiply(h_T, vw::sqrt(vw::multiply(s_T, s)))), w = outgoing_speed(vw::sqrt(sh), u_T);
            const Expr D = Bh + vw::multiply(s, BS) - K_n - K - sh - vw::multiply(s, b_T);
            return std::pair{(scale ? vw::multiply(F_T, scale) : F_T) + vw::multiply(h_c, vw::divide(D, w)), vw::divide(h_c, w)};
        };
        const auto [leaving, w_out] = through(s_c, tangential_energy(f, x), vw::sqrt(vw::divide(s_T, s_c)));
        const auto [entering, w_in] = through(s_T, K_t, {});
        const Expr leaves = vw::step(leaving), enters = vw::plus(-leaves, 1);
        const auto side = [&](const Expr& in, const Expr& from) { return vw::multiply(leaves, in) + vw::multiply(enters, from); };
        const Expr Fb = slots(f, side(leaving, entering));
        add(flux, Fb);
        columns.push_back({&f, vw::multiply(constant(*f.inverse_slot, "1/|b|"), slots(f, side(w_out, w_in)))});
        parts.emplace_back(Fb, vw::multiply(constant(*f.inverse_slot, "1/|b|"), slots(f, leaves)));
        const Expr m = parameter(boundary_mask(T0_->boundary_space(), f), "edges");
        q_in = vw::multiply(vw::plus(-m, 1), q_in) + vw::multiply(m, parameter(e.q, "q_T"));
        q_f_in = vw::multiply(vw::plus(-m, 1), q_f_in) + vw::multiply(m, parameter(e.q_coriolis, "f/h_T"));
    }
    // The head includes the work of the flux against the vorticity term of the edges in the face.
    const Expr q_b = declib::boundary_values((*open_pv_)({declib::with_boundary_values(F, flux), declib::with_boundary_values(q, q_in), q}));
    const Expr q_f_b = declib::boundary_values((*open_pv_)({declib::with_boundary_values(F, flux), declib::with_boundary_values(q_f, q_f_in), q_f}));
    const Expr qb = declib::with_boundary_values(q, q_b);
    for (const Column& c : columns) {
        const Face& f = *c.face;
        const Expr work = declib::boundary_values((*f.slot)({constant(*zero0_, "0"), qb, F})) - constant(*f.offset, "offset");
        const Expr more = vw::multiply(c.weight, work - parameter(f.exterior->column, "work_T"));
        flux = flux + more;
        parts[static_cast<std::size_t>(std::find(order.begin(), order.end(), &f) - order.begin())].first =
            parts[static_cast<std::size_t>(std::find(order.begin(), order.end(), &f) - order.begin())].first + more;
    }
    const Expr none = constant(*zero1_, "0");
    const auto out_of_cells = [&](const Expr& e) { return (*dF_)(declib::with_boundary_values(none, e)); };
    // The value of a half cell acts at the vertex in the face.
    const auto own_ratio = [&](const Face& f, std::size_t k) {
        return vw::multiply(constant(*f.inverse_slot, "1/|b|"), slots(f, vw::divide(x.at(b_.densities[k].index), h)));
    };
    if (fluxes) {
        Expr leaves, enters = 0.0 * flux;
        std::vector<Expr> brought(b_.densities.size(), enters), taken(b_.densities.size());
        for (std::size_t i = 0; i < order.size(); ++i) {
            const Face& f = *order[i];
            const Expr& Fb = parts[i].first;
            const Expr in = f.inflow ? vw::multiply(vw::plus(-vw::step(Fb), 1), Fb) : Expr{};
            const Expr leaving = in ? Fb - in : Fb;
            add(leaves, leaving);
            for (std::size_t k = 0; k < b_.densities.size(); ++k) add(taken[k], vw::multiply(own_ratio(f, k), leaving));
            if (!in) continue;
            enters = enters + in;
            for (std::size_t k = 0; k < b_.densities.size(); ++k)
                brought[k] = brought[k] + vw::multiply(in, vw::multiply(constant(*f.inverse_slot, "1/|b|"),
                                                                        slots(f, parameter(f.exterior->ratios[k], "a/h_T"))));
        }
        fluxes->leaves = out_of_cells(leaves);
        fluxes->enters = -out_of_cells(enters);
        for (std::size_t k = 0; k < b_.densities.size(); ++k) {
            fluxes->carried[b_.densities[k].index] = -out_of_cells(brought[k]);
            fluxes->left[b_.densities[k].index] = out_of_cells(taken[k]);
        }
    }
    for (std::size_t k = 0; k < b_.densities.size() && !fluxes; ++k)
        for (std::size_t i = 0; i < order.size(); ++i) {
            const Face& f = *order[i];
            const Expr own = own_ratio(f, k);
            Expr r = own;
            if (f.inflow) {
                const Expr from = vw::multiply(constant(*f.inverse_slot, "1/|b|"), slots(f, parameter(f.exterior->ratios[k], "a/h_T")));
                r = vw::multiply(parts[i].second, own) + vw::multiply(vw::plus(-parts[i].second, 1), from);
            }
            add(density_flux[k], vw::multiply(r, parts[i].first));
        }
    if (!fluxes) {
        out[b_.h] = -out_of_cells(flux);
        for (std::size_t k = 0; k < b_.densities.size(); ++k) out[b_.densities[k].index] = -out_of_cells(density_flux[k]);
    }
    // At a corner between two faces of the mesh the flux leaves through its own face alone, which only the vorticity term sees.
    std::vector<Expr> through{none};
    for (const auto& p : parts) through.push_back(declib::with_boundary_values(none, p.first));
    const auto with_flux = [&](const Expr& e) {
        through.front() = e;
        return (*slot_flux_)(through);
    };
    out[b_.v] = -b_.vorticity_term(x, {}, {q_b, q_f_b}, with_flux(none), with_flux);
    return out;
}

CurlFormOpenBoundary::Param CurlFormOpenBoundary::boundary_mask(const declib::SpacePtr& V, const Face& f) const
{
    // Forms in the faces carry the orientation of the faces.
    const auto segments = ctx_->segments(f.axis, f.side);
    const bool polar = ctx_->geometry().type == MeshGeometry::Type::Annulus;
    return std::make_shared<Form>(absolute(V->from_function([&](std::span<const Real> p, std::span<Scalar> out) {
        out[0] = ctx_->on_face(f.axis, f.side, p) ? 1 : 0;
        if (segments.size() < 2 && !segments.front()->bounded) return;
        // In an end of a segment it counts half: look to both sides along the face.
        std::array<Real, 2> along{f.axis == 1 ? 1.0 : 0.0, f.axis == 0 ? 1.0 : 0.0};
        if (polar) {
            const Real x = p[0] - ctx_->geometry().center[0], y = p[1] - ctx_->geometry().center[1], r = std::hypot(x, y);
            along = f.axis == 0 ? std::array<Real, 2>{-y / r, x / r} : std::array<Real, 2>{x / r, y / r};
        }
        Real share = 0;
        for (const Real step : {-1e-3, 1e-3}) {
            const std::array<Real, 2> q{p[0] + step * ctx_->min_spacing() * along[0], p[1] + step * ctx_->min_spacing() * along[1]};
            const auto first = std::find_if(segments.begin(), segments.end(), [&q](const BoundarySegment* s) { return s->contains(q); });
            if (first != segments.end() && (*first)->index == f.segment) share += 0.5;
        }
        const bool corner = ctx_->on_face(1 - f.axis, 0, p) || ctx_->on_face(1 - f.axis, 1, p); // one of the two is outside
        out[0] *= corner && share > 0 ? 1 : share;
    })));
}

void CurlFormOpenBoundary::build_exterior(const Face& f) const
{
    Exterior& e = *f.exterior;
    StateExprs x;
    GradientExprs g;
    // The leaves are the state and its energy gradient, in the order of set_exterior().
    for (const auto& V : state_spaces_) x.push_back(Expr::argument(V, "x" + std::to_string(x.size())));
    for (const auto& V : gradient_spaces_) g.push_back(Expr::argument(V, "g" + std::to_string(g.size())));
    const Expr &h = x.at(b_.h), &S = x.at(b_.S), iv = constant(*inv_vol_, "1/|c|"), V = (*star_)(x.at(b_.v));
    const Expr half_h = 0.5 * vw::multiply(h, iv), K_t = tangential_energy(f, x);
    const Expr K_n = cell(g.at(b_.h)) - 0.5 * potential(vw::multiply(S, iv)) - K_t, b = cell(g.at(b_.S)) - potential(half_h);
    std::vector<Expr> out;
    const auto give = [&](Param& p, const Expr& v, bool averaged) {
        p = std::make_shared<Form>(v.space()->zeros());
        e.outputs.push_back(p);
        e.averaged.push_back(averaged);
        out.push_back(v);
    };
    const bool edges = b_.wall_values != nullptr;
    // straight-on-primal compares the half cells with the same cells of the exterior state.
    const auto place = [&](const Expr& c) { return edges ? at_edges(c) : c; };
    give(e.h, place(2.0 * half_h), edges);
    give(e.s, place(vw::divide(S, h)), edges);
    give(e.normal_energy, place(K_n), edges);
    give(e.tangential_energy, place(K_t), edges);
    give(e.b, place(b), edges);
    const Expr q = b_.potential_vorticity(x), q_f = b_.coriolis_part(x);
    e.ratios.resize(b_.densities.size());
    if (edges) {
        give(e.u, vw::multiply(vw::multiply(constant(*f.normal, "outward"), V), constant(reciprocal(length_->copy()), "1/|f|")), false);
        for (std::size_t k = 0; k < b_.densities.size(); ++k) give(e.ratios[k], place(vw::divide(x.at(b_.densities[k].index), h)), true);
        give(e.q, q, false);
        // The square root of the pressure in the face over that in the cells beside it.
        give(e.pressure, vw::multiply(at_edges(2.0 * half_h), vw::sqrt(at_edges(vw::divide(S, h)))), false);
        e.pressure_step = std::make_shared<Form>(e.h->space().zeros());
        e.tangential_step = std::make_shared<Form>(e.h->space().zeros());
        e.enters_fast = std::make_shared<Form>(e.h->space().zeros());
        e.leaves_fast = std::make_shared<Form>(e.h->space().zeros());
    } else {
        const Expr F = g.at(b_.v);
        give(e.u, outward(f, V), true);
        give(e.flux, outward(f, F), true);
        for (std::size_t k = 0; k < b_.densities.size(); ++k) give(e.ratios[k], on_last_edge(f, b_.densities[k].ratio(x)), true);
        give(e.q, declib::boundary_values((*open_pv_)({constant(*outflow_, "outflow"), q, q})), true);
        give(e.q_coriolis, declib::boundary_values((*open_pv_)({constant(*outflow_, "outflow"), q_f, q_f})), true);
        e.column = std::make_shared<Form>(T1_->boundary_space()->zeros());
    }
    std::vector<Expr> leaves = x;
    leaves.insert(leaves.end(), g.begin(), g.end());
    e.graph = declib::ComposedOperator::create(out, leaves, "exterior state");
}

void CurlFormOpenBoundary::set_exterior(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                                        const Gradient& d_outer) const
{
    for (const Face& f : faces_) {
        if (f.segment != segment || !f.inflow) continue;
        const Exterior& e = *f.exterior;
        std::vector<Form> values;
        for (const auto& p : e.outputs) values.push_back(p->space().zeros());
        const auto evaluate = [&](const State& x, const Gradient& g, std::vector<Form*> to) {
            std::vector<const Form*> in;
            for (std::size_t i = 0; i < x.size(); ++i) in.push_back(&x[i]);
            for (std::size_t i = 0; i < g.size(); ++i) in.push_back(&g[i]);
            e.graph->apply(in, to);
        };
        std::vector<Form*> first, second;
        for (std::size_t k = 0; k < values.size(); ++k) first.push_back(e.outputs[k].get()), second.push_back(&values[k]);
        evaluate(inner, d_inner, first);
        evaluate(outer, d_outer, second);
        // From the cells beside the face to the face.
        if (e.tangential_step) e.tangential_step->fill(0).axpy(-1, *e.tangential_energy);
        for (std::size_t k = 0; k < values.size(); ++k)
            if (e.averaged[k]) {
                check(VecScale(e.outputs[k]->global_vec(), 0.5));
                e.outputs[k]->axpy(0.5, values[k]);
            }
        if (e.tangential_step) e.tangential_step->axpy(1, *e.tangential_energy);
        if (b_.wall_values) {
            // The velocity of the half edges at the face stands for the flow through it, but the exterior states hold it a
            // quarter of a cell inside each. Move it to the faces of the two cells, and their energies with it: half of a
            // cell's normal energy is that of each edge.
            const auto k = static_cast<std::size_t>(std::find(e.outputs.begin(), e.outputs.end(), e.u) - e.outputs.begin());
            const Form K = e.normal_energy->copy(), u_in = e.u->copy();
            const Expr K_n = Expr::argument(K.space_ptr(), "K_n"), in = Expr::argument(u_in.space_ptr(), "u_in"),
                       out = Expr::argument(values[k].space_ptr(), "u_out"), step = 0.25 * (in - out), at = in - step, beyond = out - step;
            const auto gain = [](const Expr& to, const Expr& from) { return vw::multiply(to - from, to + from); };
            declib::ComposedOperator::create({K_n + 0.125 * (gain(at, in) + gain(beyond, out)), at}, {K_n, in, out}, "exterior velocity at the face")
                ->apply({&K, &u_in, &values[k]}, {e.normal_energy.get(), e.u.get()});
        }
        if (e.pressure_step) {
            const Expr h = Expr::argument(e.h->space_ptr(), "h"), s = Expr::argument(e.s->space_ptr(), "s"), in = Expr::argument(e.h->space_ptr(), "in");
            declib::ComposedOperator::create({vw::divide(vw::multiply(h, vw::sqrt(s)), in)}, {h, s, in}, "pressure step")
                ->apply({e.h.get(), e.s.get(), e.pressure.get()}, {e.pressure_step.get()});
        }
        if (e.column) {
            Form q = T0_->zeros();
            q.set_boundary_values(*e.q);
            Form work = slot_data(f, *zero0_, q, d_inner[b_.v]);
            work.axpy(-1, *f.offset);
            e.column->fill(0).axpy(1, work);
        }
        // An exterior state that is faster than its waves fixes all values or none.
        const Expr h = Expr::argument(e.h->space_ptr(), "h"), s = Expr::argument(e.s->space_ptr(), "s"), u = Expr::argument(e.u->space_ptr(), "u");
        const Expr mask = b_.wall_values ? constant(*f.mask, "face") : constant(product(absolute(f.inverse_length->copy()), reciprocal(f.inverse_length->copy())), "face");
        const auto excess = declib::ComposedOperator::create({vw::multiply(mask, vw::multiply(u, u) - potential(vw::multiply(s, h)))}, {h, s, u}, "u^2 - c^2");
        Form value = e.h->space().zeros();
        excess->apply({e.h.get(), e.s.get(), e.u.get()}, {&value});
        PetscReal largest = 0;
        check(VecMax(value.global_vec(), nullptr, &largest));
        if (e.enters_fast) {
            const Expr over = Expr::argument(value.space_ptr(), "u^2 - c^2"), fast = vw::plus(-vw::step(-over), 1); // 0 away from the face
            declib::ComposedOperator::create({vw::multiply(fast, vw::step(-u)), vw::multiply(fast, vw::step(u))}, {over, u}, "faster than the waves")
                ->apply({&value, e.u.get()}, {e.enters_fast.get(), e.leaves_fast.get()});
        } else if (largest > 0) {
            throw ConfigError(ctx_->boundary_segments().at(segment).path,
                              "the exterior state flows through the face faster than its gravity waves; curl-form needs a slower one or mesh.grid_mapping: twisted-on-primal");
        }
    }
}

} // namespace gemina
