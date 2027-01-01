#include "shallow_water_metric.hpp"

#include <petscvec.h>

#include "declib/declib.hpp"
#include "gemina/core/errors.hpp"

namespace gemina {

namespace {

namespace vw = declib::valuewise;

void check(PetscErrorCode ierr)
{
    if (ierr) throw Error("shallow water metric brackets: PETSc error");
}

/// The edge weights of the velocity form are those of the diagonal star.
void need_orthogonal(const DecContext& ctx)
{
    if (!ctx.orthogonal())
        throw ConfigError("model.metric_brackets", "viscosity and diffusion of the curl form, and with straight-on-primal, need an orthogonal mesh "
                                                   "(mesh.geometry: rectilinear, stretched or annulus), not " + ctx.geometry().name);
}

} // namespace

declib::Form ones(const declib::SpacePtr& V)
{
    declib::Form f = V->zeros();
    f.fill(1);
    return f;
}

declib::Expr constant(const declib::Form& f, const char* name) { return declib::Expr::constant(f.copy(), name); }

declib::Form pairing_signs(const declib::SpacePtr& V, const declib::SpacePtr& layout)
{
    declib::Form f = layout->zeros();
    Vec s = declib::TopologicalPairing::signs(*V);
    check(VecCopy(s, f.global_vec()));
    check(VecDestroy(&s));
    return f;
}

declib::Form axis_orientation(const declib::SpacePtr& F, int axis)
{
    // The flux of a unit vector along the axis over its size; a component that is not there counts as 1.
    declib::Form f = F->from_function(
        [axis](std::span<const Real>, std::span<Scalar> o) {
            o[0] = axis == 0 ? 1 : 0;
            o[1] = axis == 1 ? 1 : 0;
        },
        declib::FieldKind::NMinusOneForm);
    declib::Form size = f.copy();
    check(VecAbs(size.global_vec()));
    check(VecReciprocal(size.global_vec())); // leaves 0 as it is
    check(VecPointwiseMult(f.global_vec(), f.global_vec(), size.global_vec()));
    return f;
}

declib::Form axis_signs(const declib::SpacePtr& F)
{
    declib::Form x = axis_orientation(F, 0), y = axis_orientation(F, 1);
    check(VecAbs(x.global_vec()));
    check(VecAbs(y.global_vec()));
    x.axpy(-1, y);
    return x;
}

void ShallowWaterCells::bind(const VariableSet& vars, const Hamiltonian& energy, const std::string& path, const std::string& name)
{
    H = dynamic_cast<const ThermalShallowWaterHamiltonian*>(&energy);
    if (!H) throw ConfigError(path, name + " needs the thermal-shallow-water or the moist-thermal-shallow-water Hamiltonian");
    h = vars.index("h");
    S = vars.index("S");
    const auto space = vars.space("h");
    to_h_ = declib::layout_identity(vars.dual_space("h"), space);
    // The pairing of a density with a point value carries one sign for all its cells.
    Vec s = declib::TopologicalPairing::signs(*space);
    PetscReal least = 0;
    check(VecMin(s, nullptr, &least));
    sign_.reset();
    if (least < 0) {
        sign_ = std::make_unique<declib::Form>(space->zeros());
        check(VecCopy(s, sign_->global_vec()));
    }
    check(VecDestroy(&s));
}

declib::Expr ShallowWaterCells::point_values(const declib::Expr& e) const
{
    const declib::Expr v = (*to_h_)(e);
    return sign_ ? vw::multiply(v, declib::Expr::constant(sign_->copy(), "pairing signs of h")) : v;
}

declib::Expr ShallowWaterCells::inverse_volumes() const
{
    return declib::Expr::constant((*to_h_)(H->inverse_volumes()), "1/|c|");
}

GradientExprs ShallowWaterCells::energy_gradient(const StateExprs& x) const
{
    const auto F = declib::ComposedFunctional::create(*H->expression(x), x, "energy");
    GradientExprs g;
    for (std::size_t j = 0; j < x.size(); ++j) g.push_back(F->gradient_expression(static_cast<int>(j)));
    return g;
}

GradientExprs ShallowWaterCells::entropy_gradient(const Entropy& entropy, const StateExprs& x) const
{
    const auto F = declib::ComposedFunctional::create(*entropy.expression(x), x, "entropy");
    GradientExprs g;
    for (std::size_t j = 0; j < x.size(); ++j) g.push_back(F->gradient_expression(static_cast<int>(j)));
    return g;
}

void ShallowWaterCells::check_temperature(const DecContext& ctx, const State& x, const std::string& path,
                                          const std::string& name) const
{
    const Real least = stats_(x, "min pi", [this](const StateExprs& v) { return declib::min_of(H->buoyancy_gradient(v)); });
    if (!(least > 0))
        throw ConfigError(path, name + " needs h / 2 + b > 0 (the temperature must be positive); the initial state has " +
                                    std::to_string(least * ctx.size(ThermalShallowWaterHamiltonian::buoyancy_gradient_unit())) +
                                    " somewhere: raise the zero level of the topography");
}

void ShallowWaterCells::check_buoyancy(const DecContext& ctx, const State& x, const std::string& path,
                                       const std::string& name) const
{
    const Real least = stats_(x, "min s", [this](const StateExprs& v) { return declib::min_of(vw::divide(v[S], v[h])); });
    if (!(least > 0))
        throw ConfigError(path, name + " with the entropy family ideal-gas-like needs a positive buoyancy S / h; the initial state has " +
                                    std::to_string(least * ctx.size(Unit::value("S") / Unit::value("h"))) + " somewhere");
}

Real ShallowWaterCells::entropy_production(const MetricBracket& M, const Entropy& entropy, const State& x) const
{
    return stats_(x, "entropy production", [this, &M, &entropy](const StateExprs& v) {
        const GradientExprs dH = energy_gradient(v);
        const GradientExprs dS = entropy_gradient(entropy, v);
        const StateExprs rate = M.expression(v, dH, dS, StateExprs(v.size()));
        // The entropy depends on densities only.
        declib::ScalarExpr sum;
        for (std::size_t j = 0; j < v.size(); ++j)
            if (rate[j] && dS[j] && v[j].space() == v[h].space()) sum = sum + declib::sum_of(vw::multiply(point_values(dS[j]), rate[j]));
        return sum;
    });
}

CellPairs::CellPairs(const DecContext& ctx, const declib::SpacePtr& C)
{
    if (C->cells().complex == declib::Complex::Primal) {
        const int n = ctx.dim();
        const declib::FormType momentum{n, declib::Orientation::Twisted,
                                        declib::Bundle::cotangent(n, declib::Orientation::Straight)};
        faces_.build(ctx, ctx.space(momentum)->dual_space(), C);
        const auto op = faces_.mean;
        mean = [op](const declib::Expr& e) { return (*op)(e); };
        mean_transpose = [op](const declib::Expr& e) { return (*declib::transpose(op))(e); };
        divergence = faces_.d;
        weight = faces_.weight;
    } else {
        need_orthogonal(ctx);
        // The mean over the two cells of an edge is the transpose of Phi applied to a unit 1-form, up to the
        // sign that the same map gives the unit density.
        const auto T1 = ctx.space(declib::FormType{1, declib::Orientation::Twisted, declib::Bundle::scalar()});
        const auto S1 = T1->dual_space();
        const auto op = declib::transpose_right(declib::TriskPhi::create(S1));
        const declib::Form unit = ones(S1);
        const declib::Expr u = declib::Expr::constant(unit.copy(), "1"),
                           s = declib::Expr::constant((*op)(unit, ones(C)), "sign");
        mean = [op, u, s](const declib::Expr& e) { return vw::multiply(s, (*op)(u, e)); };
        const auto phi = declib::TriskPhi::create(S1);
        mean_transpose = [phi, u, s](const declib::Expr& e) { return (*phi)(u, vw::multiply(s, e)); };
        divergence = declib::ExteriorDerivative::create(T1);
        declib::Form w = (*declib::HodgeStar::create(S1))(unit);
        check(VecAbs(w.global_vec()));
        weight = declib::Expr::constant(std::move(w), "edge weights");
    }
    jump = declib::transpose(divergence);
}

CurlFormForce::CurlFormForce(const DecContext& ctx, const VariableSet& vars)
    : v(vars.index("v")), dv(declib::ExteriorDerivative::create(vars.space("v"))),
      vertex_weight(std::make_unique<declib::Form>(ones(dv->range()))), S1_(vars.space("v")), T1_(vars.dual_space("v")),
      signs_(pairing_signs(S1_, S1_)), to_straight_(declib::layout_identity(T1_, S1_))
{
    need_orthogonal(ctx);
    const auto periodic = ctx.periodic();
    if ((periodic[0] && periodic[1]) || S1_->cells().complex == declib::Complex::Primal) return;
    // Walls through the vorticity points: no stress there.
    const declib::SpacePtr S2 = dv->range(), T0 = S2->dual_space();
    to_vertices_ = declib::layout_identity(S2, T0);
    const declib::Form inside = (*declib::boundary_projection(T0, {declib::BoundaryRegion::all()}))(ones(T0));
    declib::layout_identity(T0, S2)->apply(inside, *vertex_weight);
    if (!vars.contains("v_wall")) return;
    iw_ = vars.index("v_wall");
    // The circulation g along the walls enters d v as sign g.
    const declib::SpacePtr B = vars.space("v_wall");
    to_wall_ = declib::layout_identity(T0->boundary_space(), B);
    no_flux_ = declib::boundary_projection(T1_, {declib::BoundaryRegion::all()});
    const declib::Expr g = declib::Expr::argument(B, "g");
    const auto probe = declib::ComposedOperator::create(
        {(*to_wall_)(at_walls(declib::with_boundary_values(declib::Expr::constant(S1_->zeros(), "0"), g)))}, {g},
        "circulation of the walls in dv");
    wall_sign_ = std::make_unique<declib::Form>(B->zeros());
    const declib::Form unit = ones(B);
    probe->apply(std::vector<const declib::Form*>{&unit}, std::vector<declib::Form*>{wall_sign_.get()});
}

/// d of @p w at the vorticity points on the walls, as a form on the walls.
declib::Expr CurlFormForce::at_walls(const declib::Expr& w) const
{
    return declib::boundary_values((*to_vertices_)((*dv)(w)));
}

void CurlFormForce::apply(const declib::Expr& force, std::vector<declib::Expr>& out) const
{
    const declib::Expr v_t = vw::multiply(constant(signs_, "pairing signs of v"), (*to_straight_)(force));
    out[v] = v_t;
    if (!iw_) return;
    // d v_t = 0 at the vorticity points on the walls, with v_t = 0 on the edges that cross them.
    const auto to_twisted = declib::layout_identity(S1_, T1_);
    const declib::Expr inside = (*to_straight_)((*no_flux_)((*to_twisted)(v_t)));
    const declib::Expr without = declib::with_boundary_values(inside, declib::Expr::constant(S1_->boundary_space()->zeros(), "0"));
    out[*iw_] = -vw::multiply(constant(*wall_sign_, "wall signs"), (*to_wall_)(at_walls(without)));
}

namespace {

/// One part of the strain on the staggered grid: E = d(u) - beta d(u[H]), with its weight.
struct Part {
    declib::Expr of_u;   // d(u[H])
    declib::Expr stress; // weight times E[S]
};

} // namespace

CurlFormStress::CurlFormStress(const DecContext& ctx, const VariableSet& vars, Real nu, Real lambda)
    : nu_(nu), lambda_(lambda), edges_(ctx, vars.space("h")), force_(ctx, vars), dF_(edges_.divergence), dv_(force_.dv),
      star_(declib::HodgeStar::create(vars.dual_space("v"))), R_(declib::TriskR::create(vars.space("h"))),
      flip_(axis_signs(vars.dual_space("v"))), volume_(declib::trisk_cell_measures(vars.space("h"))),
      vertex_volume_(dv_->range()->zeros())
{
    R_->apply(volume_, vertex_volume_);
}

void CurlFormStress::tendency(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                              const declib::Expr& T, const declib::Expr& pi, const declib::Expr& beta, std::vector<declib::Expr>& out,
                              const declib::Expr& local) const
{
    const declib::Expr& h = x.at(cells.h);
    const declib::Expr iv = cells.inverse_volumes(), flip = constant(flip_, "+1 (x) or -1 (y)");
    const declib::Expr depth = edges_.mean(vw::multiply(h, iv));
    const auto shearing = [&](const declib::Expr& U) { return (*dv_)((*star_)(vw::multiply(flip, U))); };
    const declib::Expr U = vw::divide(dH.at(force_.v), depth);
    declib::Expr G; // the velocity of the gradient dS, zero for an entropy of the densities
    if (dS.at(force_.v)) G = vw::divide(dS.at(force_.v), depth);
    const auto part = [&](const auto& strain, const declib::Expr& b, const declib::Expr& weight) {
        Part p;
        p.of_u = strain(U);
        declib::Expr E;
        if (b) E = -vw::multiply(b, p.of_u);
        if (G) E = E ? E + strain(G) : strain(G);
        p.stress = vw::multiply(weight, E);
        return p;
    };

    // The divergence and the stretching at the mass points, as integrals over the cells.
    declib::Expr W = vw::multiply(vw::multiply(h, T), vw::multiply(iv, iv));
    if (local) W = vw::multiply(W, local);
    const Part div = part([&](const declib::Expr& u) { return (*dF_)(u); }, beta, (nu_ + lambda_) * W);
    declib::Expr acceleration = (*declib::transpose(dF_))(div.stress), work = vw::multiply(div.stress, div.of_u);
    if (nu_ > 0) {
        const Part stretch = part([&](const declib::Expr& u) { return (*dF_)(vw::multiply(flip, u)); }, beta, nu_ * W);
        // The shear at the vorticity points: weight h_v / (|v| mean(1 / T)).
        const declib::Expr volume = constant(volume_, "|c|"), Rc = constant(vertex_volume_, "R|c|");
        declib::Expr bv;
        if (beta) bv = vw::divide((*R_)(vw::multiply(beta, volume)), Rc);
        declib::Expr Wv = vw::multiply(constant(*force_.vertex_weight, "0 on walls"),
                                             vw::divide((*R_)(h), vw::multiply((*R_)(vw::divide(volume, T)), Rc)));
        if (local) Wv = vw::multiply(Wv, vw::divide((*R_)(vw::multiply(local, volume)), Rc));
        const Part shear = part(shearing, bv, nu_ * Wv);
        acceleration = acceleration + vw::multiply(flip, (*declib::transpose(dF_))(stretch.stress)) +
                       vw::multiply(flip, (*declib::transpose(star_))((*declib::transpose(dv_))(shear.stress)));
        work = work + vw::multiply(stretch.stress, stretch.of_u) +
               vw::multiply(volume, (*declib::transpose(R_))(vw::divide(vw::multiply(shear.stress, shear.of_u), Rc)));
    }
    force_.apply(vw::divide(acceleration, depth), out);
    out[cells.S] = -vw::divide(work, pi);
}

CellDivergence::CellDivergence(const DecContext& ctx, const VariableSet& vars)
{
    edges_ = std::make_unique<CellPairs>(ctx, vars.space("h"));
    if (vars.contains("v")) {
        force_ = std::make_unique<CurlFormForce>(ctx, vars);
        return;
    }
    im_ = vars.index("m");
    signs_ = std::make_unique<declib::Form>(pairing_signs(vars.space("m"), vars.dual_space("m")));
    g_.build(ctx, vars.dual_space("m"), vars.space("h"));
    strain_ = std::make_unique<FaceStrain>(g_, FaceStrain::Walls::Slip);
    to_m_ = declib::layout_identity(g_.M, vars.space("m"));
}

declib::Expr CellDivergence::operator()(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& a) const
{
    const declib::Expr& e = a.at(force_ ? force_->v : im_);
    if (!e) return {};
    if (strain_) return strain_->divergence(vw::multiply(e, constant(*signs_, "pairing signs of m")));
    const declib::Expr iv = cells.inverse_volumes(), depth = edges_->mean(vw::multiply(x.at(cells.h), iv));
    return vw::multiply(iv, (*edges_->divergence)(vw::divide(e, depth)));
}

void CellDivergence::transpose(const ShallowWaterCells& cells, const StateExprs& x, const declib::Expr& p,
                               std::vector<declib::Expr>& out) const
{
    if (strain_) {
        out[im_] = (*to_m_)(strain_->divergence_transpose(p));
        return;
    }
    const declib::Expr iv = cells.inverse_volumes(), depth = edges_->mean(vw::multiply(x.at(cells.h), iv));
    force_->apply(vw::divide((*edges_->jump)(vw::multiply(iv, p)), depth), out);
}

declib::Expr CellDivergence::reach(const ShallowWaterCells& cells) const
{
    // The sum of the sizes in a row of the Laplacian, twice its diagonal. The centered one of the Lie-Poisson form has twice the distance.
    return (strain_ ? 1.0 : 4.0) * vw::multiply(cells.inverse_volumes(), edges_->mean_transpose(edges_->weight));
}

} // namespace gemina
