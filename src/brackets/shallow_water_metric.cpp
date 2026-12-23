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

declib::Form ones(const declib::SpacePtr& V)
{
    declib::Form f = V->zeros();
    f.fill(1);
    return f;
}

} // namespace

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

GradientExprs ShallowWaterCells::entropy_gradient(const Entropy& entropy, const StateExprs& x) const
{
    const auto F = declib::ComposedFunctional::create(*entropy.expression(x), x, "entropy");
    GradientExprs g;
    for (std::size_t j = 0; j < x.size(); ++j) g.push_back(F->gradient_expression(static_cast<int>(j)));
    return g;
}

void ShallowWaterCells::check_temperature(const State& x, const std::string& path, const std::string& name) const
{
    const Real least = stats_(x, "min pi", [this](const StateExprs& v) { return declib::min_of(H->buoyancy_gradient(v)); });
    if (!(least > 0))
        throw ConfigError(path, name + " needs h / 2 + b > 0 (the temperature must be positive); the initial state has " +
                                    std::to_string(least) + " somewhere: raise the zero level of the topography");
}

Real ShallowWaterCells::entropy_production(const MetricBracket& M, const Entropy& entropy, const State& x) const
{
    return stats_(x, "entropy production", [this, &M, &entropy](const StateExprs& v) {
        const auto energy = declib::ComposedFunctional::create(*H->expression(v), v, "energy");
        GradientExprs dH;
        for (std::size_t j = 0; j < v.size(); ++j) dH.push_back(energy->gradient_expression(static_cast<int>(j)));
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
        const auto op = faces_.mean();
        mean = [op](const declib::Expr& e) { return (*op)(e); };
        divergence = faces_.d;
        declib::Form w = faces_.wface->copy();
        check(VecPointwiseMult(w.global_vec(), w.global_vec(), faces_.mask->global_vec()));
        weight = declib::Expr::constant(std::move(w), "edge weights");
    } else {
        // The mean over the two cells of an edge is the transpose of Phi applied to a unit 1-form, up to the
        // sign that the same map gives the unit density.
        const auto T1 = ctx.space(declib::FormType{1, declib::Orientation::Twisted, declib::Bundle::scalar()});
        const auto S1 = T1->dual_space();
        const auto op = declib::transpose_right(declib::TriskPhi::create(S1));
        const declib::Form unit = ones(S1);
        const declib::Expr u = declib::Expr::constant(unit.copy(), "1"),
                           s = declib::Expr::constant((*op)(unit, ones(C)), "sign");
        mean = [op, u, s](const declib::Expr& e) { return vw::multiply(s, (*op)(u, e)); };
        divergence = declib::ExteriorDerivative::create(T1);
        declib::Form w = (*declib::HodgeStar::create(S1))(unit);
        check(VecAbs(w.global_vec()));
        weight = declib::Expr::constant(std::move(w), "edge weights");
    }
    jump = declib::transpose(divergence);
}

} // namespace gemina
