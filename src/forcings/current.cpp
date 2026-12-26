#include "gemina/forcings/current.hpp"

#include <algorithm>
#include <cmath>
#include <numbers>
#include <petscvec.h>

#include "declib/declib.hpp"

#include "gemina/core/errors.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

CurrentForcing::CurrentForcing(std::shared_ptr<const DecContext> ctx, const Config& block)
    : ctx_(std::move(ctx)), path_(block.path())
{
    if (ctx_->dim() != 3) throw ConfigError(block.path(), "current needs dim 3");
    src_ = CurrentSource::parse(block, *ctx_);
}

CurrentForcing::~CurrentForcing() = default;

std::vector<StateVariable> CurrentForcing::variables() const
{
    const declib::FormType face{2, declib::Orientation::Twisted, declib::Bundle::scalar()};
    return {{"Q_J", face, Role::Diagnostic, "", ""}, {"W_J", face, Role::Diagnostic, "", ""}};
}

void CurrentForcing::bind(const VariableSet& vars, const Hamiltonian& H)
{
    iD_ = vars.index("D");
    H_ = &H;
    vars_ = &vars;
    const auto& space = vars.space("D");
    const auto& t = vars[iD_].type;
    if (!(t.degree == 2 && t.orientation == declib::Orientation::Twisted))
        throw ConfigError(path_, "current needs D to be a twisted 2-form");
    const CurrentSource* src = &src_;
    const auto density = [src](std::span<const Real> x, std::span<Scalar> v) {
        const Real p = src->profile_at(x);
        for (int a = 0; a < 3; ++a) v[a] = p * src->direction[a];
    };
    pattern_ = std::make_unique<declib::Form>(space->zeros());
    if (!H.discretize_source(iD_, density, *pattern_))
        pattern_->axpy(1, space->from_vector_field(density, declib::FieldKind::NMinusOneForm));
    pair_ = declib::TopologicalPairing::create(space);
    iQ_ = vars.index("Q_J");
    iW_ = vars.index("W_J");
    g_ = std::make_unique<Gradient>(vars.make_gradient());
    div_ = declib::ExteriorDerivative::create(space);

    std::vector<declib::BoundaryRegion> walls;
    for (int a = 0; a < 3; ++a)
        if (!ctx_->periodic()[a]) {
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::Low));
            walls.push_back(declib::BoundaryRegion::face(a, declib::Side::High));
        }
    if (!walls.empty()) {
        // No current on the wall edges, where the conducting wall holds D (Yee layout: D and E share it).
        const auto& edges = vars.dual_space("D");
        if (edges->global_size() != space->global_size() || edges->local_size() != space->local_size())
            throw ConfigError(path_, "current with walls needs mesh.grid_mapping: straight-on-primal");
        declib::Form ones = edges->zeros(), mask = edges->zeros();
        ones.fill(1);
        declib::boundary_projection(edges, walls)->apply(ones, mask);
        PetscCallAbort(PETSC_COMM_WORLD,
                       VecPointwiseMult(pattern_->global_vec(), pattern_->global_vec(), mask.global_vec()));
        // Dual cells away from the walls, through the straight 0-forms that share their layout.
        auto vertices = ctx_->space(declib::FormType{0, declib::Orientation::Straight, declib::Bundle::scalar()});
        const auto& charge = div_->range();
        if (vertices->global_size() == charge->global_size() && vertices->local_size() == charge->local_size()) {
            declib::Form one = vertices->zeros(), m = vertices->zeros();
            one.fill(1);
            declib::boundary_projection(vertices, walls)->apply(one, m);
            interior_ = std::make_unique<declib::Form>(charge->zeros());
            PetscCallAbort(PETSC_COMM_WORLD, VecCopy(m.global_vec(), interior_->global_vec()));
        }
    }
    Vec sign = declib::TopologicalPairing::signs(*space);
    spattern_ = std::make_unique<declib::Form>(pattern_->copy());
    PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(spattern_->global_vec(), spattern_->global_vec(), sign));
    PetscCallAbort(PETSC_COMM_WORLD, VecDestroy(&sign));
    gJ_ = std::make_unique<declib::Form>(space->zeros());
    gsJ_ = std::make_unique<declib::Form>(vars.space("W_J")->zeros());
    // E (straight 1-form on the primal edges) and D (twisted 2-form on their dual faces) share a
    // layout only on the Yee grid; without it the forcing stays a hand-written node.
    try {
        E_as_D_ = declib::layout_identity(vars.dual_space("D"), vars.space("W_J"));
    } catch (const declib::TypeError&) {
        E_as_D_ = nullptr;
    }
}

void CurrentForcing::set_time(Real t) const
{
    const Real g = time_factor(t);
    PetscCallAbort(PETSC_COMM_WORLD, VecAXPBY(gJ_->global_vec(), g, 0.0, pattern_->global_vec()));
    PetscCallAbort(PETSC_COMM_WORLD, VecAXPBY(gsJ_->global_vec(), g, 0.0, spattern_->global_vec()));
}

std::vector<declib::Expr> CurrentForcing::expression(const StateExprs& x, const GradientExprs& dH) const
{
    if (!E_as_D_ || !dH.at(iD_)) return {};
    StateExprs out(x.size());
    const declib::Expr gJ = declib::Expr::parameter(*gJ_, "g J");
    out[iD_] = -gJ;
    out[iQ_] = gJ;
    out[iW_] = declib::valuewise::multiply(declib::Expr::parameter(*gsJ_, "g sigma J"), (*E_as_D_)(dH[iD_]));
    return out;
}

void CurrentForcing::initialized(const State& x)
{
    charge0_ = std::make_unique<declib::Form>(div_->range()->zeros());
    div_->apply(x[iD_], *charge0_);
    H0_ = H_->value(x);
}

Real CurrentForcing::time_factor(Real t) const { return src_.time_factor(t); }

Real CurrentForcing::time_derivative(Real t, int k) const { return src_.time_derivative(t, k); }

void CurrentForcing::derivative(Real t, int k, State& out) const { out[iD_].axpy(-time_derivative(t, k), *pattern_); }

void CurrentForcing::accumulate(const std::vector<std::size_t>& group, const ForcingInterval& update, State& x) const
{
    if (std::find(group.begin(), group.end(), iD_) == group.end()) return;
    // Q_J mirrors the update's pure current part, so D + Q_J does not feel the current.
    Real q = 0;
    for (int k = 0; k < 3; ++k)
        if (update.c[k] != 0) q += update.c[k] * time_derivative(update.tq, k);
    x[iQ_].axpy(q, *pattern_);
    // W_J += int_a^b g sigma J E dt by two-point Gauss, D(s) from the cubic about t0 (E linear in D).
    const Real mid = 0.5 * (update.a + update.b), half = 0.5 * (update.b - update.a);
    State y = x.copy();
    declib::Form w = spattern_->copy();
    for (const Real node : {-1 / std::sqrt(3.0), 1 / std::sqrt(3.0)}) {
        const Real s = mid + node * half, th = s - update.t0;
        Real coef = 1;
        VecSet(y[iD_].global_vec(), 0);
        for (int k = 0; k < 4; ++k) {
            y[iD_].axpy(coef, (*update.taylor[k])[iD_]);
            coef *= th / (k + 1);
        }
        H_->partial_gradient(y, {iD_}, *g_);
        PetscCallAbort(PETSC_COMM_WORLD,
                       VecPointwiseMult(w.global_vec(), spattern_->global_vec(), (*g_)[iD_].global_vec()));
        x[iW_].axpy(half * time_factor(s), w);
    }
}

void CurrentForcing::apply(Real t, const State& x, State& xdot) const
{
    const Real g = time_factor(t);
    xdot[iD_].axpy(-g, *pattern_);
    xdot[iQ_].axpy(g, *pattern_);
    // W_J' = g sigma J E, dof by dof.
    H_->partial_gradient(x, {iD_}, *g_);
    declib::Form w = spattern_->copy();
    PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(w.global_vec(), w.global_vec(), (*g_)[iD_].global_vec()));
    xdot[iW_].axpy(g, w);
}

void CurrentForcing::substep(const std::vector<std::size_t>& group, Real t, Real h, const State& before, State& x) const
{
    if (std::find(group.begin(), group.end(), iD_) == group.end()) return;
    const Real g = time_factor(t);
    x[iD_].axpy(-h * g, *pattern_);
    x[iQ_].axpy(h * g, *pattern_);
    // W_J += h g sigma J E((D_before + D_after) / 2); E is linear in D for the Maxwell energy.
    State mid = x.copy();
    mid[iD_].scale(0.5).axpy(0.5, before[iD_]);
    H_->partial_gradient(mid, {iD_}, *g_);
    declib::Form w = spattern_->copy();
    PetscCallAbort(PETSC_COMM_WORLD, VecPointwiseMult(w.global_vec(), w.global_vec(), (*g_)[iD_].global_vec()));
    x[iW_].axpy(h * g, w);
}

void CurrentForcing::statistics(Real t, const State& x, StatsRow& row) const
{
    Gradient g = vars_->make_gradient();
    H_->partial_gradient(x, {iD_}, g);
    row.add("current_power", -time_factor(t) * PetscRealPart((*pair_)(*pattern_, g[iD_])), Unit::energy() / Unit::time());

    PetscScalar W = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecSum(x[iW_].global_vec(), &W));
    row.add("current_work", PetscRealPart(W), Unit::energy());
    if (charge0_) {
        const Unit charge = Unit::value("D") * Unit::length(2);
        const Real H = H_->value(x) + PetscRealPart(W);
        row.add("energy_balance", H0_ != 0 ? (H - H0_) / std::abs(H0_) : H - H0_, H0_ != 0 ? Unit::one() : Unit::energy());
        declib::Form q = div_->range()->zeros(), c = div_->range()->zeros();
        div_->apply(x[iQ_], q);
        row.add("current_charge", q.norm_max(), charge);
        div_->apply(x[iD_], c);
        c.axpy(1, q).axpy(-1, *charge0_);
        if (interior_) VecPointwiseMult(c.global_vec(), interior_->global_vec(), c.global_vec());
        row.add("charge_balance", c.norm_max(), charge);
    }
}

} // namespace gemina
