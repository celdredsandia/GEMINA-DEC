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
    block.expect_keys({"type", "amplitude", "direction", "profile", "time"});
    if (ctx_->dim() != 3) throw ConfigError(block.path(), "current needs dim 3");
    amplitude_ = block.get<Real>("amplitude", 1.0);
    if (!std::isfinite(amplitude_)) throw ConfigError(block.path() + ".amplitude", "must be finite");
    if (block.has("direction")) {
        const Config d = block.child("direction");
        if (!d.is_sequence() || d.size() != 3) throw ConfigError(d.path(), "expected three values");
        for (int a = 0; a < 3; ++a) direction_[a] = d.at(a).as<Real>();
        if (direction_[0] == 0 && direction_[1] == 0 && direction_[2] == 0)
            throw ConfigError(d.path(), "must not be zero");
    }
    if (block.has("profile")) profile_ = make_scalar_field(block.child("profile"), *ctx_);
    const Config tc = block.child_or_empty("time");
    if (!tc.is_null()) {
        tc.expect_keys({"shape", "frequency", "phase", "center", "width"});
        const auto shape = tc.get<std::string>("shape", "constant");
        if (shape == "constant") {
            shape_ = Shape::Constant;
        } else if (shape == "sine") {
            shape_ = Shape::Sine;
            frequency_ = tc.get<Real>("frequency", 1.0);
            phase_ = tc.get<Real>("phase", 0.0);
        } else if (shape == "gaussian-pulse") {
            shape_ = Shape::GaussianPulse;
            center_ = tc.get<Real>("center", 0.0);
            width_ = tc.get<Real>("width", 1.0);
            if (!(width_ > 0)) throw ConfigError(tc.path() + ".width", "must be positive");
        } else {
            throw ConfigError(tc.child("shape").path(),
                              "unknown shape '" + shape + "' (known: constant, sine, gaussian-pulse)");
        }
    }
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
    const ScalarField* f = profile_.get();
    const auto dir = direction_;
    declib::Form j = space->from_vector_field(
        [f, dir](std::span<const Real> x, std::span<Scalar> v) {
            const Real p = f ? (*f)(x) : 1.0;
            for (int a = 0; a < 3; ++a) v[a] = p * dir[a];
        },
        declib::FieldKind::NMinusOneForm);
    pattern_ = std::make_unique<declib::Form>(space->zeros());
    pattern_->axpy(1, j);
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
}

void CurrentForcing::initialized(const State& x)
{
    charge0_ = std::make_unique<declib::Form>(div_->range()->zeros());
    div_->apply(x[iD_], *charge0_);
    H0_ = H_->value(x);
}

Real CurrentForcing::time_factor(Real t) const
{
    switch (shape_) {
    case Shape::Sine: return amplitude_ * std::sin(2 * std::numbers::pi * frequency_ * t + phase_);
    case Shape::GaussianPulse: {
        const Real z = (t - center_) / width_;
        return amplitude_ * std::exp(-z * z);
    }
    case Shape::Constant: break;
    }
    return amplitude_;
}

Real CurrentForcing::time_derivative(Real t, int k) const
{
    if (k == 0) return time_factor(t);
    switch (shape_) {
    case Shape::Sine: {
        const Real w = 2 * std::numbers::pi * frequency_;
        return amplitude_ * std::pow(w, k) * std::sin(w * t + phase_ + k * std::numbers::pi / 2);
    }
    case Shape::GaussianPulse: {
        const Real z = (t - center_) / width_, g = amplitude_ * std::exp(-z * z);
        if (k == 1) return -2 * z / width_ * g;
        if (k == 2) return (4 * z * z - 2) / (width_ * width_) * g;
        throw Error("current: time derivatives of order " + std::to_string(k) + " are not available");
    }
    case Shape::Constant: break;
    }
    return 0;
}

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
    row.add("current_power", -time_factor(t) * PetscRealPart((*pair_)(*pattern_, g[iD_])));

    PetscScalar W = 0;
    PetscCallAbort(PETSC_COMM_WORLD, VecSum(x[iW_].global_vec(), &W));
    row.add("current_work", PetscRealPart(W));
    if (charge0_) {
        const Real H = H_->value(x) + PetscRealPart(W);
        row.add("energy_balance", H0_ != 0 ? (H - H0_) / std::abs(H0_) : H - H0_);
        declib::Form q = div_->range()->zeros(), c = div_->range()->zeros();
        div_->apply(x[iQ_], q);
        row.add("current_charge", q.norm_max());
        div_->apply(x[iD_], c);
        c.axpy(1, q).axpy(-1, *charge0_);
        if (interior_) VecPointwiseMult(c.global_vec(), interior_->global_vec(), c.global_vec());
        row.add("charge_balance", c.norm_max());
    }
}

} // namespace gemina
