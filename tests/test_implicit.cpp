// Diagonally implicit Runge-Kutta methods and the LinearizableSystem interface:
// orders on pointwise ODEs and on tracer advection, steps far beyond the explicit
// limit, solver reuse, the dot-product and Taylor tests of the linearization, the
// constraint hook and the refusals. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <petscvec.h>

#include "hand_written_forcing.hpp"
#include "gemina/core/config.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/time/butcher_rk.hpp"
#include "gemina/time/dirk.hpp"
#include "gemina/time/integrator.hpp"

using namespace gemina;

namespace {

/// y' = lambda y or y' = -y^3 pointwise on a 0-form, with its exact linearization.
class LinearizableODE final : public System, public LinearizableSystem {
public:
    LinearizableODE(std::shared_ptr<const DecContext> ctx, bool nonlinear, Real lambda)
        : vars_(ctx), nonlinear_(nonlinear), lambda_(lambda)
    {
        StateVariable v;
        v.name = "y";
        v.type.degree = 0;
        v.type.orientation = declib::Orientation::Straight;
        vars_.add(v);
    }
    const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition&, State& x) const override { x[0].fill(1.0); }
    void rhs(Real, const State& x, State& xdot) const override
    {
        VecCopy(x[0].global_vec(), xdot[0].global_vec());
        if (nonlinear_) {
            Vec out = xdot[0].global_vec();
            VecPointwiseMult(out, x[0].global_vec(), x[0].global_vec());
            VecPointwiseMult(out, out, x[0].global_vec());
            xdot[0].scale(-1);
        } else {
            xdot[0].scale(lambda_);
        }
    }
    Real max_wavespeed(Real, const State&) const override { return 0; }
    void statistics(Real, const State&, StatsRow&) const override {}

    declib::MultiOpPtr linearization(Real, const State& x) const override
    {
        declib::Form d = x[0].copy();
        if (nonlinear_) {
            VecPointwiseMult(d.global_vec(), x[0].global_vec(), x[0].global_vec());
            d.scale(-3);
        } else {
            d.fill(lambda_);
        }
        return declib::block_diag({declib::diagonal(std::move(d))});
    }
    LinearizationQuality linearization_quality() const override { return LinearizationQuality::Exact; }
    bool linear() const override { return !nonlinear_; }
    bool autonomous() const override { return true; }

    Real exact(Real t) const { return nonlinear_ ? 1.0 / std::sqrt(1 + 2 * t) : std::exp(lambda_ * t); }

private:
    VariableSet vars_;
    bool nonlinear_;
    Real lambda_;
};

/// A system without a linearization.
class PlainODE final : public System {
public:
    explicit PlainODE(std::shared_ptr<const DecContext> ctx) : vars_(ctx)
    {
        StateVariable v;
        v.name = "y";
        v.type.degree = 0;
        v.type.orientation = declib::Orientation::Straight;
        vars_.add(v);
    }
    const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition&, State& x) const override { x[0].fill(1.0); }
    void rhs(Real, const State& x, State& xdot) const override
    {
        VecCopy(x[0].global_vec(), xdot[0].global_vec());
        xdot[0].scale(-1);
    }
    Real max_wavespeed(Real, const State&) const override { return 0; }
    void statistics(Real, const State&, StatsRow&) const override {}

private:
    VariableSet vars_;
};

/// y' = -y with a constraint that records the times it is called at and sets y to 1 there.
class ConstrainedODE final : public System {
public:
    explicit ConstrainedODE(std::shared_ptr<const DecContext> ctx) : inner_(std::move(ctx)) {}
    const VariableSet& variables() const override { return inner_.variables(); }
    void initialize(const InitialCondition& ic, State& x) const override { inner_.initialize(ic, x); }
    void rhs(Real t, const State& x, State& xdot) const override { inner_.rhs(t, x, xdot); }
    Real max_wavespeed(Real, const State&) const override { return 0; }
    void statistics(Real, const State&, StatsRow&) const override {}
    bool constrained() const override { return true; }
    void constrain(Real t, State& x) const override
    {
        times.push_back(t);
        x[0].fill(1.0);
    }
    mutable std::vector<Real> times;

private:
    PlainODE inner_;
};

/// The ODE with its linearization, for the implicit methods.
class ConstrainedLinearizableODE final : public System, public LinearizableSystem {
public:
    explicit ConstrainedLinearizableODE(std::shared_ptr<const DecContext> ctx) : inner_(std::move(ctx), false, -1.0) {}
    const VariableSet& variables() const override { return inner_.variables(); }
    void initialize(const InitialCondition& ic, State& x) const override { inner_.initialize(ic, x); }
    void rhs(Real t, const State& x, State& xdot) const override { inner_.rhs(t, x, xdot); }
    Real max_wavespeed(Real, const State&) const override { return 0; }
    void statistics(Real, const State&, StatsRow&) const override {}
    bool constrained() const override { return true; }
    void constrain(Real t, State& x) const override
    {
        times.push_back(t);
        x[0].fill(1.0);
    }
    declib::MultiOpPtr linearization(Real t, const State& x) const override { return inner_.linearization(t, x); }
    LinearizationQuality linearization_quality() const override { return LinearizationQuality::Exact; }
    bool linear() const override { return true; }
    bool autonomous() const override { return true; }
    mutable std::vector<Real> times;

private:
    LinearizableODE inner_;
};

std::shared_ptr<const DecContext> small_context()
{
    return DecContext::create(PETSC_COMM_WORLD,
                              Config::load_string("dim: 1\ncells: [32]\nlengths: [1.0]\nperiodic: true\n"));
}

std::unique_ptr<Integrator> make(const std::string& method, const char* block = "{}")
{
    return IntegratorRegistry::instance().create(method, "timestepping.method", Config::load_string(block));
}

Real ode_error(const std::string& method, const LinearizableODE& ode, int steps, Real T)
{
    auto integrator = make(method);
    State x = ode.variables().make_state();
    x[0].fill(1.0);
    const Real dt = T / steps;
    for (int n = 0; n < steps; ++n) integrator->step(ode, x, n * dt, dt);
    VecShift(x[0].global_vec(), -ode.exact(T));
    return x[0].norm_max();
}

Real ode_order(const std::string& method, const LinearizableODE& ode, int coarse)
{
    return std::log2(ode_error(method, ode, coarse, 1.0) / ode_error(method, ode, 2 * coarse, 1.0));
}

/// Random state in the space of @p like.
State random_state(const State& like, unsigned seed)
{
    State v = like.space_ptr()->zeros();
    PetscRandom rng;
    PetscRandomCreate(PETSC_COMM_WORLD, &rng);
    PetscRandomSetSeed(rng, seed);
    PetscRandomSeed(rng);
    VecSetRandom(v.global_vec(), rng);
    PetscRandomDestroy(&rng);
    VecShift(v.global_vec(), -0.5);
    return v;
}

Real dot(const State& a, const State& b)
{
    PetscScalar d;
    VecDot(a.global_vec(), b.global_vec(), &d);
    return PetscRealPart(d);
}

Real norm(const State& a)
{
    PetscReal n;
    VecNorm(a.global_vec(), NORM_2, &n);
    return n;
}

const char* kAdvection = R"(
mesh: {dim: 1, cells: [64], lengths: [1.0], periodic: true}
model:
  type: prescribed-advection
  velocity: {type: uniform, value: [1.0]}
  transport: {reconstruction: centered}
  variables:
    tracers: [{name: q}]
initial-conditions:
  name: tracer-fields
  params:
    q: {shape: gaussian, center: [0.5], width: 0.1}
timestepping: {method: implicit-midpoint, cfl: 0.5, final_time: 0.25}
output: {stats_every: 1}
)";

Config advection(const std::string& method, const std::string& reconstruction, Real cfl)
{
    Config c = Config::load_string(kAdvection);
    c.set("timestepping.method", method);
    c.set("timestepping.cfl", std::to_string(cfl));
    c.set("model.transport.reconstruction", reconstruction);
    return c;
}

/// Max-norm difference of the final states of two runs.
Real final_difference(Simulation& a, Simulation& b)
{
    State d = a.state().space_ptr()->zeros();
    VecWAXPY(d.global_vec(), -1.0, b.state().global_vec(), a.state().global_vec());
    PetscReal n;
    VecNorm(d.global_vec(), NORM_INFINITY, &n);
    return n;
}

class EveryImplicitMethod : public ::testing::TestWithParam<std::string> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

class Implicit : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_P(EveryImplicitMethod, TableauIsDiagonallyImplicitAndConsistent)
{
    const ImplicitTableau t = implicit_tableau(GetParam());
    ASSERT_EQ(static_cast<int>(t.A.size()), t.stages);
    Real sb = 0, bc = 0;
    for (int i = 0; i < t.stages; ++i) {
        Real row = 0;
        for (int j = 0; j < t.stages; ++j) {
            if (j > i) EXPECT_EQ(t.A[i][j], 0.0) << "A must be lower triangular";
            row += t.A[i][j];
        }
        EXPECT_NEAR(t.c[i], row, 1e-15);
        sb += t.b[i];
        bc += t.b[i] * t.c[i];
    }
    EXPECT_NEAR(sb, 1.0, 1e-15);
    EXPECT_NEAR(bc, 0.5, 1e-15);
    EXPECT_FALSE(t.description.empty());
}

TEST_P(EveryImplicitMethod, LinearOrder)
{
    const ImplicitTableau t = implicit_tableau(GetParam());
    LinearizableODE ode(small_context(), false, -1.0);
    EXPECT_NEAR(ode_order(GetParam(), ode, 20), t.order, 0.25);
}

TEST_P(EveryImplicitMethod, NonlinearOrder)
{
    const ImplicitTableau t = implicit_tableau(GetParam());
    LinearizableODE ode(small_context(), true, 0.0);
    EXPECT_NEAR(ode_order(GetParam(), ode, 32), t.order, 0.25);
}

TEST_P(EveryImplicitMethod, StiffDecayStaysBounded)
{
    // lambda dt = -1000: every explicit method blows up; A-stable methods do not.
    LinearizableODE ode(small_context(), false, -1e4);
    auto integrator = make(GetParam());
    State x = ode.variables().make_state();
    x[0].fill(1.0);
    for (int n = 0; n < 20; ++n) {
        integrator->step(ode, x, n * 0.1, 0.1);
        EXPECT_LE(x[0].norm_max(), 1.0);
    }
}

TEST_P(EveryImplicitMethod, LinearAutonomousSystemAssemblesOnce)
{
    LinearizableODE ode(small_context(), false, -2.0);
    auto integrator = make(GetParam());
    auto* dirk = dynamic_cast<DiagonallyImplicitRK*>(integrator.get());
    ASSERT_NE(dirk, nullptr);
    State x = ode.variables().make_state();
    x[0].fill(1.0);
    for (int n = 0; n < 10; ++n) integrator->step(ode, x, n * 0.05, 0.05);
    // Every implicit stage of these methods has the same diagonal entry.
    EXPECT_EQ(dirk->assemblies(), 1);
    StatsRow row;
    integrator->statistics(row);
    const int implicit_stages = GetParam() == "crank-nicolson" ? 1 : implicit_tableau(GetParam()).stages;
    EXPECT_EQ(row.get("nonlinear_iterations"), implicit_stages) << "one linear solve per implicit stage";
    // A new step length assembles once more.
    integrator->step(ode, x, 0.5, 0.025);
    EXPECT_EQ(dirk->assemblies(), 2);
}

TEST_P(EveryImplicitMethod, AdvectionOrderInTime)
{
    // Temporal error against a fine RK4 solution of the same semi-discretization.
    Simulation ref(PETSC_COMM_WORLD, advection("rk4", "centered", 0.05));
    ref.run();
    Simulation a(PETSC_COMM_WORLD, advection(GetParam(), "centered", 0.8));
    a.run();
    Simulation b(PETSC_COMM_WORLD, advection(GetParam(), "centered", 0.4));
    b.run();
    const Real ea = final_difference(a, ref), eb = final_difference(b, ref);
    EXPECT_NEAR(std::log2(ea / eb), implicit_tableau(GetParam()).order, 0.3) << ea << " " << eb;
}

TEST_P(EveryImplicitMethod, UpwindAdvectionFarBeyondTheExplicitLimitIsContractive)
{
    // CFL 4: the L2 norm does not grow (an A-stable method of a dissipative linear system), mass is conserved.
    Simulation sim(PETSC_COMM_WORLD, advection(GetParam(), "upwind", 4.0));
    sim.run();
    const auto& h = sim.history();
    ASSERT_GT(h.size(), 2u);
    for (std::size_t n = 1; n < h.size(); ++n) {
        EXPECT_LE(h[n].get("norm2_q"), h[n - 1].get("norm2_q") * (1 + 1e-12));
        EXPECT_NEAR(h[n].get("mass_q"), h[0].get("mass_q"), 1e-12 * std::abs(h[0].get("mass_q")));
    }
}

INSTANTIATE_TEST_SUITE_P(Methods, EveryImplicitMethod, ::testing::ValuesIn(implicit_tableau_names()),
                         [](const auto& info) {
                             std::string s = info.param;
                             for (char& ch : s)
                                 if (ch == '-') ch = '_';
                             return s;
                         });

TEST_F(Implicit, MidpointConservesTheNormOfCenteredAdvection)
{
    // Centered transport by a uniform flux is skew-symmetric, so its quadratic invariant is kept
    // by the implicit midpoint rule to the solver tolerance, at any step.
    Config c = advection("implicit-midpoint", "centered", 5.0);
    c.set("timestepping.final_time", "1.0");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& h = sim.history();
    for (const auto& row : h) EXPECT_NEAR(row.get("norm2_q"), h[0].get("norm2_q"), 1e-11 * h[0].get("norm2_q"));
    // Crank-Nicolson is the same map for linear systems.
    c.set("timestepping.method", "crank-nicolson");
    Simulation cn(PETSC_COMM_WORLD, c);
    cn.run();
    EXPECT_LT(final_difference(sim, cn), 1e-10);
}

TEST_F(Implicit, WenoAdvectionUsesNewtonKrylovWithThePicardPreconditioner)
{
    Config c = advection("sdirk2", "weno5", 2.0);
    c.set("mesh.cells", "[32, 32]");
    c.set("mesh.dim", "2");
    c.set("mesh.lengths", "[1.0, 1.0]");
    c.set("model.velocity.value", "[1.0, 0.5]");
    c.set("initial-conditions.params.q", "{shape: gaussian, center: [0.5, 0.5], width: 0.1}");
    c.set("timestepping.final_time", "0.2");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto* lin = as_linearizable(sim.system());
    ASSERT_NE(lin, nullptr);
    EXPECT_FALSE(lin->linear());
    // The WENO5 preset's domain-mean epsilon has its chain rule: the exact Jacobian couples every cell, so it is
    // applied matrix-free, preconditioned by the sparse Picard linearization.
    EXPECT_EQ(lin->linearization_quality(), LinearizationQuality::Exact);
    EXPECT_TRUE(lin->dense_linearization());
    sim.run();
    const auto& h = sim.history();
    EXPECT_NEAR(h.back().get("mass_q"), h[0].get("mass_q"), 1e-11 * std::abs(h[0].get("mass_q")));
    // Newton converges in a few iterations per stage.
    EXPECT_GE(h.back().get("nonlinear_iterations"), 2);
    EXPECT_LE(h.back().get("nonlinear_iterations"), 16);
    EXPECT_GT(h.back().get("linear_iterations"), 0);
}

TEST_F(Implicit, ShallowWaterStagesConvergeWithThePicardIteration)
{
    // The Picard iteration with the graph's sparse approximate linearization (the WENO3 weights and
    // epsilon frozen at the iterate) converges, about a factor 30 per iteration at CFL 1. Newton's
    // method applies the dense exact Jacobian matrix-free: fewer iterations (2 to 3 per stage on
    // 32^2 cells), but each Krylov step applies the graph's Jacobian matrix-free.
    auto config = [](const std::string& timestepping) {
        Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/double-vortex.yaml");
        c.set("mesh.cells", "[16, 16]");
        c.set("timestepping", timestepping);
        c.set("output.stats_every", "1");
        return c;
    };
    Simulation sim(PETSC_COMM_WORLD, config("{method: sdirk2, sdirk2: {jacobian: picard}, cfl: 1.0, final_time: 7500.0}"));
    // Exact (the upwind switch is smooth, and the WENO3 preset's epsilon has its chain rule) but dense once assembled:
    // the Picard iteration assembles the sparse approximate linearization.
    EXPECT_EQ(as_linearizable(sim.system())->linearization_quality(), LinearizationQuality::Exact);
    EXPECT_TRUE(as_linearizable(sim.system())->dense_linearization());
    ASSERT_NO_THROW(sim.run());
    const auto& h = sim.history();
    EXPECT_NEAR(h.back().get("mass_h"), h[0].get("mass_h"), 1e-12 * h[0].get("mass_h"));
    for (std::size_t i = 1; i < h.size(); ++i) EXPECT_LE(h[i].get("nonlinear_iterations"), 24) << "step " << i;
    // The same solution as an explicit run with small steps, to the implicit method's error (1.1e-4 in max_h).
    Simulation ref(PETSC_COMM_WORLD, config("{method: ssprk3, cfl: 0.2, final_time: 7500.0}"));
    ref.run();
    EXPECT_NEAR(h.back().get("max_h"), ref.history().back().get("max_h"), 5e-4 * ref.history().back().get("max_h"));
    EXPECT_NEAR(h.back().get("energy"), ref.history().back().get("energy"), 1e-6 * std::abs(ref.history().back().get("energy")));
}

TEST_F(Implicit, EulerWithViscousRegularizationStepsImplicitly)
{
    // Compressible Euler with Gibbs-Duhem face means, open boundaries and the viscous regularization
    // with the entropy viscosity: every component is a graph with exact (piecewise) derivatives except
    // the face viscosity, a frozen node. The linearization is approximate, so Newton-Krylov runs
    // preconditioned by it (5 or 6 iterations per step of two stages here; the linearization alone,
    // `jacobian: picard`, takes 13 to 30).
    auto config = [](const std::string& timestepping) {
        Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/compressible-euler/lax-liu-1.yaml");
        c.set("mesh.cells", "[16, 16]");
        c.set("timestepping", timestepping);
        c.set("output.stats_every", "1");
        return c;
    };
    Simulation sim(PETSC_COMM_WORLD, config("{method: sdirk2, cfl: 0.5, final_time: 0.05}"));
    EXPECT_EQ(as_linearizable(sim.system())->linearization_quality(), LinearizationQuality::Approximate);
    ASSERT_NO_THROW(sim.run());
    const auto& h = sim.history();
    for (std::size_t i = 1; i < h.size(); ++i) EXPECT_LE(h[i].get("nonlinear_iterations"), 10) << "step " << i;
    // The explicit solution with small steps, to the implicit method's error (5e-5 in the energy, 7e-3 in
    // the entropy).
    Simulation ref(PETSC_COMM_WORLD, config("{method: ssprk3, cfl: 0.1, final_time: 0.05}"));
    ref.run();
    const auto& r = ref.history().back();
    EXPECT_NEAR(h.back().get("energy"), r.get("energy"), 2e-4 * std::abs(r.get("energy")));
    EXPECT_NEAR(h.back().get("entropy"), r.get("entropy"), 3e-2 * std::abs(r.get("entropy")));
    EXPECT_NEAR(h.back().get("min_rho"), r.get("min_rho"), 1e-3 * r.get("min_rho"));
}

TEST_F(Implicit, EulerWithConstantViscosityTakesExactNewtonSteps)
{
    // The same problem with a constant viscosity: nothing is frozen, the linearization is the graph's
    // piecewise-exact Jacobian and Newton converges quadratically (2 iterations per stage).
    auto config = [](const std::string& timestepping) {
        Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/compressible-euler/lax-liu-1.yaml");
        c.set("mesh.cells", "[16, 16]");
        c.set("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: constant, value: 0.002}}]");
        c.set("timestepping", timestepping);
        c.set("output.stats_every", "1");
        return c;
    };
    Simulation sim(PETSC_COMM_WORLD, config("{method: sdirk2, cfl: 0.5, final_time: 0.01}"));
    EXPECT_EQ(as_linearizable(sim.system())->linearization_quality(), LinearizationQuality::Piecewise);
    ASSERT_NO_THROW(sim.run());
    const auto& h = sim.history();
    ASSERT_EQ(h.size(), 2U); // one step of two stages
    for (std::size_t i = 1; i < h.size(); ++i) EXPECT_LE(h[i].get("nonlinear_iterations"), 4) << "step " << i;
    Simulation ref(PETSC_COMM_WORLD, config("{method: ssprk3, cfl: 0.1, final_time: 0.01}"));
    ref.run();
    const auto& r = ref.history().back();
    EXPECT_NEAR(h.back().get("energy"), r.get("energy"), 2e-4 * std::abs(r.get("energy")));
    EXPECT_NEAR(h.back().get("min_rho"), r.get("min_rho"), 1e-3 * r.get("min_rho"));
}

TEST_F(Implicit, LinearizationPassesTheDotProductTest)
{
    for (const char* rec : {"upwind", "centered", "weno5"}) {
        Config c = advection("sdirk2", rec, 0.5);
        c.set("mesh.cells", "[16, 16]");
        c.set("mesh.dim", "2");
        c.set("mesh.lengths", "[1.0, 1.0]");
        c.set("model.velocity.value", "[1.0, -0.5]");
        c.set("initial-conditions.params.q", "{shape: gaussian, center: [0.5, 0.5], width: 0.1}");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto* lin = as_linearizable(sim.system());
        ASSERT_NE(lin, nullptr);
        const State& x = sim.state();
        auto J = lin->linearization(0.0, x);
        State v = random_state(x, 1), w = random_state(x, 2);
        State Jv = x.space_ptr()->zeros(), JTw = x.space_ptr()->zeros();
        J->apply(v, Jv);
        J->apply_transpose(w, JTw);
        const Real lhs = dot(Jv, w), rhs = dot(v, JTw);
        EXPECT_NEAR(lhs, rhs, 1e-12 * norm(Jv) * norm(w)) << rec;
        // The assembled matrix applies the same operator.
        Mat A = J->assemble(MATAIJ);
        State Av = x.space_ptr()->zeros();
        MatMult(A, v.global_vec(), Av.global_vec());
        MatDestroy(&A);
        VecAXPY(Av.global_vec(), -1.0, Jv.global_vec());
        EXPECT_LT(norm(Av), 1e-12 * norm(Jv)) << rec;
    }
}

TEST_F(Implicit, LinearizationPassesTheTaylorTest)
{
    // Linear tendencies (centered, upwind): f(x + e v) - f(x) - e J v is round-off.
    // WENO (Picard): J(x) x = f(x), since the frozen-weight flux is linear and the weights are kept.
    for (const char* rec : {"upwind", "centered", "weno5"}) {
        Config c = advection("sdirk2", rec, 0.5);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto* lin = as_linearizable(sim.system());
        const State& x = sim.state();
        auto J = lin->linearization(0.0, x);
        State f = x.space_ptr()->zeros(), Jx = x.space_ptr()->zeros();
        sim.system().rhs(0.0, x, f);
        J->apply(x, Jx);
        VecAXPY(Jx.global_vec(), -1.0, f.global_vec());
        EXPECT_LT(norm(Jx), 1e-12 * norm(f)) << rec;
        if (std::string(rec) == "weno5") continue;
        const Real e = 1e-3;
        State v = random_state(x, 3), xe = x.space_ptr()->zeros(), fe = x.space_ptr()->zeros(),
              Jv = x.space_ptr()->zeros();
        VecWAXPY(xe.global_vec(), e, v.global_vec(), x.global_vec());
        sim.system().rhs(0.0, xe, fe);
        J->apply(v, Jv);
        VecAXPY(fe.global_vec(), -1.0, f.global_vec());
        VecAXPY(fe.global_vec(), -e, Jv.global_vec());
        EXPECT_LT(norm(fe), 1e-12 * e * norm(Jv)) << rec;
    }
    // A nonlinear system with an exact linearization: the remainder falls like e^2.
    LinearizableODE ode(small_context(), true, 0.0);
    State x = ode.variables().make_state();
    x[0].fill(0.7);
    State v = random_state(x, 4);
    State f = x.space_ptr()->zeros(), Jv = x.space_ptr()->zeros();
    ode.rhs(0.0, x, f);
    auto J = ode.linearization(0.0, x);
    J->apply(v, Jv);
    Real previous = 0;
    for (Real e : {1e-2, 5e-3, 2.5e-3}) {
        State xe = x.space_ptr()->zeros(), fe = x.space_ptr()->zeros();
        VecWAXPY(xe.global_vec(), e, v.global_vec(), x.global_vec());
        ode.rhs(0.0, xe, fe);
        VecAXPY(fe.global_vec(), -1.0, f.global_vec());
        VecAXPY(fe.global_vec(), -e, Jv.global_vec());
        const Real r = norm(fe);
        if (previous > 0) EXPECT_NEAR(std::log2(previous / r), 2.0, 0.1);
        previous = r;
    }
}

TEST_F(Implicit, ImplicitMethodsRefuseSystemsWithoutALinearization)
{
    PlainODE ode(small_context());
    for (const auto& name : implicit_tableau_names()) EXPECT_THROW(make(name)->check(ode, "m"), ConfigError) << name;
    // A metriplectic model with a hand-written component has no linearization: the run fails
    // when it is built. Every example is a graph (Graph.EveryExampleIsAGraph), so the test adds one.
    test::register_hand_written_forcing();
    EXPECT_THROW((Simulation(PETSC_COMM_WORLD, Config::load_string(test::hand_written_plane_wave()))), ConfigError);
    for (const char* name : {"maxwell/cavity.yaml", "shallow-water/double-vortex.yaml",
                             "compressible-euler/isentropic-vortex.yaml", "compressible-euler/lax-liu-1.yaml"}) {
        Config m = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/" + name);
        m.set("timestepping", "{method: sdirk3, dt: 0.01, num_steps: 1}");
        EXPECT_NO_THROW((Simulation(PETSC_COMM_WORLD, m))) << name;
    }
}

TEST_F(Implicit, SolverOptionsAreChecked)
{
    EXPECT_NO_THROW(make("sdirk2", "{rtol: 1e-8, atol: 0, max_iterations: 20}"));
    EXPECT_THROW(make("sdirk2", "{rtol: 0}"), ConfigError);
    EXPECT_THROW(make("sdirk2", "{max_iterations: 0}"), ConfigError);
    EXPECT_THROW(make("sdirk2", "{tolerance: 1e-8}"), ConfigError);
    EXPECT_NO_THROW(make("sdirk2", "{jacobian: picard}"));
    EXPECT_THROW(make("sdirk2", "{jacobian: broyden}"), ConfigError);
}

TEST_F(Implicit, ConstraintsAreAppliedToEveryStageValue)
{
    // ButcherRK in Butcher form (rk4), in Shu-Osher form (ssprk3), and the implicit methods:
    // one call per stage value at its own time, and one at t + dt.
    for (const std::string method : {"rk4", "ssprk3"}) {
        ConstrainedODE ode(small_context());
        auto integrator = make(method);
        EXPECT_TRUE(integrator->applies_constraints());
        EXPECT_NO_THROW(check_integrator(*integrator, ode, "m"));
        State x = ode.variables().make_state();
        x[0].fill(1.0);
        integrator->step(ode, x, 1.0, 0.5);
        const Tableau t = tableau(method);
        ASSERT_EQ(ode.times.size(), static_cast<std::size_t>(t.stages + 1)) << method;
        for (int i = 0; i < t.stages; ++i) EXPECT_DOUBLE_EQ(ode.times[i], 1.0 + 0.5 * t.c[i]) << method;
        EXPECT_DOUBLE_EQ(ode.times.back(), 1.5);
        EXPECT_EQ(x[0].norm_max(), 1.0) << "the new state is constrained";
    }
    for (const auto& method : implicit_tableau_names()) {
        ConstrainedLinearizableODE ode(small_context());
        auto integrator = make(method);
        EXPECT_NO_THROW(check_integrator(*integrator, ode, "m"));
        State x = ode.variables().make_state();
        x[0].fill(1.0);
        integrator->step(ode, x, 1.0, 0.5);
        const ImplicitTableau t = implicit_tableau(method);
        ASSERT_EQ(ode.times.size(), static_cast<std::size_t>(t.stages + 1)) << method;
        for (int i = 0; i < t.stages; ++i) EXPECT_DOUBLE_EQ(ode.times[i], 1.0 + 0.5 * t.c[i]) << method;
        EXPECT_DOUBLE_EQ(ode.times.back(), 1.5);
    }
}

TEST_F(Implicit, IntegratorsThatDoNotApplyConstraintsRefuseConstrainedSystems)
{
    class Plain final : public Integrator {
    public:
        void step(const System&, State&, Real, Real) override {}
        std::string name() const override { return "plain"; }
    } plain;
    ConstrainedODE constrained(small_context());
    PlainODE unconstrained(small_context());
    EXPECT_THROW(check_integrator(plain, constrained, "m"), ConfigError);
    EXPECT_NO_THROW(check_integrator(plain, unconstrained, "m"));
    EXPECT_FALSE(make("stormer-verlet")->applies_constraints());
    EXPECT_FALSE(make("energy-conserving")->applies_constraints());
}
