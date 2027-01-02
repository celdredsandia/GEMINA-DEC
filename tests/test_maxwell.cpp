// Maxwell's equations through the metriplectic stack: the Born-Infeld bracket,
// the Maxwell Hamiltonian, and the staggered and energy-conserving integrators.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <filesystem>
#include <petscvec.h>

#include <declib/declib.hpp>
#include <yaml-cpp/yaml.h>

#include "gemina/core/config.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/time/collocation.hpp"
#include "gemina/time/energy_conserving.hpp"
#include "gemina/time/staggered.hpp"

using namespace gemina;

namespace {

const char* kPlaneWave = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
initial-conditions:
  name: plane-wave
  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}
timestepping: {method: rk4, dt: 0.01, num_steps: 10}
)";

const char* kCavity = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: false, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
initial-conditions:
  name: cavity-mode
  params: {modes: [1, 1, 1], polarization: [1, -2, 1]}
timestepping: {method: rk4, dt: 0.01, num_steps: 10}
)";

/// A heterogeneous medium: epsilon and mu vary smoothly in space.
void make_material(Config& c)
{
    c.set("model.hamiltonian.epsilon", "{shape: gaussian, center: [0.5, 0.5, 0.5], width: 0.2, amplitude: 1.0, background: 1.0}");
    c.set("model.hamiltonian.mu", "{shape: sine, wavenumbers: [1, 0, 1], amplitude: 0.3, background: 1.5}");
}

Config block(const std::string& yaml) { return Config::load_string(yaml); }

std::unique_ptr<Integrator> make_integrator(const std::string& method, const std::string& yaml = "{}")
{
    return IntegratorRegistry::instance().create(method, "timestepping.method", block(yaml));
}

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

void randomize(declib::MultiForm& f, unsigned seed)
{
    PetscRandom r;
    PetscRandomCreate(PETSC_COMM_WORLD, &r);
    PetscRandomSetSeed(r, seed);
    PetscRandomSeed(r);
    PetscRandomSetInterval(r, -1.0, 1.0);
    VecSetRandom(f.global_vec(), r);
    PetscRandomDestroy(&r);
}

/// Relative 2-norm distance between two states.
Real distance(const State& a, const State& b)
{
    State d = a.copy();
    d.axpy(-1, b);
    return d.norm2() / b.norm2();
}

class Maxwell : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

// ---------------------------------------------------------------- bracket and Hamiltonian

TEST_F(Maxwell, BracketIsSkewAndConservesEnergyOnEveryGeometry)
{
    for (const char* base : {kPlaneWave, kCavity}) {
        for (bool material : {false, true}) {
            Config c = Config::load_string(base);
            if (material) make_material(c);
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            Gradient a = vars.make_gradient(), b = vars.make_gradient();
            randomize(a, 1);
            randomize(b, 2);
            State x = vars.make_state();
            randomize(x, 3);
            const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
            const Real aa = sys.poisson_bilinear(x, a, a);
            const Real scale = std::abs(ab) + 1;
            EXPECT_LT(std::abs(ab + ba), 1e-12 * scale) << base << " material " << material;
            EXPECT_LT(std::abs(aa), 1e-12 * scale);
            // dH/dt = <rhs, grad H> = 0 for any state.
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-12 * (xdot.norm2() * g.norm2() + 1));
        }
    }
}

TEST_F(Maxwell, GradientIsExactForTheQuadraticHamiltonian)
{
    for (const char* base : {kPlaneWave, kCavity}) {
        Config c = Config::load_string(base);
        make_material(c);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State x = sys.variables().make_state(), v = sys.variables().make_state();
        randomize(x, 4);
        randomize(v, 5);
        Gradient g = sys.variables().make_gradient();
        sys.energy_gradient(x, g);
        // H quadratic: H(x + e v) = H(x) + e <v, grad H(x)> + e^2 H(v), exactly.
        for (Real e : {1.0, 1e-3}) {
            State xe = x.copy();
            xe.axpy(e, v);
            const Real lhs = sys.energy(xe);
            const Real rhs = sys.energy(x) + e * sys.pair(v, g) + e * e * sys.energy(v);
            EXPECT_LT(std::abs(lhs - rhs), 1e-12 * std::abs(lhs)) << base << " e = " << e;
        }
    }
}

TEST_F(Maxwell, InitialStatesAreDivergenceFree)
{
    for (const char* base : {kPlaneWave, kCavity}) {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(base));
        StatsRow row;
        sim.system().statistics(0, sim.state(), row);
        EXPECT_LT(row.get("max_divB"), 1e-13) << base;
    }
}

TEST_F(Maxwell, DiscreteModesAreExactToRoundOff)
{
    // With `discrete_wavenumber` nothing but the time step is left, here far below round-off: no floor from quadrature.
    for (const char* base : {kPlaneWave, kCavity}) {
        Config c = Config::load_string(base);
        c.set("initial-conditions.params", base == kCavity ? "{modes: [1, 1, 0], polarization: [0, 0, 1], discrete_wavenumber: true}"
                                                           : "{wavenumbers: [1, 1, 0], polarization: [0, 0, 1], discrete_wavenumber: true}");
        c.set("timestepping", "{method: composition, composition: {table: kahan-li8}, dt: 0.01, num_steps: 20}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        EXPECT_LT(sim.history().back().get("error_D"), 1e-11) << base;
        EXPECT_LT(sim.history().back().get("error_B"), 1e-11) << base;
    }
}

// ---------------------------------------------------------------- tables

TEST(MaxwellTables, CollocationAndQuadrature)
{
    for (int q = 1; q <= 8; ++q) {
        const auto r = gauss_legendre(q);
        for (int k = 0; k + 1 < q; ++k) EXPECT_LT(r.nodes[k], r.nodes[k + 1]);
        for (int m = 0; m <= 2 * q - 1; ++m) {
            Real s = 0;
            for (int i = 0; i < q; ++i) s += r.weights[i] * std::pow(r.nodes[i], m);
            EXPECT_NEAR(s, 1.0 / (m + 1), 1e-14) << "q = " << q << ", degree " << m;
        }
    }
    for (int q = 2; q <= 5; ++q) {
        const auto r = gauss_lobatto(q);
        for (int m = 0; m <= 2 * q - 3; ++m) {
            Real s = 0;
            for (int i = 0; i < q; ++i) s += r.weights[i] * std::pow(r.nodes[i], m);
            EXPECT_NEAR(s, 1.0 / (m + 1), 1e-14) << "lobatto q = " << q << ", degree " << m;
        }
    }
    const LagrangeBasis l(gauss_legendre(3).nodes);
    for (std::size_t j = 0; j < 3; ++j)
        for (std::size_t m = 0; m < 3; ++m) EXPECT_NEAR(l.value(j, l.nodes()[m]), j == m ? 1.0 : 0.0, 1e-14);
    // Collocation weights b_j = int l_j = the Gauss weights.
    const auto r3 = gauss_legendre(3);
    for (std::size_t j = 0; j < 3; ++j) EXPECT_NEAR(l.integral(j, 1.0), r3.weights[j], 1e-14);
}

TEST(MaxwellTables, StaggeredCoefficientsAndStability)
{
    EXPECT_NEAR(splitting_scheme("stormer-verlet").stability, 2.0, 1e-9);
    for (const auto& name : composition_table_names()) {
        Real sum = 0;
        for (Real w : composition_table(name).weights) sum += w;
        EXPECT_NEAR(sum, 1.0, 1e-14) << name;
    }
    for (const auto& name : splitting_scheme_names()) {
        Real kick = 0, drift = 0;
        for (const auto& [g, c] : splitting_scheme(name).substeps) (g == 0 ? kick : drift) += c;
        EXPECT_NEAR(kick, 1.0, 1e-14) << name;
        EXPECT_NEAR(drift, 1.0, 1e-14) << name;
        EXPECT_GT(splitting_scheme(name).stability, 0.1) << name;
    }
}

TEST(MaxwellTables, ShadowEnergyPolynomials)
{
    // Störmer-Verlet: Q = |p|^2 + (1 - h^2/4) |q|^2.
    const SplittingScheme sv = splitting_scheme("stormer-verlet");
    ASSERT_EQ(sv.shadow_kick.size(), 1u);
    ASSERT_EQ(sv.shadow_drift.size(), 2u);
    EXPECT_NEAR(sv.shadow_kick[0], 1.0, 1e-15);
    EXPECT_NEAR(sv.shadow_drift[0], 1.0, 1e-15);
    EXPECT_NEAR(sv.shadow_drift[1], -0.25, 1e-15);
    // Every scheme is symmetric; an order >= 4 scheme matches sin(h)/h = 1 - h^2/6 + ... in both.
    for (const auto& name : splitting_scheme_names()) {
        const SplittingScheme s = splitting_scheme(name);
        ASSERT_FALSE(s.shadow_kick.empty()) << name;
        EXPECT_NEAR(s.shadow_kick[0], 1.0, 1e-13) << name;
        EXPECT_NEAR(s.shadow_drift[0], 1.0, 1e-13) << name;
        if (s.order >= 4) {
            EXPECT_NEAR(s.shadow_kick[1], -1.0 / 6, 1e-12) << name;
            EXPECT_NEAR(s.shadow_drift[1], -1.0 / 6, 1e-12) << name;
        }
    }
    // A non-symmetric sequence (kick then drift) has no such form.
    std::vector<Real> k, d;
    EXPECT_FALSE(shadow_polynomials({{0, 1.0}, {1, 1.0}}, k, d));
    EXPECT_TRUE(k.empty() && d.empty());
}

// ---------------------------------------------------------------- temporal order

namespace {

struct OrderCase {
    std::string label, method, block;
    int order;
    int steps; ///< coarse number of steps over the interval
};

std::ostream& operator<<(std::ostream& os, const OrderCase& c) { return os << c.label; }

class TemporalOrder : public ::testing::TestWithParam<OrderCase> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

/// Error at time T after n steps against x(t) = cos(w t) x0 + sin(w t)/w A x0, the semi-discrete solution
/// for a single discrete plane-wave mode (A^2 x0 = -w^2 x0).
Real temporal_error(const OrderCase& oc, int n)
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto& sys = sim.system();
    State x = sim.state().copy();
    const State x0 = x.copy();
    State ax = x.copy(), a2x = x.copy();
    sys.rhs(0, x0, ax);
    sys.rhs(0, ax, a2x);
    const Real w2 = -PetscRealPart(a2x.dot(x0)) / PetscRealPart(x0.dot(x0));
    a2x.axpy(w2, x0);
    EXPECT_LT(a2x.norm2(), 1e-10 * w2 * x0.norm2()) << "the initial state is not a single discrete mode";
    const Real w = std::sqrt(w2), T = 0.25;
    auto integ = make_integrator(oc.method, oc.block);
    integ->check(sys, "timestepping.method");
    const Real dt = T / n;
    for (int k = 0; k < n; ++k) integ->step(sys, x, k * dt, dt);
    State ref = x0.copy();
    ref.scale(std::cos(w * T));
    ref.axpy(std::sin(w * T) / w, ax);
    return distance(x, ref);
}

} // namespace

TEST_P(TemporalOrder, MatchesTheDesignOrder)
{
    const auto& oc = GetParam();
    const Real e1 = temporal_error(oc, oc.steps), e2 = temporal_error(oc, 2 * oc.steps);
    const Real p = std::log2(e1 / e2);
    PetscPrintf(PETSC_COMM_WORLD, "  %-20s errors %.3e %.3e  order %.2f (design %d)\n", oc.label.c_str(), e1, e2, p,
                oc.order);
    EXPECT_NEAR(p, oc.order, 0.3) << oc.label << ": errors " << e1 << ", " << e2;
    EXPECT_GT(e2, 1e-12) << "the finer error is at round-off; the order is not measured";
}

INSTANTIATE_TEST_SUITE_P(
    Staggered, TemporalOrder,
    ::testing::Values(OrderCase{"stormer_verlet", "stormer-verlet", "{}", 2, 32},
                      OrderCase{"stormer_verlet_half_D", "stormer-verlet", "{half_steps: D}", 2, 32},
                      OrderCase{"yoshida4", "composition", "{table: yoshida4}", 4, 16},
                      OrderCase{"suzuki4", "composition", "{table: suzuki4}", 4, 16},
                      OrderCase{"yoshida6", "composition", "{table: yoshida6}", 6, 16},
                      OrderCase{"kahan_li6", "composition", "{table: kahan-li6}", 6, 16},
                      OrderCase{"kahan_li8", "composition", "{table: kahan-li8}", 8, 6},
                      OrderCase{"blanes_moan_prk4", "composition", "{table: blanes-moan-prk4}", 4, 16},
                      OrderCase{"blanes_moan_prk6", "composition", "{table: blanes-moan-prk6}", 6, 8},
                      OrderCase{"stormer_verlet_4", "stormer-verlet", "{order: 4}", 4, 16},
                      OrderCase{"stormer_verlet_4_half_D", "stormer-verlet", "{order: 4, half_steps: D}", 4, 16},
                      OrderCase{"leapfrog_me4", "leapfrog-me4", "{}", 4, 16}),
    [](const auto& info) { return info.param.label; });

INSTANTIATE_TEST_SUITE_P(
    EnergyConserving, TemporalOrder,
    ::testing::Values(OrderCase{"gauss1", "energy-conserving", "{stages: 1}", 2, 32},
                      OrderCase{"gauss2", "energy-conserving", "{stages: 2}", 4, 16},
                      OrderCase{"gauss3", "energy-conserving", "{stages: 3}", 6, 8},
                      OrderCase{"lobatto2", "energy-conserving", "{stages: 2, nodes: lobatto}", 2, 32},
                      OrderCase{"lobatto3", "energy-conserving", "{stages: 3, nodes: lobatto}", 4, 16},
                      OrderCase{"gauss1_picard", "energy-conserving", "{stages: 1, solver: picard}", 2, 32},
                      OrderCase{"yoshida4_of_gauss1", "composition", "{table: yoshida4, base: energy-conserving}", 4,
                                16}),
    [](const auto& info) { return info.param.label; });

// ---------------------------------------------------------------- discrete invariants

namespace {

class EveryMaxwellIntegrator : public ::testing::TestWithParam<OrderCase> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_P(EveryMaxwellIntegrator, KeepsDivergencesAtRoundOffWithWallsAndMaterials)
{
    const auto& oc = GetParam();
    Config c = Config::load_string(kCavity);
    make_material(c);
    c.set("timestepping.method", oc.method);
    c.set("timestepping." + oc.method, oc.block);
    c.set("timestepping.dt", "null");
    c.set("timestepping.cfl", "0.25");
    c.set("timestepping.num_steps", "20");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    for (const auto& row : sim.history()) {
        EXPECT_LT(row.get("max_divB"), 1e-13) << oc.label;
        EXPECT_LT(row.get("charge_drift"), 1e-13) << oc.label;
    }
}

TEST_P(EveryMaxwellIntegrator, RestartsWhenTheStateChangesBehindItsBack)
{
    // After someone else rescales the state, the next step must be the step a
    // fresh integrator takes from the rescaled state (the system is linear).
    const auto& oc = GetParam();
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(kPlaneWave));
    const auto& sys = sim.system();
    State x = sim.state().copy();
    auto a = make_integrator(oc.method, oc.block);
    const Real dt = 0.01;
    for (int k = 0; k < 3; ++k) a->step(sys, x, k * dt, dt);
    x.scale(0.5);
    State y = x.copy();
    a->step(sys, x, 3 * dt, dt);
    auto b = make_integrator(oc.method, oc.block);
    b->step(sys, y, 3 * dt, dt);
    EXPECT_LT(distance(x, y), 1e-12) << oc.label;
}

INSTANTIATE_TEST_SUITE_P(
    All, EveryMaxwellIntegrator,
    ::testing::Values(OrderCase{"rk4", "rk4", "{}", 4, 0}, OrderCase{"stormer_verlet", "stormer-verlet", "{}", 2, 0},
                      OrderCase{"stormer_verlet_half_D", "stormer-verlet", "{half_steps: D}", 2, 0},
                      OrderCase{"yee", "yee", "{}", 2, 0}, OrderCase{"yee_half_D", "yee", "{half_steps: D}", 2, 0},
                      OrderCase{"kahan_li8", "composition", "{table: kahan-li8}", 8, 0},
                      OrderCase{"blanes_moan_prk6", "composition", "{table: blanes-moan-prk6}", 6, 0},
                      OrderCase{"stormer_verlet_4", "stormer-verlet", "{order: 4}", 4, 0},
                      OrderCase{"yee_4", "yee", "{order: 4}", 4, 0},
                      OrderCase{"leapfrog_me4", "leapfrog-me4", "{}", 4, 0},
                      OrderCase{"gauss2", "energy-conserving", "{stages: 2}", 4, 0},
                      OrderCase{"lobatto3_picard", "energy-conserving", "{stages: 3, nodes: lobatto, solver: picard}", 4,
                                0}),
    [](const auto& info) { return info.param.label; });

TEST_F(Maxwell, EnergyConservingDriftIsAtSolverTolerance)
{
    // Picard contracts by about omega_max dt / 2 per iteration, so it gets a smaller step.
    for (const auto& [blk, cfl] : std::vector<std::pair<std::string, std::string>>{
             {"{stages: 1, rtol: 1e-13}", "0.5"},
             {"{stages: 2, rtol: 1e-13}", "0.5"},
             {"{stages: 1, solver: picard, rtol: 1e-13, max_iterations: 100}", "0.2"}}) {
        Config c = Config::load_string(kCavity);
        make_material(c);
        c.set("timestepping.method", "energy-conserving");
        c.set("timestepping.energy-conserving", blk);
        c.set("timestepping.dt", "null");
        c.set("timestepping.cfl", cfl);
        c.set("timestepping.num_steps", "100");
        c.set("output.stats_every", "10");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        for (const auto& row : sim.history()) EXPECT_LT(std::abs(row.get("energy_change")), 1e-12) << blk;
        EXPECT_GT(sim.history().back().get("solver_iterations"), 0) << blk;
    }
}

TEST_F(Maxwell, StaggeredMethodsKeepEnergyBounded)
{
    // Symplectic methods do not conserve the discrete energy exactly but keep
    // its error bounded and small over long times.
    Config c = Config::load_string(kCavity);
    make_material(c);
    c.set("timestepping.method", "stormer-verlet");
    c.set("timestepping.dt", "null");
    c.set("timestepping.cfl", "0.4");
    c.set("timestepping.num_steps", "400");
    c.set("output.stats_every", "20");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    for (const auto& row : sim.history()) EXPECT_LT(std::abs(row.get("energy_change")), 0.05);
}

// ---------------------------------------------------------------- spatial order

TEST_F(Maxwell, SpatialOrderIsTwoForThePlaneWaveAndTheCavity)
{
    for (const char* base : {kPlaneWave, kCavity}) {
        std::vector<Real> errors;
        for (int n : {8, 16}) {
            Config c = Config::load_string(base);
            const std::string cells = "[" + std::to_string(n) + ", " + std::to_string(n) + ", " + std::to_string(n) + "]";
            c.set("mesh.cells", cells);
            c.set("timestepping.method", "composition");
            c.set("timestepping.composition", "{table: kahan-li8}");
            c.set("timestepping.dt", "null");
            c.set("timestepping.cfl", "0.2");
            c.set("timestepping.num_steps", "null");
            c.set("timestepping.final_time", "0.2");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            const auto& last = sim.history().back();
            errors.push_back(std::max(last.get("error_D"), last.get("error_B")));
        }
        const Real p = std::log2(errors[0] / errors[1]);
        EXPECT_NEAR(p, 2.0, 0.25) << base << ": errors " << errors[0] << ", " << errors[1];
    }
}

// ---------------------------------------------------------------- configuration errors

TEST_F(Maxwell, UnsupportedCombinationsFailAtConstruction)
{
    const char* tracer = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true}
model:
  type: prescribed-advection
  velocity: {type: uniform, value: [1.0, 0.5]}
  variables: {tracers: [{name: q}]}
initial-conditions: {name: tracer-fields, params: {q: {shape: gaussian, center: [0.5, 0.5], width: 0.1}}}
timestepping: {method: stormer-verlet, dt: 0.01, num_steps: 1}
)";
    for (const char* m : {"stormer-verlet", "yee", "leapfrog-me4", "composition", "energy-conserving"}) {
        Config c = Config::load_string(tracer);
        c.set("timestepping.method", m);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << m;
    }
    {
        // adaptive: the staggered integrators need steps of equal length.
        Config c = Config::load_string(kPlaneWave);
        c.set("timestepping", "{method: yee, cfl: 0.3, final_time: 0.1}");
        EXPECT_NO_THROW(Simulation(PETSC_COMM_WORLD, c));
        c.set("timestepping.adaptive", "true");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError);
    }
    for (const auto& [method, blk] : std::vector<std::pair<std::string, std::string>>{
             {"composition", "{table: nope}"},
             {"composition", "{table: blanes-moan-prk4, base: energy-conserving}"},
             {"composition", "{base: rk4}"},
             {"stormer-verlet", "{order: 3}"},
             {"yee", "{order: 6}"},
             {"staggered-ab", "{}"},
             {"energy-conserving", "{stages: 1, nodes: lobatto}"},
             {"energy-conserving", "{solver: gmres}"},
             {"energy-conserving", "{quadrature_points: 0}"},
             {"energy-conserving", "{stagse: 2}"}}) {
        Config c = Config::load_string(kPlaneWave);
        c.set("timestepping.method", method);
        c.set("timestepping." + method, blk);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << method << " " << blk;
    }
}

TEST_F(Maxwell, WritesTheExactSolutionAndTheDefaultsItUsed)
{
    int size = 1, rank = 0;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    const auto dir = std::filesystem::temp_directory_path() / ("gemina-exact-fields-np" + std::to_string(size));
    Config c = Config::load_string(kPlaneWave);
    c.set("output.directory", dir.string());
    c.set("output.exact_fields", "true");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    if (rank == 0) {
        EXPECT_TRUE(std::filesystem::exists(dir / "exact.h5"));
        // statistics.h5 holds every row the run recorded, column by column.
        const auto table = gemina::read_statistics((dir / "statistics.h5").string());
        const auto& history = sim.history();
        ASSERT_EQ(table.size(), history.front().entries().size());
        for (std::size_t c = 0; c < table.size(); ++c) {
            EXPECT_EQ(table[c].first, history.front().entries()[c].first);
            ASSERT_EQ(table[c].second.size(), history.size());
            for (std::size_t r = 0; r < history.size(); ++r)
                EXPECT_EQ(table[c].second[r], history[r].entries()[c].second) << table[c].first << " row " << r;
        }
        const YAML::Node meta = YAML::LoadFile((dir / "run-metadata.yaml").string());
        EXPECT_EQ(meta["defaults"]["mesh.origin"].size(), 3u);
        EXPECT_DOUBLE_EQ(meta["defaults"]["initial-conditions.params.amplitude"].as<double>(), 1.0);
        EXPECT_FALSE(meta["defaults"]["output.exact_fields"].IsDefined()) << "given, so not a default";
    }
    MPI_Barrier(PETSC_COMM_WORLD);

    // An initial condition without an exact solution cannot write one.
    Config m = Config::load_string(kPlaneWave);
    make_material(m);
    m.set("output.exact_fields", "true");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, m), ConfigError);
}

// ---------------------------------------------------------------- shadow energies

namespace {

struct ShadowCase {
    std::string label, method, block;
};

std::ostream& operator<<(std::ostream& os, const ShadowCase& c) { return os << c.label; }

class ShadowEnergy : public ::testing::TestWithParam<ShadowCase> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_P(ShadowEnergy, IsConservedToRoundOffWithWallsAndMaterials)
{
    const auto& sc = GetParam();
    Config c = Config::load_string(kCavity);
    make_material(c);
    c.set("timestepping.method", sc.method);
    c.set("timestepping." + sc.method, sc.block);
    c.set("timestepping.dt", "null");
    c.set("timestepping.cfl", "0.4");
    c.set("timestepping.num_steps", "30");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    Real energy_change = 0;
    for (const auto& row : sim.history()) {
        ASSERT_TRUE(row.contains("shadow_energy")) << sc.label;
        if (row.contains("shadow_energy_change"))
            EXPECT_LT(std::abs(row.get("shadow_energy_change")), 1e-13) << sc.label << " step " << row.get("step");
        if (row.contains("energy_change")) energy_change = std::max(energy_change, std::abs(row.get("energy_change")));
    }
    // The energy itself is not conserved: the shadow energy is a different invariant.
    EXPECT_GT(energy_change, 1e-11) << sc.label;
}

INSTANTIATE_TEST_SUITE_P(
    Staggered, ShadowEnergy,
    ::testing::Values(ShadowCase{"stormer_verlet", "stormer-verlet", "{}"},
                      ShadowCase{"stormer_verlet_half_D", "stormer-verlet", "{half_steps: D}"},
                      ShadowCase{"yee", "yee", "{}"}, ShadowCase{"yee_half_D", "yee", "{half_steps: D}"},
                      ShadowCase{"stormer_verlet_4", "stormer-verlet", "{order: 4}"},
                      ShadowCase{"stormer_verlet_4_half_D", "stormer-verlet", "{order: 4, half_steps: D}"},
                      ShadowCase{"yee_4", "yee", "{order: 4}"},
                      ShadowCase{"yee_4_half_D", "yee", "{order: 4, half_steps: D}"},
                      ShadowCase{"yoshida4", "composition", "{table: yoshida4}"},
                      ShadowCase{"suzuki4", "composition", "{table: suzuki4}"},
                      ShadowCase{"yoshida6", "composition", "{table: yoshida6}"},
                      ShadowCase{"kahan_li6", "composition", "{table: kahan-li6}"},
                      ShadowCase{"kahan_li8", "composition", "{table: kahan-li8}"},
                      ShadowCase{"blanes_moan_prk4", "composition", "{table: blanes-moan-prk4}"},
                      ShadowCase{"blanes_moan_prk6", "composition", "{table: blanes-moan-prk6}"},
                      ShadowCase{"leapfrog_me4", "leapfrog-me4", "{}"}),
    [](const auto& info) { return info.param.label; });

TEST_F(Maxwell, StormerVerletShadowEnergyIsTheMixedTimeLevelEnergy)
{
    // H~ = 1/2 <D^n, D^n>_H + 1/2 <B^{n+1/2}, B^{n-1/2}>_H, B^{n+-1/2} = B^n +- dt/2 f_B(D^n),
    // with the bilinear form from H by polarization: <u, v>_H = (H(u + v) - H(u - v)) / 2.
    Config c = Config::load_string(kCavity);
    make_material(c);
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& ms = metriplectic(sim);
    State x = sim.state().copy();
    const Real dt = 0.02;
    SplittingIntegrator sv(splitting_scheme("stormer-verlet"));
    for (int k = 0; k < 3; ++k) sv.step(ms, x, k * dt, dt);

    const auto& vars = ms.variables();
    const std::size_t iB = vars.index("B"), iD = vars.index("D");
    State f = vars.make_state();
    ms.group_tendency(0, x, f); // group 0 is B
    State bp = vars.make_state(), bm = vars.make_state(), d = vars.make_state();
    VecCopy(x[iB].global_vec(), bp[iB].global_vec());
    VecCopy(x[iB].global_vec(), bm[iB].global_vec());
    bp[iB].axpy(dt / 2, f[iB]);
    bm[iB].axpy(-dt / 2, f[iB]);
    VecCopy(x[iD].global_vec(), d[iD].global_vec());
    State sum = bp.copy(), diff = bp.copy();
    sum.axpy(1, bm);
    diff.axpy(-1, bm);
    const Real mixed = ms.energy(d) + 0.25 * (ms.energy(sum) - ms.energy(diff));
    const Real shadow = sv.shadow_energy(ms, x, dt);
    EXPECT_NEAR(shadow, mixed, 1e-14 * std::abs(mixed));
    EXPECT_GT(std::abs(shadow - ms.energy(x)), 1e-8 * std::abs(mixed));
}

TEST_F(Maxwell, OnlyConservativeStaggeredMethodsReportAShadowEnergy)
{
    // Runge-Kutta methods damp or amplify every mode; the energy-conserving methods conserve H itself.
    for (const auto& [method, blk] : std::vector<std::pair<std::string, std::string>>{
             {"rk4", "{}"}, {"energy-conserving", "{stages: 1}"}}) {
        Config c = Config::load_string(kCavity);
        c.set("timestepping.method", method);
        c.set("timestepping." + method, blk);
        c.set("timestepping.num_steps", "2");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        EXPECT_FALSE(sim.history().back().contains("shadow_energy")) << method;
    }
}

// ---------------------------------------------------------------- group choice and the Yee scheme

TEST(MaxwellTables, SwappedStormerVerletIsDriftKickDrift)
{
    const SplittingScheme s = swap_groups(splitting_scheme("stormer-verlet"));
    ASSERT_EQ(s.substeps.size(), 3u);
    EXPECT_EQ(s.substeps[0].first, 1);
    EXPECT_EQ(s.substeps[1].first, 0);
    EXPECT_NEAR(s.substeps[0].second, 0.5, 1e-15);
    EXPECT_NEAR(s.stability, 2.0, 1e-9);
    // The half steps now act on group 1 (D): Q = (1 - h^2/4) |p|^2 + |q|^2.
    ASSERT_EQ(s.shadow_kick.size(), 2u);
    EXPECT_NEAR(s.shadow_kick[1], -0.25, 1e-15);
    ASSERT_EQ(s.shadow_drift.size(), 1u);
}

TEST_F(Maxwell, YeeIsStormerVerletWithTheHalfStepGroupAhead)
{
    // After n steps from the same synchronized state, the Yee state holds x_f^n and
    // x_h^{n+1/2} = x_h^n + dt/2 f_h(x_f^n), with x^n the Störmer-Verlet state.
    for (const std::string half : {"B", "D"}) {
        Config c = Config::load_string(kCavity);
        make_material(c);
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& ms = metriplectic(sim);
        const std::string blk = "{half_steps: " + half + "}";
        auto yee = make_integrator("yee", blk), sv = make_integrator("stormer-verlet", blk);
        yee->check(ms, "timestepping.method");
        State y = sim.state().copy(), x = sim.state().copy();
        const Real dt = 0.02;
        for (int k = 0; k < 7; ++k) {
            yee->step(ms, y, k * dt, dt);
            sv->step(ms, x, k * dt, dt);
        }
        const std::size_t g = ms.variables().index(half) == ms.group(0)[0] ? 0 : 1;
        State expect = x.copy(), k = x.copy();
        ms.group_tendency(g, x, k);
        for (const std::size_t i : ms.group(g)) expect[i].axpy(dt / 2, k[i]);
        EXPECT_LT(distance(y, expect), 1e-13) << half;
    }
}

TEST_F(Maxwell, HalfStepsMustNameAVariable)
{
    for (const std::string method : {"stormer-verlet", "yee"}) {
        Config c = Config::load_string(kCavity);
        c.set("timestepping.method", method);
        c.set("timestepping." + method, "{half_steps: E}");
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            ADD_FAILURE() << method << ": no error";
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find("timestepping." + method + ".half_steps"), std::string::npos) << e.what();
        }
    }
    EXPECT_THROW(make_integrator("leapfrog"), Error);
}

TEST_F(Maxwell, FourthOrderYeeAndStormerVerletShareTheirStaggeredValues)
{
    Config c = Config::load_string(kCavity);
    make_material(c);
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& ms = metriplectic(sim);
    const std::size_t iD = ms.variables().index("D"), iB = ms.variables().index("B");
    const Real dt = 0.02;

    // The fourth-order Yee scheme and leapfrog-me4 take the same start and the same updates: same D.
    auto yee = make_integrator("yee", "{order: 4}"), me4 = make_integrator("leapfrog-me4");
    State y = sim.state().copy(), x = sim.state().copy();
    for (int k = 0; k < 6; ++k) {
        yee->step(ms, y, k * dt, dt);
        me4->step(ms, x, k * dt, dt);
    }
    State dy = y.copy();
    dy.axpy(-1, x);
    EXPECT_LT(dy[iD].norm2(), 1e-13 * x[iD].norm2());

    // Störmer-Verlet of order 4 is the Yee scheme in synchronized variables: the staggered B^{n+1/2}
    // computed forward from x^n, C B^n + dt/2 W f_B(D^n), equals the one computed back from x^{n+1},
    // C B^{n+1} - dt/2 W f_B(D^{n+1}), with C = 1 + dt^2/8 f_B f_D and W f = f + dt^2/24 f_B f_D f.
    auto sv4 = make_integrator("stormer-verlet", "{order: 4}");
    State s0 = sim.state().copy();
    for (int k = 0; k < 3; ++k) sv4->step(ms, s0, k * dt, dt);
    State s1 = s0.copy();
    sv4->step(ms, s1, 3 * dt, dt);
    auto half = [&](const State& s, Real sign) {
        State a = ms.variables().make_state(), b = ms.variables().make_state(), w = ms.variables().make_state();
        State out = ms.variables().make_state();
        ms.group_tendency(1, s, a); // f_D(B)
        ms.group_tendency(0, a, b); // f_B f_D B
        out[iB].axpy(1, s[iB]);
        out[iB].axpy(dt * dt / 8, b[iB]);
        ms.group_tendency(0, s, w); // f_B(D)
        ms.group_tendency(1, w, a);
        ms.group_tendency(0, a, b); // f_B f_D f_B(D)
        out[iB].axpy(sign * dt / 2, w[iB]);
        out[iB].axpy(sign * dt * dt * dt / 48, b[iB]);
        return out;
    };
    const State fwd = half(s0, +1), back = half(s1, -1);
    State d = fwd.copy();
    d.axpy(-1, back);
    EXPECT_LT(d[iB].norm2(), 1e-12 * fwd[iB].norm2());
    StatsRow row;
    sv4->statistics(row);
    EXPECT_GT(row.get("solver_iterations"), 0);
    EXPECT_LT(row.get("solver_iterations"), 60);
}
