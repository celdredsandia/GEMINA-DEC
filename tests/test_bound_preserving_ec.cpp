// The energy-conserving integrator in energy coordinates: exact energy for any solver tolerance,
// SSP coefficients of its tableaux, order, and the bounds of Toro's test 3
// (docs/theory/bound-preserving-energy-conservation.md). CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"
#include "gemina/time/energy_conserving.hpp"

using namespace gemina;

namespace {

const char* kTube = R"(
mesh: {dim: 1, cells: [64], lengths: [1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: graph-viscosity}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {left: {rho: 1.0, u: 0.75, p: 1.0}, right: {rho: 0.125, u: 0.0, p: 0.1}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 20}
)";

// Toro's test 3 (pressure ratio 1e5) between slip walls.
const char* kBlast = R"(
mesh: {dim: 1, cells: [100], lengths: [1.0], periodic: false, boundaries: {default: slip-wall}}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: graph-viscosity}]
  hamiltonian: {type: compressible-euler}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {left: {rho: 1.0, u: 0.0, p: 1000.0}, right: {rho: 1.0, u: 0.0, p: 0.01}}
timestepping: {method: ssprk3, cfl: 0.3, final_time: 0.012}
output: {stats_every: 1}
)";

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

class BoundPreservingEC : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

std::vector<Real> owned(const declib::Form& f)
{
    PetscInt n;
    VecGetLocalSize(f.global_vec(), &n);
    const PetscScalar* a;
    VecGetArrayRead(f.global_vec(), &a);
    std::vector<Real> v(static_cast<std::size_t>(n));
    for (PetscInt i = 0; i < n; ++i) v[i] = PetscRealPart(a[i]);
    VecRestoreArrayRead(f.global_vec(), &a);
    return v;
}

EnergyConserving::Options options(int stages, const std::string& nodes, const std::string& scheme = "collocation")
{
    EnergyConserving::Options o;
    o.stages = stages;
    o.nodes = nodes;
    o.scheme = scheme;
    o.energy_coordinates = true;
    return o;
}

/// Run @p c; true if it reached the end without an error.
bool runs(const Config& c)
{
    try {
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return true;
    } catch (const Error&) {
        return false;
    }
}

} // namespace

TEST_F(BoundPreservingEC, SspCoefficientsAndOrders)
{
    // Implicit midpoint and trapezoidal rule: C = 2; sspirk3: C = 1 + sqrt(3); higher-order Gauss and
    // Lobatto IIIA have a negative coefficient, so C = 0.
    const EnergyConserving mid(options(1, "gauss")), trap(options(2, "lobatto")), ssp(options(1, "gauss", "sspirk3")),
        g2(options(2, "gauss")), l3(options(3, "lobatto"));
    EXPECT_NEAR(mid.ssp_coefficient(), 2, 1e-9);
    EXPECT_NEAR(trap.ssp_coefficient(), 2, 1e-9);
    EXPECT_NEAR(ssp.ssp_coefficient(), 1 + std::sqrt(3.0), 1e-9);
    EXPECT_EQ(g2.ssp_coefficient(), 0);
    EXPECT_EQ(l3.ssp_coefficient(), 0);
    EXPECT_EQ(mid.order(), 2);
    EXPECT_EQ(ssp.order(), 3);
    EXPECT_EQ(g2.order(), 4);
}

TEST_F(BoundPreservingEC, EnergyIsExactForAnySolverTolerance)
{
    // In energy coordinates H = sum E is linear and every stage's energy rates sum to zero, so the
    // energy is exact even when the stage equations are solved loosely.
    for (const char* block : {"{coordinates: energy}", "{coordinates: energy, stages: 2}",
                              "{coordinates: energy, nodes: lobatto, stages: 2}", "{coordinates: energy, scheme: sspirk3}",
                              "{coordinates: energy, solver: picard}"}) {
        Config c = Config::load_string(kTube);
        c.set("timestepping", std::string("{method: energy-conserving, energy-conserving: ") + block +
                                  ", cfl: 0.3, num_steps: 20}");
        c.set("timestepping.energy-conserving.rtol", "1.0e-4");
        c.set("timestepping.energy-conserving.atol", "1.0e-6");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const Real H0 = sys.energy(sim.state()), S0 = sys.entropy(sim.state());
        sim.run();
        EXPECT_LT(std::abs(sys.energy(sim.state()) - H0), 1e-13 * H0) << block;
        EXPECT_GT(sys.entropy(sim.state()), S0) << block;
    }
}

TEST_F(BoundPreservingEC, EnergyCoordinatesKeepTheOrder)
{
    const char* cfg = R"(
mesh: {dim: 1, cells: [32], lengths: [1.0], periodic: true}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  hamiltonian: {type: compressible-euler}
initial-conditions:
  name: acoustic-wave
  params: {amplitude: 0.1}
timestepping: {method: rk4, dt: 0.004, num_steps: 25}
)";
    auto solve = [&](const std::string& ts) {
        Config c = Config::load_string(cfg);
        c.set("timestepping", ts);
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return sim.state().copy();
    };
    const State ref = solve("{method: rk4, rk4: {coordinates: energy}, dt: 0.00025, num_steps: 400}");
    struct Case {
        const char* block;
        Real ratio; // error ratio for dt / 2 (2^p, with margin)
    };
    for (const Case& k : {Case{"{coordinates: energy}", 3.6}, Case{"{coordinates: energy, scheme: sspirk3}", 7.0},
                          Case{"{coordinates: energy, stages: 2}", 13.0}}) {
        std::vector<Real> err;
        for (int refine : {1, 2}) {
            State x = solve(std::string("{method: energy-conserving, energy-conserving: ") + k.block +
                            ", dt: " + std::to_string(0.01 / refine) + ", num_steps: " + std::to_string(10 * refine) + "}");
            VecAXPY(x.global_vec(), -1, ref.global_vec());
            err.push_back(x.norm2());
        }
        EXPECT_GT(err[0] / err[1], k.ratio) << k.block << ": " << err[0] << " " << err[1];
    }
}

TEST_F(BoundPreservingEC, ImplicitMidpointTakesLargerBoundPreservingSteps)
{
    // Without a floor, forward Euler and SSPRK3 in energy coordinates reach negative internal energy
    // on Toro 3 at CFL 0.15; the implicit midpoint rule (SSP coefficient 2) runs there, keeps the
    // density positive and the global minimum entropy principle, and conserves energy exactly.
    Config c = Config::load_string(kBlast);
    int size = 1;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    if (size == 1) { // explicit methods detect the negative internal energy on the owning rank only
        c.set("timestepping", "{method: euler, euler: {coordinates: energy}, cfl: 0.15, final_time: 0.012}");
        EXPECT_FALSE(runs(c));
        c.set("timestepping", "{method: ssprk3, ssprk3: {coordinates: energy}, cfl: 0.15, final_time: 0.012}");
        EXPECT_FALSE(runs(c));
    }
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {coordinates: energy, solver: picard, "
                          "rtol: 1.0e-10, atol: 1.0e-9, max_iterations: 300}, cfl: 0.15, final_time: 0.012}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    std::vector<Real> b0;
    dynamic_cast<const EnergyCoordinates&>(sys.hamiltonian()).specific_entropy_bound(sim.state(), false, b0);
    const Real H0 = sys.energy(sim.state());
    sim.run();
    EXPECT_NEAR(sys.energy(sim.state()), H0, 1e-13 * H0);
    for (const auto& row : sim.history()) ASSERT_GT(row.get("min_rho"), 0);
    const auto r = owned(sim.state()[vars.index("rho")]), s = owned(sim.state()[vars.index("s")]);
    for (std::size_t i = 0; i < r.size(); ++i) {
        ASSERT_GT(r[i], 0);
        EXPECT_GE(s[i] / r[i], b0.front() - 1e-12);
    }
}

TEST_F(BoundPreservingEC, SspSolverRunsTheBlastWithoutAFloor)
{
    // The SSP fixed-point solver keeps every iterate a convex combination of the old state and forward
    // Euler steps of size dt / C, each energy-exact. On Toro 3 at CFL 0.3 (twice the step at which
    // explicit methods in energy coordinates fail) the implicit midpoint rule and sspirk3 run without a
    // floor, with positive density, the global minimum entropy principle and exact energy.
    // (The trapezoidal rule's first stage is an explicit forward Euler step of dt / 2, so it fails here.)
    for (const char* block : {"{coordinates: energy, solver: ssp}", "{coordinates: energy, solver: ssp, scheme: sspirk3}"}) {
        Config c = Config::load_string(kBlast);
        c.set("timestepping", std::string("{method: energy-conserving, energy-conserving: ") + block +
                                  ", cfl: 0.3, final_time: 0.012}");
        c.set("timestepping.energy-conserving.rtol", "1.0e-10");
        c.set("timestepping.energy-conserving.atol", "1.0e-9");
        c.set("timestepping.energy-conserving.max_iterations", "500");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        const auto& vars = sys.variables();
        std::vector<Real> b0;
        dynamic_cast<const EnergyCoordinates&>(sys.hamiltonian()).specific_entropy_bound(sim.state(), false, b0);
        const Real H0 = sys.energy(sim.state());
        sim.run();
        EXPECT_NEAR(sys.energy(sim.state()), H0, 1e-13 * H0) << block;
        for (const auto& row : sim.history()) ASSERT_GT(row.get("min_rho"), 0) << block;
        const auto r = owned(sim.state()[vars.index("rho")]), s = owned(sim.state()[vars.index("s")]);
        for (std::size_t i = 0; i < r.size(); ++i) {
            ASSERT_GT(r[i], 0) << block;
            // Up to the round-off of recovering s from E - |m|^2 / (2 rho) in the cold gas.
            EXPECT_GE(s[i] / r[i], b0.front() - 1e-9) << block;
        }
    }
}

TEST_F(BoundPreservingEC, EntropyFloorAccountsForItsEnergy)
{
    // At CFL 0.3 the step is beyond what the scheme keeps admissible in energy coordinates; with the
    // local floor the run completes and the energy changes by exactly what the floor added.
    Config c = Config::load_string(kBlast);
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {coordinates: energy, entropy_floor: local, "
                          "rtol: 1.0e-10, atol: 1.0e-9}, cfl: 0.3, final_time: 0.012}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    std::vector<Real> b0;
    dynamic_cast<const EnergyCoordinates&>(sys.hamiltonian()).specific_entropy_bound(sim.state(), false, b0);
    const Real H0 = sys.energy(sim.state());
    sim.run();
    const Real added = sim.history().back().get("entropy_floor_energy");
    EXPECT_NEAR(sys.energy(sim.state()), H0 + added, 1e-12 * H0);
    EXPECT_GE(added, 0);
    EXPECT_LT(added, 1e-2 * H0);
    const auto r = owned(sim.state()[vars.index("rho")]), s = owned(sim.state()[vars.index("s")]);
    for (std::size_t i = 0; i < r.size(); ++i) {
        ASSERT_GT(r[i], 0);
        EXPECT_GE(s[i] / r[i], b0.front() - 1e-12);
    }
}

TEST_F(BoundPreservingEC, ConfigurationErrors)
{
    auto fails = [](const std::string& value) {
        Config c = Config::load_string(kTube);
        c.set("timestepping", "{method: energy-conserving, energy-conserving: " + value + ", num_steps: 1}");
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << value;
    };
    fails("{coordinates: bogus}");
    fails("{scheme: bogus, coordinates: energy}");
    fails("{scheme: sspirk3}");
    fails("{scheme: sspirk3, coordinates: energy, stages: 2}");
    fails("{entropy_floor: local}");
    fails("{coordinates: energy, entropy_floor: bogus}");
    fails("{solver: ssp}");
    fails("{coordinates: energy, solver: ssp, stages: 2}");
    fails("{coordinates: energy, solver: ssp, nodes: lobatto, stages: 3}");
    // Energy coordinates need a fluid Hamiltonian with energy coordinates (thermal shallow water has none).
    Config t = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/double-vortex-ec.yaml");
    t.set("timestepping", "{method: energy-conserving, energy-conserving: {coordinates: energy}, num_steps: 1}");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, t), ConfigError);
}
