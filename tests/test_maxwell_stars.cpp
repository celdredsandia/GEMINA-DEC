// The `hodge_star` block of the `maxwell` energy: what holds exactly for every star (energy, gradient, dB, the initial
// field), the order against exact modes, sources and media, the meaning of `cfl`, and what is refused.
#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

#include <declib/declib.hpp>
#include <petscvec.h>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

/// A run of the unit box with @p n cells per axis: the (1, 1, 1) cavity mode with walls, else a plane wave.
std::string config(const std::string& star, int n, const std::string& grid, bool walls, const std::string& time,
                   const std::string& hamiltonian = "")
{
    const std::string N = std::to_string(n);
    std::string geometry;
    if (grid == "wavy") geometry = ", geometry: {type: wavy, amplitude: 0.04}";
    if (grid == "stretched") geometry = ", geometry: {type: stretched, amplitude: 0.1}";
    return "mesh: {dim: 3, cells: [" + N + ", " + N + ", " + N + "], stencil_width: 4, grid_mapping: straight-on-primal, periodic: " +
           (walls ? "false" : "true") + geometry + "}\n" +
           "model:\n  poisson_brackets: [{type: born-infeld}]\n  hamiltonian: {type: maxwell" + hamiltonian +
           (star.empty() ? "" : ", hodge_star: " + star) + "}\n" + "initial-conditions: " +
           (walls ? "{name: cavity-mode, params: {modes: [1, 1, 1], polarization: [1, -2, 1]}}\n"
                  : "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1]}}\n") +
           "timestepping: {" + time + "}\n";
}

const char* const kShort = "method: stormer-verlet, cfl: 0.3, num_steps: 5";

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

struct Case {
    std::string label, star, grid;
    bool walls;
    std::string medium = "";
};

std::ostream& operator<<(std::ostream& os, const Case& c) { return os << c.label; }

class MaxwellStar : public ::testing::TestWithParam<Case> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

class MaxwellStars : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const std::string kMedium = ", epsilon: {shape: gaussian, center: [0.5, 0.5, 0.5], width: 0.2, amplitude: 1.0, background: 1.0}"
                            ", mu: {shape: sine, wavenumbers: [1, 0, 1], amplitude: 0.3, background: 1.5}";

/// The errors of D and B at time @p T.
std::pair<Real, Real> errors(const std::string& star, int n, const std::string& grid, bool walls, const std::string& extra = "")
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(config(star, n, grid, walls,
                                                               "method: composition, composition: {table: blanes-moan-prk4}, cfl: 0.5, final_time: 0.2", extra)));
    sim.run();
    const StatsRow& r = sim.history().back();
    PetscPrintf(PETSC_COMM_WORLD, "  %-60s %-9s %-8s n=%d D %.3e B %.3e\n", star.c_str(), grid.c_str(), walls ? "walls" : "periodic", n,
                r.get("error_D"), r.get("error_B"));
    return {r.get("error_D"), r.get("error_B")};
}

} // namespace

TEST_P(MaxwellStar, KeepsTheExactProperties)
{
    const Case& c = GetParam();
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(config(c.star, 10, c.grid, c.walls, kShort, c.medium)));
    const auto& sys = dynamic_cast<const MetriplecticSystem&>(sim.system());
    const auto& vars = sys.variables();
    State x = vars.make_state(), v = vars.make_state(), xdot = vars.make_state();
    randomize(x, 3);
    randomize(v, 4);
    const std::vector<std::size_t> all{vars.index("D"), vars.index("B")};
    sys.hamiltonian().constrain(x, all);
    sys.hamiltonian().constrain(v, all);
    Gradient g = vars.make_gradient();
    sys.energy_gradient(x, g);
    EXPECT_GT(sys.energy(x), 0);
    // dH/dt = 0, and the gradient is that of the quadratic energy.
    sys.rhs(0, x, xdot);
    EXPECT_LT(std::abs(sys.pair(xdot, g)), 1e-10 * xdot.norm2() * g.norm2());
    State xv = x.copy();
    xv.axpy(1, v);
    const Real lhs = sys.energy(xv), rhs = sys.energy(x) + sys.pair(v, g) + sys.energy(v);
    EXPECT_LT(std::abs(lhs - rhs), 1e-10 * std::abs(lhs));
    // E of the initial D is the edge integrals of the exact E.
    const auto& sE = *vars.dual_space("D");
    declib::Form exact = sE.zeros();
    InitialCondition::VectorFunction f;
    ASSERT_TRUE(sim.initial_condition().vector_field("E", 0, f));
    exact.axpy(1, sE.from_vector_field(f, declib::FieldKind::OneForm));
    sys.energy_gradient(sim.state(), g);
    const Real size = exact.norm2();
    exact.axpy(-1, g[vars.index("D")]);
    EXPECT_LT(exact.norm2(), 1e-9 * size);
    // dB and the interior charge do not change. (dB itself starts at the quadrature error of the fluxes on curved faces.)
    StatsRow a;
    sim.system().statistics(0, sim.state(), a);
    sim.run();
    const StatsRow& b = sim.history().back();
    EXPECT_NEAR(b.get("max_divB"), a.get("max_divB"), 1e-12);
    EXPECT_LT(b.get("charge_drift"), 1e-11);
}

INSTANTIATE_TEST_SUITE_P(
    Every, MaxwellStar,
    ::testing::Values(Case{"whitney_box", "{scheme: galerkin}", "uniform", true},
                      Case{"whitney_periodic", "{scheme: galerkin}", "uniform", false},
                      Case{"whitney_wavy", "{scheme: galerkin}", "wavy", true},
                      Case{"mgd4_box", "{scheme: galerkin, order: 4}", "uniform", true},
                      Case{"geometric_wavy", "{scheme: discrete-geometric}", "wavy", true},
                      Case{"averaged_wavy", "{scheme: metric-averaged}", "wavy", true},
                      Case{"averaged_primal_wavy", "{scheme: metric-averaged, sparse_side: primal}", "wavy", true},
                      Case{"averaged_wavy_periodic", "{scheme: metric-averaged}", "wavy", false},
                      Case{"collocation4_box", "{scheme: collocation}", "uniform", true},
                      Case{"collocation4_wavy", "{scheme: collocation}", "wavy", true},
                      Case{"collocation4_wavy_periodic", "{scheme: collocation}", "wavy", false},
                      Case{"sbp4_stretched", "{scheme: high-order, variant: sbp}", "stretched", true},
                      Case{"pam4_box", "{scheme: high-order}", "uniform", true},
                      Case{"full4_periodic", "{scheme: high-order, variant: full}", "uniform", false, ", epsilon: 2.0, mu: 0.5"},
                      Case{"two_stars", "{electric: {scheme: collocation}, magnetic: {scheme: galerkin}}", "wavy", true},
                      Case{"electric_only", "{electric: {scheme: galerkin}}", "uniform", true},
                      Case{"whitney_medium", "{scheme: galerkin}", "wavy", true, kMedium},
                      Case{"averaged_medium", "{scheme: metric-averaged}", "wavy", true, kMedium},
                      Case{"collocation4_medium", "{scheme: collocation}", "wavy", true, kMedium}),
    [](const auto& info) { return info.param.label; });

TEST_F(MaxwellStars, OrdersAgainstExactModes)
{
    struct Order {
        std::string star, grid;
        bool walls;
        int n;
        Real order;
    };
    for (const Order& o : {Order{"{scheme: galerkin}", "wavy", true, 10, 1.8}, Order{"{scheme: metric-averaged}", "wavy", true, 10, 1.7},
                           Order{"{scheme: collocation}", "wavy", true, 10, 2.7}, Order{"{scheme: collocation}", "uniform", false, 8, 3.7},
                           Order{"{scheme: high-order, variant: full}", "uniform", false, 8, 3.7},
                           Order{"{scheme: galerkin, order: 4}", "uniform", false, 8, 3.7}}) {
        const auto [d1, b1] = errors(o.star, o.n, o.grid, o.walls);
        const auto [d2, b2] = errors(o.star, 2 * o.n, o.grid, o.walls);
        EXPECT_GT(std::log2(d1 / d2), o.order) << o.star << " " << o.grid << ": D";
        EXPECT_GT(std::log2(b1 / b2), o.order) << o.star << " " << o.grid << ": B";
    }
}

TEST_F(MaxwellStars, CflIsTheSameFractionOfTheStabilityLimitForEveryStar)
{
    // Störmer-Verlet is stable below cfl = 1 / sqrt(3) = 0.577 on cubes with the diagonal star.
    for (const char* star : {"{scheme: galerkin}", "{scheme: collocation}", "{scheme: metric-averaged}"}) {
        for (const auto& [cfl, stable] : {std::pair<std::string, bool>{"0.57", true}, {"0.61", false}}) {
            Simulation sim(PETSC_COMM_WORLD, Config::load_string(config(star, 10, "wavy", true,
                                                                       "method: stormer-verlet, cfl: " + cfl + ", num_steps: 200")));
            State& x = sim.state();
            randomize(x, 7);
            const auto& sys = dynamic_cast<const MetriplecticSystem&>(sim.system());
            sys.hamiltonian().constrain(x, {sys.variables().index("D"), sys.variables().index("B")});
            const Real before = sys.energy(x);
            sim.run();
            const Real growth = sys.energy(sim.state()) / before;
            if (stable) EXPECT_LT(growth, 100) << star;
            else EXPECT_GT(growth, 1e4) << star;
        }
    }
}

TEST_F(MaxwellStars, ACurrentDrivesTheModeAndItsWorkBalancesTheEnergy)
{
    // The (1, 1, 0) mode from rest, driven by a current of its shape: the exact amplitude is known.
    const auto run = [](const std::string& star, int n) {
        const std::string N = std::to_string(n);
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(
            "mesh: {dim: 3, cells: [" + N + ", " + N + ", " + N + "], stencil_width: 4, periodic: false, grid_mapping: straight-on-primal, geometry: {type: wavy, amplitude: 0.04}}\n"
            "model:\n  poisson_brackets: [{type: born-infeld}]\n  hamiltonian: {type: maxwell, hodge_star: " + star + "}\n"
            "  forcings:\n    - &drive {type: current, amplitude: 1.0, direction: [0, 0, 1], profile: {shape: sine, wavenumbers: [0.5, 0.5, 0]}, time: {shape: sine, frequency: 0.7}}\n"
            "initial-conditions: {name: cavity-mode, params: {modes: [1, 1, 0], polarization: [0, 0, 1], amplitude: 0.0, current: *drive}}\n"
            "timestepping: {method: energy-conserving, energy-conserving: {stages: 1, rtol: 1.0e-12, forcings: midpoint}, cfl: 0.5, final_time: 0.5}\n"));
        sim.run();
        const StatsRow& r = sim.history().back();
        EXPECT_LT(std::abs(r.get("energy_balance")), 1e-10) << star;
        EXPECT_LT(r.get("charge_balance"), 1e-12) << star;
        return r.get("error_D");
    };
    for (const char* star : {"{scheme: galerkin}", "{scheme: metric-averaged}"}) {
        const Real coarse = run(star, 8), fine = run(star, 16);
        EXPECT_GT(std::log2(coarse / fine), 1.7) << star << ": " << coarse << ", " << fine;
    }
}

TEST_F(MaxwellStars, RefusesWhatDoesNotExist)
{
    const auto refused = [](const std::string& star, const std::string& grid, const std::string& extra = "") {
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, Config::load_string(config(star, 10, grid, true, kShort, extra))), ConfigError)
            << star << " " << grid;
    };
    refused("{scheme: high-order}", "wavy");
    refused("{scheme: high-order}", "uniform", kMedium);
    refused("{scheme: diagonal, tolerance: 1.0e-8}", "uniform");
    refused("{scheme: galerkin, sparse_side: both}", "uniform");
    refused("{scheme: galerkin, tolerance: 2}", "uniform");
    refused("{electric: {scheme: galerkin}, scheme: galerkin}", "uniform");
    refused("{magnetic: {scheme: galerkin, tolerance: 1.0e-8}}", "uniform");
}
