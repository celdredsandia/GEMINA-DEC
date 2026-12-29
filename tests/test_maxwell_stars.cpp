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

/// The errors of E and B at t = 0.2 in the common norm.
std::pair<Real, Real> errors(const std::string& star, int n, const std::string& grid, bool walls, const std::string& extra = "")
{
    Simulation sim(PETSC_COMM_WORLD, Config::load_string(config(star, n, grid, walls,
                                                               "method: composition, composition: {table: blanes-moan-prk4}, cfl: 0.5, final_time: 0.2", extra)));
    sim.run();
    const StatsRow& r = sim.history().back();
    PetscPrintf(PETSC_COMM_WORLD, "  %-60s %-9s %-8s n=%d E %.3e B %.3e\n", star.c_str(), grid.c_str(), walls ? "walls" : "periodic", n,
                r.get("error_fields_E"), r.get("error_fields_B"));
    return {r.get("error_fields_E"), r.get("error_fields_B")};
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
    // The order of B with the metric-averaged star is 1.68 here, and 1.90 and 1.94 from 20 to 30 to 40 cells.
    for (const Order& o : {Order{"{scheme: galerkin}", "wavy", true, 10, 1.8}, Order{"{scheme: metric-averaged}", "wavy", true, 10, 1.6},
                           Order{"{scheme: collocation}", "wavy", true, 10, 2.7}, Order{"{scheme: collocation}", "uniform", false, 8, 3.7},
                           Order{"{scheme: high-order, variant: full}", "uniform", false, 8, 3.7},
                           Order{"{scheme: galerkin, order: 4}", "uniform", false, 8, 3.7}}) {
        const auto [e1, b1] = errors(o.star, o.n, o.grid, o.walls);
        const auto [e2, b2] = errors(o.star, 2 * o.n, o.grid, o.walls);
        EXPECT_GT(std::log2(e1 / e2), o.order) << o.star << " " << o.grid << ": E";
        EXPECT_GT(std::log2(b1 / b2), o.order) << o.star << " " << o.grid << ": B";
    }
}

TEST_F(MaxwellStars, AJumpOfTheMaterialOnAGridPlaneIsAveraged)
{
    // A cavity half filled with a dielectric. Without the mean of eps on the edges in the interface the metric-averaged and
    // the collocation star are first order, with an error of 5 % on 32 cells.
    const auto error = [](const std::string& star, int n) {
        const std::string eps = "{shape: step, low: [0, 0, 0], high: [0.5, 1, 1], inside: 4.0, outside: 1.0}";
        Simulation sim(PETSC_COMM_WORLD, Config::load_string("mesh: {dim: 3, cells: [" + std::to_string(n) + ", " + std::to_string(n) + ", 10], lengths: [1, 1, 1], "
                                                             "periodic: false, stencil_width: 4, grid_mapping: straight-on-primal}\n"
                                                             "model: {poisson_brackets: [{type: born-infeld}], hamiltonian: {type: maxwell, epsilon: " + eps + ", hodge_star: " + star + "}}\n"
                                                             "initial-conditions: {name: layered-cavity, params: {epsilon: " + eps + ", root: 1, mode_y: 1}}\n"
                                                             "timestepping: {method: composition, composition: {table: blanes-moan-prk4}, cfl: 0.5, final_time: 0.5}\n"));
        sim.run();
        return sim.history().back().get("error_fields");
    };
    for (const std::string star : {"{scheme: metric-averaged}", "{scheme: collocation}", "{scheme: galerkin}"}) {
        const Real coarse = error(star, 10), fine = error(star, 20);
        PetscPrintf(PETSC_COMM_WORLD, "  %-30s %.3e %.3e\n", star.c_str(), coarse, fine);
        EXPECT_GT(std::log2(coarse / fine), 1.4) << star;
        EXPECT_LT(fine, 0.01) << star;
    }
}

TEST_F(MaxwellStars, AUniformBThroughLayersOfMuHasTheExactEnergy)
{
    // B normal to the layers is continuous, so H is the integral of B^2 / (2 mu): the harmonic mean of mu on the faces in the interfaces.
    const std::string mu = "{shape: step, low: [0.25, 0, 0], high: [0.75, 1, 1], inside: 4.0, outside: 1.0}";
    for (const std::string star : {"{scheme: metric-averaged}", "{scheme: collocation}", "{scheme: galerkin}"}) {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(config(star, 8, "uniform", false, kShort, ", mu: " + mu)));
        const auto& sys = dynamic_cast<const MetriplecticSystem&>(sim.system());
        const auto& vars = sys.variables();
        State x = vars.make_state();
        x[vars.index("B")].axpy(1, vars.space("B")->from_vector_field([](std::span<const Real>, std::span<Real> v) { v[0] = 1, v[1] = 0, v[2] = 0; },
                                                                      declib::FieldKind::NMinusOneForm));
        EXPECT_NEAR(sys.energy(x), 0.5 * (0.5 + 0.5 / 4), 1e-6) << star;
    }
}

TEST_F(MaxwellStars, TheErrorOfTheFieldsIsMeasuredAlikeForEveryStar)
{
    // At the start the error of E is that of the initial D: zero for the stars that start from the edge integrals. The
    // diagonal star starts from fluxes. All of them have the same B, hence the same error of B after no step.
    for (const char* star : {"", "{scheme: galerkin}", "{scheme: metric-averaged}", "{scheme: collocation}"}) {
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(config(star, 10, "uniform", true, "method: stormer-verlet, cfl: 0.3, num_steps: 1")));
        StatsRow r;
        sim.run();
        r = sim.history().front();
        if (*star) EXPECT_LT(r.get("error_fields"), 1e-10) << star;
        else EXPECT_GT(r.get("error_fields_E"), 1e-3);
        EXPECT_LT(r.get("error_fields_B"), 1e-12) << star;
        // A field scaled by 1 + d has the relative error d, whatever the star.
        State& x = sim.state();
        const StatsRow& last = sim.history().back();
        EXPECT_NEAR(std::pow(last.get("error_fields"), 2),
                    std::pow(last.get("error_fields_E"), 2) + std::pow(last.get("error_fields_B"), 2), 1e-14);
        sim.system().exact_state(sim.initial_condition(), 0, x);
        if (*star) {
            x.scale(1.01);
            StatsRow scaled;
            sim.system().field_errors(sim.initial_condition(), 0, x, scaled);
            EXPECT_NEAR(scaled.get("error_fields"), 0.01, 1e-10) << star;
        }
    }
}

TEST_F(MaxwellStars, ModesOfAnAnnulusConvergeAndBoxModesHaveNoErrorsThere)
{
    const auto run = [](const std::string& star, int n, const std::string& angles, const std::string& periodic, const std::string& ic) {
        const std::string N = std::to_string(n);
        Simulation sim(PETSC_COMM_WORLD, Config::load_string(
            "mesh: {dim: 3, cells: [" + N + ", " + std::to_string(angles == "[0, 360]" ? 4 * n : n) + ", 4], periodic: " + periodic +
            ", grid_mapping: straight-on-primal, geometry: {type: annulus, radii: [1.0, 2.0], angles: " + angles + "}}\n"
            "model:\n  poisson_brackets: [{type: born-infeld}]\n  hamiltonian: {type: maxwell" + (star.empty() ? "" : ", hodge_star: " + star) + "}\n"
            "initial-conditions: " + ic + "\ntimestepping: {method: composition, composition: {table: blanes-moan-prk4}, cfl: 0.5, final_time: 0.4}\n"));
        sim.run();
        return sim.history().back();
    };
    const std::string tm = "{name: annulus-mode, params: {mode: 1}}", te = "{name: annulus-mode, params: {polarization: te, mode: 1}}",
                      te0 = "{name: annulus-mode, params: {polarization: te, mode: 0}}", tem = "{name: annulus-mode, params: {polarization: tem, mode: 0}}";
    const std::string sector = "[0, 90]", ring = "[0, 360]", walls = "[false, false, false]", tube = "[false, false, true]",
                      round = "[false, true, true]";
    struct Mode {
        std::string star, angles, periodic, ic;
    };
    for (const Mode& m : {Mode{"", sector, walls, tm}, Mode{"", sector, tube, te}, Mode{"", ring, round, te}, Mode{"", ring, round, te0}, Mode{"", ring, round, tem},
                          Mode{"{scheme: galerkin}", sector, walls, tm}, Mode{"{scheme: metric-averaged}", sector, tube, te}}) {
        const StatsRow a = run(m.star, 8, m.angles, m.periodic, m.ic), b = run(m.star, 16, m.angles, m.periodic, m.ic);
        PetscPrintf(PETSC_COMM_WORLD, "  %-28s %-9s %-60s fields %.3e %.3e E max %.3e %.3e\n", m.star.c_str(), m.angles.c_str(), m.ic.c_str(),
                    a.get("error_fields"), b.get("error_fields"), a.get("error_linf_E"), b.get("error_linf_E"));
        EXPECT_GT(std::log2(a.get("error_fields") / b.get("error_fields")), 1.8) << m.star << " " << m.ic;
        EXPECT_LT(b.get("error_fields"), 0.02);
    }
    const StatsRow none = run("", 8, sector, walls, "{name: cavity-mode}");
    EXPECT_FALSE(none.contains("error_D"));
    EXPECT_FALSE(none.contains("error_fields"));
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
        return r.get("error_fields");
    };
    for (const char* star : {"{scheme: galerkin}", "{scheme: metric-averaged}"}) {
        const Real coarse = run(star, 8), fine = run(star, 16);
        EXPECT_GT(std::log2(coarse / fine), 1.7) << star << ": " << coarse << ", " << fine;
    }
}

TEST_F(MaxwellStars, AnnulusModeChecksItsKeysAndItsMesh)
{
    const auto start = [](const std::string& geometry, const std::string& periodic, const std::string& params) {
        Simulation(PETSC_COMM_WORLD, Config::load_string(
            "mesh: {dim: 3, cells: [8, 8, 4], grid_mapping: straight-on-primal, periodic: " + periodic + geometry + "}\n"
            "model:\n  poisson_brackets: [{type: born-infeld}]\n  hamiltonian: {type: maxwell}\n"
            "initial-conditions: {name: annulus-mode, params: {" + params + "}}\n"
            "timestepping: {method: stormer-verlet, cfl: 0.3, num_steps: 1}\n"));
    };
    const std::string sector = ", geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 90]}", walls = "false", tube = "[false, false, true]";
    EXPECT_NO_THROW(start(sector, walls, "mode: 2, root: 3"));
    EXPECT_NO_THROW(start(sector, tube, "polarization: te, mode: 0"));
    EXPECT_THROW(start("", walls, ""), ConfigError);
    EXPECT_THROW(start(sector, walls, "polarization: te"), ConfigError);
    EXPECT_THROW(start(sector, walls, "polarization: tz"), ConfigError);
    EXPECT_THROW(start(sector, tube, "polarization: tem"), ConfigError);
    EXPECT_THROW(start(sector, walls, "mode: 0"), ConfigError);
    EXPECT_THROW(start(sector, walls, "root: 0"), ConfigError);
    EXPECT_THROW(start(sector, walls, "epsilon: -1"), ConfigError);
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
