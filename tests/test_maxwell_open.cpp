// Maxwell's equations with open faces: the first-order absorbing condition, the waves that enter, and what a step of
// leapfrog-ohmic and of energy-conserving does with the energy that leaves. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>
#include <string>
#include <vector>

#include <declib/declib.hpp>
#include <petscvec.h>

#include "gemina/brackets/born_infeld.hpp"
#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* const kBothOpen = "{x-low: {type: inflow, moving: true}, x-high: transmissive}";
const char* const kWave = "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1], reflected_at: x-high}}";
const char* const kSine = "{shape: sine, background: 1.5, amplitude: 0.5, wavenumbers: [0, 1, 0]}";

/// A box of n x n x 4 cells that is open along x and periodic along y and z, unless @p periodic says otherwise.
Config open_box(int n, const std::string& star, const std::string& boundaries, const std::string& wave, const std::string& time,
                const std::string& medium = "", const std::string& periodic = "[false, true, true]", const std::string& geometry = "")
{
    const std::string N = std::to_string(n), nz = periodic == "false" || !geometry.empty() ? N : "8", lz = nz == N ? "1.0" : std::to_string(8.0 / n);
    return Config::load_string("mesh: {dim: 3, cells: [" + N + ", " + N + ", " + nz + "], lengths: [1.0, 1.0, " + lz +
                               "], stencil_width: 4, grid_mapping: straight-on-primal, periodic: " + periodic + ", boundaries: " + boundaries + geometry + "}\n" +
                               "model:\n  poisson_brackets: [{type: born-infeld}]\n  hamiltonian: {type: maxwell, hodge_star: " + star + medium + "}\n" +
                               "initial-conditions: " + wave + "\ntimestepping: {" + time + "}\n");
}

const MetriplecticSystem& metriplectic(const Simulation& sim) { return dynamic_cast<const MetriplecticSystem&>(sim.system()); }

const AbsorbingBoundary& faces(const Simulation& sim)
{
    return *dynamic_cast<const BornInfeldBracket&>(*metriplectic(sim).poisson_brackets().front()).open_faces();
}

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

Real dot(const declib::Form& a, const declib::Form& b)
{
    Scalar d = 0;
    VecDot(a.global_vec(), b.global_vec(), &d);
    return PetscRealPart(d);
}

/// The power E^T K E that leaves with the field of @p x, without incoming waves.
Real outflow(const Simulation& sim, const State& x)
{
    const auto& sys = metriplectic(sim);
    Gradient g = sys.variables().make_gradient();
    sys.energy_gradient(x, g);
    const auto& E = g[sys.variables().index("D")];
    return dot(E, (*faces(sim).admittance())(E));
}

const std::vector<std::string> kStars{"{scheme: diagonal}", "{scheme: metric-averaged}", "{scheme: galerkin}", "{scheme: galerkin, order: 4}",
                                      "{scheme: collocation, order: 4}"};
const char* const kShort = "method: rk4, cfl: 0.3, num_steps: 2";

class MaxwellOpen : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(MaxwellOpen, TheEnergyThatLeavesIsAPositiveQuadraticForm)
{
    // dH/dt = -E^T K E for any state, K symmetric, with conducting and open faces that meet, varying media and curved walls.
    const std::string open = "{x-high: transmissive, y-low: transmissive}", wavy = ", geometry: {type: wavy, shape: transverse, amplitude: 0.03}";
    const std::string rest = "{name: electrostatic, params: {amplitude: 0.0}}";
    for (const auto& star : kStars)
        for (const bool mapped : {false, true}) {
            if (mapped && star == "{scheme: diagonal}") continue;
            const Simulation sim(PETSC_COMM_WORLD, open_box(10, star, open, rest, kShort, std::string(", epsilon: ") + kSine + ", mu: 2.0", "false", mapped ? wavy : ""));
            const auto& sys = metriplectic(sim);
            State x = sys.variables().make_state(), xdot = sys.variables().make_state();
            randomize(x, 7);
            sys.rhs(0, x, xdot);
            Gradient g = sys.variables().make_gradient(), b = sys.variables().make_gradient();
            sys.energy_gradient(x, g);
            const Real power = outflow(sim, x);
            EXPECT_GT(power, 0);
            EXPECT_NEAR(sys.pair(xdot, g) / power, -1, 1e-9) << star << mapped;
            StatsRow row;
            sys.statistics(0, x, row);
            EXPECT_NEAR(row.get("boundary_energy_rate") / power, -1, 1e-9) << star << mapped;
            randomize(b, 8);
            const auto& K = *faces(sim).admittance();
            const auto &u = g[sys.variables().index("D")], &v = b[sys.variables().index("D")];
            EXPECT_NEAR(dot(u, K(v)) / dot(K(u), v), 1, 1e-9) << star << mapped;
        }
}

TEST_F(MaxwellOpen, AUniformFieldStaysWhereItEntersAndLeaves)
{
    // The boundary integrals of the star see a uniform E and H exactly, of any direction, through every face.
    const std::string wave = "{name: plane-wave, params: {wavenumbers: [1.0e-9, 2.0e-9, -1.5e-9], polarization: [1, -1, 1], epsilon: 2.0, mu: 0.5}}";
    for (const auto& star : kStars) {
        Simulation sim(PETSC_COMM_WORLD, open_box(10, star, "{default: {type: inflow, moving: true}}", wave, kShort, ", epsilon: 2.0, mu: 0.5", "false"));
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, sim.state(), xdot);
        EXPECT_LT(xdot.norm_max(), 1e-7 * sim.state().norm_max()) << star; // the wave is uniform to 1e-8
    }
}

TEST_F(MaxwellOpen, WavesEnterAndLeaveAtTheOrderOfTheStar)
{
    // A wave at 45 degrees, with what the condition reflects of it: an exact solution.
    for (const auto& star : kStars) {
        Real error[2];
        for (int r = 0; r < 2; ++r) {
            Simulation sim(PETSC_COMM_WORLD, open_box(10 << r, star, kBothOpen, kWave, "method: rk4, cfl: 0.5, final_time: 0.25"));
            sim.run();
            error[r] = sim.history().back().get("error_fields");
        }
        const Real order = std::log2(error[0] / error[1]), expected = star.find("order: 4") == std::string::npos ? 2 : 3.5;
        EXPECT_GT(order, expected - 0.35) << star << " " << error[0] << " " << error[1];
    }
}

TEST_F(MaxwellOpen, ACoaxialCableLetsItsWaveThrough)
{
    Real error[2];
    for (int r = 0; r < 2; ++r) {
        const int n = 8 << r;
        Simulation sim(PETSC_COMM_WORLD, open_box(n, "{scheme: diagonal}", "{z-low: {type: inflow, moving: true}, z-high: transmissive}",
                                                  "{name: annulus-mode, params: {polarization: tem, mode: 1}}", "method: leapfrog-ohmic, cfl: 0.5, final_time: 0.5", "",
                                                  "[false, true, false]", ", geometry: {type: annulus, radii: [1.0, 2.0], angles: [0.0, 360.0]}"));
        sim.run();
        error[r] = sim.history().back().get("error_fields");
    }
    EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.3) << error[0] << " " << error[1];
}

TEST_F(MaxwellOpen, AMatchedPulseLeavesAMediumThatVaries)
{
    // Out through the far face, with a layer of eps = mu in the way: the field left behind is the error of the scheme.
    const std::string index = "{shape: gaussian, background: 1.0, amplitude: 0.5, center: [0.8, 0.5, 0.125], widths: [0.3, 0.0, 0.0]}";
    const Config c = open_box(32, "{scheme: collocation, order: 4}", "{x-low: transmissive, x-high: transmissive}",
                              "{name: matched-pulse, params: {index: " + index + ", center: 0.4, width: 0.12}}", "method: leapfrog-ohmic, cfl: 0.5, final_time: 1.4",
                              ", epsilon: " + index + ", mu: " + index);
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& h = sim.history();
    EXPECT_LT(h.back().get("energy"), 1e-4 * h.front().get("energy"));
}

TEST_F(MaxwellOpen, LeapfrogLosesExactlyWhatLeaves)
{
    // shadow_energy falls by dt E^T K E of the mean E in every step, also in steps far over sigma dt / eps = 1 in a conductor.
    const std::string rest = "{name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1]}}";
    for (const std::string star : {"{scheme: diagonal}", "{scheme: collocation, order: 4, tolerance: 1e-14}", "{scheme: galerkin, tolerance: 1e-14}"})
        for (const bool conductor : {false, true}) {
            Config c = open_box(10, star, "{x-low: transmissive, x-high: transmissive}", rest, "method: leapfrog-ohmic, dt: 0.02, num_steps: 1",
                                std::string(", epsilon: ") + kSine);
            if (conductor) {
                c.set("model.hamiltonian.internal_energy", "{}");
                c.set("model.metric_brackets", "[{type: dissipative-em, conductivity: 300.0}]");
                c.set("model.entropy", "{type: total-entropy}");
            }
            Simulation sim(PETSC_COMM_WORLD, c);
            State middle = sim.state().copy();
            sim.run();
            const std::size_t iD = metriplectic(sim).variables().index("D");
            middle[iD].scale(0.5).axpy(0.5, sim.state()[iD]);
            const auto& h = sim.history();
            const Real loss = h.front().get("shadow_energy") - h.back().get("shadow_energy"), out = 0.02 * outflow(sim, middle);
            EXPECT_GT(out, 1e-6);
            EXPECT_NEAR(loss / out, 1, 1e-7) << star << conductor;
        }
}

TEST_F(MaxwellOpen, TheMethodsAgreeWithAConductorAtTheOpenFaces)
{
    for (const std::string star : {"{scheme: diagonal}", "{scheme: collocation, order: 4}"}) {
        const auto run = [&](const std::string& time) {
            Config c = open_box(10, star, kBothOpen, kWave, time, ", internal_energy: {heat_capacity: 1.0e+6}");
            c.set("model.metric_brackets", std::string("[{type: dissipative-em, conductivity: ") + kSine + "}]");
            c.set("model.entropy", "{type: total-entropy}");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            return sim.state()[metriplectic(sim).variables().index("D")].copy();
        };
        const auto distance = [](const declib::Form& a, const declib::Form& b) {
            declib::Form d = a.copy();
            VecAXPY(d.global_vec(), -1, b.global_vec()); // the forms of two runs
            return d.norm2() / b.norm2();
        };
        const declib::Form ref = run("method: rk4, dt: 0.0025, num_steps: 80");
        Real error[2];
        for (int r = 0; r < 2; ++r)
            error[r] = distance(run("method: leapfrog-ohmic, dt: " + std::to_string(0.02 / (1 << r)) + ", num_steps: " + std::to_string(10 << r)), ref);
        EXPECT_NEAR(std::log2(error[0] / error[1]), 2, 0.3) << star << " " << error[0] << " " << error[1];
    }
}

TEST_F(MaxwellOpen, TheImplicitMidpointRuleBalancesTheEnergy)
{
    // The change of the energy over a step is dt times the power through the faces at the middle, in and out.
    Simulation sim(PETSC_COMM_WORLD, open_box(10, "{scheme: diagonal}", kBothOpen, kWave, "method: energy-conserving, energy-conserving: {stages: 1, rtol: 1.0e-13}, dt: 0.05, num_steps: 1"));
    const auto& sys = metriplectic(sim);
    State middle = sim.state().copy();
    const Real before = sys.energy(middle);
    sim.run();
    middle.scale(0.5);
    middle.axpy(0.5, sim.state());
    State xdot = sys.variables().make_state();
    sys.rhs(0.025, middle, xdot);
    Gradient g = sys.variables().make_gradient();
    sys.energy_gradient(middle, g);
    EXPECT_NEAR(sys.energy(sim.state()) - before, 0.05 * sys.pair(xdot, g), 1e-10 * before);
}

TEST_F(MaxwellOpen, WhatIsRefused)
{
    const auto refuses = [](const Config& c, const std::string& what) {
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            ADD_FAILURE() << "accepted: " << what;
        } catch (const std::exception& e) {
            EXPECT_NE(std::string(e.what()).find(what), std::string::npos) << e.what();
        }
    };
    const std::string d = "{scheme: diagonal}", step = "method: leapfrog-ohmic, dt: 0.01, num_steps: 1";
    refuses(open_box(10, d, kBothOpen, kWave, "method: yee, dt: 0.01, num_steps: 1"), "use leapfrog-ohmic");
    refuses(open_box(10, "{scheme: metric-averaged}", kBothOpen, kWave, step), "sparse_side: primal");
    refuses(open_box(10, "{scheme: collocation, order: 4}", kBothOpen, kWave, "method: leapfrog-ohmic, leapfrog-ohmic: {conduction: exact}, dt: 0.01, num_steps: 1"), "conduction: midpoint");
    refuses(open_box(10, d, "{x-high: {type: transmissive, y: [0.0, 0.5]}}", kWave, step), "all of a face");
    refuses(open_box(10, d, kBothOpen, "{name: plane-wave, params: {wavenumbers: [1, 1, 0], reflected_at: x-low}}", step), "does not leave");
    refuses(open_box(10, d, kBothOpen, "{name: plane-wave, params: {wavenumbers: [0.5, 0.5, 0]}}", step), "integer");
    refuses(open_box(10, d, "{x-high: transmissive}", "{name: cavity-mode}", step, "", "false"), "conducting walls");
}
