// The open boundaries (transmissive, inflow) of the curl-form shallow water bracket on both grid mappings.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <map>
#include <utility>
#include <petscvec.h>

#include "curl_form_case.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

/// A uniform flow with a buoyancy patch, open on all sides.
const char* const kOpen = R"(
mesh:
  dim: 2
  cells: [16, 16]
  lengths: [2.0, 2.0]
  periodic: false
  grid_mapping: twisted-on-primal
  boundaries: {default: transmissive}
model:
  poisson_brackets: [{type: curl-form}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions:
  name: buoyancy-patch
  params: {velocity: [0.3, 0.2], s0: 1.0, H0: 1.0, jump: 0.3, radius: 0.3, width: 0.12}
timestepping: {method: rk4, cfl: 0.5, final_time: 1.0}
)";

/// A jet in thermal geostrophic balance in a channel, in physical units.
// For a flow faster than its waves.
const std::string kFast = "{default: {type: inflow}}";

// Sides in parts: twisted-on-primal only.
const std::string kParts = "{default: inflow, x-low: [{type: inflow, y: [0.0, 0.75]}, {type: transmissive}], x-high: [{type: transmissive, y: [0.5, 1.25]}, {type: inflow}]}";

const char* const kJet = R"(
mesh:
  dim: 2
  cells: [16, 16]
  lengths: [2.0e7, 2.0e7]
  periodic: false
  boundaries: {default: slip-wall, x-low: inflow, x-high: inflow}
model:
  poisson_brackets: [{type: curl-form, coriolis: 1.0313e-4}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: zonal-flow, params: {profile: sine, U0: 20.0, f0: 1.0313e-4, H0: 3059.2, delta: 0.05, diagonal: false}}
timestepping: {method: rk4, cfl: 0.5, final_time: 86400.0}
)";

const std::string kInflow = "{default: inflow}", kMixed = "{default: slip-wall, x-low: inflow, x-high: transmissive}";

Config open_case(const std::string& mapping, const std::string& boundaries)
{
    Config c = Config::load_string(kOpen);
    c.set("mesh.grid_mapping", mapping);
    c.set("mesh.boundaries", boundaries);
    return c;
}

void set_cells(Config& c, int n)
{
    c.set("mesh.cells", "[" + std::to_string(n) + ", " + std::to_string(n) + "]");
}

/// The state with a relative perturbation; the velocity stays zero on closed walls.
State rough_state(const MetriplecticSystem& sys, const State& x0, Real size, unsigned seed)
{
    const auto& vars = sys.variables();
    State x = x0.copy(), r = vars.make_state();
    randomize(r, seed);
    for (std::size_t i = 0; i < vars.size(); ++i) x[i].axpy(size * vmax(x0[i]), r[i]);
    std::vector<std::size_t> all;
    for (std::size_t i = 0; i < vars.size(); ++i) all.push_back(i);
    sys.hamiltonian().constrain(x, all);
    return x;
}

class CurlFormOpen : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(CurlFormOpen, UniformFlowPassesThroughOpenFaces)
{
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {"{default: transmissive}", "{default: inflow}", "{default: inflow, x-high: transmissive}"}) {
            SCOPED_TRACE(mapping + " " + boundaries);
            Config c = open_case(mapping, boundaries);
            c.set("initial-conditions.params.jump", "0.0");
            c.set("model.variables", "{tracers: [{name: q}]}");
            c.set("initial-conditions.params.tracers", "{q: {shape: constant, value: 2.0}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            State xdot = sys.variables().make_state();
            sys.rhs(0, sim.state(), xdot);
            for (std::size_t i = 0; i < xdot.size(); ++i)
                EXPECT_LT(vmax(xdot[i]), 1e-12 * (vmax(sim.state()[i]) + 1)) << sys.variables()[i].name;
        }
}

TEST_F(CurlFormOpen, EnergyAndMassesChangeByTheBoundaryFluxesAlone)
{
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {std::string("{default: transmissive}"), kInflow, kMixed, kFast}) {
            if (boundaries == kFast && mapping != "twisted-on-primal") continue;
            SCOPED_TRACE(mapping + " " + boundaries);
            Config c = open_case(mapping, boundaries == kMixed ? std::string("{default: inflow}") : boundaries);
            c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 0.7}]");
            c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 0.1, width: 0.4}");
            if (boundaries == kFast) c.set("initial-conditions.params.velocity", "[1.5, 0.2]");
            if (boundaries == kMixed) {
                c.set("mesh.boundaries", kMixed);
                c.set("initial-conditions", "{name: density-wave}");
            }
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough_state(sys, sim.state(), 0.05, 3);
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            StatsRow row;
            sys.statistics(0, x, row);
            const Real rate = row.get("boundary_energy_rate"), scale = xdot.norm2() * g.norm2();
            EXPECT_GT(std::abs(rate), 1e-6);
            EXPECT_LT(std::abs(sys.pair(xdot, g) - rate), 1e-12 * scale);
            for (std::size_t i = 0; i < vars.size(); ++i)
                if (vars[i].name == "h" || vars[i].name == "S") {
                    const Real mass = row.get("boundary_mass_rate_" + vars[i].name);
                    EXPECT_GT(std::abs(mass), 1e-6);
                    EXPECT_LT(std::abs(total(xdot[i]) - mass), 1e-12 * l1(xdot[i]));
                }
        }
}

TEST_F(CurlFormOpen, PatchEntersAndLeavesAtSecondOrder)
{
    // The exact solution moves through every face: in through the low sides, out through the high ones.
    for (const auto& mapping : kMappings)
        for (const std::string start : {"[0.0, 0.3]", "[1.7, 1.5]"}) {
            SCOPED_TRACE(mapping + " from " + start);
            std::vector<Real> eh, ev;
            for (int n : {16, 32}) {
                Config c = open_case(mapping, "{default: {type: inflow, moving: true}}");
                set_cells(c, n);
                c.set("initial-conditions.params.center", start);
                c.set("initial-conditions.params.width", "0.25");
                c.set("timestepping.cfl", "0.8");
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                eh.push_back(sim.history().back().get("error_h"));
                ev.push_back(sim.history().back().get("error_v"));
            }
            EXPECT_LT(eh[1], 2e-3);
            EXPECT_GT(std::log2(eh[0] / eh[1]), 1.7) << eh[0] << " " << eh[1];
            EXPECT_GT(std::log2(ev[0] / ev[1]), 1.5) << ev[0] << " " << ev[1];
        }
}

TEST_F(CurlFormOpen, FlowFasterThanTheWavesEntersAndLeaves)
{
    // With |u| = 1.5 c along x all values come from outside on one side and none on the other.
    for (const std::string velocity : {"[1.5, 0.2]", "[-1.5, 0.2]"})
        for (const bool enters : {true, false}) {
            SCOPED_TRACE(velocity + (enters ? " enters" : " leaves"));
            std::vector<Real> eh, ev;
            for (int n : {16, 32}) {
                Config c = open_case("twisted-on-primal", "{default: {type: inflow, moving: true}}");
                set_cells(c, n);
                c.set("initial-conditions.params.velocity", velocity);
                c.set("initial-conditions.params.center", enters == (velocity[1] != '-') ? "[0.0, 0.8]" : "[1.6, 0.8]");
                c.set("initial-conditions.params.width", "0.25");
                c.set("timestepping.final_time", "0.3");
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                eh.push_back(sim.history().back().get("error_h"));
                ev.push_back(sim.history().back().get("error_v"));
            }
            EXPECT_LT(eh[1], 2e-3);
            EXPECT_GT(std::log2(eh[0] / eh[1]), 1.7) << eh[0] << " " << eh[1];
            EXPECT_LT(ev[1], 5e-5);
            EXPECT_GT(std::log2(ev[0] / ev[1]), 1.4) << ev[0] << " " << ev[1];
        }
}

TEST_F(CurlFormOpen, FlowFasterThanTheWavesForgetsItsStartAndTheStateBehindIt)
{
    // The exterior states have a depth of 1, and the flow starts with 1.02: it keeps that while the state behind it
    // is another, and takes the depth and the velocity of the one in front within a few crossings of the
    // slow wave, up to waves as short as the grid, which centred values carry slowly.
    const auto state = [](const std::string& H0) {
        return "{type: inflow, state: {name: buoyancy-patch, params: {velocity: [1.5, 0.0], s0: 1.0, H0: " + H0 + ", jump: 0.0}}}";
    };
    Config c = open_case("twisted-on-primal", "{default: transmissive, x-low: " + state("1.02") + ", x-high: " + state("1.0") + "}");
    c.set("initial-conditions.params", "{velocity: [1.5, 0.0], s0: 1.0, H0: 1.02, jump: 0.0}");
    {
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, sim.state(), xdot);
        for (std::size_t i = 0; i < xdot.size(); ++i) EXPECT_LT(vmax(xdot[i]), 1e-12) << sys.variables()[i].name;
    }
    c.set("mesh.boundaries", "{default: transmissive, x-low: " + state("1.0") + ", x-high: " + state("1.02") + "}");
    c.set("timestepping.final_time", "8.0");
    Simulation sim(PETSC_COMM_WORLD, c);
    const State start = sim.state().copy();
    sim.run();
    const auto h = metriplectic(sim).variables().index("h"), v = metriplectic(sim).variables().index("v");
    declib::Form depth = sim.state()[h].copy(), velocity = sim.state()[v].copy();
    depth.axpy(-1 / 1.02, start[h]);
    velocity.axpy(-1, start[v]);
    EXPECT_LT(vmax(depth), 2e-3 * vmax(start[h]));
    EXPECT_LT(vmax(velocity), 2e-3 * vmax(start[v]));
}

TEST_F(CurlFormOpen, GeostrophicFlowRunsAlongOpenFacesAndThroughOpenCorners)
{
    // The same flow everywhere, balanced by the slope of the depth: along two faces and through the other two,
    // with all faces open or with walls beside it.
    for (const auto& mapping : kMappings)
        for (const bool walls : {false, true}) {
            SCOPED_TRACE(mapping + (walls ? " walls" : " open"));
            std::vector<Real> eh, ev;
            for (int n : {16, 32}) {
                Config c = Config::load_string(kJet);
                c.set("mesh.grid_mapping", mapping);
                if (!walls) c.set("mesh.boundaries", "{default: inflow}");
                c.set("initial-conditions.params.profile", "uniform");
                set_cells(c, n);
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                eh.push_back(sim.history().back().get("error_h"));
                ev.push_back(sim.history().back().get("error_v"));
            }
            EXPECT_GT(std::log2(eh[0] / eh[1]), 1.8) << eh[0] << " " << eh[1];
            EXPECT_GT(std::log2(ev[0] / ev[1]), 1.5) << ev[0] << " " << ev[1];
            EXPECT_LT(ev[1], 5e-3);
        }
}

TEST_F(CurlFormOpen, SteadyJetPassesThroughOpenEnds)
{
    // Steady: the errors are against the initial state.
    for (const auto& mapping : kMappings) {
        SCOPED_TRACE(mapping);
        std::vector<Real> eh, ev;
        for (int n : {16, 32}) {
            Config c = Config::load_string(kJet);

            c.set("mesh.grid_mapping", mapping);
            set_cells(c, n);
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            eh.push_back(sim.history().back().get("error_h"));
            ev.push_back(sim.history().back().get("error_v"));
        }
        EXPECT_GT(std::log2(eh[0] / eh[1]), 1.8) << eh[0] << " " << eh[1];
        EXPECT_GT(std::log2(ev[0] / ev[1]), 1.8) << ev[0] << " " << ev[1];
        EXPECT_LT(ev[1], 5e-3);
    }
}

TEST_F(CurlFormOpen, EveryEdgeValueReadsTheOpenFaces)
{
    // The options of the bracket change the error of the steady jet by little; first-order values add their diffusion.
    for (const auto& mapping : kMappings)
        for (const std::string options : {"vorticity: {edge: apvm}", "vorticity: {edge: weno5}", "vorticity: {edge: weno3, weno_upwind: sign}",
                                          "vorticity: {edge: weno5, coriolis_edge: centered4}", "vorticity: {edge: weno5, coriolis_edge: combined}",
                                          "transport: {depth: weno5, buoyancy: weno5}", "transport: {depth: upwind, buoyancy: upwind}"}) {
            SCOPED_TRACE(mapping + " " + options);
            Config c = Config::load_string(kJet);
            c.set("mesh.grid_mapping", mapping);
            c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 1.0313e-4, " + options + "}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            const bool diffusive = options.find("depth: upwind") != std::string::npos;
            EXPECT_LT(sim.history().back().get("error_h"), diffusive ? 5e-3 : 1e-3);
            EXPECT_LT(sim.history().back().get("error_v"), diffusive ? 0.3 : 0.02);
        }
}

TEST_F(CurlFormOpen, TheVorticityTermIsTheSumOfItsParts)
{
    // As between closed walls: a(4, 2) + a(2, 4) = a(4, 4) + a(2, 2) for the edge values of zeta / h and f / h, with the
    // potential vorticity that enters through each kind of open face.
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {kInflow.c_str(), "{default: transmissive}", "jet"}) { // the jet has walls as well
            // The flux through a transmissive face of straight-on-primal depends on v_t, thus on the edge values.
            if (mapping == "straight-on-primal" && boundaries == "{default: transmissive}") continue;
            const auto rate = [&](const std::string& zeta, const std::string& f) {
                const bool jet = boundaries == "jet";
                Config c = jet ? Config::load_string(kJet) : open_case(mapping, boundaries);
                c.set("mesh.grid_mapping", mapping);
                c.set("model.poisson_brackets", "[{type: curl-form, coriolis: " + std::string(jet ? "1.0313e-4" : "5.0") + ", vorticity: {edge: " + zeta + ", coriolis_edge: " + f + "}}]");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const State x = rough_state(sys, sim.state(), 0.2, 9);
                State xdot = sys.variables().make_state();
                sys.rhs(0, x, xdot);
                return xdot[sys.variables().index("v")].copy();
            };
            const std::string what = mapping + " " + boundaries;
            const declib::Form a22 = rate("centered", "centered"), a44 = rate("centered4", "centered4");
            declib::Form mixed = rate("centered4", "centered"), one = a22.copy();
            EXPECT_GT(difference(mixed, a22), 1e-4 * vmax(a22)) << what;
            EXPECT_GT(difference(mixed, a44), 1e-4 * vmax(a22)) << what;
            VecAXPY(mixed.global_vec(), 1, rate("centered", "centered4").global_vec()); // the forms of two simulations
            VecAXPY(one.global_vec(), 1, a44.global_vec());
            EXPECT_LT(difference(mixed, one), 1e-12 * vmax(one)) << what;
        }
}

TEST_F(CurlFormOpen, MoistFlowPassesThroughOpenEnds)
{
    // Williamson's second case with vapour on a beta plane, steady.
    std::vector<Real> ev, eq;
    for (int n : {16, 32}) {
        Config c = Config::load_string(kJet);
        set_cells(c, n);
        c.set("mesh.lengths", "[1.0008e7, 1.0008e7]");
        c.set("timestepping.final_time", "43200.0");
        c.set("mesh.grid_mapping", "twisted-on-primal");
        c.set("model.poisson_brackets", "[{type: curl-form, coriolis: {shape: linear, background: 1.0313e-4, gradient: [0.0, 1.6186e-11], center: [0.0, 5.004e6]}}]");
        c.set("model.hamiltonian", "{type: moist-thermal-shallow-water, latent_energy: 1.5e5}");
        c.set("model.entropy", "{type: moist-shallow-water, q0: 0.007, H0: 3059.2}");
        c.set("initial-conditions.params", "{profile: uniform, U0: 20.0, f0: 1.0313e-4, beta: 1.6186e-11, y_ref: 5.004e6, H0: 3059.2, delta: 0.05, "
                                           "moisture: {xi: 0.0, physics: {type: moist-shallow-water, q0: 0.007, H0: 3059.2}}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        ev.push_back(sim.history().back().get("error_v"));
        eq.push_back(sim.history().back().get("error_Qv"));
    }
    EXPECT_GT(std::log2(ev[0] / ev[1]), 1.5) << ev[0] << " " << ev[1];
    EXPECT_GT(std::log2(eq[0] / eq[1]), 1.3) << eq[0] << " " << eq[1];
    EXPECT_LT(ev[1], 2e-3);
}

TEST_F(CurlFormOpen, WavesAndPatchesLeave)
{
    // A hump spreads and leaves: the energy above that of the state at rest falls to a small part.
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {std::string("{default: transmissive}"), kInflow}) {
            SCOPED_TRACE(mapping + " " + boundaries);
            Config c = open_case(mapping, "{default: transmissive}");
            c.set("initial-conditions.params.velocity", "[0.0, 0.0]");
            c.set("initial-conditions.params.jump", "0.0");
            if (boundaries == kInflow)
                c.set("mesh.boundaries", "{default: {type: inflow, state: {name: buoyancy-patch, params: {velocity: [0.0, 0.0], s0: 1.0, H0: 1.0, jump: 0.0}}}}");
            c.set("mesh.cells", "[32, 32]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const std::size_t ih = vars.index("h"), iS = vars.index("S");
            const State rest = sim.state().copy();
            // A hump of 1% in the depth.
            const declib::Form bump = rest[ih].space().from_function([](std::span<const Real> p, std::span<Scalar> o) {
                o[0] = 0.01 * std::exp(-((p[0] - 1) * (p[0] - 1) + (p[1] - 1) * (p[1] - 1)) / 0.04);
            });
            State x = rest.copy();
            x[ih].axpy(1, bump);
            x[iS].axpy(1, bump);
            const auto distance = [&](const State& y) {
                declib::Form d = y[ih].copy();
                d.axpy(-1, rest[ih]);
                return d.norm2();
            };
            const Real before = distance(x);
            const Real dt = 0.02;
            State k = vars.make_state(), y = vars.make_state();
            for (int step = 0; step < 150; ++step) {
                State sum = x.copy();
                Real weight[] = {1.0 / 6, 1.0 / 3, 1.0 / 3, 1.0 / 6}, stage[] = {0, 0.5, 0.5, 1};
                for (int s = 0; s < 4; ++s) {
                    y.fill(0);
                    y.axpy(1, x);
                    if (s > 0) y.axpy(stage[s] * dt, k);
                    sys.rhs(0, y, k);
                    sum.axpy(weight[s] * dt, k);
                }
                x = std::move(sum);
            }
            EXPECT_LT(distance(x), (boundaries == kInflow ? 0.03 : 0.1) * before) << distance(x) / before;
        }
}

TEST_F(CurlFormOpen, SidesInPartsPassAUniformFlow)
{
    // Inflow, a transmissive part and an exterior state of its own, on the sides the flow crosses and on those it runs along.
    for (const std::string sides : {kParts,
                                    std::string("{default: transmissive, x-low: [{type: inflow, y: [0.0, 1.0]}, {type: inflow}], y-low: [{type: transmissive, x: [0.5, 1.0]}, {type: inflow}]}")}) {
        SCOPED_TRACE(sides);
        Config c = open_case("twisted-on-primal", sides);
        c.set("initial-conditions.params.jump", "0.0");
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, sim.state(), xdot);
        for (std::size_t i = 0; i < xdot.size(); ++i) EXPECT_LT(vmax(xdot[i]), 1e-12 * (vmax(sim.state()[i]) + 1)) << sys.variables()[i].name;
    }
}

TEST_F(CurlFormOpen, SidesWithWallsInPartsKeepTheBudgets)
{
    Config c = open_case("twisted-on-primal", "{default: slip-wall, x-low: [{type: inflow, y: [0.5, 1.5]}, {type: slip-wall}], x-high: [{type: transmissive, y: [0.75, 2.0]}, {type: slip-wall}]}");
    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 0.7}]");
    c.set("initial-conditions", "{name: density-wave}");
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    const auto& vars = sys.variables();
    const State x = rough_state(sys, sim.state(), 0.05, 3);
    State xdot = vars.make_state(), held = vars.make_state();
    Gradient g = vars.make_gradient();
    sys.rhs(0, x, xdot);
    sys.energy_gradient(x, g);
    StatsRow row;
    sys.statistics(0, x, row);
    EXPECT_GT(std::abs(row.get("boundary_energy_rate")), 1e-6);
    EXPECT_LT(std::abs(sys.pair(xdot, g) - row.get("boundary_energy_rate")), 1e-12 * xdot.norm2() * g.norm2());
    EXPECT_LT(std::abs(total(xdot[vars.index("h")]) - row.get("boundary_mass_rate_h")), 1e-12 * l1(xdot[vars.index("h")]));
    // Without the constraint of the energy the head alone holds the walls: the tendency of v there is zero.
    const Real before = vmax(xdot[vars.index("v")]);
    held[vars.index("v")] = xdot[vars.index("v")].copy();
    sys.hamiltonian().constrain(held, {vars.index("v")});
    held[vars.index("v")].axpy(-1, xdot[vars.index("v")]);
    EXPECT_LT(vmax(held[vars.index("v")]), 1e-13 * before);
}

TEST_F(CurlFormOpen, AJetLeavesThroughAPartOfASide)
{
    // The errors are those of the same condition on the whole side: the place where two parts meet adds none.
    const auto error = [](const std::string& high, int n) {
        Config c = Config::load_string(kJet);
        c.set("mesh.grid_mapping", "twisted-on-primal");
        c.set("mesh.boundaries", "{default: slip-wall, x-low: [{type: inflow, y: [0.0, 1.0e+7]}, {type: inflow}], x-high: " + high + "}");
        set_cells(c, n);
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return sim.history().back().get("error_v");
    };
    for (const int n : {16, 32}) {
        EXPECT_LT(error("[{type: inflow, y: [0.0, 1.0e+7]}, {type: inflow}]", n), 1.01 * error("inflow", n)) << n;
        EXPECT_LT(error("[{type: inflow, y: [0.0, 1.0e+7]}, {type: transmissive}]", n), 1.05 * error("transmissive", n)) << n;
    }
}

/// The options of the curl form that use DecLib++'s interior products, for twisted-on-primal.
const std::vector<std::string> kInteriorProducts = {
    "transport: {scheme: lie, reconstruction: weno5}", "vorticity: {scheme: interior-product, reconstruction: weno5}",
    "transport: {scheme: lie, reconstruction: weno5}, mixing_ratios: {S: {carrier: h}}, vorticity: {scheme: interior-product, reconstruction: weno5}",
    "transport: {scheme: lie, reconstruction: weno5, buoyancy: ratio-weno5}, vorticity: {scheme: interior-product, reconstruction: weno5}"};

TEST_F(CurlFormOpen, InteriorProductsPassAUniformFlow)
{
    for (const auto& options : kInteriorProducts)
        for (const std::string& boundaries : {std::string("{default: transmissive}"), kInflow, kParts}) {
            SCOPED_TRACE(options + " " + boundaries);
            Config c = open_case("twisted-on-primal", boundaries);
            c.set("model.poisson_brackets", "[{type: curl-form, " + options + "}]");
            c.set("initial-conditions.params.jump", "0.0");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            State xdot = sys.variables().make_state();
            sys.rhs(0, sim.state(), xdot);
            for (std::size_t i = 0; i < xdot.size(); ++i) EXPECT_LT(vmax(xdot[i]), 1e-12 * (vmax(sim.state()[i]) + 1)) << sys.variables()[i].name;
        }
}

TEST_F(CurlFormOpen, InteriorProductsKeepTheBudgets)
{
    for (const auto& options : kInteriorProducts)
        for (const std::string& boundaries : {std::string("{default: transmissive}"), kInflow}) {
            SCOPED_TRACE(options + " " + boundaries);
            Config c = open_case("twisted-on-primal", boundaries);
            c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 0.7, " + options + "}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough_state(sys, sim.state(), 0.05, 3);
            State xdot = vars.make_state();
            Gradient g = vars.make_gradient();
            sys.rhs(0, x, xdot);
            sys.energy_gradient(x, g);
            StatsRow row;
            sys.statistics(0, x, row);
            EXPECT_LT(std::abs(sys.pair(xdot, g) - row.get("boundary_energy_rate")), 1e-12 * xdot.norm2() * g.norm2());
            for (const char* name : {"h", "S"})
                EXPECT_LT(std::abs(total(xdot[vars.index(name)]) - row.get(std::string("boundary_mass_rate_") + name)), 1e-12 * l1(xdot[vars.index(name)]));
        }
}

TEST_F(CurlFormOpen, InteriorProductsCarryPatchesAndJetsThroughOpenFaces)
{
    for (const auto& options : kInteriorProducts) {
        for (const std::string start : {"[0.0, 0.3]", "[1.7, 1.5]", "jet"}) {
            if (start == "[1.7, 1.5]" && options != kInteriorProducts.back()) continue;
            SCOPED_TRACE(options + " " + start);
            std::vector<Real> eh, ev;
            for (int n : {16, 32}) {
                Config c = start == "jet" ? Config::load_string(kJet) : open_case("twisted-on-primal", "{default: {type: inflow, moving: true}}");
                c.set("mesh.grid_mapping", "twisted-on-primal");
                c.set("model.poisson_brackets", "[{type: curl-form, coriolis: " + std::string(start == "jet" ? "1.0313e-4" : "0.0") + ", " + options + "}]");
                set_cells(c, n);
                if (start != "jet") {
                    c.set("initial-conditions.params.center", start);
                    c.set("initial-conditions.params.width", "0.25");
                }
                Simulation sim(PETSC_COMM_WORLD, c);
                sim.run();
                eh.push_back(sim.history().back().get("error_h"));
                ev.push_back(sim.history().back().get("error_v"));
            }
            // The bounds of a mixing ratio know the cells inside alone, and cut off an extremum on its way through a face.
            const bool cut = options.find("carrier") != std::string::npos && start == "[0.0, 0.3]";
            EXPECT_LT(eh[1], cut ? 2e-3 : 5e-4);
            EXPECT_GT(std::log2(eh[0] / eh[1]), cut ? 1.1 : 1.7) << eh[0] << " " << eh[1];
            EXPECT_GT(std::log2(ev[0] / ev[1]), 1.5) << ev[0] << " " << ev[1];
        }
    }
}

TEST_F(CurlFormOpen, TendencyHasItsDerivatives)
{
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {std::string("{default: transmissive}"), kInflow, kParts, kFast}) {
            if ((boundaries == kParts || boundaries == kFast) && mapping != "twisted-on-primal") continue;
            SCOPED_TRACE(mapping + " " + boundaries);
            Config c = open_case(mapping, boundaries);
            if (boundaries == kFast) c.set("initial-conditions.params.velocity", "[1.5, 0.2]");
            if (boundaries == kParts)
                c.set("model.poisson_brackets", "[{type: curl-form, transport: {scheme: lie, reconstruction: centered}, vorticity: {scheme: interior-product, reconstruction: centered}}]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x = rough_state(sys, sim.state(), 0.01, 5);
            State w = rough_state(sys, sim.state(), 0.3, 6);
            w.axpy(-1, sim.state());
            ASSERT_EQ(sys.linearization_obstacle(), "");
            const auto J = sys.linearization(0, x, sys.all_terms());
            State Jw = vars.make_state(), p = vars.make_state(), m = vars.make_state();
            J->apply(w, Jw);
            const Real eps = 1e-5;
            State xp = x.copy(), xm = x.copy();
            xp.axpy(eps, w);
            xm.axpy(-eps, w);
            sys.rhs(0, xp, p);
            sys.rhs(0, xm, m);
            p.axpy(-1, m);
            for (std::size_t i = 0; i < vars.size(); ++i) {
                declib::Form d = p[i].copy();
                d.scale(1 / (2 * eps));
                EXPECT_LT(difference(d, Jw[i]), 1e-6 * (vmax(Jw[i]) + 1)) << vars[i].name;
            }
        }
}

TEST_F(CurlFormOpen, EnergyConservingStepsBalanceTheBoundaryFlux)
{
    // The discrete gradient closes the bracket's part of the energy; what is left is the work at the open faces.
    for (const auto& mapping : kMappings) {
        SCOPED_TRACE(mapping);
        std::vector<Real> drift;
        for (const std::string method : {"method: rk4", "method: energy-conserving",
                                         "method: energy-conserving, energy-conserving: {solver: sweeps, sweeps: 4, quadrature_points: 3}"}) {
            Config c = open_case(mapping, kInflow);
            c.set("timestepping", "{" + method + ", cfl: 0.2, num_steps: 5}");
            // The patch crosses the face x = 2 into fluid at the exterior's rest height: a flux of work of its own.
            c.set("initial-conditions.params.center", "[1.9, 1.0]");
            c.set("mesh.boundaries", "{default: {type: inflow, state: {name: buoyancy-patch, params: {velocity: [0.3, 0.2], s0: 1.0, H0: 1.1, jump: 0.0}}}}");
            Simulation sim(PETSC_COMM_WORLD, c);
            const Real before = metriplectic(sim).energy(sim.state());
            sim.run();
            drift.push_back(metriplectic(sim).energy(sim.state()) - before);
        }
        EXPECT_GT(std::abs(drift[0]), 1e-2);
        for (const Real d : drift) EXPECT_NEAR(d, drift[0], 0.01 * std::abs(drift[0]));
    }
}

TEST_F(CurlFormOpen, LimitedStepsKeepTheirBoundsNextToOpenFaces)
{
    // Sharp discs of a tracer and of buoyancy leave through the high sides, others enter through the low ones.
    const std::string limiter = "[{type: curl-form, coriolis: 0.7, vorticity: {edge: weno5}, transport: {depth: weno5, buoyancy: weno5, tracers: "
                                "weno5}, step_limiter: {default: {bounds: local}, per_variable: {q: {bounds: positive}}}}]";
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {std::string("{default: transmissive}"), std::string("{default: {type: inflow, moving: true}}"), std::string("{default: {type: inflow, moving: true}, x-high: transmissive}")})
            for (const std::string method : {"{method: ssprk3, cfl: 0.6, num_steps: 40}",
                                             "{method: energy-conserving, cfl: 0.6, num_steps: 40, energy-conserving: {solver: sweeps, sweeps: 4, "
                                             "quadrature_points: 3}}"}) {
                SCOPED_TRACE(mapping + " " + boundaries + " " + method);
                Config c = open_case(mapping, boundaries);
                c.set("model.poisson_brackets", limiter);
                c.set("model.variables", "{tracers: [{name: q}]}");
                c.set("initial-conditions", "{name: buoyancy-patch, params: {velocity: [0.3, 0.2], s0: 1.0, H0: 1.0, jump: 0.3, radius: 0.3, width: "
                                            "0.02, center: [1.6, 1.6], tracers: {q: {shape: disc, center: [0.1, 0.2], radius: 0.3}}}}");
                c.set("timestepping", method);
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& vars = metriplectic(sim).variables();
                const auto extremes = [&](const State& x, const char* name) {
                    declib::Form r = x[vars.index(name)].copy();
                    VecPointwiseDivide(r.global_vec(), r.global_vec(), x[vars.index("h")].global_vec());
                    PetscReal low = 0, high = 0;
                    VecMin(r.global_vec(), nullptr, &low);
                    VecMax(r.global_vec(), nullptr, &high);
                    return std::pair{low, high};
                };
                const auto before = extremes(sim.state(), "S");
                sim.run();
                const auto after = extremes(sim.state(), "S");
                EXPECT_GE(extremes(sim.state(), "q").first, 0);
                EXPECT_GE(after.first, before.first * (1 - 1e-10));
                EXPECT_LE(after.second, before.second * (1 + 1e-10));
            }
}

TEST_F(CurlFormOpen, LimitedStageHasItsDerivatives)
{
    for (const auto& mapping : kMappings)
        for (const std::string boundaries : {std::string("{default: transmissive}"), kInflow}) {
            SCOPED_TRACE(mapping + " " + boundaries);
            Config c = open_case(mapping, boundaries);
            c.set("model.poisson_brackets", "[{type: curl-form, step_limiter: {default: {bounds: local}}}]");
            c.set("timestepping.method", "ssprk3");
            c.set("initial-conditions.params.center", "[1.7, 1.5]");
            Simulation sim(PETSC_COMM_WORLD, c);
            const auto& sys = metriplectic(sim);
            const auto& vars = sys.variables();
            const State x0 = rough_state(sys, sim.state(), 0.02, 5);
            Gradient g = vars.make_gradient(), sigma = vars.make_gradient();
            sys.energy_gradient(x0, g);
            const auto in = sys.euler_stage().inputs(0.03, x0, g, sigma);
            const auto& G = sys.euler_stage().graph();
            EXPECT_NE(G.derivative_quality(1), declib::DerivativeQuality::Approximate);
            declib::MultiForm x(G.domains()), v(G.domains()), z(G.domains()), y(G.ranges()), w(G.ranges());
            for (std::size_t i = 0; i < in.size(); ++i) VecCopy(in[i]->global_vec(), x[i].global_vec());
            randomize(v, 3);
            VecPointwiseMult(v.global_vec(), v.global_vec(), x.global_vec());
            G.apply_jacobian(x, v, y, declib::Linearization::Piecewise);
            std::vector<Real> error(vars.size(), 1);
            // The best of three, because a limiter may switch between the points of the larger ones.
            for (const Real eps : {1e-6, 1e-7, 1e-8}) {
                declib::MultiForm a = x.copy(), b = x.copy(), above(G.ranges()), below(G.ranges());
                a.axpy(eps, v);
                b.axpy(-eps, v);
                G.apply(a, above);
                G.apply(b, below);
                above.axpy(-1, below);
                above.scale(1 / (2 * eps));
                above.axpy(-1, y);
                for (std::size_t i = 0; i < vars.size(); ++i)
                    if (vmax(y[i]) > 0) error[i] = std::min(error[i], vmax(above[i]) / vmax(y[i]));
                    else error[i] = vmax(above[i]);
            }
            for (std::size_t i = 0; i < vars.size(); ++i) EXPECT_LT(error[i], 1e-5) << vars[i].name;
            randomize(w, 5);
            for (std::size_t i = vars.size(); i < G.ranges()->size(); ++i) w[i].fill(0);
            G.apply_jacobian_transpose(x, w, z, declib::Linearization::Piecewise);
            PetscScalar forward = 0, reverse = 0;
            VecDot(w.global_vec(), y.global_vec(), &forward);
            VecDot(z.global_vec(), v.global_vec(), &reverse);
            EXPECT_LT(std::abs(forward - reverse), 1e-10 * std::abs(forward));
        }
}

TEST_F(CurlFormOpen, LimitedPatchEntersAndLeavesAccurately)
{
    for (const auto& mapping : kMappings)
        for (const std::string start : {"[0.0, 0.3]", "[1.7, 1.5]"}) {
            std::map<std::string, std::vector<Real>> eh, ev;
            for (const std::string extra : {"", ", step_limiter: {default: {bounds: local}}"})
                for (int n : {16, 32}) {
                    Config c = open_case(mapping, "{default: {type: inflow, moving: true}}");
                    set_cells(c, n);
                    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 0.0, transport: {depth: weno5, buoyancy: weno5}" + extra + "}]");
                    c.set("initial-conditions.params.center", start);
                    c.set("initial-conditions.params.width", "0.25");
                    c.set("timestepping", "{method: ssprk3, cfl: 0.8, final_time: 1.0}");
                    Simulation sim(PETSC_COMM_WORLD, c);
                    sim.run();
                    eh[extra].push_back(sim.history().back().get("error_S"));
                    ev[extra].push_back(sim.history().back().get("error_v"));
                }
            SCOPED_TRACE(mapping + " from " + start);
            for (const auto& [extra, e] : eh) {
                EXPECT_GT(std::log2(e[0] / e[1]), 1.8) << extra << " " << e[0] << " " << e[1];
                EXPECT_LT(e[1], 1.15 * eh[""][1]) << extra;
                EXPECT_LT(ev[extra][1], 2 * ev[""][1]) << extra;
            }
        }
}

TEST_F(CurlFormOpen, ConfigurationErrorsNameTheKey)
{
    const auto message = [](const Config& c) -> std::string {
        try {
            Simulation sim(PETSC_COMM_WORLD, c);
        } catch (const ConfigError& e) {
            return e.what();
        }
        return "";
    };
    const auto with = [](const std::string& key, const std::string& value) {
        Config c = open_case("twisted-on-primal", "{default: transmissive}");
        c.set(key, value);
        return c;
    };
    const auto bracket = [&](const std::string& options) { return message(with("model.poisson_brackets", "[{type: curl-form, " + options + "}]")); };
    Config product = with("model.poisson_brackets", "[{type: curl-form, vorticity: {scheme: interior-product}}]");
    product.set("mesh.grid_mapping", "straight-on-primal");
    EXPECT_NE(message(product).find("vorticity.scheme"), std::string::npos);
    EXPECT_NE(bracket("vorticity: {wall_circulation: hold}").find("wall_circulation"), std::string::npos);
    EXPECT_NE(bracket("vorticity: {wall_rule: boundary-data}").find("wall_rule"), std::string::npos);
    Config lie = with("model.poisson_brackets", "[{type: curl-form, transport: {scheme: lie}}]");
    lie.set("mesh.grid_mapping", "straight-on-primal");
    EXPECT_NE(message(lie).find("transport.scheme"), std::string::npos);
    Config parts = open_case("straight-on-primal", "{default: transmissive, x-low: [{type: inflow, y: [0.0, 1.0]}, {type: transmissive}]}");
    EXPECT_NE(message(parts).find("x-low"), std::string::npos);
    Config fast = open_case("straight-on-primal", kInflow);
    fast.set("initial-conditions.params.velocity", "[1.5, 0.0]");
    EXPECT_NE(message(fast).find("faster than its gravity waves"), std::string::npos);
}
