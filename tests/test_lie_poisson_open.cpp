// The open boundaries (transmissive, inflow) of the lie-poisson bracket: both fiber terms and face velocities of order 2 and 4.
// CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <string>
#include <utility>
#include <vector>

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
  stencil_width: 4
  grid_mapping: twisted-on-primal
  boundaries: {default: transmissive}
model:
  poisson_brackets: [{type: lie-poisson}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions:
  name: buoyancy-patch
  params: {velocity: [0.3, 0.2], s0: 1.0, H0: 1.0, jump: 0.3, radius: 0.3, width: 0.12}
timestepping: {method: rk4, cfl: 0.5, final_time: 1.0}
)";

/// A uniform flow of a gas in one or three dimensions.
const char* const kGas = R"(
mesh: {dim: 1, cells: [32], lengths: [1.0], periodic: false, stencil_width: 4, boundaries: {default: transmissive}}
model:
  poisson_brackets: [{type: lie-poisson}]
  hamiltonian: {type: compressible-euler}
initial-conditions: {name: uniform, params: {rho: 1.2, u: 0.6, p: 0.9}}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 2}
)";

const std::vector<std::string> kFiberTerms{"adjoint-fiber", "velocity-gradient"};
/// Options of the open sides: of the waves and of the upwind values.
const std::vector<std::string> kConditions{"central", "characteristic", "characteristic, open_values: faces"};

std::string bracket(const std::string& fiber, int order, const std::string& more = "", const std::string& scheme = "weno5")
{
    return "[{type: lie-poisson, momentum_advection: " + fiber + ", transport: {reconstruction: " + scheme +
           ", velocity_order: " + std::to_string(order) + "}" + more + "}]";
}

/// The options of open sides, with the values of the cells unless @p name says more.
std::string condition(const std::string& name)
{
    return ", open_condition: " + name + (name.find("open_values") != std::string::npos ? "" : ", open_values: cells");
}

State rough_state(const MetriplecticSystem& sys, const State& x0, Real size, unsigned seed)
{
    State x = x0.copy(), r = sys.variables().make_state();
    randomize(r, seed);
    for (std::size_t i = 0; i < x.size(); ++i) x[i].axpy(size * vmax(x0[i]), r[i]);
    return x;
}

/// The largest rate of change of each variable at the initial state, relative to its size.
void expect_steady(const Config& c)
{
    Simulation sim(PETSC_COMM_WORLD, c);
    const auto& sys = metriplectic(sim);
    State xdot = sys.variables().make_state();
    sys.rhs(0, sim.state(), xdot);
    for (std::size_t i = 0; i < xdot.size(); ++i)
        EXPECT_LT(vmax(xdot[i]), 1e-11 * (vmax(sim.state()[i]) + 1)) << sys.variables()[i].name;
}

/// The error of a field at the end of runs on n and 2 n cells a side.
std::vector<Real> errors(Config c, int n, const std::string& name)
{
    std::vector<Real> e;
    for (const int cells : {n, 2 * n}) {
        c.set("mesh.cells", "[" + std::to_string(cells) + ", " + std::to_string(cells) + "]");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        e.push_back(sim.history().back().get(name));
    }
    return e;
}

class LiePoissonOpen : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_F(LiePoissonOpen, UniformFlowPassesThroughOpenFaces)
{
    for (const auto& fiber : kFiberTerms)
        for (const int order : {2, 4})
            for (const auto& open : kConditions)
                for (const std::string boundaries : {"{default: transmissive}", "{default: inflow}", "{default: inflow, x-high: transmissive}"}) {
                    SCOPED_TRACE(fiber + " order " + std::to_string(order) + " " + open + " " + boundaries);
                    Config c = Config::load_string(kOpen);
                    c.set("mesh.boundaries", boundaries);
                    c.set("model.poisson_brackets", bracket(fiber, order, condition(open)));
                    c.set("initial-conditions.params.jump", "0.0");
                    expect_steady(c);
                }
}

TEST_F(LiePoissonOpen, UniformGasPassesThroughOpenFacesInOneAndThreeDimensions)
{
    for (const auto& fiber : kFiberTerms)
        for (const int dim : {1, 3}) {
            const std::string open = fiber == "adjoint-fiber" ? "characteristic, open_values: faces" : "central";
            SCOPED_TRACE(fiber + " " + open + " dim " + std::to_string(dim));
            Config c = Config::load_string(kGas);
            c.set("model.poisson_brackets", bracket(fiber, 2, condition(open), "weno3"));
            if (dim == 3) {
                c.set("mesh", "{dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: false, boundaries: {default: transmissive}}");
                c.set("initial-conditions.params", "{rho: 1.2, u: 0.6, v: -0.4, w: 0.2, p: 0.9}");
            }
            expect_steady(c);
        }
}

TEST_F(LiePoissonOpen, BracketIsSkewAndTheBudgetsCloseOnTheBoundaryFluxes)
{
    // Also with a side that is open in part, on a stretched and on a curved grid.
    struct Case {
        std::string mesh, boundaries, open = "central";
    };
    const std::vector<Case> cases{{"", "{default: transmissive}"},
                                  {"", "{default: inflow, x-high: transmissive}", "characteristic"},
                                  {"{type: stretched, amplitude: 0.05}", "{default: inflow, x-high: transmissive}", "central, open_values: faces"},
                                  {"{type: annulus, radii: [1.0, 2.0], angles: [0, 90]}", "{default: slip-wall, x-low: [{type: inflow, y: [0.0, 1.0]}, {type: slip-wall}], x-high: transmissive}", "characteristic, open_values: faces"},
                                  {"", "{default: slip-wall, x-low: [{type: transmissive, y: [0.0, 1.0]}, {type: slip-wall}], x-high: transmissive}"},
                                  {"{type: stretched, amplitude: 0.05}", "{default: transmissive}"},
                                  {"{type: annulus, radii: [1.0, 2.0], angles: [0, 90]}", "{default: transmissive}"}};
    for (const auto& k : cases)
        for (const auto& fiber : kFiberTerms)
            for (const int order : {2, 4}) {
                SCOPED_TRACE(k.mesh + " " + k.boundaries + " " + k.open + " " + fiber + " order " + std::to_string(order));
                Config c = Config::load_string(kOpen);
                c.set("mesh.boundaries", k.boundaries);
                if (!k.mesh.empty()) c.set("mesh.geometry", k.mesh);
                c.set("model.poisson_brackets", bracket(fiber, order, ", coriolis: 0.7" + condition(k.open)));
                c.set("initial-conditions", "{name: density-wave}");
                Simulation sim(PETSC_COMM_WORLD, c);
                const auto& sys = metriplectic(sim);
                const auto& vars = sys.variables();
                const State x = rough_state(sys, sim.state(), 0.05, 3);
                Gradient a = vars.make_gradient(), b = vars.make_gradient(), g = vars.make_gradient();
                randomize(a, 32);
                randomize(b, 33);
                const Real ab = sys.poisson_bilinear(x, a, b), ba = sys.poisson_bilinear(x, b, a);
                EXPECT_GT(std::abs(ab), 1e-6);
                EXPECT_LT(std::abs(ab + ba), 1e-12 * (std::abs(ab) + 1));
                State xdot = vars.make_state();
                sys.rhs(0, x, xdot);
                sys.energy_gradient(x, g);
                StatsRow row;
                sys.statistics(0, x, row);
                const Real rate = row.get("boundary_energy_rate");
                EXPECT_GT(std::abs(rate), 1e-6);
                EXPECT_LT(std::abs(sys.pair(xdot, g) - rate), 1e-12 * xdot.norm2() * g.norm2());
                for (std::size_t i = 0; i < vars.size(); ++i)
                    if (vars[i].name == "h" || vars[i].name == "S")
                        EXPECT_LT(std::abs(total(xdot[i]) - row.get("boundary_mass_rate_" + vars[i].name)), 1e-12 * l1(xdot[i]));
            }
}

TEST_F(LiePoissonOpen, TendencyHasItsDerivatives)
{
    for (const auto& fiber : kFiberTerms)
        for (const int order : {2, 4}) {
            const std::string open = std::string((order == 4) == (fiber == "adjoint-fiber") ? "characteristic" : "central") +
                                     (order == 2 ? ", open_values: faces" : "");
            SCOPED_TRACE(fiber + " " + open + " order " + std::to_string(order));
            Config c = Config::load_string(kOpen);
            c.set("mesh.boundaries", "{default: inflow, x-high: transmissive}");
            c.set("model.poisson_brackets", bracket(fiber, order, condition(open), "centered"));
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
            // The transpose, which the adjoint of a run applies.
            State v = vars.make_state(), JTv = vars.make_state();
            randomize(v, 7);
            J->apply_transpose(v, JTv);
            Real left = 0, right = 0;
            for (std::size_t i = 0; i < vars.size(); ++i) {
                PetscScalar s;
                VecDot(Jw[i].global_vec(), v[i].global_vec(), &s);
                left += PetscRealPart(s);
                VecDot(w[i].global_vec(), JTv[i].global_vec(), &s);
                right += PetscRealPart(s);
            }
            EXPECT_NEAR(left, right, 1e-11 * (Jw.norm2() * v.norm2() + 1));
        }
}

namespace {

/// The same velocity everywhere, balanced by the slope of the depth, through a box or a sector of a ring with four open sides.
void expect_balanced_flow_converges(const std::string& geometry, Real order, Real largest)
{
    for (const auto& [fiber, open] : std::vector<std::pair<std::string, std::string>>{
             {"adjoint-fiber", "central"}, {"velocity-gradient", "central"}, {"adjoint-fiber", "characteristic"},
             {"adjoint-fiber", "characteristic, open_values: faces"}})
        for (const int velocity_order : {2, 4}) {
            SCOPED_TRACE(fiber + " " + open + " order " + std::to_string(velocity_order));
            Config c = Config::load_string(kOpen);
            if (!geometry.empty()) c.set("mesh.geometry", geometry);
            c.set("mesh.boundaries", "{default: inflow}");
            c.set("model.poisson_brackets", bracket(fiber, velocity_order, ", coriolis: 1.0" + condition(open)));
            c.set("initial-conditions", "{name: zonal-flow, params: {profile: uniform, U0: 0.3, f0: 1.0, g: 1.0, H0: 3.0, diagonal: false}}");
            c.set("timestepping", "{method: rk4, cfl: 0.5, final_time: 0.5}");
            const auto e = errors(c, 12, "error_h");
            EXPECT_GT(std::log2(e[0] / e[1]), order) << e[0] << " " << e[1];
            EXPECT_LT(e[1], largest);
        }
}

} // namespace

TEST_F(LiePoissonOpen, BalancedFlowCrossesABoxAtSecondOrder) { expect_balanced_flow_converges("", 1.8, 3e-5); }

TEST_F(LiePoissonOpen, BalancedFlowCrossesAStretchedBoxAtSecondOrder)
{
    expect_balanced_flow_converges("{type: stretched, amplitude: 0.05}", 1.8, 6e-4);
}

// Through the rays the velocity across the face changes along the flow, and the first-order upwind values there show.
TEST_F(LiePoissonOpen, BalancedFlowCrossesASector) { expect_balanced_flow_converges("{type: annulus, radii: [1.0, 2.0], angles: [0, 90]}", 1.5, 2e-4); }

TEST_F(LiePoissonOpen, PatchEntersAndLeavesAtThirdOrder)
{
    // Across the corner of two sides. With the values of the cells the errors are of first order.
    for (const auto& [open, center] : std::vector<std::pair<std::string, std::string>>{{"central", "[-0.1, 0.0]"}, {"characteristic", "[1.6, 1.7]"}}) {
        SCOPED_TRACE(open + " from " + center);
        Config c = Config::load_string(kOpen);
        c.set("mesh.boundaries", "{default: {type: inflow, moving: true}}");
        c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, condition(open + ", open_values: faces")));
        c.set("initial-conditions.params", "{velocity: [0.6, 0.6], s0: 1.0, H0: 1.0, jump: 0.2, radius: 0.5, width: 0.2, center: " + center + "}");
        c.set("timestepping", "{method: ssprk3, cfl: 0.4, final_time: 0.8}");
        const auto e = errors(c, 24, "error_S");
        EXPECT_GT(std::log2(e[0] / e[1]), 2.3) << e[0] << " " << e[1];
        EXPECT_LT(e[1], 1e-4);
    }
}

TEST_F(LiePoissonOpen, ShocksLeaveThroughFacesWithTheirOwnValues)
{
    // A shock tube until its shock, its contact and its fast rarefaction are gone: no overshoot at the sides, positive pressures.
    for (const std::string open : {"central", "characteristic"}) {
        SCOPED_TRACE(open);
        Config c = Config::load_string(kGas);
        c.set("mesh.cells", "[100]");
        c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, condition(open + ", open_values: faces"), "weno3"));
        c.set("model.entropy", "{type: total-entropy}");
        c.set("model.metric_brackets", "[{type: viscous-regularization}]");
        c.set("initial-conditions", "{name: riemann, params: {x0: 0.5, left: {rho: 1.0, u: 0.75, p: 1.0}, right: {rho: 0.125, u: 0.0, p: 0.1}}}");
        c.set("timestepping", "{method: ssprk3, cfl: 0.3, final_time: 0.6}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto& sys = metriplectic(sim);
        declib::Form rho = sim.state()[sys.variables().index("rho")].copy();
        rho.scale(100);
        PetscReal low, high;
        VecMin(rho.global_vec(), nullptr, &low);
        VecMax(rho.global_vec(), nullptr, &high);
        EXPECT_GT(low, 0.1);
        EXPECT_LT(high, 1.001);
    }
}

TEST_F(LiePoissonOpen, VelocityGradientSaysWhichStencilWidthItNeeds)
{
    Config c = Config::load_string(kOpen);
    c.set("mesh.stencil_width", "1");
    c.set("model.poisson_brackets", "[{type: lie-poisson, momentum_advection: velocity-gradient}]");
    try {
        Simulation(PETSC_COMM_WORLD, c);
        ADD_FAILURE() << "accepted";
    } catch (const ConfigError& e) {
        EXPECT_NE(std::string(e.what()).find("mesh.stencil_width"), std::string::npos) << e.what();
    }
}

TEST_F(LiePoissonOpen, WavesLeaveThroughCharacteristicSides)
{
    // A round hump of 0.01 spreads and leaves. With `central` sides 0.0006 to 0.004 of it are still there after one and a half crossings.
    for (const std::string side : {"transmissive", "inflow"})
        for (const int order : {2, 4}) {
            SCOPED_TRACE(side + " order " + std::to_string(order));
            Config c = Config::load_string(kOpen);
            c.set("mesh.cells", "[32, 32]");
            c.set("mesh.boundaries", "{default: " + side + "}");
            c.set("model.poisson_brackets", bracket("adjoint-fiber", order, condition("characteristic")));
            c.set("initial-conditions", "{name: shallow-water-gaussian, params: {H0: 1.0, dh: 0.01, sigma: 0.2, c: 0.0, g: 1.0}}");
            c.set("timestepping", "{method: ssprk3, cfl: 0.5, final_time: 3.0}");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            const auto& sys = metriplectic(sim);
            declib::Form h = sim.state()[sys.variables().index("h")].copy();
            h.scale(256); // over the area of a cell
            declib::Form one = h.copy();
            one.fill(1);
            EXPECT_LT(difference(h, one), order == 2 ? 5e-4 : 2.5e-4);
            // At rest outside, the energy of a small wave can only leave.
            for (const auto& row : sim.history()) EXPECT_LT(row.get("boundary_energy_rate") - row.get("boundary_mass_rate_h"), 1e-6);
        }
}

TEST_F(LiePoissonOpen, AFastGasLeavesAndEntersThroughCharacteristicSides)
{
    // Faster than sound every wave of the inflow comes from outside and none at the outflow: a jump of the state passes.
    Config c = Config::load_string(kGas);
    c.set("mesh.boundaries", "{x-low: inflow, x-high: transmissive}");
    c.set("mesh.cells", "[64]");
    c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, condition("characteristic"), "weno3"));
    c.set("initial-conditions", "{name: riemann, params: {x0: 0.6, left: {rho: 1.0, u: 3.0, p: 1.0}, right: {rho: 1.1, u: 3.0, p: 1.0}}}");
    c.set("timestepping", "{method: ssprk3, cfl: 0.4, final_time: 0.6}");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& sys = metriplectic(sim);
    declib::Form rho = sim.state()[sys.variables().index("rho")].copy();
    rho.scale(64);
    declib::Form one = rho.copy();
    one.fill(1);
    EXPECT_LT(difference(rho, one), 1e-3);
}

TEST_F(LiePoissonOpen, SeventhOrderTransportIsStableWhereTheFlowEnters)
{
    // Through the corner of two inflow sides. Before the stencils of DecLib++ next to such a side kept to the upwind cells round-off
    // grew to 3 % within ten crossings.
    Config c = Config::load_string(kOpen);
    c.set("mesh.boundaries", "{default: inflow}");
    c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, "", "weno7-z"));
    c.set("initial-conditions.params", "{velocity: [0.6, 0.6], s0: 1.0, H0: 1.0, jump: 0.0, radius: 0.3, width: 0.12}");
    c.set("timestepping", "{method: ssprk3, cfl: 0.8, final_time: 30.0}");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    EXPECT_LT(sim.history().back().get("error_S"), 1e-11);
}

// With a Froude number of 0.66 the reconstructions of order 5 and more from downstream cells alone, in the first face behind the inflow,
// let waves of two cells grow to 4 to 9 % of S in the same time.
TEST_F(LiePoissonOpen, FastFlowStaysSteadyBehindAnInflow)
{
    for (const std::string scheme : {"weno5", "weno7-z"}) {
        SCOPED_TRACE(scheme);
        Config c = Config::load_string(kOpen);
        c.set("mesh", "{dim: 1, lengths: [1.0], periodic: false, stencil_width: 4, boundaries: {default: inflow}, geometry: {type: stretched, amplitude: 0.05}}");
        c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, condition("characteristic, open_values: faces"), scheme));
        c.set("initial-conditions.params", "{velocity: [0.66], s0: 1.0, H0: 1.0, jump: 0.0}");
        c.set("timestepping", "{method: ssprk3, cfl: 0.4, final_time: 3.4}");
        std::vector<Real> e;
        for (const int cells : {32, 64}) {
            c.set("mesh.cells", "[" + std::to_string(cells) + "]");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            e.push_back(sim.history().back().get("error_S"));
        }
        EXPECT_LT(e[0], 5e-3);
        EXPECT_GT(std::log2(e[0] / e[1]), 1.5) << e[0] << " " << e[1];
    }
}

TEST_F(LiePoissonOpen, OptionsOfOpenSidesAreChecked)
{
    const auto expect_error = [](const std::string& boundaries, const std::string& key, const std::string& value, const std::string& text, int width = 4) {
        Config c = Config::load_string(kOpen);
        c.set("mesh.boundaries", boundaries);
        c.set("mesh.stencil_width", std::to_string(width));
        c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, ", " + key + ": " + value, "centered"));
        try {
            Simulation(PETSC_COMM_WORLD, c);
            ADD_FAILURE() << "accepted " << key << ": " << value;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(key), std::string::npos) << e.what();
            EXPECT_NE(std::string(e.what()).find(text), std::string::npos) << e.what();
        }
    };
    expect_error("{default: transmissive}", "open_condition", "absorbing", "central or characteristic");
    expect_error("{default: slip-wall}", "open_condition", "characteristic", "transmissive or an inflow side");
    expect_error("{default: transmissive}", "open_values", "edges", "cells or faces");
    expect_error("{default: slip-wall}", "open_values", "faces", "transmissive or an inflow side");
    expect_error("{default: transmissive}", "open_values", "faces", "mesh.stencil_width >= 2", 1);
}

// Shallow water takes the characteristic condition and the values in the faces, if the stencils are wide enough.
TEST_F(LiePoissonOpen, LimitedStepsKeepTheirBoundsNextToOpenSides)
{
    // Sharp discs of a tracer and of buoyancy leave through the high sides, others enter through the low ones.
    const std::string limiter = bracket("adjoint-fiber", 2, ", coriolis: 0.7, step_limiter: {default: {bounds: local}, per_variable: {q: {bounds: positive}}}");
    for (const std::string boundaries : {"{default: transmissive}", "{default: {type: inflow, moving: true}}", "{default: {type: inflow, moving: true}, x-high: transmissive}"})
        for (const std::string method : {"{method: ssprk3, cfl: 0.6, num_steps: 30}",
                                         "{method: energy-conserving, cfl: 0.6, num_steps: 30, energy-conserving: {solver: sweeps, sweeps: 4, quadrature_points: 3}}"}) {
            SCOPED_TRACE(boundaries + " " + method);
            Config c = Config::load_string(kOpen);
            c.set("mesh.boundaries", boundaries);
            c.set("model.poisson_brackets", limiter);
            c.set("model.variables", "{tracers: [{name: q}]}");
            c.set("initial-conditions", "{name: buoyancy-patch, params: {velocity: [0.3, 0.2], s0: 1.0, H0: 1.0, jump: 0.3, radius: 0.3, width: "
                                        "0.02, center: [1.6, 1.6], tracers: {q: {shape: disc, center: [0.1, 0.2], radius: 0.3}}}}");
            c.set("timestepping", method);
            Simulation sim(PETSC_COMM_WORLD, c);
            StatsRow before, after;
            metriplectic(sim).statistics(0, sim.state(), before);
            sim.run();
            metriplectic(sim).statistics(0, sim.state(), after);
            EXPECT_GE(after.get("min_ratio_q"), 0);
            EXPECT_GE(after.get("min_ratio_S"), before.get("min_ratio_S") * (1 - 1e-10));
            EXPECT_LE(after.get("max_ratio_S"), before.get("max_ratio_S") * (1 + 1e-10));
        }
}

TEST_F(LiePoissonOpen, LimitedStageHasItsDerivativesAndIsTheBracketWithinTheBounds)
{
    for (const std::string boundaries : {"{default: transmissive}", "{default: inflow}"})
        for (const std::string bounds : {"local", "global, lower: 0.1, upper: 10.0"}) {
            SCOPED_TRACE(boundaries + " " + bounds);
            Config c = Config::load_string(kOpen);
            c.set("mesh.boundaries", boundaries);
            c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, ", step_limiter: {default: {bounds: " + bounds + "}}"));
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
            if (bounds != "local") {
                State rate = vars.make_state();
                sys.rhs(0, x0, rate);
                G.apply(x, y);
                for (std::size_t i = 0; i < vars.size(); ++i) {
                    declib::Form d = rate[i].copy();
                    d.axpy(-1, y[i]);
                    EXPECT_LT(vmax(d), 1e-10 * vmax(rate[i])) << vars[i].name;
                }
                continue;
            }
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
                for (std::size_t i = 0; i < vars.size(); ++i) error[i] = std::min(error[i], vmax(above[i]) / vmax(y[i]));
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

TEST_F(LiePoissonOpen, LimitedPatchEntersAndLeavesAccurately)
{
    for (const std::string start : {"[0.0, 0.3]", "[1.7, 1.5]"}) {
        std::vector<std::vector<Real>> e;
        for (const std::string extra : {"", ", step_limiter: {default: {bounds: local}}"}) {
            Config c = Config::load_string(kOpen);
            c.set("mesh.boundaries", "{default: {type: inflow, moving: true}}");
            c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, extra));
            c.set("initial-conditions.params.center", start);
            c.set("initial-conditions.params.width", "0.25");
            c.set("timestepping", "{method: ssprk3, cfl: 0.8, final_time: 1.0}");
            e.push_back(errors(c, 16, "error_S"));
        }
        EXPECT_GT(std::log2(e[1][0] / e[1][1]), 1.8) << start << " " << e[1][0] << " " << e[1][1];
        EXPECT_LT(e[1][1], 1.25 * e[0][1]) << start << " " << e[1][1] << " " << e[0][1];
    }
}

TEST_F(LiePoissonOpen, DefaultsOfShallowWaterAreThoseOfTheStudy)
{
    const auto rate = [](const std::string& more, int width) {
        Config c = Config::load_string(kOpen);
        c.set("mesh.stencil_width", std::to_string(width));
        c.set("model.poisson_brackets", bracket("adjoint-fiber", 2, more, "centered"));
        Simulation sim(PETSC_COMM_WORLD, c);
        const auto& sys = metriplectic(sim);
        State xdot = sys.variables().make_state();
        sys.rhs(0, rough_state(sys, sim.state(), 0.05, 3), xdot);
        return xdot;
    };
    for (const auto& [width, options] : std::vector<std::pair<int, std::string>>{{4, "characteristic, open_values: faces"}, {1, "characteristic"}}) {
        const State x = rate("", width), y = rate(condition(options), width), old = rate(condition("central"), width);
        for (std::size_t i = 0; i < x.size(); ++i) EXPECT_LT(difference(x[i], y[i]), 1e-13 * vmax(y[i])) << i;
        EXPECT_GT(difference(x[0], old[0]), 1e-4 * vmax(x[0]));
    }
}
