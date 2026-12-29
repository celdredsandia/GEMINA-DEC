// The test problems of the thermal shallow water study in both forms: the steady thermal vortex on every kind of mesh, the
// same vortex carried by a uniform flow, the unstable vortex of arXiv:2411.08064, and a thin jet held by topography.
#include <gtest/gtest.h>

#include <array>
#include <cmath>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include <declib/solvers/eigen_solver.hpp>

#include "curl_form_case.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/eigen_run.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class ShallowWaterStudyCases : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const std::string kCurl = "type: curl-form", kLie = "type: lie-poisson, transport: {reconstruction: weno5}";
const std::string kRing = "periodic: [false, true], geometry: {type: annulus, radii: [1.0, 2.0], angles: [0, 360]}";

Config study_case(const std::string& bracket, Real f, const std::string& mesh, int nx, int ny, const std::string& ic)
{
    Config c = Config::load_string(kUnitBox);
    c.set("mesh", "{dim: 2, cells: [" + std::to_string(nx) + ", " + std::to_string(ny) + "], " + mesh + ", grid_mapping: twisted-on-primal}");
    c.set("model.poisson_brackets", "[{" + bracket + ", coriolis: " + std::to_string(f) + "}]");
    c.set("initial-conditions", ic);
    c.set("timestepping", "{method: ssprk3, cfl: 0.4, final_time: 0.2}");
    return c;
}

StatsRow last_row(const Config& c)
{
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    return sim.history().back();
}

std::string vortex(Real f, Real radius, const std::string& more = "")
{
    return "{name: thermal-vortex, params: {U0: 0.5, f: " + std::to_string(f) + ", s0: 10.0, H0: 1.0, radius: " + std::to_string(radius) + more + "}}";
}

} // namespace

TEST_F(ShallowWaterStudyCases, TheThermalVortexIsSteadyAtSecondOrder)
{
    struct Case {
        std::string mesh;
        Real f, radius;
        int along; // cells along axis 1 per cell along axis 0
        std::string more;
    };
    const std::vector<Case> cases{{"periodic: true", 5, 0.45, 1, ""},
                                  {"periodic: false", 5, 0.45, 1, ""},
                                  {"periodic: true, geometry: {type: stretched, amplitude: 0.1}", -5, 0.45, 1, ""},
                                  {kRing, 5, 4, 4, ""},
                                  {"periodic: true", 0, 0.45, 1, ", velocity: [1.0, 0.5]"}};
    for (const auto& k : cases)
        for (const auto& bracket : {kCurl, kLie}) {
            std::vector<Real> eh, eu;
            const int coarse = k.along == 1 ? 20 : 10; // the vortex around the ring is wider
            for (const int n : {coarse, 2 * coarse}) {
                Config c = study_case(bracket, k.f, k.mesh, n, k.along * n, vortex(k.f, k.radius, k.more));
                c.set("timestepping.final_time", "0.1");
                const auto row = last_row(c);
                eh.push_back(row.get("error_h"));
                eu.push_back(row.get(bracket == kCurl ? "error_v" : "error_m"));
            }
            const std::string what = k.mesh + k.more + " " + bracket + " " + std::to_string(eh[0]) + " " + std::to_string(eu[0]);
            EXPECT_GT(std::log2(eh[0] / eh[1]), 1.6) << what;
            EXPECT_GT(std::log2(eu[0] / eu[1]), 1.6) << what;
            EXPECT_LT(eh[1], 2e-3) << what;
        }
}

TEST_F(ShallowWaterStudyCases, TheUnstableVortexHasThePublishedFields)
{
    const Config c = study_case(kLie, 1, "origin: [-4.0, -4.0], lengths: [8.0, 8.0], periodic: true", 8, 8,
                                "{name: thermal-vortex, params: {profile: gaussian, U0: 0.1, f: 1.0, s0: 1.0, H0: 1.0, radius: 1.0, "
                                "perturbation: {amplitude: 0.01, waves: 4}}}");
    const Simulation sim(PETSC_COMM_WORLD, c);
    // (sim owns the mesh.)
    const std::shared_ptr<const DecContext> ctx(std::shared_ptr<void>(), &sim.context());
    const auto ic = InitialConditionRegistry::instance().create("thermal-vortex", "initial-conditions", ctx, c.child("initial-conditions").child("params"));
    EXPECT_FALSE(ic->has_exact_solution());
    InitialCondition::VectorFunction u;
    ASSERT_TRUE(ic->vector_field("u", 0, u));
    for (const auto& p : std::vector<std::array<Real, 2>>{{0.4, 0.2}, {-0.5, 0.3}, {0.1, -1.2}, {0, 0}}) {
        const Real r = std::hypot(p[0], p[1]), phi = std::atan2(p[1], p[0]), pi = std::acos(-1.0);
        const Real e = 0.01 * std::exp(-60 * (r - 0.5) * (r - 0.5)) * std::sin(6 * pi * (r - 0.5)) * std::cos(4 * phi);
        const Real b = 1 - 0.2 * (std::exp((1 - r * r) / 2) + 0.05 * std::exp(1 - r * r)) + e;
        const Real w = 0.1 * r * std::exp((1 - r * r) / 2);
        std::array<Scalar, 2> v{};
        u(p, v);
        EXPECT_NEAR(v[0], -w * std::sin(phi) + e, 1e-15);
        EXPECT_NEAR(v[1], w * std::cos(phi) + e, 1e-15);
        EXPECT_NEAR((*ic->scalar("h"))(p), 1 - e, 1e-15);
        EXPECT_NEAR((*ic->scalar("S"))(p), (1 - e) * b, 1e-14);
    }
}

TEST_F(ShallowWaterStudyCases, TopographyHoldsAThinJetAtUniformDepth)
{
    // c / U = 0.1. b = f U0 L / (2 pi g) cos(2 pi y / L) is the free surface, so h = H0.
    const Real U = 1, f = 5, g = 1, H = 0.01, amplitude = f * U / (2 * std::acos(-1.0) * g);
    for (const auto& bracket : {kCurl, kLie}) {
        std::vector<Real> eh;
        for (const int n : {16, 32}) {
            const std::string b = "{shape: sine, wavenumbers: [0, 1], phase: [1.5707963267948966, 1.5707963267948966], amplitude: " + std::to_string(amplitude) + "}";
            Config c = study_case(bracket, f, "periodic: true", n, n,
                                  "{name: zonal-flow, params: {profile: sine, U0: 1.0, f0: 5.0, g: 1.0, H0: 0.01, topography: " + b + "}}");
            c.set("model.hamiltonian.topography", b);
            c.set("timestepping.final_time", "0.1");
            Simulation sim(PETSC_COMM_WORLD, c);
            sim.run();
            EXPECT_NEAR(sim.history().front().get("min_h"), H, 1e-4 * H) << bracket;
            EXPECT_NEAR(sim.history().front().get("max_h"), H, 1e-4 * H) << bracket;
            eh.push_back(sim.history().back().get("error_h"));
        }
        EXPECT_GT(std::log2(eh[0] / eh[1]), 1.6) << bracket << " " << eh[0] << " " << eh[1];
    }
    // Topography that changes along the flow leaves no steady state.
    Config c = study_case(kCurl, f, "periodic: true", 8, 8,
                          "{name: zonal-flow, params: {profile: sine, U0: 1.0, f0: 5.0, H0: 100.0, topography: {shape: sine, wavenumbers: [1, 1]}}}");
    c.set("model.hamiltonian.topography", "{shape: sine, wavenumbers: [1, 1]}");
    c.set("timestepping", "{method: ssprk3, cfl: 0.4, num_steps: 1}");
    EXPECT_FALSE(last_row(c).contains("error_h"));
}

TEST_F(ShallowWaterStudyCases, ALakeOfUniformBuoyancyStaysAtRestOverAMountain)
{
    // The initial condition and the topography, both from profiles, balance on the grid.
    const std::string hill = "{shape: gaussian, amplitude: 0.2, width: 0.15, center: [0.4, 0.55]}";
    const std::string ring = "{shape: gaussian, amplitude: 0.2, width: 0.3, center: [1.2, 0.6]}";
    for (const std::string& bracket : {kCurl, std::string("type: curl-form, transport: {depth: weno5, buoyancy: weno5}"), kLie})
        for (const std::string& mesh : {std::string("periodic: true"), std::string("periodic: false"), kRing}) {
            const std::string& b = mesh == kRing ? ring : hill;
            Config c = study_case(bracket, 5, mesh, 12, mesh == kRing ? 48 : 12, "{name: lake-at-rest, params: {h0: 1.0, s0: 10.0, topography: " + b + "}}");
            c.set("model.hamiltonian.topography", b);
            c.set("timestepping", "{method: ssprk3, cfl: 0.4, num_steps: 10}");
            const StatsRow row = last_row(c);
            EXPECT_LT(row.get("kinetic_energy"), 1e-24) << bracket << " " << mesh;
            EXPECT_LT(row.get("error_h"), 1e-13) << bracket << " " << mesh;
        }
    Config dual = study_case(kCurl, 5, "periodic: false", 12, 12, "{name: lake-at-rest, params: {h0: 1.0, s0: 10.0, topography: " + hill + "}}");
    dual.set("mesh.grid_mapping", "straight-on-primal");
    dual.set("model.hamiltonian.topography", hill);
    dual.set("timestepping", "{method: ssprk3, cfl: 0.4, num_steps: 10}");
    EXPECT_LT(last_row(dual).get("kinetic_energy"), 1e-24);
}

TEST_F(ShallowWaterStudyCases, VorticesThatDoNotFitAreRefused)
{
    const auto refused = [](const std::string& mesh, const std::string& ic, const std::string& key) {
        try {
            Simulation sim(PETSC_COMM_WORLD, study_case(kCurl, 0, mesh, 16, 16, ic));
            ADD_FAILURE() << ic;
        } catch (const ConfigError& e) {
            EXPECT_NE(std::string(e.what()).find(key), std::string::npos) << e.what();
        }
    };
    refused("periodic: true", vortex(0, 0.6), "radius");
    refused("periodic: false", vortex(0, 0.4, ", center: [0.3, 0.5]"), "radius");
    refused("periodic: true", vortex(5, 0.4, ", velocity: [1.0, 0.0]"), "velocity");
    refused("periodic: false", vortex(0, 0.4, ", velocity: [1.0, 0.0]"), "velocity");
    refused("periodic: true", vortex(0, 0.4, ", perturbation: {}"), "perturbation");
    refused("periodic: true", vortex(200, 0.4), "U0");
    refused(kRing, vortex(0, 4, ", center: [0.1, 0.0]"), "center");
}

// lie-poisson with coriolis_force: balanced, the means of the pressure force in the Coriolis force.

TEST_F(ShallowWaterStudyCases, TheBalancedCoriolisForceDoesNoWork)
{
    using Case = std::pair<std::string, int>; // the mesh and the order of the velocities on the faces
    for (const auto& [mesh, order] : {Case{"periodic: true", 2}, {"periodic: false", 2}, {"periodic: true, geometry: {type: stretched, amplitude: 0.1}", 2}, {"dual cells", 2},
                                      {"periodic: true", 4}, {"periodic: false", 4}}) {
        const std::string balanced = "type: lie-poisson, transport: {reconstruction: weno5, velocity_order: " + std::to_string(order) + "}, coriolis_force: balanced";
        const bool dual = mesh == "dual cells";
        Config c = study_case(balanced, 5, dual ? "periodic: true" : mesh, 16, 16, vortex(5, 0.45, ", profile: gaussian, perturbation: {amplitude: 0.1, waves: 3}"));
        if (dual) c.set("mesh.grid_mapping", "straight-on-primal");
        // No factor closes the energy: it is constant because the force does no work.
        c.set("timestepping", "{method: energy-conserving, cfl: 0.4, num_steps: 4, energy-conserving: {solver: sweeps, sweeps: converged, "
                              "rtol: 1e-13, max_iterations: 200, quadrature_points: 6, close_energy: none}}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        const auto energy = [](const StatsRow& r) { return r.get("kinetic_energy") + r.get("potential_energy"); };
        const auto& h = sim.history();
        EXPECT_NEAR(energy(h.back()) / energy(h.front()), 1, 2e-12) << mesh << " order " << order;
        EXPECT_NEAR(h.back().get("mass_h") / h.front().get("mass_h"), 1, 1e-13) << mesh << " order " << order;
    }
}

TEST_F(ShallowWaterStudyCases, TheBalancedCoriolisForceIsSecondOrderAndBetterAtWalls)
{
    for (const auto& [mesh, along, radius] : {std::tuple<std::string, int, Real>{"periodic: false", 1, 0.45}, {kRing, 4, 4.0}}) {
        std::vector<Real> error;
        for (const int n : {along == 1 ? 20 : 10, along == 1 ? 40 : 20}) {
            Config c = study_case(kLie + ", coriolis_force: balanced", 5, mesh, n, along * n, vortex(5, radius));
            c.set("timestepping.final_time", "0.1");
            error.push_back(last_row(c).get("error_h"));
        }
        EXPECT_GT(std::log2(error[0] / error[1]), 1.6) << mesh;
    }
    // A jet along the walls of a channel: the pressure force and the Coriolis force have the same means there.
    const auto jet = [](const std::string& force, const std::string& order = "2") {
        Config c = study_case("type: lie-poisson, transport: {reconstruction: weno5, velocity_order: " + order + "}, coriolis_force: " + force, 5, "periodic: [true, false]", 24, 24,
                              "{name: zonal-flow, params: {profile: sine, U0: 0.5, f0: 5.0, g: 10.0, H0: 1.0}}");
        return last_row(c).get("error_m");
    };
    const Real reference = jet("balanced");
    EXPECT_LT(reference, 0.2 * jet("pointwise"));
    // So have they with velocities of order 4 on the faces.
    EXPECT_LT(jet("balanced", "4"), 1.5 * reference);
}

TEST_F(ShallowWaterStudyCases, TheBalancedCoriolisForceStopsTheGrowthOnAJet)
{
    if (!declib::EigenSolver::available()) GTEST_SKIP() << "DecLib++ without SLEPc";
    // The jet sin(2 pi y) over a bottom that keeps the depth uniform, with waves five times faster than the flow. The equations
    // have no growing disturbance.
    const auto rate = [](const std::string& force, const std::string& order = "2") {
        const std::string b = "{shape: sine, wavenumbers: [0, 1], phase: [1.5707963267948966, 1.5707963267948966], amplitude: 0.06366197723675814}";
        Config c = Config::load_string(
            "mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true, grid_mapping: twisted-on-primal}\n"
            "model:\n"
            "  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered, velocity_order: " + order + "}, coriolis: 10.0, coriolis_force: " + force + "}]\n"
            "  hamiltonian: {type: thermal-shallow-water, topography: " + b + "}\n"
            "initial-conditions: {name: zonal-flow, params: {profile: sine, U0: 1.0, H0: 1.0, g: 25.0, f0: 10.0, topography: " + b + "}}\n"
            "eigen: {count: 1, which: fastest-growing, write_modes: false}\n");
        EigenRun run(PETSC_COMM_WORLD, c);
        run.run();
        return run.history().back().get("growth_rate");
    };
    EXPECT_GT(rate("pointwise"), 0.25);
    EXPECT_LT(rate("balanced"), 0.02);
    EXPECT_GT(rate("pointwise", "4"), 0.25);
    EXPECT_LT(rate("balanced", "4"), 0.03);
}

TEST_F(ShallowWaterStudyCases, TheCoriolisForceIsBalancedByDefault)
{
    // The state after a few steps, with the default and with each of the options.
    const auto end = [](const std::string& option, const std::string& mesh) {
        Config c = study_case(kLie + option, 5, mesh, 16, 16, vortex(5, 0.45));
        c.set("timestepping", "{method: ssprk3, cfl: 0.4, num_steps: 3}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        return sim.state()[sim.system().variables().index("m")].copy();
    };
    for (const std::string mesh : {"periodic: true", "periodic: false"}) {
        const declib::Form m = end("", mesh);
        EXPECT_EQ(difference(m, end(", coriolis_force: balanced", mesh)), 0) << mesh;
        EXPECT_GT(difference(m, end(", coriolis_force: pointwise", mesh)), 1e-6 * vmax(m)) << mesh;
    }
    // The dual cells of a uniform periodic grid are its cells moved by half a cell: the force is the same.
    const auto jet_error = [](const std::string& mapping, const std::string& force) {
        Config c = study_case(kLie + ", coriolis_force: " + force, 5, "periodic: true", 24, 24,
                              "{name: zonal-flow, params: {profile: sine, U0: 0.5, f0: 5.0, g: 10.0, H0: 1.0}}");
        c.set("mesh.grid_mapping", mapping);
        return last_row(c).get("error_m");
    };
    const Real primal = jet_error("twisted-on-primal", "balanced");
    EXPECT_NEAR(jet_error("straight-on-primal", "balanced") / primal, 1, 0.02);
    EXPECT_LT(primal, 0.7 * jet_error("twisted-on-primal", "pointwise"));
    // Open boundaries have no balanced force: the default is pointwise there.
    const std::string open = "periodic: false, boundaries: {default: transmissive}";
    EXPECT_EQ(difference(end("", open), end(", coriolis_force: pointwise", open)), 0);
}

TEST_F(ShallowWaterStudyCases, TheCoriolisForceOptionIsChecked)
{
    const auto build = [](const std::string& bracket, const std::string& mesh) {
        Simulation sim(PETSC_COMM_WORLD, study_case(bracket, 5, mesh, 16, 16, vortex(5, 0.45)));
    };
    EXPECT_THROW(build(kLie + ", coriolis_force: averaged", "periodic: true"), ConfigError);
    EXPECT_THROW(build(kLie + ", coriolis_force: balanced", "periodic: false, boundaries: {default: transmissive}"), ConfigError);
    Config none = study_case(kLie, 0, "periodic: true", 16, 16, vortex(0, 0.45));
    none.set("model.poisson_brackets", "[{" + kLie + ", coriolis_force: balanced}]");
    EXPECT_THROW(Simulation(PETSC_COMM_WORLD, none), ConfigError);
}
