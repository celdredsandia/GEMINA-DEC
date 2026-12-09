// The Maxwell and moist thermal shallow water test problems (docs/developer/test-problems-plan.md):
// their initial conditions, exact solutions and the options they need. CTest runs this file on 1, 2
// and 4 ranks, so every mesh has at least 4 cells per axis on each rank.
#include <gtest/gtest.h>

#include <cmath>
#include <numbers>
#include <string>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/forcings/current_source.hpp"
#include "gemina/ic/maxwell_fields.hpp"
#include "gemina/ic/scalar_field.hpp"
#include "gemina/ic/shallow_water_fields.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/metriplectic.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

constexpr Real pi = std::numbers::pi_v<Real>;

class Problems : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

Config config_file(const std::string& rel) { return Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/" + rel); }

std::shared_ptr<const DecContext> context(const std::string& mesh) { return DecContext::create(PETSC_COMM_WORLD, Config::load_string(mesh)); }

Real at(const ScalarField& f, Real x, Real y)
{
    const Real p[2] = {x, y};
    return f(std::span<const Real>(p, 2));
}

Real run_error(Config c, const std::string& key)
{
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    return sim.history().back().get(key);
}

} // namespace

// ---------------------------------------------------------------- profiles and current time shapes

TEST(ProblemProfiles, ConeLinearAndPerAxisGaussian)
{
    auto ctx = context("{dim: 2, cells: [8, 8], lengths: [1.0, 2.0], periodic: [true, false]}");
    auto cone = make_scalar_field(Config::load_string("{shape: cone, center: [0.5, 1.0], radius: 0.5, amplitude: 2.0, background: 1.0}"), *ctx);
    EXPECT_NEAR(at(*cone, 0.5, 1.0), 3.0, 1e-14);
    EXPECT_NEAR(at(*cone, 0.5, 1.25), 2.0, 1e-14);
    EXPECT_NEAR(at(*cone, 0.5, 1.75), 1.0, 1e-14);
    auto lin = make_scalar_field(Config::load_string("{shape: linear, center: [0.0, 1.0], gradient: [0.0, 3.0], background: 2.0}"), *ctx);
    EXPECT_NEAR(at(*lin, 0.3, 1.5), 3.5, 1e-14);
    EXPECT_THROW(make_scalar_field(Config::load_string("{shape: linear, gradient: [1.0, 0.0]}"), *ctx), ConfigError);
    // widths: 0 is constant along that axis.
    auto g = make_scalar_field(Config::load_string("{shape: gaussian, center: [0.5, 1.0], widths: [0.1, 0.0]}"), *ctx);
    EXPECT_NEAR(at(*g, 0.5, 0.1), 1.0, 1e-14);
    EXPECT_NEAR(at(*g, 0.6, 1.9), std::exp(-1.0), 1e-14);
}

TEST(ProblemProfiles, CurrentTimeDerivativesMatchFiniteDifferences)
{
    auto ctx = context("{dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true}");
    for (const char* time : {"{shape: sine, frequency: 1.3, phase: 0.2, ramp: 0.4}", "{shape: ricker, center: 0.5, width: 0.2}",
                             "{shape: gaussian-pulse, center: 0.5, width: 0.2}"}) {
        const CurrentSource s = CurrentSource::parse(Config::load_string(std::string("{amplitude: 2.0, time: ") + time + "}"), *ctx);
        const Real h = 1e-4;
        for (Real t : {0.1, 0.37, 0.8}) {
            const Real d1 = (s.time_derivative(t + h, 0) - s.time_derivative(t - h, 0)) / (2 * h);
            const Real d2 = (s.time_derivative(t + h, 1) - s.time_derivative(t - h, 1)) / (2 * h);
            EXPECT_NEAR(s.time_derivative(t, 1), d1, 1e-6 * (1 + std::abs(d1))) << time << " t " << t;
            EXPECT_NEAR(s.time_derivative(t, 2), d2, 1e-6 * (1 + std::abs(d2))) << time << " t " << t;
        }
    }
    // A Ricker pulse moves no net charge: int g dt = 0.
    const CurrentSource r = CurrentSource::parse(Config::load_string("{time: {shape: ricker, center: 2.0, width: 0.2}}"), *ctx);
    Real sum = 0;
    for (int i = 0; i < 4000; ++i) sum += r.time_factor(i * 1e-3) * 1e-3;
    EXPECT_LT(std::abs(sum), 1e-10);
}

// ---------------------------------------------------------------- Maxwell

TEST_F(Problems, ElectrostaticPotentialIsExactlyStatic)
{
    // E = -d phi: dE = 0 on the grid, so nothing moves (X1); the flux discretization is not static.
    Config c = config_file("maxwell/electrostatic-equilibrium.yaml");
    c.set("timestepping.final_time", "0.5");
    c.set("output.stats_every", "1000");
    EXPECT_LT(run_error(c, "error_D"), 1e-13);
    c.set("initial-conditions.params.discretization", "flux");
    EXPECT_GT(run_error(c, "error_D"), 1e-4);
}

TEST_F(Problems, ChargeRelaxationAndUniformCurrentHaveOnlyTimeError)
{
    // X7 and X12: every edge decays (or charges) as the exact ODE, so only the time error is left.
    Config c = config_file("maxwell/charge-relaxation.yaml");
    c.set("timestepping.final_time", "0.1");
    EXPECT_LT(run_error(c, "error_D"), 1e-5);
    Config u = config_file("maxwell/uniform-current-conductor.yaml");
    u.set("mesh.cells", "[8, 8, 8]");
    u.set("timestepping.final_time", "0.5");
    Simulation sim(PETSC_COMM_WORLD, u);
    sim.run();
    const auto& row = sim.history().back();
    EXPECT_LT(row.get("error_D"), 1e-6);
    EXPECT_EQ(row.get("error_B"), 0.0);
    EXPECT_LT(std::abs(row.get("energy_balance")), 1e-12);
}

TEST_F(Problems, DampedCavityWithTheDiscreteWavenumberIsExactInSpace)
{
    // X10: the sampled cavity mode is an eigenvector of the discrete curl curl.
    Config c = config_file("maxwell/damped-cavity.yaml");
    c.set("mesh.cells", "[8, 8, 8]");
    c.set("timestepping.final_time", "0.4");
    EXPECT_LT(run_error(c, "error_D"), 1e-5);
}

TEST_F(Problems, LayeredCavityFindsTheEvanescentFundamental)
{
    // eps = 4 for x < 1/2: the lowest mode lies below the vacuum cutoff (w < pi), evanescent there.
    auto ctx = context("{dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: false}");
    const char* eps = "{shape: step, low: [0.0, 0.0, 0.0], high: [0.5, 1.0, 1.0], inside: 4.0, outside: 1.0}";
    LayeredCavity fundamental(ctx, Config::load_string(std::string("{epsilon: ") + eps + "}"));
    EXPECT_NEAR(fundamental.frequency(), 2.624532818065193, 1e-10);
    LayeredCavity second(ctx, Config::load_string(std::string("{epsilon: ") + eps + ", root: 2}"));
    EXPECT_NEAR(second.frequency(), 4.8573616132814355, 1e-9);
    // The same medium given from the other wall.
    LayeredCavity mirrored(ctx, Config::load_string("{epsilon: {shape: step, low: [0.5, 0.0, 0.0], high: [1.0, 1.0, 1.0], "
                                                    "inside: 4.0, outside: 1.0}}"));
    EXPECT_NEAR(mirrored.frequency(), fundamental.frequency(), 1e-10);
}

TEST_F(Problems, MaterialInterfacesConvergeAtSecondOrder)
{
    // X18: D = star_eps (edge integrals of E) at the jump; the dual-face flux of eps E would sample eps at
    // the jump and converge at order 1/2.
    Real err[2];
    for (int r = 0; r < 2; ++r) {
        Config c = config_file("maxwell/layered-cavity.yaml");
        const std::string n = std::to_string(8 << r);
        c.set("mesh.cells", "[" + n + ", " + n + ", 8]");
        c.set("timestepping.final_time", "0.25");
        err[r] = run_error(c, "error_D");
    }
    EXPECT_GT(std::log2(err[0] / err[1]), 1.8) << err[0] << " " << err[1];
}

// ---------------------------------------------------------------- shallow water

TEST_F(Problems, ZonalFlowIsInThermalBalance)
{
    // The sine jet: Phi = f0 U0 P / (2 pi) (1 - cos(2 pi y / P)), so eta = H0 + f0 U0 P / (2 pi g) cos(2 pi y / P).
    auto ctx = context("{dim: 2, cells: [8, 8], lengths: [2.8306e7, 2.0016e7], periodic: true}");
    ZonalFlow ic(ctx, Config::load_string("{profile: sine, H0: 3000.0, delta: 0.05}"));
    const Real f0 = 1.0313e-4, U0 = 20, P = 2.0016e7, g = 9.80616, H0 = 3000;
    for (Real y : {0.1e7, 0.73e7, 1.6e7}) {
        const Real eta = H0 + f0 * U0 * P / (2 * pi * g) * std::cos(2 * pi * y / P);
        EXPECT_NEAR(at(*ic.scalar("h"), 1e6, y), eta, 1e-9 * H0);
        EXPECT_NEAR(at(*ic.scalar("S"), 1e6, y), eta * g * (1 + 0.05 * H0 * H0 / (eta * eta)), 1e-9 * H0 * g);
    }
    EXPECT_TRUE(ic.has_exact_solution());
    // (eta^2 s)' = -2 eta f u, checked by central differences for the Galewsky jet on a beta plane.
    auto channel = context("{dim: 2, cells: [8, 8], lengths: [2.8306e7, 1.0008e7], periodic: [true, false]}");
    ZonalFlow jet(channel, Config::load_string("{profile: galewsky, beta: 1.6186e-11, y_ref: 5.004e6, H0: 1.0e4, delta: 0.05}"));
    const Real dy = 100;
    for (Real y : {4.0e6, 5.004e6, 6.1e6}) {
        auto e2s = [&](Real yy) {
            const Real h = at(*jet.scalar("h"), 0, yy);
            return h * at(*jet.scalar("S"), 0, yy);
        };
        const Real lhs = (e2s(y + dy) - e2s(y - dy)) / (2 * dy);
        InitialCondition::VectorFunction u;
        ASSERT_TRUE(jet.vector_field("u", 0, u));
        Scalar v[2];
        const Real p[2] = {0, y};
        u(std::span<const Real>(p, 2), std::span<Scalar>(v, 2));
        const Real f = 1.0313e-4 + 1.6186e-11 * (y - 5.004e6);
        const Real rhs = -2 * at(*jet.scalar("h"), 0, y) * f * PetscRealPart(v[0]);
        EXPECT_NEAR(lhs, rhs, 1e-6 * std::abs(rhs)) << y;
    }
    // A single jet on a doubly periodic f-plane has a non-periodic Phi.
    EXPECT_THROW(ZonalFlow(ctx, Config::load_string("{profile: galewsky}")), ConfigError);
    EXPECT_NO_THROW(ZonalFlow(ctx, Config::load_string("{profile: double-galewsky}")));
    EXPECT_THROW(ZonalFlow(ctx, Config::load_string("{profile: uniform, beta: 1.0e-11}")), ConfigError);
}

TEST_F(Problems, SteadyZonalFlowConvergesAtSecondOrder)
{
    Real err[2];
    for (int r = 0; r < 2; ++r) {
        Config c = config_file("shallow-water/moist-w2-periodic.yaml");
        const std::string n = std::to_string(16 << r);
        c.set("mesh.cells", "[" + n + ", " + n + "]");
        c.set("timestepping.dt", std::to_string(4800 >> r));
        c.set("timestepping.final_time", "38400");
        c.set("model.forcings", "[{type: three-way-physics, tau: " + std::to_string(4800 >> r) +
                                    ", q0: 0.007, H0: 3059.2, L: 10.0, initial_relative_humidity: 1.0}]");
        err[r] = run_error(c, "error_m");
    }
    EXPECT_GT(std::log2(err[0] / err[1]), 1.6) << err[0] << " " << err[1];
}

TEST_F(Problems, LakeAtRestVariantsBalanceTheirPressure)
{
    // s grad(h + b) + (h / 2) grad s = 0 for each variant, by central differences.
    auto ctx = context("{dim: 2, cells: [8, 8], lengths: [5.0e6, 5.0e6], periodic: true}");
    const std::string topo = "topography: {shape: gaussian, width: 5.0e5, amplitude: 150.0}";
    for (const std::string& params : {"{variant: a, " + topo + "}", std::string("{variant: b}"), "{variant: c, " + topo + "}"}) {
        LakeAtRest ic(ctx, Config::load_string(params));
        auto b = make_scalar_field(Config::load_string("{shape: gaussian, width: 5.0e5, amplitude: 150.0}"), *ctx);
        const bool flat = params.find("topography") == std::string::npos;
        auto h = [&](Real x, Real y) { return at(*ic.scalar("h"), x, y); };
        auto s = [&](Real x, Real y) { return at(*ic.scalar("S"), x, y) / h(x, y); };
        auto eta = [&](Real x, Real y) { return h(x, y) + (flat ? 0.0 : at(*b, x, y)); };
        const Real d = 10;
        for (Real x : {2.1e6, 2.6e6, 3.3e6}) {
            const Real y = 2.4e6;
            const Real res = s(x, y) * (eta(x + d, y) - eta(x - d, y)) / (2 * d) + 0.5 * h(x, y) * (s(x + d, y) - s(x - d, y)) / (2 * d);
            const Real scale = s(x, y) * std::abs(h(x + d, y) - h(x - d, y)) / (2 * d) + 1e-12;
            EXPECT_LT(std::abs(res), 1e-5 * scale + 1e-12) << params << " x " << x;
        }
        EXPECT_TRUE(ic.has_exact_solution());
    }
    EXPECT_THROW(LakeAtRest(ctx, Config::load_string("{variant: b, " + topo + "}")), ConfigError);
}

TEST_F(Problems, GeostrophicAdjustmentFourierSeriesMatchesTheBump)
{
    auto ctx = context("{dim: 2, cells: [8, 8], lengths: [1.0e7, 1.0e7], periodic: true}");
    GeostrophicAdjustment ic(ctx, Config::load_string("{epsilon: 0.01}"));
    ASSERT_TRUE(ic.has_exact_solution());
    InitialCondition::ScalarFunction h;
    ASSERT_TRUE(ic.scalar_at("h", 1e-9, h));
    for (Real x : {0.1e7, 0.45e7, 0.52e7}) {
        const Real p[2] = {x, 0.48e7};
        EXPECT_NEAR(h(std::span<const Real>(p, 2)), at(*ic.scalar("h"), x, 0.48e7), 1e-10 * 750);
    }
    // epsilon = 0.01: at these resolutions the spatial error dominates the O(epsilon^2) of the linearization.
    Real err[2];
    for (int r = 0; r < 2; ++r) {
        Config c = config_file("shallow-water/geostrophic-adjustment.yaml");
        const std::string n = std::to_string(32 << r);
        c.set("mesh.cells", "[" + n + ", " + n + "]");
        c.set("timestepping.final_time", "21600");
        err[r] = run_error(c, "error_m");
    }
    EXPECT_GT(std::log2(err[0] / err[1]), 1.6) << err[0] << " " << err[1];
    // No exact solution with moisture or a buoyancy anomaly.
    GeostrophicAdjustment thermal(ctx, Config::load_string("{buoyancy_amplitude: 0.01}"));
    EXPECT_FALSE(thermal.has_exact_solution());
}

TEST_F(Problems, MoistPhysicsConservesEquivalentBuoyancyAndStartsSaturated)
{
    // M4a with saturated vapour from the discrete cell means: the physics alone (no brackets) makes no
    // cloud, and S - beta2 Qv is conserved by physics and brackets together.
    Config c = config_file("shallow-water/thermal-lake-at-rest-a.yaml");
    c.set("mesh.cells", "[16, 16]");
    c.set("timestepping.final_time", "4000");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    const auto& h = sim.history();
    const Real eb0 = h.front().get("equivalent_buoyancy"), w0 = h.front().get("total_water");
    EXPECT_EQ(h.front().get("total_cloud"), 0.0);
    EXPECT_LT(std::abs(h.back().get("equivalent_buoyancy") - eb0), 1e-12 * std::abs(eb0));
    EXPECT_LT(std::abs(h.back().get("total_water") - w0), 1e-12 * w0);

    // At the start the physics tendency is zero in every cell: no cell is supersaturated.
    Config p = config_file("shallow-water/thermal-lake-at-rest-a.yaml");
    p.set("mesh.cells", "[16, 16]");
    Simulation start(PETSC_COMM_WORLD, p);
    const auto& sys = dynamic_cast<const MetriplecticSystem&>(start.system());
    State xdot = sys.variables().make_state();
    sys.rhs_terms(0, start.state(), xdot, sys.select_terms({"three-way-physics"}, "test"));
    EXPECT_EQ(xdot[sys.variables().index("Qc")].norm2(), 0.0);
    EXPECT_EQ(xdot[sys.variables().index("Qv")].norm2(), 0.0);
}
