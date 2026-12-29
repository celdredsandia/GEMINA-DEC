// The keys of a transport block: every reconstruction, and the bounds of 0-forms and densities.
#include <gtest/gtest.h>

#include <map>

#include "advection_case.hpp"
#include "gemina/models/prescribed_advection.hpp"
#include "gemina/time/butcher_rk.hpp"

using namespace gemina;
using namespace gemina::advection_test;

namespace {

class AdvectionSchemes : public Advection {};

std::string scheme_name(const std::string& transport)
{
    return make_transport_scheme(Config::load_string("{" + transport + "}"))->name();
}

/// A square of ones on a background of one, carried across a 2D box: values outside [1, 2] are errors.
Case square(int degree, const std::string& reconstruction, const std::string& extra)
{
    Case c;
    c.dim = 2;
    c.cells = 24;
    c.degree = degree;
    c.orientation = degree ? "twisted" : "straight";
    c.reconstruction = reconstruction;
    c.transport_extra = extra;
    c.profile = "{shape: step, low: [0.25, 0.25], high: [0.75, 0.75], inside: 2, outside: 1}";
    c.velocity = "{type: uniform, value: [1.0, 0.7]}";
    c.cfl = 0.4;
    c.final_time = 0.15;
    return c;
}

/// How far the run leaves the range of the initial values.
Real excursion(const Case& c)
{
    std::unique_ptr<Simulation> sim;
    const StatsRow& last = run(c, c.cells, sim);
    return std::max(last.get("undershoot_q"), last.get("overshoot_q"));
}

/// Expects a ConfigError whose text holds @p text.
void refuses(const Case& c, const std::string& text)
{
    try {
        Simulation sim(PETSC_COMM_WORLD, c.config(c.cells));
        ADD_FAILURE() << "accepted: " << c.reconstruction << c.transport_extra;
    } catch (const ConfigError& e) {
        EXPECT_NE(std::string(e.what()).find(text), std::string::npos) << e.what();
    }
}

} // namespace

TEST_F(AdvectionSchemes, VelocityOrderIsFourWhereItCanBe)
{
    const auto order = [](const Case& c) {
        Config::clear_defaults_used();
        Simulation sim(PETSC_COMM_WORLD, c.config(16));
        for (const auto& [key, value] : Config::defaults_used())
            if (key == "model.transport.velocity_order") return value.as<int>();
        return 0;
    };
    Case c;
    c.dim = 2;
    c.degree = 2;
    c.orientation = "twisted";
    c.reconstruction = "centered";
    EXPECT_EQ(order(c), 4);
    Case set = c;
    set.transport_extra = ", velocity_order: 2";
    EXPECT_EQ(order(set), 0); // not a default
    Case skew = c;
    skew.transport_extra = ", lie_form: skew";
    EXPECT_EQ(order(skew), 2);
    Case density = c;
    density.velocity_extra = ", density: {shape: sine, background: 2}";
    EXPECT_EQ(order(density), 2);
    density.transport_extra = ", density_order: 4";
    EXPECT_EQ(order(density), 4);
    Case open = c;
    open.boundaries = "{default: {type: inflow, moving: true}}";
    EXPECT_EQ(order(open), 2);
    open.mesh_extra = ", stencil_width: 4";
    EXPECT_EQ(order(open), 4);
    open.bundle = "bundle: cotangent";
    open.profile = "{fiber: [{shape: sine}, {shape: sine}]}";
    open.representation = "vector";
    open.transport_extra = ", fiber_term: adjoint";
    EXPECT_EQ(order(open), 2);
}

TEST_F(AdvectionSchemes, VelocityOrderLimitsTheOrderInAFlowWithShear)
{
    // A density in a vortex: the sixth-order reconstruction is second order with a velocity of order 2.
    Case c;
    c.dim = 2;
    c.degree = 2;
    c.orientation = "twisted";
    c.velocity = "{type: vortex}";
    c.profile = "{shape: gaussian, center: [0.5, 0.65], width: 0.12}";
    c.reconstruction = "centered6";
    c.method = "ssprk104";
    c.cfl = 0.8;
    const Real by_default = l2_error(c, 64);
    c.transport_extra = ", velocity_order: 2";
    EXPECT_LT(by_default, l2_error(c, 64) / 2);
}

TEST_F(AdvectionSchemes, EveryNameBuildsItsScheme)
{
    // The name without the mark of the bounds along one axis, the default here (DecLib++'s is the star, which has no mark).
    const auto plain_name = [](const std::string& keys) {
        std::string name = scheme_name(keys);
        const std::string mark = "-ratio-axis";
        const auto at = name.find(mark);
        EXPECT_NE(at, std::string::npos) << name;
        return at == std::string::npos ? name : name.erase(at, mark.size());
    };
    const std::map<std::string, std::string> names{
        {"centered", "centered"},       {"centered4", "centered4"},   {"centered6", "centered6"},
        {"upwind", "upwind"},           {"weno3", "weno3"},           {"weno5", "weno5"},
        {"weno5-z", "weno5-z"},         {"weno7-z", "weno7-z"},       {"weno5-z-bvd", "weno5-z-bvd"},
        {"teno6", "teno6"},             {"mc", "limited-mc"},         {"koren", "limited-koren"},
        {"superbee", "limited-superbee"}, {"mp5", "mp5"},             {"ppm", "ppm"}};
    for (const auto& [key, name] : names) EXPECT_EQ(plain_name("reconstruction: " + key), "extrusion-" + name);
    for (const char* key : {"centered", "upwind", "weno3", "weno5", "weno5-z"})
        EXPECT_EQ(plain_name(std::string("stencil: block, reconstruction: ") + key), std::string("extrusion-") + key + "-block");
    EXPECT_EQ(plain_name("stencil: block, reconstruction: barth-jespersen"), "extrusion-limited-barth-jespersen-block");
    EXPECT_EQ(plain_name("reconstruction: mp5, geometric_carrier: true"), "extrusion-mp5-geometric");
    EXPECT_EQ(plain_name("reconstruction: mp5, bound: monotone"), "extrusion-mp5-monotone");
    EXPECT_EQ(plain_name("reconstruction: mp5, bound: smooth-extrema"), "extrusion-mp5-monotone-smooth");
    EXPECT_EQ(scheme_name("reconstruction: weno5, ratio_bounds: smooth-extrema, ratio_neighbourhood: star"),
              "extrusion-weno5-ratio-smooth");
}

TEST_F(AdvectionSchemes, BadCombinationsAreConfigErrors)
{
    for (const char* bad : {"reconstruction: weno9", "stencil: sector", "reconstruction: mc, stencil: block",
                            "reconstruction: barth-jespersen", "reconstruction: mp5, stencil: block",
                            "reconstruction: centered4, bound: monotone", "bound: negative", "ratio_bounds: strict",
                            "ratio_neighbourhood: ring", "reconstruction: weno5-z, weno_epsilon: 0.1",
                            // the keys of prescribed-advection alone
                            "reconstruction: weno5, density_bounds: {lower: 0}", "reconstruction: weno5, flux_limiter: {lower: 0}"})
        EXPECT_THROW((void)scheme_name(bad), ConfigError) << bad;
    EXPECT_NO_THROW((void)scheme_name("reconstruction: weno5-z, stencil: block, weno_epsilon: 0.1"));
}

TEST_F(AdvectionSchemes, HighOrderReconstructionsReachTheirOrder)
{
    // {reconstruction, lowest rate from 16 to 32 cells}; densities at a small step, so that space errors dominate.
    const std::vector<std::pair<std::string, Real>> schemes{{"centered4", 3.7}, {"centered6", 5.6}, {"weno5-z", 4.6},
                                                            {"teno6", 5.4},     {"mp5", 4.6},       {"ppm", 3.4},
                                                            {"weno7-z", 6.0}};
    for (const auto& [rec, order] : schemes) {
        Case c;
        c.cells = 16;
        c.degree = 1;
        c.orientation = "twisted";
        c.reconstruction = rec;
        c.method = "rk4";
        c.cfl = 0.1;
        c.mesh_extra = ", stencil_width: 4";
        EXPECT_GT(rate(c), order) << rec;
    }
}

TEST_F(AdvectionSchemes, Weno5ZIsTheDefaultOfThisModelOnly)
{
    for (int k : {0, 2}) {
        Case c = square(k, "weno5-z", "");
        c.final_time = 0.5;
        const Real named = l2_error(c, c.cells);
        c.reconstruction = "";
        EXPECT_EQ(l2_error(c, c.cells), named) << k;
        c.reconstruction = "upwind";
        EXPECT_GT(l2_error(c, c.cells), 1.1 * named) << k;
    }
    refuses(square(2, "", ", lie_form: skew"), "centered");
    Case thin = square(2, "", "");
    thin.mesh_extra = ", stencil_width: 2";
    refuses(thin, "mesh.stencil_width");
    EXPECT_EQ(scheme_name("stencil: pencil"), scheme_name("reconstruction: upwind")); // the block of a bracket
}

TEST_F(AdvectionSchemes, HalosTooThinNameTheKey)
{
    Case c = square(2, "weno7-z", "");
    c.mesh_extra = ", stencil_width: 3";
    refuses(c, "mesh.stencil_width");
    c.mesh_extra = ", stencil_width: 4";
    EXPECT_NO_THROW(Simulation(PETSC_COMM_WORLD, c.config(c.cells)));
}

TEST_F(AdvectionSchemes, BoundsOfZeroFormsKeepTheirRange)
{
    // The bound of a 0-form holds for kappa * dt * sum |u| / h <= 1: 2 * 0.4.
    EXPECT_GT(excursion(square(0, "weno5", "")), 1e-3);
    EXPECT_LT(excursion(square(0, "weno5", ", bound: monotone")), 1e-13);
    EXPECT_LT(excursion(square(0, "mp5", ", bound: monotone")), 1e-13);
    // Strict at jumps, open at resolved extrema.
    EXPECT_LT(excursion(square(0, "weno5", ", bound: smooth-extrema")), 1e-3);
}

TEST_F(AdvectionSchemes, BoundsOfDensitiesKeepTheirRange)
{
    EXPECT_GT(excursion(square(2, "weno5", "")), 1e-3);
    EXPECT_LT(excursion(square(2, "weno5", ", density_bounds: {rule: local}")), 1e-13);
    EXPECT_LT(excursion(square(2, "superbee", ", density_bounds: {rule: local, neighbourhood: star}")), 1e-13);
    EXPECT_LT(excursion(square(2, "weno5", ", density_bounds: {lower: 1, upper: 2, rule: global}")), 1e-13);
    EXPECT_LT(excursion(square(2, "weno5", ", density_bounds: {lower: 1, upper: 2, rule: smooth-extrema}")), 1e-13);
}

TEST_F(AdvectionSchemes, FluxLimiterKeepsTheRangeOfEveryEulerStep)
{
    const std::string local = ", flux_limiter: {rule: local}";
    Case c = square(2, "weno5", local);
    c.cfl = 0.8;
    EXPECT_LT(excursion(c), 1e-13);
    // The stages of SSPRK(4,3) are Euler steps of half its step, those of SSPRK(10,4) of a sixth.
    c.method = "ssprk43";
    c.cfl = 1.6;
    EXPECT_LT(excursion(c), 1e-13);
    c.method = "ssprk104";
    c.cfl = 3.0;
    EXPECT_LT(excursion(c), 1e-13);
    c = square(2, "mp5", ", flux_limiter: {lower: 1, upper: 2, rule: global}");
    EXPECT_LT(excursion(c), 1e-13);
    // Mass is conserved whatever the limiter does.
    std::unique_ptr<Simulation> sim;
    run(c, c.cells, sim);
    EXPECT_NEAR(sim->history().back().get("mass_q"), sim->history().front().get("mass_q"), 1e-13);
}

TEST_F(AdvectionSchemes, MethodsOfEulerStepsAreKnown)
{
    for (const char* m : {"euler", "ssprk2", "ssprk3", "ssprk43", "ssprk104", "ssprk52", "ssprk93"})
        EXPECT_TRUE(ButcherRK(tableau(m)).steps_by_euler()) << m;
    for (const char* m : {"rk4", "kinnmark-gray-s5-p3"}) EXPECT_FALSE(ButcherRK(tableau(m)).steps_by_euler()) << m;
}

TEST_F(AdvectionSchemes, BoundsOnOtherFormsAreRefused)
{
    refuses(square(0, "weno5", ", bound: positive"), "densities");
    refuses(square(2, "weno5", ", bound: monotone"), "0-forms");
    refuses(square(0, "weno5", ", density_bounds: {lower: 0}"), "densities");
    refuses(square(0, "weno5", ", flux_limiter: {lower: 0}"), "densities");
    refuses(square(0, "weno5", ", geometric_carrier: true"), "scalar 2-forms");
    Case c = square(1, "weno5", ", bound: monotone");
    refuses(c, "0-forms");
    refuses(square(2, "weno5", ", bound: positive, density_bounds: {lower: 0}"), "density_bounds");
    refuses(square(2, "weno5", ", bound: positive, flux_limiter: {lower: 0}"), "both bound");
    refuses(square(2, "weno5", ", ratio_bounds: global, density_bounds: {lower: 0}"), "density_bounds.rule");
    refuses(square(2, "weno5", ", density_bounds: {lower: 1, upper: 0}"), "lower < upper");
    refuses(square(2, "weno5", ", density_bounds: {rule: global}"), "lower or upper");
    refuses(square(2, "centered", ", density_bounds: {lower: 0}"), "upwind-biased");
    refuses(square(2, "weno5", ", flux_limiter: {neighbourhood: axis}"), "neighbourhood");
    c = square(2, "weno5", ", flux_limiter: {lower: 0}");
    c.representation = "vector";
    refuses(c, "representation: flux");
    c = square(2, "weno5", ", flux_limiter: {lower: 0}");
    c.method = "rk4";
    refuses(c, "Euler steps");
    c.method = "sdirk2";
    refuses(c, "Euler steps");
    c = square(2, "centered", ", lie_form: skew, flux_limiter: {lower: 0}");
    refuses(c, "flux_limiter");
}
