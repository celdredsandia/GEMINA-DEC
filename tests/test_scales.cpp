// Runs in scaled variables (the `scales` block): the same solution, statistics and files as in the
// configuration's units, and the same derivatives of the tendency. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <sstream>

#include <petscvec.h>
#include <yaml-cpp/yaml.h>

#include "curl_form_case.hpp"
#include "declib/declib.hpp"
#include "fingerprints.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/io/output_frame.hpp"
#include "gemina/system/components.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class ScaledRun : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const char* const kLiePoisson = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: weno3}, coriolis: 6.147e-5}]
  hamiltonian: {type: thermal-shallow-water}
initial-conditions: {name: double-vortex, params: {f: 6.147e-5}}
timestepping: {method: ssprk3, dt: 512.0, num_steps: 5}
)";

/// Scales of no special values around the size of the initial state of @p c, with a Froude number of 0.3.
std::string scales_for(const Config& c)
{
    const Simulation sim(PETSC_COMM_WORLD, c.clone());
    const auto& vars = sim.system().variables();
    const State& x = const_cast<Simulation&>(sim).state();
    const Real volume = total(sim.context().cell_volumes());
    const Real h = total(x[vars.index("h")]) / volume, S = total(x[vars.index("S")]) / volume;
    std::ostringstream s;
    s.precision(17);
    s << "{length: " << 0.37 * sim.context().lengths()[0] << ", depth: " << 1.3 * h << ", buoyancy: " << 0.7 * S / h
      << ", froude: 0.3}";
    return s.str();
}

/// Divide (or multiply, with @p back) the components of @p x by the size of their unit times @p extra.
void rescale(declib::MultiForm& x, const System& sys, const Unit& extra, bool back = false)
{
    const auto& vars = sys.variables();
    for (std::size_t i = 0; i < x.size(); ++i) {
        const Real s = vars.context().size(coefficient_unit(vars[i]) * extra);
        x[i].scale(back ? s : 1 / s);
    }
}

/// The values of @p x in the state space of @p sys, which has the same layout.
State moved(const State& x, const System& sys)
{
    State y = sys.variables().make_state();
    for (std::size_t i = 0; i < x.size(); ++i) VecCopy(x[i].global_vec(), y[i].global_vec());
    return y;
}

/// The largest over the components of ||a - b|| / ||b||.
Real distance(const State& a, const State& b)
{
    Real worst = 0;
    for (std::size_t i = 0; i < a.size(); ++i) {
        declib::Form d = b[i].copy();
        VecAXPY(d.global_vec(), -1.0, a[i].global_vec());
        const Real n = b[i].norm2();
        worst = std::max(worst, n > 0 ? d.norm2() / n : d.norm2());
    }
    return worst;
}

/// The two runs of @p c: in its own units, and with @p scales.
struct Pair {
    std::unique_ptr<Simulation> plain, scaled;
    Pair(const Config& c, const std::string& scales)
    {
        plain = std::make_unique<Simulation>(PETSC_COMM_WORLD, c.clone());
        Config s = c.clone();
        s.set("scales", scales);
        scaled = std::make_unique<Simulation>(PETSC_COMM_WORLD, s);
    }
    [[nodiscard]] State result() const // of the scaled run, in the configuration's units
    {
        State y = scaled->state().copy();
        rescale(y, scaled->system(), Unit::one(), true);
        return moved(y, plain->system());
    }
};

/// The tendencies of both runs at one generic state near the initial one, and how much round-off changes them.
void expect_same_tendency(const Config& c)
{
    const Pair p(c, scales_for(c));
    // DecLib++ differentiates a mapping by differences, whose round-off depends on the size of the coordinates.
    EXPECT_LT(distance(p.result(), p.plain->state()), c.child("mesh").has("geometry") ? 1e-10 : 1e-13);
    const System &sys = p.plain->system(), &hat = p.scaled->system();
    State x = p.plain->state().copy();
    perturb_generic(x, 3);
    State y = moved(x, hat);
    rescale(y, hat, Unit::one());
    State f = sys.variables().make_state(), g = hat.variables().make_state(), f2 = f.copy();
    sys.rhs(0, x, f);
    hat.rhs(0, y, g);
    rescale(g, hat, Unit::one() / Unit::time(), true);
    State x2 = x.copy();
    perturb_generic(x2, 5, 1e-15);
    sys.rhs(0, x2, f2);
    EXPECT_LT(distance(moved(g, sys), f), std::max(1e-11, 30 * distance(f2, f)));
    const Real c0 = sys.max_wavespeed(0, x), c1 = hat.max_wavespeed(0, y) * hat.variables().context().size(Unit::velocity());
    EXPECT_NEAR(c1 / c0, 1, 1e-12);
}

/// Both histories, statistic by statistic.
void expect_same_history(const Pair& p, Real tol)
{
    const auto &a = p.plain->history(), &b = p.scaled->history();
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t r = 0; r < a.size(); ++r) {
        ASSERT_EQ(a[r].entries().size(), b[r].entries().size());
        for (std::size_t i = 0; i < a[r].entries().size(); ++i) {
            const auto& [name, v] = a[r].entries()[i];
            EXPECT_EQ(name, b[r].entries()[i].first);
            const Real w = b[r].entries()[i].second;
            if (name.find("solver_residual") != name.npos || name.find("solver_iterations") != name.npos) continue; // of the solver's own variables
            // On faces next to cells without condensate the factor is 0 or 1 by the sign of a round-off.
            if (name.find("mean_limiter_theta_Qc") != name.npos || name.find("mean_limiter_theta_Qr") != name.npos) continue;
            if (name.rfind("error_", 0) == 0) continue; // cancellations: compared where they are large
            // Totals that may be zero up to round-off: relative to the size of what is summed.
            const DecContext& ctx = p.scaled->context();
            Real size = std::abs(v);
            if (name == "energy_change" || name.find("energy_closure") != name.npos) size = 1;
            // Clouds form from the small excess of the vapour over saturation, and carry its round-off.
            if (name == "total_cloud" || name == "total_rain" || name == "mass_Qc" || name == "mass_Qr")
                size = std::max(size, a[r].get("total_water"));
            if (name.rfind("wall_circulation", 0) == 0) size = std::max(size, ctx.size(Unit::velocity() * Unit::length()));
            if (name.rfind("baroclinic_wall_source", 0) == 0) size = std::max(size, ctx.size(Unit::velocity() * Unit::velocity()));
            if (name.rfind("boundary_", 0) == 0) size = std::max(size, a[r].get("mass_h") / ctx.size(Unit::time()));
            EXPECT_NEAR(w, v, tol * std::max(size, 1e-300)) << name << " row " << r;
        }
    }
}

/// Three steps of both runs, with their statistics.
void expect_same_steps(const Config& c)
{
    Config three = c.clone();
    three.set("timestepping.final_time", "null");
    three.set("timestepping.num_steps", "3");
    const Pair p(three, scales_for(three));
    p.plain->run();
    p.scaled->run();
    // The clouds against the vapour they form from, whose round-off they carry.
    State a = p.result(), b = p.plain->state().copy();
    const auto& vars = p.plain->system().variables();
    const Real vapour = b[vars.index("Qv")].norm2();
    for (std::size_t i = 0; i < b.size(); ++i) {
        const Real size = vars[i].name == "Qc" || vars[i].name == "Qr" ? vapour : b[i].norm2();
        VecAXPY(a[i].global_vec(), -1.0, b[i].global_vec());
        EXPECT_LE(a[i].norm2(), 1e-9 * size) << vars[i].name;
    }
    expect_same_history(p, 1e-9);
}

} // namespace

// ---------------------------------------------------------------- configuration

TEST_F(ScaledRun, ReadsTheBlock)
{
    const Config model = Config::load_string(kLiePoisson).child("model");
    const auto s = Scales::create(Config::load_string("{length: 8.0, depth: 4.0, buoyancy: 2.0, velocity: 0.5}"), model, 2);
    EXPECT_EQ(s->size(Unit::length()), 8);
    EXPECT_EQ(s->size(Unit::time()), 16);
    EXPECT_EQ(s->size(Unit::value("S")), 8);
    EXPECT_EQ(s->size(Unit::value("m")), 2);
    EXPECT_EQ(s->size(Unit::value("some-tracer")), 1);
    EXPECT_EQ(s->size(Unit::energy()), 4 * 0.25 * 64);
    EXPECT_EQ(s->size(Unit::value("h") / Unit::length(2)), 4.0 / 64);
    EXPECT_EQ(s->potential_factor(), 32);
    EXPECT_THROW((void)s->size(Unit()), Error);
    EXPECT_FALSE((Unit() * Unit::length()).known());
    // The default velocity is the wave speed; froude sets it relative to that.
    EXPECT_EQ(Scales::create(Config::load_string("{length: 1.0, depth: 3.0, buoyancy: 7.0}"), model, 2)->potential_factor(), 1);
    const auto fr = Scales::create(Config::load_string("{length: 1.0, depth: 4.0, buoyancy: 4.0, froude: 0.5}"), model, 2);
    EXPECT_EQ(fr->size(Unit::velocity()), 2);
    EXPECT_EQ(fr->potential_factor(), 4);
}

TEST_F(ScaledRun, RefusesWhatItCannotScale)
{
    const std::string good = "{length: 1.0e6, depth: 750.0, buoyancy: 9.8}";
    const auto path_of = [](const Config& c) -> std::string {
        try {
            (void)make_run(PETSC_COMM_WORLD, c);
        } catch (const ConfigError& e) {
            return e.path();
        }
        return "accepted";
    };
    const auto with = [](const std::string& key, const std::string& value) {
        Config c = Config::load_string(kLiePoisson);
        c.set("scales", "{length: 1.0e6, depth: 750.0, buoyancy: 9.8}");
        c.set(key, value);
        return c;
    };
    EXPECT_EQ(path_of(with("output.units", "physical")), "accepted");
    EXPECT_EQ(path_of(with("output.units", "metric")), "output.units");
    EXPECT_EQ(path_of(with("scales", "{length: 1.0e6, depth: 750.0}")), "scales.buoyancy");
    EXPECT_EQ(path_of(with("scales.depth", "-1.0")), "scales.depth");
    EXPECT_EQ(path_of(with("scales.pressure", "1.0")), "scales.pressure");
    EXPECT_EQ(path_of(with("scales", "{length: 1.0, depth: 1.0, buoyancy: 1.0, velocity: 1.0, froude: 1.0}")), "scales");
    EXPECT_EQ(path_of(with("scales.mixing_ratio", "0.002")), "scales.mixing_ratio"); // of the moist model
    // Components without scaled variables.
    Config regularized = with("model.metric_brackets", "[{type: viscous-regularization}]");
    regularized.set("model.entropy", "{type: total-entropy, variable: S}");
    EXPECT_EQ(path_of(regularized), "model.metric_brackets[0].type");
    Config tracer = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/tracer-advection/tracer-2d.yaml");
    tracer.set("scales", good);
    EXPECT_EQ(path_of(tracer), "scales");
    Config maxwell = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/maxwell/plane-wave.yaml");
    maxwell.set("scales", good);
    EXPECT_EQ(path_of(maxwell), "scales");
    // Scaled output needs scales, and only time runs take them.
    Config c = Config::load_string(kLiePoisson);
    c.set("output.units", "scaled");
    EXPECT_EQ(path_of(c), "output.units");
}

TEST_F(ScaledRun, RefusesAStatisticWithoutAUnit)
{
    Config c = Config::load_string(kLiePoisson);
    c.set("scales", "{length: 1.0e6, depth: 750.0, buoyancy: 9.8}");
    Simulation sim(PETSC_COMM_WORLD, c);
    StatsRow row;
    row.add("length", 2, Unit::length());
    EXPECT_EQ(OutputFrame(sim.system().variables(), false).row(row).get("length"), 2.0e6);
    EXPECT_EQ(OutputFrame(sim.system().variables(), true).row(row).get("length"), 2);
    row.add("no-unit", 1);
    EXPECT_THROW((void)OutputFrame(sim.system().variables(), false).row(row), Error);
    EXPECT_NO_THROW((void)OutputFrame(sim.system().variables(), true).row(row));
}

// ---------------------------------------------------------------- the same solution

TEST_F(ScaledRun, PowersOfTwoGiveTheSameBits)
{
    // Scales 2^k only shift exponents, so a factor that is missing anywhere shows at once.
    for (const char* text : {kLiePoisson, kDoubleVortex}) {
        Config c = Config::load_string(text);
        c.set("mesh.lengths", "[4194304.0, 4194304.0]");
        c.set("timestepping", "{method: ssprk3, dt: 512.0, num_steps: 5}");
        const Pair p(c, "{length: 1048576.0, depth: 1024.0, buoyancy: 8.0, velocity: 64.0}"); // 1 / Fr^2 = 2
        p.plain->run();
        p.scaled->run();
        EXPECT_EQ(distance(p.result(), p.plain->state()), 0);
        expect_same_history(p, 0);
    }
}

TEST_F(ScaledRun, EveryShallowWaterExampleIsTheSame)
{
    int checked = 0;
    for (const auto& e : std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "shallow-water")) {
        Config c = Config::load_file(e.path().string());
        if (c.has("scales")) continue;
        SCOPED_TRACE(e.path().filename().string());
        c.set("mesh.cells", c.child("mesh").get<int>("dim") == 1 ? "[32]" : "[16, 16]");
        c.set("output", "{}");
        ++checked;
        // Phase changes with tau 0 have no tendency: compare the steps of the split integrator.
        if (Simulation(PETSC_COMM_WORLD, c.clone()).system().tendency_obstacle().empty()) expect_same_tendency(c);
        else expect_same_steps(c);
        // The step limiter acts in the steps of `solver: sweeps` alone.
        if (c.child("model").child("poisson_brackets").at(0).has("step_limiter")) expect_same_steps(c);
    }
    EXPECT_GE(checked, 28);
}

TEST_F(ScaledRun, EveryDimensionalKeyIsScaled)
{
    const auto with = [](const char* text, const std::vector<std::pair<std::string, std::string>>& sets) {
        Config c = Config::load_string(text);
        for (const auto& [k, v] : sets) c.set(k, v);
        return c;
    };
    const std::string brackets = "model.poisson_brackets";
    const std::string beta = "coriolis: {shape: linear, background: 6.0e-5, gradient: [0.0, 1.0e-11], center: [0.0, 0.0]}";
    const auto straight = [](const std::string& example) {
        Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/" + example + ".yaml");
        c.set("mesh.cells", "[16, 16]");
        c.set("mesh.grid_mapping", "straight-on-primal");
        c.set("output", "{}");
        return c;
    };
    const std::vector<std::pair<std::string, Config>> cases{
        {"mountain, beta plane, origin and walls",
         with(kLiePoisson, {{"mesh.origin", "[-1.0e6, 2.0e6]"},
                            {"mesh.periodic", "[true, false]"},
                            {"model.hamiltonian.topography", "{shape: gaussian, amplitude: 150.0, width: 8.0e5}"},
                            {brackets, "[{type: lie-poisson, transport: {reconstruction: weno5}, " + beta + "}]"}})},
        {"uniform topography", with(kLiePoisson, {{"model.hamiltonian.topography", "120.0"}})},
        {"curl form with a mountain on a beta plane",
         with(kDoubleVortex, {{"mesh.periodic", "[true, false]"},
                              {"model.hamiltonian.topography", "{shape: gaussian, amplitude: 150.0, width: 8.0e5}"},
                              {brackets, "[{type: curl-form, " + beta + "}]"}})},
        {"smooth upwind switch and bounded ratios",
         with(kLiePoisson, {{brackets, "[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: weno3, upwind_switch: tanh, "
                                       "switch_width: 3.0}, mixing_ratios: {S: {carrier: h, lower: 9.9, upper: 10.1}}}]"}})},
        {"curl form with Lie transport and vorticity",
         with(kDoubleVortex, {{brackets, "[{type: curl-form, coriolis: 6.147e-5, vorticity: {scheme: interior-product, reconstruction: "
                                         "weno3, upwind_switch: algebraic, switch_width: 2.0}, transport: {scheme: lie, reconstruction: "
                                         "weno3, upwind_switch: algebraic, switch_width: 4.0}, mixing_ratios: {S: {carrier: h, lower: "
                                         "9.9, upper: 10.1}}}]"}})},
        {"curl form with APVM", with(kDoubleVortex, {{brackets, "[{type: curl-form, coriolis: 6.147e-5, vorticity: {edge: apvm}}]"}})},
        {"open boundaries with a segment and its own state",
         with(kLiePoisson, {{"mesh.periodic", "[false, true]"},
                            {"mesh.boundaries", "{x-low: [{type: inflow, y: [1.0e6, 3.0e6], state: {name: shallow-water-gaussian, params: "
                                                "{g: 9.0, H0: 700.0, dh: 50.0}}}, {type: transmissive}], "
                                                "x-high: transmissive}"}})},
        {"annulus", with(kLiePoisson, {{"mesh.lengths", "[1.0, 1.0]"},
                                       {"mesh.periodic", "[false, true]"},
                                       {"mesh.geometry", "{type: annulus, radii: [1.0e6, 3.0e6], angles: [0, 360], center: [2.0e5, "
                                                         "-1.0e5]}"},
                                       {"initial-conditions", "{name: shallow-water-gaussian, params: {g: 9.8, H0: 750.0, dh: 75.0}}"}})},
        {"open faces of the curl form, straight-on-primal", straight("open-box-waves-curl-form")},
        {"inflow faces of the curl form, straight-on-primal", straight("open-channel-jet-curl-form")},
        {"tracer", with(kLiePoisson, {{"model.variables", "{tracers: [{name: q}, {name: T, degree: 0}]}"},
                                      {"initial-conditions.params.tracers", "{q: {shape: gaussian}, T: {shape: sine}}"}})},
    };
    for (const auto& [name, c] : cases) {
        SCOPED_TRACE(name);
        expect_same_tendency(c);
    }
}

/// The moist model with every process, on the momentum or the velocity form (@p curl).
static Config moist_case(bool curl)
{
    Config c = Config::load_string(curl ? kDoubleVortex : kLiePoisson);
    c.set("model.poisson_brackets", curl ? "[{type: curl-form, coriolis: 6.147e-5, transport: {buoyancy: entropy-conserving}}]"
                                         : "[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: weno3}, "
                                           "mixing_ratios: {Qv: {carrier: h, lower: 0.0, upper: 0.02}}}]");
    c.set("model.hamiltonian", "{type: moist-thermal-shallow-water, latent_energy: 3.677e4, topography: {shape: gaussian, "
                               "amplitude: 150.0, width: 8.0e5}}");
    c.set("model.entropy", "{type: moist-shallow-water, q0: 0.002, H0: 750.0, g: 9.7, alpha: 18.0}");
    c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: 1800.0}, rain_evaporation: {tau: 7200.0}}, "
                                   "{type: shallow-water-viscosity, nu: 2.0e6, lambda: 1.0e6}, "
                                   "{type: moist-diffusion, conductivity: 1.0e6, vapour_diffusivity: 2.0e6}]");
    c.set("model.forcings", "[{type: rain-formation, rate: 1.0e-4, threshold: 5.0e-6}]");
    c.set("initial-conditions.params", "{f: 6.147e-5, zeta: -0.02}"); // clouds form at once
    c.set("timestepping", "{method: rk4, dt: 200.0, num_steps: 5}");
    return c;
}

TEST_F(ScaledRun, MoistProcessesAreScaled)
{
    for (const bool curl : {false, true})
        for (const bool walls : {false, true}) {
            SCOPED_TRACE(std::string(curl ? "curl form" : "lie-poisson") + (walls ? ", walls" : ""));
            Config c = moist_case(curl);
            if (walls) c.set("mesh.periodic", "[true, false]");
            // Five steps make clouds and rain, so that every process is at work.
            const Pair p(c, scales_for(c));
            p.plain->run();
            p.scaled->run();
            const StatsRow& end = p.plain->history().back();
            EXPECT_GT(end.get("total_cloud"), 0);
            EXPECT_GT(end.get("total_rain"), 0);
            EXPECT_LT(distance(p.result(), p.plain->state()), 1e-9);
            expect_same_history(p, 1e-9);
            // The waters are of order one, by default over q0 of the entropy.
            EXPECT_DOUBLE_EQ(p.scaled->context().size(Unit::value("Qv") / Unit::value("h")), 0.002);
        }
    // The unit of the waters is a choice without effect on the results.
    const Config c = moist_case(false);
    std::string scales = scales_for(c);
    scales.insert(scales.size() - 1, ", mixing_ratio: 0.013");
    const Pair p(c, scales);
    p.plain->run();
    p.scaled->run();
    EXPECT_LT(distance(p.result(), p.plain->state()), 1e-9);
    expect_same_history(p, 1e-9);
}

TEST_F(ScaledRun, StatisticsAndErrorsAreInTheConfigurationsUnits)
{
    // A channel with wall statistics and an exact solution, and an open mesh with boundary rates.
    Config channel = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/kelvin-wave-curl-form.yaml");
    channel.set("mesh.cells", "[16, 16]");
    channel.set("output", "{}");
    channel.set("timestepping", "{method: rk4, dt: 600.0, num_steps: 6}");
    channel.set("initial-conditions.params.epsilon", "0.05"); // far from cancellation in the errors
    Config open = Config::load_string(kLiePoisson);
    open.set("mesh.periodic", "[false, true]");
    open.set("mesh.boundaries", "{default: transmissive}");
    open.set("timestepping", "{method: ssprk3, cfl: 0.3, adaptive: true, final_time: 5000.0}");
    for (const Config& c : {channel, open}) {
        const Pair p(c, scales_for(c));
        p.plain->run();
        p.scaled->run();
        EXPECT_EQ(p.scaled->time(), p.plain->time());
        EXPECT_NEAR(p.scaled->dt() / p.plain->dt(), 1, 1e-12);
        expect_same_history(p, 1e-9);
        for (const auto& [name, v] : p.plain->history().back().entries())
            if (name.rfind("error_", 0) == 0) {
                EXPECT_NEAR(p.scaled->history().back().get(name), v, 1e-8 * std::abs(v)) << name;
            }
        EXPECT_LT(distance(p.result(), p.plain->state()), 1e-11);
    }
}

TEST_F(ScaledRun, ConservesEnergyWithFewerIterations)
{
    Config c = Config::load_string(kDoubleVortex);
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {rtol: 1e-12}, dt: 900.0, num_steps: 4}");
    const Pair p(c, "{length: 5.0e6, depth: 750.0, buoyancy: 9.80616}");
    p.plain->run();
    p.scaled->run();
    EXPECT_LT(distance(p.result(), p.plain->state()), 1e-11);
    EXPECT_LT(std::abs(p.scaled->history().back().get("energy_change")), 1e-13);
    EXPECT_LT(p.scaled->history().back().get("solver_iterations"), p.plain->history().back().get("solver_iterations"));
}

TEST_F(ScaledRun, CrossEffectsAreScaled)
{
    for (const bool curl : {false, true}) {
        SCOPED_TRACE(curl ? "curl form" : "lie-poisson");
        Config c = moist_case(curl);
        c.set("model.entropy", "{type: moist-shallow-water, family: ideal-gas-like, q0: 0.002, H0: 750.0, g: 9.7, alpha: 18.0}");
        c.set("model.metric_brackets",
              "[{type: phase-change, condensation: {tau: 1800.0}, rain_evaporation: {tau: 7200.0}, "
              "coupling: {reactions: 0.3, condensation: 600.0, rain_evaporation: -300.0}}, "
              "{type: moist-diffusion, conductivity: 1.0e6, vapour_diffusivity: 2.0e6, cloud_diffusivity: 1.0e6, rain_diffusivity: 5.0e5, "
              "correlations: {heat_vapour: 0.5, vapour_cloud: 0.3, heat_rain: 0.2}, odd_correlations: {heat_vapour: 0.4}}]");
        const Pair p(c, scales_for(c));
        p.plain->run();
        p.scaled->run();
        EXPECT_GT(p.plain->history().back().get("total_cloud"), 0);
        EXPECT_LT(distance(p.result(), p.plain->state()), 1e-9);
        expect_same_history(p, 1e-9);
    }
}

TEST_F(ScaledRun, StepLimiterIsScaled)
{
    for (const bool curl : {false, true}) {
        SCOPED_TRACE(curl ? "curl form" : "lie-poisson");
        Config c = Config::load_string(curl ? kDoubleVortex : kLiePoisson);
        const std::string limiter = "step_limiter: {per_variable: {S: {bounds: global, lower: 9.803, upper: 10.0}}}";
        c.set("model.poisson_brackets", curl ? "[{type: curl-form, coriolis: 6.147e-5, " + limiter + "}]"
                                             : "[{type: lie-poisson, coriolis: 6.147e-5, transport: {reconstruction: centered}, " + limiter + "}]");
        c.set("timestepping", "{method: energy-conserving, energy-conserving: {solver: sweeps, sweeps: 6, quadrature_points: 3}, dt: 900.0, num_steps: 4}");
        const Pair p(c, scales_for(c));
        p.plain->run();
        p.scaled->run();
        // The bounds are inside the range of the buoyancy, so the limiter acts.
        EXPECT_LT(p.plain->history().back().get("mean_limiter_theta_S"), 0.999);
        EXPECT_LT(distance(p.result(), p.plain->state()), 1e-10);
        expect_same_history(p, 1e-10);
    }
}

// ---------------------------------------------------------------- derivatives

/// The factors are constants of the expression graphs: every derivative keeps its quality, the adjoint is the
/// transpose of the tangent, and tangent, adjoint and second-order adjoint products are the scaled ones.
static void expect_same_derivatives(Config c)
{
    c.set("model.hamiltonian.topography", "{shape: gaussian, amplitude: 150.0, width: 8.0e5}");
    const Pair p(c, scales_for(c));
    const auto &sys = metriplectic(*p.plain), &hat = metriplectic(*p.scaled);
    EXPECT_TRUE(hat.hand_written_components(hat.all_terms()).empty());
    EXPECT_EQ(hat.linearization_quality(), sys.linearization_quality());
    const auto &G = sys.tendency_graph(sys.all_terms()), &Ghat = hat.tendency_graph(hat.all_terms());
    for (int order : {1, 2}) EXPECT_EQ(Ghat.derivative_quality(order), G.derivative_quality(order)) << order;
    const auto kind = G.derivative_quality(2) == declib::DerivativeQuality::Exact       ? declib::Linearization::Exact
                      : G.derivative_quality(2) == declib::DerivativeQuality::Piecewise ? declib::Linearization::Piecewise
                                                                                        : declib::Linearization::Approximate;

    const auto& vars = sys.variables();
    const State &x = p.plain->state(), &y = p.scaled->state();
    // A direction v of the size of the state and a weight w on the tendency, of size one in scaled variables.
    State vhat = hat.variables().make_state(), what = vhat.copy();
    for (std::size_t i = 0; i < y.size(); ++i) {
        declib::Form g = generic_form(y[i].space(), 40 + static_cast<unsigned>(i));
        VecCopy(g.global_vec(), vhat[i].global_vec());
        vhat[i].scale(0.1 * y[i].norm2() / g.norm2());
        VecCopy(generic_form(y[i].space(), 50 + static_cast<unsigned>(i)).global_vec(), what[i].global_vec());
    }
    const State v = [&] {
        State a = vhat.copy();
        rescale(a, hat, Unit::one(), true);
        return moved(a, sys);
    }();
    // <what, dyhat/dt> = <w, dx/dt> up to one factor per component: w = what T / size.
    const State w = [&] {
        State a = what.copy();
        rescale(a, hat, Unit::one() / Unit::time());
        return moved(a, sys);
    }();
    EXPECT_LT(declib::check_adjoint(Ghat, y, vhat, what, kind), 1e-12);

    State jv = vars.make_state(), jvhat = hat.variables().make_state();
    G.apply_jacobian(x, v, jv, kind);
    Ghat.apply_jacobian(y, vhat, jvhat, kind);
    rescale(jvhat, hat, Unit::one() / Unit::time(), true);
    EXPECT_LT(distance(moved(jvhat, sys), jv), 1e-10);

    // Covectors of the state scale with the inverse size.
    const auto same_covector = [&](declib::MultiForm& zhat, const declib::MultiForm& z) {
        for (std::size_t i = 0; i < z.size(); ++i) {
            zhat[i].scale(1 / hat.variables().context().size(coefficient_unit(vars[i])));
            declib::Form d = z[i].copy();
            VecAXPY(d.global_vec(), -1.0, zhat[i].global_vec());
            EXPECT_LE(d.norm2(), 1e-9 * z[i].norm2()) << vars[i].name;
        }
    };
    State z = vars.make_state(), zhat = hat.variables().make_state();
    G.apply_jacobian_transpose(x, w, z, kind);
    Ghat.apply_jacobian_transpose(y, what, zhat, kind);
    same_covector(zhat, z);
    G.apply_second_derivative(x, v, v, jv, kind);
    Ghat.apply_second_derivative(y, vhat, vhat, jvhat, kind);
    rescale(jvhat, hat, Unit::one() / Unit::time(), true);
    EXPECT_LT(distance(moved(jvhat, sys), jv), 1e-9);
    G.apply_second_derivative_transpose(x, v, w, z, kind);
    Ghat.apply_second_derivative_transpose(y, vhat, what, zhat, kind);
    same_covector(zhat, z);
}

TEST_F(ScaledRun, DerivativesAreThoseOfTheUnscaledModel)
{
    Config centered = Config::load_string(kLiePoisson);
    centered.set("model.poisson_brackets", "[{type: lie-poisson, transport: {reconstruction: centered}, coriolis: 6.147e-5}]");
    for (const Config& c : {centered, Config::load_string(kLiePoisson), Config::load_string(kDoubleVortex)}) expect_same_derivatives(c);
}

TEST_F(ScaledRun, MoistLiePoissonDerivativesAreThoseOfTheUnscaledModel) { expect_same_derivatives(moist_case(false)); }

// In two halves: the second-order adjoint of all processes at once is a kernel that compiles for many minutes.
TEST_F(ScaledRun, MoistCurlFormDerivativesAreThoseOfTheUnscaledModel)
{
    Config c = moist_case(true);
    c.set("model.metric_brackets", "[{type: phase-change, condensation: {tau: 1800.0}, rain_evaporation: {tau: 7200.0}}]");
    expect_same_derivatives(c);
}

TEST_F(ScaledRun, ViscousCurlFormDerivativesAreThoseOfTheUnscaledModel)
{
    Config c = moist_case(true);
    c.set("model.poisson_brackets", "[{type: curl-form, coriolis: 6.147e-5, transport: {buoyancy: ratio-of-means}}]");
    c.set("model.metric_brackets", "[{type: shallow-water-viscosity, nu: 2.0e6, lambda: 1.0e6}, "
                                   "{type: moist-diffusion, conductivity: 1.0e6, vapour_diffusivity: 2.0e6}]");
    c.set("model.forcings", "[]");
    expect_same_derivatives(c);
}

// ---------------------------------------------------------------- output

TEST_F(ScaledRun, WritesTheFilesOfTheUnscaledRun)
{
    int size = 1, rank = 0;
    MPI_Comm_size(PETSC_COMM_WORLD, &size);
    MPI_Comm_rank(PETSC_COMM_WORLD, &rank);
    const auto dir = std::filesystem::temp_directory_path() / ("gemina-scaled-run-np" + std::to_string(size));
    Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/shallow-water/channel-jet-curl-form.yaml"); // has v_wall
    c.set("mesh.cells", "[16, 16]");
    c.set("timestepping", "{method: rk4, dt: 600.0, num_steps: 3}");
    const std::string scales = scales_for(c);
    const auto run = [&](const std::string& name, const std::vector<std::pair<std::string, std::string>>& sets) {
        Config r = c.clone();
        r.set("output", "{directory: " + (dir / name).string() + ", exact_fields: true}");
        for (const auto& [k, v] : sets) r.set(k, v);
        auto sim = std::make_unique<Simulation>(PETSC_COMM_WORLD, r);
        sim->run();
        return sim;
    };
    const auto plain = run("plain", {}), physical = run("physical", {{"scales", scales}});
    const auto scaled = run("scaled", {{"scales", scales}, {"output.units", "scaled"}});
    const auto& vars = plain->system().variables();
    const auto open = [&](const std::string& name, const char* file) {
        return declib::CheckpointFile::open(PETSC_COMM_WORLD, (dir / name / file).string(), declib::FileMode::Read);
    };
    for (const char* file : {"fields.h5", "exact.h5"}) {
        auto a = open("plain", file), b = open("physical", file), s = open("scaled", file);
        for (std::size_t i = 0; i < vars.size(); ++i) {
            SCOPED_TRACE(std::string(file) + " " + vars[i].name);
            const auto space = vars.space(i);
            const declib::Form fa = a->load(space, vars[i].name), fb = b->load(space, vars[i].name);
            EXPECT_LE(difference(fa, fb), 1e-11 * vmax(fa));
            // Scaled output is the solver's state, on its own mesh.
            const declib::Form fs = s->load(scaled->system().variables().space(i), vars[i].name);
            if (std::string(file) == "fields.h5") {
                EXPECT_EQ(difference(fs, scaled->state()[i]), 0);
            }
        }
        a->close();
        b->close();
        s->close();
    }
    // The diagnostic fields.
    {
        const auto fields = plain->system().diagnostic_fields(plain->state());
        ASSERT_EQ(fields.size(), 2u);
        auto b = open("physical", "fields.h5");
        for (const auto& f : fields) EXPECT_LT(difference(f.form, b->load(f.form.space_ptr(), f.name)), 1e-10 * vmax(f.form)) << f.name;
        b->close();
    }
    // Times: in the configuration's units, or over the time scale.
    const Real T = scaled->context().size(Unit::time());
    EXPECT_EQ(physical->history().back().get("time"), 1800);
    EXPECT_DOUBLE_EQ(scaled->history().back().get("time"), 1800 / T);
    EXPECT_NEAR(scaled->history().back().get("energy") * scaled->context().size(Unit::energy()) / plain->history().back().get("energy"), 1,
                1e-12);
    if (rank == 0) {
        const YAML::Node meta = YAML::LoadFile((dir / "physical" / "run-metadata.yaml").string());
        EXPECT_NEAR(meta["scales"]["froude"].as<double>(), 0.3, 1e-14);
        EXPECT_NEAR(meta["scales"]["rossby"].as<double>() * 1.0313e-4 * T, 1, 1e-12);
        EXPECT_EQ(meta["output_units"].as<std::string>(), "physical");
        EXPECT_FALSE(YAML::LoadFile((dir / "plain" / "run-metadata.yaml").string())["scales"].IsDefined());
    }
    MPI_Barrier(PETSC_COMM_WORLD);
    if (rank == 0) std::filesystem::remove_all(dir);
}
