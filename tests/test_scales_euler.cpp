// The compressible Euler equations in scaled variables (the `scales` block): the same solution, statistics and
// derivatives as in the configuration's units. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <sstream>

#include <petscvec.h>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/equation_of_state.hpp"
#include "scaled_pair.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class ScaledEuler : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const char* const kWave = R"(
mesh: {dim: 2, cells: [16, 16], lengths: [3.0, 2.0], origin: [-1.0, 0.5], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem}]
  metric_brackets: [{type: viscous-regularization, coefficient: {type: entropy-viscosity}}]
  hamiltonian: {type: compressible-euler, gamma: 1.4, gas_constant: 287.0}
  entropy: {type: total-entropy}
initial-conditions:
  name: entropy-wave
  params: {rho0: 1.2, p0: 1.0e+5, amplitude: 0.3, velocity: [200.0, 100.0]}
timestepping: {method: ssprk3, cfl: 0.3, num_steps: 4}
)";

Config example(const std::string& name)
{
    Config c = Config::load_file(std::string(GEMINA_SOURCE_DIR) + "/configs/compressible-euler/" + name + ".yaml");
    const int dim = c.child("mesh").get<int>("dim");
    c.set("mesh.cells", dim == 1 ? "[32]" : dim == 2 ? "[16, 16]" : "[6, 6, 6]");
    c.set("output", "{}");
    return c;
}

/// Scales of no special values around the size of the initial state of @p c; the velocity is not sqrt(p / rho), so
/// that the Euler number is 1 / 0.36 and in the constants of the equation of state.
std::string scales_for(const Config& c, const std::string& more = "")
{
    Simulation sim(PETSC_COMM_WORLD, c.clone());
    const auto& ctx = sim.context();
    const auto& vars = sim.system().variables();
    const Real volume = total(ctx.cell_volumes());
    const Real rho = 1.3 * total(sim.state()[vars.index("rho")]) / volume;
    StatsRow row;
    metriplectic(sim).hamiltonian().statistics(sim.state(), row);
    const Real p = 0.7 * std::abs(row.get("internal_energy")) / volume;
    std::ostringstream s;
    s.precision(17);
    s << "{length: " << 0.37 * std::max(ctx.lengths()[0], 1e-3) << ", density: " << rho << ", pressure: " << p
      << ", velocity: " << 0.6 * std::sqrt(p / rho) << more << "}";
    return s.str();
}

/// Both histories, statistic by statistic.
void expect_same_history(const Pair& p, Real tol)
{
    const auto &a = p.plain->history(), &b = p.scaled->history();
    const DecContext& ctx = p.scaled->context();
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t r = 0; r < a.size(); ++r) {
        ASSERT_EQ(a[r].entries().size(), b[r].entries().size());
        for (std::size_t i = 0; i < a[r].entries().size(); ++i) {
            const auto& [name, v] = a[r].entries()[i];
            EXPECT_EQ(name, b[r].entries()[i].first);
            if (name.rfind("solver_", 0) == 0 || name.rfind("error_", 0) == 0) continue; // the solver's own; cancellations
            // On faces between cells of a uniform state a limiter takes the sign of a round-off (the solution does not).
            if (name.find("limiter_factor") != name.npos || name.find("limiter_theta") != name.npos) continue;
            // Totals that may be zero up to round-off: relative to the size of what is summed.
            const Real mass = a[r].get("mass_rho");
            Real size = std::abs(v);
            if (name == "energy_change" || name == "max_mach" || name == "expanding_faces") size = std::max(size, 1.0);
            if (name.rfind("momentum_", 0) == 0) size = std::max(size, mass * ctx.size(Unit::velocity()));
            if (name == "mass_s" || name == "entropy") size = std::max(size, mass * ctx.size(Unit::value("s") / Unit::value("rho")));
            if (name.find("energy") != name.npos) size = std::max(size, mass * std::pow(ctx.size(Unit::velocity()), 2));
            if (name == "min_p") size = std::max(size, ctx.size(Unit::value("p")));
            if (name.rfind("boundary_mass_rate_", 0) == 0)
                size = std::max(size, mass * ctx.size(Unit::value(name.substr(19)) / Unit::value("rho") / Unit::time()));
            if (name == "boundary_energy_rate") size = std::max(size, a[r].get("internal_energy") / ctx.size(Unit::time()));
            EXPECT_NEAR(b[r].entries()[i].second, v, tol * std::max(size, 1e-300)) << name << " row " << r;
        }
    }
}

/// Both runs of @p c to the end of @p steps steps.
void expect_same_run(Config c, int steps, const std::string& scales = "")
{
    const Real tol = 1e-9;
    c.set("timestepping.adaptive", "false");
    c.set("timestepping.final_time", "null");
    c.set("timestepping.num_steps", std::to_string(steps));
    const Pair p(c, scales.empty() ? scales_for(c) : scales);
    p.plain->run();
    p.scaled->run();
    EXPECT_LT(distance(p.result(), p.plain->state(), &p.scaled->system()), tol);
    expect_same_history(p, tol);
}

} // namespace

// ---------------------------------------------------------------- configuration

TEST_F(ScaledEuler, ReadsTheBlock)
{
    const Config model = Config::load_string("{hamiltonian: {type: compressible-euler, gamma: 1.4, gas_constant: 287.0}}");
    const auto make = [&model](const std::string& block) { return Scales::create(Config::load_string(block), model, 2); };
    const auto number = [](const Scales& s, const std::string& name) {
        for (const auto& [k, v] : s.summary())
            if (k == name) return v;
        return std::nan("");
    };
    // The default velocity makes the Euler number 1, the default temperature the specific heat.
    const auto s = make("{length: 2.0, density: 4.0, pressure: 100.0}");
    EXPECT_EQ(s->size(Unit::velocity()), 5);
    EXPECT_EQ(s->size(Unit::time()), 0.4);
    EXPECT_EQ(s->size(Unit::value("p")), 100);
    EXPECT_EQ(s->size(Unit::value("m")), 20);
    EXPECT_EQ(s->size(Unit::energy()), 400);
    EXPECT_DOUBLE_EQ(s->size(Unit::value("s") / Unit::value("rho")), 287.0 / 0.4);
    EXPECT_DOUBLE_EQ(s->size(Unit::temperature()), 25 / (287.0 / 0.4));
    EXPECT_EQ(s->potential_factor(), 1);
    EXPECT_DOUBLE_EQ(number(*s, "euler"), 1);
    EXPECT_DOUBLE_EQ(number(*s, "mach"), 1 / std::sqrt(1.4));
    // A Mach number, or a velocity; the pressures of the scaled variables are over density velocity^2.
    const auto mach = make("{length: 2.0, density: 4.0, pressure: 100.0, mach: 0.1, temperature: 300.0}");
    EXPECT_DOUBLE_EQ(mach->size(Unit::velocity()), 0.1 * std::sqrt(35.0));
    EXPECT_DOUBLE_EQ(mach->size(Unit::value("p")), 4 * 0.35);
    EXPECT_DOUBLE_EQ(number(*mach, "euler"), 100 / 1.4);
    EXPECT_DOUBLE_EQ(mach->size(Unit::value("s")), 1.4 / 300);

    const auto path_of = [&model](const std::string& block, const std::string& hamiltonian = "") -> std::string {
        try {
            Config m = model.clone();
            if (!hamiltonian.empty()) m.set("hamiltonian", hamiltonian);
            Config c = Config::load_string("{}");
            c.set("scales", block);
            (void)Scales::create(c.child("scales"), m, 1);
        } catch (const ConfigError& e) {
            return e.path();
        }
        return "accepted";
    };
    EXPECT_EQ(path_of("{length: 1.0, density: 1.0}"), "scales.pressure");
    EXPECT_EQ(path_of("{length: 1.0, density: -1.0, pressure: 1.0}"), "scales.density");
    EXPECT_EQ(path_of("{length: 1.0, density: 1.0, pressure: 1.0, depth: 1.0}"), "scales.depth");
    EXPECT_EQ(path_of("{length: 1.0, density: 1.0, pressure: 1.0, temperature: 0.0}"), "scales.temperature");
    EXPECT_EQ(path_of("{length: 1.0, density: 1.0, pressure: 1.0, velocity: 1.0, mach: 1.0}"), "scales");
    // No state with this density: a velocity can be given, a Mach number not.
    const std::string noble_abel = "{type: compressible-euler, eos: {type: noble-abel, b: 0.5}}";
    EXPECT_EQ(path_of("{length: 1.0, density: 3.0, pressure: 1.0, mach: 1.0}", noble_abel), "scales.mach");
    EXPECT_EQ(path_of("{length: 1.0, density: 3.0, pressure: 1.0}", noble_abel), "accepted");
}

TEST_F(ScaledEuler, MessagesAreInTheConfigurationsUnits)
{
    Config c = example("riemann-vdw-shock-tube");
    c.set("initial-conditions.params.left.rho", "1.0e+4"); // beyond the covolume
    c.set("scales", "{length: 1.0, density: 7.0, pressure: 3.0}");
    try {
        const Simulation sim(PETSC_COMM_WORLD, c);
        FAIL() << "accepted";
    } catch (const ConfigError& e) {
        const std::string what = e.what();
        EXPECT_TRUE(what.find("rho = 10000.0") != what.npos || what.find("another rank") != what.npos) << what;
    }
}

// ---------------------------------------------------------------- the same solution

/// The examples in alphabetical order, dealt to four tests.
class ScaledEulerExamples : public ScaledEuler, public ::testing::WithParamInterface<int> {};

TEST_P(ScaledEulerExamples, HaveTheSameTendency)
{
    const NodeByNode numbers_only;
    std::vector<std::string> names;
    for (const auto& e : std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "compressible-euler"))
        names.push_back(e.path().stem().string());
    std::sort(names.begin(), names.end());
    EXPECT_GE(names.size(), 80u);
    for (std::size_t i = static_cast<std::size_t>(GetParam()); i < names.size(); i += 4) {
        const Config c = example(names[i]);
        if (c.has("scales")) continue;
        SCOPED_TRACE(names[i]);
        expect_same_tendency(c, scales_for(c));
    }
}

INSTANTIATE_TEST_SUITE_P(Part, ScaledEulerExamples, ::testing::Range(0, 4));

TEST_F(ScaledEuler, EveryEquationOfStateRunsTheSame)
{
    for (const char* name : {"riemann-sod", "riemann-water-shock-tube", "riemann-nasg-water-shock-tube",
                             "riemann-vdw-shock-tube", "riemann-jwl-shock-tube", "riemann-mie-gruneisen-shock-tube"}) {
        SCOPED_TRACE(name);
        expect_same_run(example(name), 5);
    }
    Config c = example("riemann-sod");
    c.set("model.hamiltonian", "{type: compressible-euler, eos: {type: noble-abel, gamma: 1.4, b: 0.2, cv: 3.0, q: 0.5}}");
    expect_same_run(c, 5);
}

TEST_F(ScaledEuler, EverySchemeRunsTheSame)
{
    for (const char* name : {"riemann-sod-convex-limiter", "riemann-sod-minbee", "riemann-sod-entropy-dissipation",
                             "riemann-toro-2-expanding-faces", "riemann-toro-3-energy-conserving"}) {
        SCOPED_TRACE(name);
        expect_same_run(example(name), 5);
    }
    // With low-order substeps the convex limiter decides by round-off in a cell at the shock, with or without scales:
    // a length scale 2^k keeps the bits of the cell volumes.
    expect_same_run(example("riemann-toro-3-energy-conserving-large-step"), 5,
                    "{length: 0.5, density: 1.3, pressure: 875.0, velocity: 15.5}");
}

const char* const kJump = "{name: riemann, params: {x0: 0.4, left: {rho: 1.2, p: 1.0e+5, u: 50.0}, right: {rho: 0.8, p: 7.0e+4, u: 0.0}}}";

TEST_F(ScaledEuler, EveryDimensionalKeyIsScaled)
{
    const NodeByNode numbers_only;
    const auto with = [](const std::vector<std::pair<std::string, std::string>>& sets) {
        Config c = Config::load_string(kWave);
        for (const auto& [k, v] : sets) c.set(k, v);
        return c;
    };
    const std::string metric = "model.metric_brackets", poisson = "model.poisson_brackets";
    const std::string viscous = "[{type: viscous-regularization, coefficient: {type: constant, value: 30.0}, ";
    const std::vector<std::pair<std::string, Config>> cases{
        {"constant viscosity and heat conductivity", with({{metric, viscous + "heat_flux: {type: constant, value: 2.0e+4}}]"}})},
        {"full stress", with({{metric, viscous + "stress: full, heat_flux: {type: scaled, coefficient: 0.7}}]"}})},
        {"Prandtl number", with({{metric, viscous + "stress_factor: 1.5, heat_flux: {type: prandtl}}]"}})},
        {"entropy dissipation", with({{metric, "[{type: entropy-dissipation}]"}})},
        {"entropy dissipation of a stiffened gas",
         with({{metric, "[{type: entropy-dissipation}]"},
               {"model.hamiltonian", "{type: compressible-euler, eos: {type: stiffened-gas, gamma: 1.4, p_inf: 5.0e+4, cv: 700.0}}"}})},
        {"every residual and the compression switch",
         with({{metric, "[{type: viscous-regularization, coefficient: {type: entropy-viscosity, residual: [energy, specific-entropy, "
                        "entropy-function], limiter: compression}}]"}})},
        {"smooth upwind switch, bounded specific entropy and rotation",
         with({{poisson, "[{type: lie-poisson, coriolis: 40.0, transport: {reconstruction: weno3, upwind_switch: tanh, switch_width: 9.0}, "
                         "mixing_ratios: {s: {carrier: rho, lower: 8000.0, upper: 8090.0}}}]"}})},
        {"expanding faces", with({{poisson, "[{type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem, "
                                            "expanding_faces: {width: 0.1, switch_width: 0.2}}]"}})},
        {"walls, an inflow segment and transmissive faces",
         with({{"mesh.periodic", "[false, false]"},
               {"initial-conditions", kJump},
               {"mesh.boundaries", "{default: transmissive, y-low: slip-wall, x-low: [{type: inflow, y: [1.0, 2.0], state: {name: uniform, "
                                   "params: {rho: 2.0, p: 2.0e+5, u: 300.0}}}, {type: transmissive}]}"}})},
    };
    for (const auto& [name, c] : cases) {
        SCOPED_TRACE(name);
        expect_same_tendency(c, scales_for(c));
    }
    // The size of the temperature is a choice without effect on the results.
    const Config& c = cases[0].second;
    expect_same_tendency(c, scales_for(c, ", temperature: 40.0"));
}

TEST_F(ScaledEuler, StatisticsAreInTheConfigurationsUnits)
{
    Config c = Config::load_string(kWave);
    c.set("initial-conditions", kJump);
    c.set("mesh.periodic", "[false, true]");
    c.set("mesh.boundaries", "{default: transmissive}");
    c.set("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: constant, value: 30.0}, "
                                   "heat_flux: {type: constant, value: 2.0e+4}}]");
    expect_same_run(c, 4);
}

// ---------------------------------------------------------------- derivatives

TEST_F(ScaledEuler, DerivativesAreThoseOfTheUnscaledModel)
{
    const NodeByNode numbers_only;
    for (const char* eos : {"{type: ideal-gas, gas_constant: 287.0}", "{type: stiffened-gas, gamma: 1.4, p_inf: 5.0e+4, cv: 700.0}",
                            "{type: van-der-waals, a: 0.5, b: 0.05, gamma: 1.4, gas_constant: 287.0}"}) {
        SCOPED_TRACE(eos);
        Config c = Config::load_string(kWave);
        c.set("mesh.cells", "[8, 8]");
        c.set("model.hamiltonian", std::string("{type: compressible-euler, eos: ") + eos + "}");
        c.set("model.metric_brackets", "[{type: viscous-regularization, coefficient: {type: constant, value: 30.0}, "
                                       "heat_flux: {type: constant, value: 2.0e+4}}]");
        // Away from the initial state, which is uniform along one diagonal: the face mobility is a ratio of jumps, whose
        // second derivatives are round-off over round-off between cells of the same state.
        expect_same_derivatives(c, scales_for(c), 0.02);
    }
}
