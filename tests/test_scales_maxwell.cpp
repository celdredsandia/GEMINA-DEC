// Maxwell's equations and dissipative electrodynamics in scaled variables (the `scales` block): the same solution,
// statistics and derivatives as in the configuration's units. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <sstream>

#include "gemina/core/errors.hpp"
#include "scaled_pair.hpp"

using namespace gemina;
using namespace gemina::test;

namespace {

class ScaledMaxwell : public ::testing::Test {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

const char* const kWave = R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [3.0, 2.0, 2.5], origin: [-1.0, 0.5, 0.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 2.0, mu: 1.5}
initial-conditions:
  name: plane-wave
  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1], amplitude: 0.8, epsilon: 2.0, mu: 1.5}
timestepping: {method: stormer-verlet, cfl: 0.3, num_steps: 4}
)";

/// Every dissipative process and a current of every dimensional key, with an uneven temperature.
Config dissipative(const std::string& coefficients = "hat")
{
    Config c = Config::load_string(kWave);
    c.set("model.hamiltonian.internal_energy", "{heat_capacity: 1.7, reference_temperature: 1.4}");
    c.set("model.entropy", "{type: total-entropy}");
    c.set("model.metric_brackets", "[{type: dissipative-em, coefficients: " + coefficients +
                                       ", heat_conduction: 0.03, thermoelectric: 0.05, conductivity: 0.4, "
                                       "magnetization_relaxation: 0.02, polarization_relaxation: 0.03}]");
    c.set("model.forcings", "[{type: current, amplitude: 0.6, direction: [0, 1, 0.5], "
                            "profile: {shape: sine, wavenumbers: [1, 0, 0], amplitude: 0.5, background: 0.7}, "
                            "time: {shape: sine, frequency: 0.8, phase: 0.3, ramp: 0.6}}]");
    c.set("initial-conditions.params.temperature", "{shape: sine, wavenumbers: [0, 1, 0], amplitude: 0.2, background: 1.3}");
    c.set("timestepping", "{method: energy-conserving, energy-conserving: {stages: 1, quadrature_points: 4, rtol: 1e-13, forcings: midpoint}, "
                          "dt: 0.05, num_steps: 3}");
    return c;
}

/// Scales of no special values, with beta = 1 / 0.6 or 1 / (0.6 sqrt(eps mu)).
std::string scales_for(const Config& c)
{
    std::ostringstream s;
    s.precision(17);
    s << "{length: " << 0.37 * c.child("mesh").child("lengths").at(0).as<Real>()
      << ", permittivity: 1.3, permeability: 0.7, electric_field: 0.45, velocity: " << 0.6 / std::sqrt(1.3 * 0.7);
    if (c.child("model").child("hamiltonian").has("internal_energy")) s << ", temperature: 1.9";
    s << "}";
    return s.str();
}

/// Both histories, statistic by statistic.
void expect_same_history(const Pair& p, Real tol)
{
    const auto &a = p.plain->history(), &b = p.scaled->history();
    const DecContext& ctx = p.scaled->context();
    const Real energy = ctx.size(Unit::energy());
    ASSERT_EQ(a.size(), b.size());
    for (std::size_t r = 0; r < a.size(); ++r) {
        ASSERT_EQ(a[r].entries().size(), b[r].entries().size());
        for (std::size_t i = 0; i < a[r].entries().size(); ++i) {
            const auto& [name, v] = a[r].entries()[i];
            EXPECT_EQ(name, b[r].entries()[i].first);
            if (name.rfind("solver_", 0) == 0) continue; // of the solver's own variables
            // Differences and totals that may be zero up to round-off: relative to the size of what is summed.
            Real size = std::abs(v);
            if (name == "energy_change" || name == "energy_balance" || name == "shadow_energy_change" || name.rfind("error_", 0) == 0)
                size = std::max(size, std::max(1.0, energy));
            if (name.find("energy") != name.npos || name == "current_work" || name == "wall_heat") size = std::max(size, energy);
            if (name == "current_power") size = std::max(size, energy / ctx.size(Unit::time()));
            if (name == "max_divB") size = std::max(size, ctx.size(Unit::value("B") * Unit::length(2)));
            if (name.rfind("charge_", 0) == 0 || name == "current_charge") size = std::max(size, ctx.size(Unit::value("D") * Unit::length(2)));
            if (name == "entropy") size = std::max(size, energy / ctx.size(Unit::temperature()));
            EXPECT_NEAR(b[r].entries()[i].second, v, tol * std::max(size, 1e-300)) << name << " row " << r;
        }
    }
}

/// Both runs of @p c to the end of its steps.
void expect_same_run(const Config& c, const std::string& scales, Real tol)
{
    const Pair p(c, scales);
    p.plain->run();
    p.scaled->run();
    EXPECT_LE(distance(p.result(), p.plain->state()), tol);
    expect_same_history(p, tol);
}

} // namespace

// ---------------------------------------------------------------- configuration

TEST_F(ScaledMaxwell, ReadsTheBlock)
{
    const auto make = [](const std::string& block, const std::string& hamiltonian) {
        Config c = Config::load_string("{}");
        c.set("scales", block);
        c.set("model.hamiltonian", hamiltonian);
        return Scales::create(c.child("scales"), c.child("model"), 3);
    };
    // The numbers of the medium give the light speed, which is the default velocity.
    const std::string medium = "{type: maxwell, epsilon: 4.0, mu: 0.25, internal_energy: {reference_temperature: 300.0}}";
    const auto s = make("{length: 2.0, electric_field: 3.0}", medium);
    EXPECT_EQ(s->size(Unit::velocity()), 1);
    EXPECT_EQ(s->size(Unit::time()), 2);
    EXPECT_EQ(s->size(Unit::value("D")), 12);
    EXPECT_EQ(s->size(Unit::value("B")), 3);
    EXPECT_EQ(s->size(Unit::value("H")), 12);
    EXPECT_EQ(s->size(Unit::energy()), 36 * 8);
    EXPECT_EQ(s->size(Unit::temperature()), 300);
    EXPECT_EQ(s->size(Unit::value("s")), 36.0 / 300);
    EXPECT_EQ(s->summary().back(), (std::pair<std::string, Real>("beta", 1)));
    // A slower velocity.
    const auto slow = make("{length: 2.0, velocity: 0.125}", medium);
    EXPECT_EQ(slow->size(Unit::time()), 16);
    EXPECT_EQ(slow->size(Unit::value("B")), 8);
    EXPECT_EQ(slow->summary().back().second, 8);

    const auto path_of = [&make](const std::string& block, const std::string& hamiltonian = "{type: maxwell}") -> std::string {
        try {
            (void)make(block, hamiltonian);
        } catch (const ConfigError& e) {
            return e.path();
        }
        return "accepted";
    };
    EXPECT_EQ(path_of("{length: 1.0}"), "accepted");
    EXPECT_EQ(path_of("{velocity: 1.0}"), "scales.length");
    EXPECT_EQ(path_of("{length: 1.0, permittivity: -1.0}"), "scales.permittivity");
    EXPECT_EQ(path_of("{length: 1.0, density: 1.0}"), "scales.density");
    EXPECT_EQ(path_of("{length: 1.0, temperature: 2.0}"), "scales.temperature");
    // A profile has no single number to take.
    const std::string slab = "{type: maxwell, epsilon: {shape: step, inside: 4.0, outside: 1.0}}";
    EXPECT_EQ(path_of("{length: 1.0}", slab), "scales.permittivity");
    EXPECT_EQ(path_of("{length: 1.0, permittivity: 1.0}", slab), "accepted");
}

// ---------------------------------------------------------------- the same solution

TEST_F(ScaledMaxwell, PowersOfTwoGiveTheSameBits)
{
    // Scales 2^k only shift exponents, so a factor that is missing anywhere shows at once.
    Config c = Config::load_string(kWave);
    c.set("model.forcings", "[{type: current, amplitude: 0.6, time: {shape: gaussian-pulse, center: 0.1, width: 0.2}}]");
    c.set("timestepping", "{method: rk4, dt: 0.0625, num_steps: 4}");
    expect_same_run(c, "{length: 4.0, permittivity: 8.0, permeability: 0.5, electric_field: 0.25, velocity: 0.125}", 0);
}

/// The examples in alphabetical order, dealt to four tests.
class ScaledMaxwellExamples : public ScaledMaxwell, public ::testing::WithParamInterface<int> {};

TEST_P(ScaledMaxwellExamples, HaveTheSameTendency)
{
    const NodeByNode numbers_only;
    std::vector<std::string> names;
    for (const auto& e : std::filesystem::directory_iterator(std::filesystem::path(GEMINA_SOURCE_DIR) / "configs" / "maxwell"))
        names.push_back(e.path().string());
    std::sort(names.begin(), names.end());
    EXPECT_GE(names.size(), 24u);
    for (std::size_t i = static_cast<std::size_t>(GetParam()); i < names.size(); i += 4) {
        Config c = Config::load_file(names[i]);
        if (c.has("scales")) continue;
        SCOPED_TRACE(names[i]);
        // Keep the long axis of the quasi-1D examples fine enough for their interfaces.
        c.set("mesh.cells", c.child("mesh").child("cells").at(1).as<int>() == 4 ? "[32, 4, 4]" : "[8, 8, 8]");
        c.set("output", "{}");
        // s = c ln(T / T0) of a temperature wave of 0.1 percent is a cancellation: take a larger wave.
        if (names[i].find("thermoelectric") != names[i].npos) c.set("initial-conditions.params.temperature.amplitude", "0.1");
        expect_same_tendency(c, scales_for(c), 0.3);
    }
}

INSTANTIATE_TEST_SUITE_P(Part, ScaledMaxwellExamples, ::testing::Range(0, 4));

TEST_F(ScaledMaxwell, EveryDimensionalKeyIsScaled)
{
    const NodeByNode numbers_only;
    for (const char* coefficients : {"hat", "ottinger"}) {
        SCOPED_TRACE(coefficients);
        const Config c = dissipative(coefficients);
        expect_same_tendency(c, scales_for(c), 0.3);
        expect_same_run(c, scales_for(c), 1e-10);
    }
    {
        // Fourier's conductivity has another unit, and a mass matrix in the weights another power of T per factor.
        SCOPED_TRACE("fourier");
        Config c = dissipative("ottinger");
        c.set("model.metric_brackets", "[{type: dissipative-em, coefficients: ottinger, heat_law: fourier, heat_conduction: 0.03,"
                                       " conductivity: 0.4, magnetization_relaxation: 0.02, hodge_star: {scheme: galerkin}}]");
        expect_same_run(c, scales_for(c), 1e-10);
    }
    for (const char* time : {"{shape: gaussian-pulse, center: 0.2, width: 0.3}", "{shape: ricker, center: 0.2, width: 0.3}"}) {
        SCOPED_TRACE(time);
        Config c = Config::load_string(kWave);
        c.set("model.forcings", std::string("[{type: current, amplitude: 0.6, time: ") + time + "}]");
        c.set("model.hamiltonian.epsilon", "{shape: sine, wavenumbers: [1, 0, 0], amplitude: 0.5, background: 2.0}");
        c.set("model.hamiltonian.mu", "{shape: sine, wavenumbers: [0, 1, 0], amplitude: 0.3, background: 1.5}");
        expect_same_tendency(c, scales_for(c), 0.3);
        expect_same_run(c, scales_for(c), 1e-11);
    }
}

TEST_F(ScaledMaxwell, EveryIntegratorRunsTheSame)
{
    const NodeByNode numbers_only;
    for (const auto& [method, options] : std::vector<std::pair<std::string, std::string>>{
             {"rk4", "{}"},
             {"stormer-verlet", "{half_steps: D}"},
             {"stormer-verlet", "{order: 4}"},
             {"yee", "{}"},
             {"yee", "{order: 4}"},
             {"leapfrog-me4", "{}"},
             {"composition", "{table: blanes-moan-prk4}"},
             {"energy-conserving", "{stages: 2, rtol: 1e-13, forcings: midpoint}"}}) {
        SCOPED_TRACE(method + " " + options);
        for (const bool driven : {false, true}) {
            Config c = Config::load_string(kWave);
            // The staggered methods of order 4 use the time derivatives of the current.
            if (driven)
                c.set("model.forcings", "[{type: current, amplitude: 0.6, direction: [0, 0, 1], "
                                        "time: {shape: sine, frequency: 0.8, ramp: 0.6}}]");
            c.set("timestepping", "{method: " + method + ", dt: 0.05, num_steps: 4}");
            c.set("timestepping." + method, options);
            expect_same_run(c, scales_for(c), 1e-11);
        }
    }
}

// ---------------------------------------------------------------- derivatives

TEST_F(ScaledMaxwell, OpenFacesRunTheSame)
{
    Config c = Config::load_string(kWave);
    c.set("mesh.periodic", "[false, true, true]");
    c.set("mesh.boundaries", "{x-low: {type: inflow, moving: true}, x-high: transmissive}");
    c.set("initial-conditions.params.reflected_at", "x-high");
    for (const char* method : {"leapfrog-ohmic", "rk4"}) {
        c.set("timestepping.method", method);
        expect_same_run(c, scales_for(c), 1e-11);
    }
}

TEST_F(ScaledMaxwell, HeatWallsAndAHallCurrentRunTheSame)
{
    for (const char* method : {"leapfrog-ohmic", "rk4"}) {
        Config c = dissipative();
        c.set("mesh.periodic", "[true, true, false]");
        c.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 0.03, conductivity: 0.4, hall_conductivity: {value: 0.7, direction: [0, 1, 1]}, "
                                       "heat_walls: {z-low: {heat_flux: {shape: sine, wavenumbers: [0, 1, 0], amplitude: 0.1, background: 0.2}}, z-high: {temperature: 1.6, transfer: 0.5}}}]");
        c.set("timestepping", "{method: " + std::string(method) + ", dt: 0.02, num_steps: 4}");
        expect_same_run(c, scales_for(c), 1e-10);
        c.set("model.metric_brackets", "[{type: dissipative-em, heat_conduction: 0.03, heat_walls: {z-high: {temperature: 1.6}}}]");
        expect_same_run(c, scales_for(c), 1e-10);
    }
}

TEST_F(ScaledMaxwell, DerivativesAreThoseOfTheUnscaledModel)
{
    const NodeByNode numbers_only;
    for (const char* coefficients : {"hat", "ottinger"}) {
        SCOPED_TRACE(coefficients);
        Config c = dissipative(coefficients);
        c.set("mesh.cells", "[6, 6, 6]");
        expect_same_derivatives(c, scales_for(c), 0.02);
    }
}
