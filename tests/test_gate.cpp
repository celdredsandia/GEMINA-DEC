// Mass conservation: a tracer advected by a prescribed flux, configured from YAML,
// conserves mass to round-off. CTest runs this file on 1, 2 and 4 ranks.
#include <gtest/gtest.h>

#include <cmath>

#include "gemina/core/config.hpp"
#include "gemina/system/components.hpp"
#include "gemina/system/simulation.hpp"

using namespace gemina;

namespace {

const char* kBase = R"(
mesh: {dim: 2, cells: [24, 24], lengths: [1.0, 1.0], periodic: true}
model:
  type: prescribed-advection
  velocity: {type: uniform, value: [1.0, 0.5]}
  transport: {reconstruction: weno5}
  variables:
    tracers: [{name: q}]
initial-conditions:
  name: tracer-fields
  params:
    q: {shape: gaussian, center: [0.5, 0.5], width: 0.1}
timestepping: {method: ssprk3, cfl: 0.4, num_steps: 30}
)";

Config base() { return Config::load_string(kBase); }

Real max_relative_drift(const Simulation& sim, const std::string& key)
{
    const auto& h = sim.history();
    const Real m0 = h.front().get(key);
    Real d = 0;
    for (const auto& row : h) d = std::max(d, std::abs(row.get(key) - m0) / std::abs(m0));
    return d;
}

Real run_error(Config c)
{
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    return sim.history().back().get("error_q");
}

class Gate : public ::testing::TestWithParam<std::string> {
protected:
    static void SetUpTestSuite() { register_builtin_components(); }
};

} // namespace

TEST_P(Gate, UniformFluxConservesMassToRoundOff)
{
    Config c = base();
    c.set("model.transport.reconstruction", GetParam());
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    EXPECT_LT(max_relative_drift(sim, "mass_q"), 1e-13);
    EXPECT_EQ(sim.history().size(), 31u);
}

TEST_P(Gate, SolidBodyRotationConservesMassToRoundOff)
{
    Config c = base();
    c.set("model.transport.reconstruction", GetParam());
    c.set("model.velocity", "{type: solid-body, angular_velocity: 6.283185307179586, center: [0.5, 0.5]}");
    c.set("initial-conditions.params.q", "{shape: cosine-bell, center: [0.5, 0.75], radius: 0.15}");
    Simulation sim(PETSC_COMM_WORLD, c);
    sim.run();
    EXPECT_LT(max_relative_drift(sim, "mass_q"), 1e-13);
    // The exact solution is the initial bell pulled back by the rotation, which stays inside the domain.
    ASSERT_TRUE(sim.history().back().contains("error_q"));
    EXPECT_TRUE(std::isfinite(sim.history().back().get("error_q")));
}

INSTANTIATE_TEST_SUITE_P(Reconstructions, Gate, ::testing::Values("centered", "upwind", "weno3", "weno5"));

TEST(GateDims, OneAndThreeDimensionsConserveMass)
{
    register_builtin_components();
    {
        Config c = base();
        c.set("mesh", "{dim: 1, cells: [64], lengths: [1.0], periodic: true}");
        c.set("model.velocity.value", "[1.0]");
        c.set("initial-conditions.params.q", "{shape: cosine-bell, center: [0.5], radius: 0.2}");
        c.set("timestepping", "{method: kinnmark-gray, kinnmark-gray: {stages: 5, order: 3}, cfl: 1.0, num_steps: 40}");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        EXPECT_LT(max_relative_drift(sim, "mass_q"), 1e-13);
    }
    {
        Config c = base();
        c.set("mesh", "{dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true}");
        c.set("model.velocity.value", "[1.0, -0.5, 0.25]");
        c.set("initial-conditions.params.q", "{shape: gaussian, center: [0.5, 0.5, 0.5], width: 0.2}");
        c.set("timestepping.num_steps", "10");
        Simulation sim(PETSC_COMM_WORLD, c);
        sim.run();
        EXPECT_LT(max_relative_drift(sim, "mass_q"), 1e-13);
    }
}

TEST(GateAccuracy, WENO5TranslationConvergesAtFifthOrder)
{
    register_builtin_components();
    std::vector<Real> errors;
    for (int n : {16, 32}) {
        Config c = base();
        c.set("mesh.cells", "[" + std::to_string(n) + ", " + std::to_string(n) + "]");
        c.set("initial-conditions.params.q", "{shape: sine, wavenumbers: [1, 1], background: 2}");
        c.set("timestepping", "{method: rk4, cfl: 0.2, final_time: 1.0}");
        errors.push_back(run_error(c));
    }
    const Real order = std::log2(errors[0] / errors[1]);
    EXPECT_GT(order, 4.5) << errors[0] << " " << errors[1];
}

TEST(GateConfig, MistakesAreConfigErrors)
{
    register_builtin_components();
    auto expect_config_error = [](const std::string& key, const std::string& value) {
        Config c = base();
        c.set(key, value);
        EXPECT_THROW(Simulation(PETSC_COMM_WORLD, c), ConfigError) << key << " = " << value;
    };
    expect_config_error("meshh", "{}");
    expect_config_error("timestepping.dt", "0.01");          // dt and cfl together
    expect_config_error("timestepping.final_time", "1.0");   // num_steps and final_time together
    expect_config_error("timestepping.method", "rk7");
    expect_config_error("model.type", "shallow-water");
    expect_config_error("model.transport.reconstruction", "weno9");
    expect_config_error("model.variables.tracers", "[{name: q, degree: 3}]");          // above the dimension
    expect_config_error("model.variables.tracers", "[{name: q, bundle: tangential}]");
    expect_config_error("model.variables.tracers", "[{name: q, rank: 2}]");            // rank without bundle: trivial
    expect_config_error("model.velocity.representation", "covector");
    expect_config_error("initial-conditions.params.q.shape", "square");
}
