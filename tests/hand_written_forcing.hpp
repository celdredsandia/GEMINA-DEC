// A forcing without an expression graph, registered for the tests only: every
// component of the examples is a graph (or a frozen-coefficient graph node), so
// the refusal of implicit methods and the naming of hand-written components
// need one of their own.
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/components.hpp"
#include "gemina/system/forcing.hpp"

namespace gemina::test {

/// Adds nothing, by hand: no expression(), so it enters the graphs as a hand-written node.
class HandWrittenForcing final : public Forcing {
public:
    [[nodiscard]] std::string name() const override { return "test-hand-written"; }
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {}; }
    void bind(const VariableSet&, const Hamiltonian&) override {}
    void apply(Real, const State&, State&) const override {}
};

/// Registers "test-hand-written" (idempotent).
inline void register_hand_written_forcing()
{
    ForcingRegistry::instance().add(
        "test-hand-written",
        [](std::shared_ptr<const DecContext>, const Config&) { return std::make_unique<HandWrittenForcing>(); },
        "tests only: a forcing without an expression graph");
}

/// A Maxwell plane wave with that forcing.
inline const char* hand_written_plane_wave()
{
    return R"(
mesh: {dim: 3, cells: [8, 8, 8], lengths: [1.0, 1.0, 1.0], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian: {type: maxwell, epsilon: 1.0, mu: 1.0}
  forcings: [{type: test-hand-written}]
initial-conditions:
  name: plane-wave
  params: {wavenumbers: [1, 1, 0], polarization: [0, 0, 1]}
timestepping: {method: sdirk2, dt: 0.01, num_steps: 1}
)";
}

} // namespace gemina::test
