/**
 * @file sponge.hpp
 * @brief Relaxation towards an exterior state beside open sides.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "gemina/system/forcing.hpp"

namespace gemina {

/**
 * @brief `sponge`: relaxation of the state towards a given one in strips along sides of the domain,
 *
 *     x_t = -rate s(d) (x - x_ref),   s(d) = (1 - d / width)^2 for d < width, else 0,
 *
 * with d the distance to the nearest of the sides. Every variable relaxes, each degree of freedom with the mean of s over
 * its cell, face or edge, so a state equal to x_ref stays as it is. It damps what the conditions at open sides reflect, such as waves that meet
 * them at an angle. It changes the energy, the masses and the entropy. An explicit method needs dt < 2 / rate.
 *
 * YAML: `width` and `rate` (per second), both required; `sides` (default: every side with an open part), a list of
 * `x-low`, `x-high`, ...; `state`, an `initial-conditions` block `{name, params}` for x_ref (default: the state at the
 * start of the run).
 *
 * Statistics: `sponge_energy_rate`, the rate at which it changes the energy.
 */
class Sponge final : public Forcing {
public:
    /// @brief Build from the forcing's block. @throws ConfigError on bad parameters.
    Sponge(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~Sponge() override;

    [[nodiscard]] std::string name() const override { return "sponge"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {}; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH) const override;
    [[nodiscard]] Config reference_state() const override { return state_; }
    void set_reference(const State& x) override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

private:
    [[nodiscard]] Real strength(std::span<const Real> x) const;

    std::shared_ptr<const DecContext> ctx_;
    Real width_ = 0, rate_ = 0;
    std::vector<std::array<int, 2>> sides_; // axis, side
    Config state_;
    const Hamiltonian* H_ = nullptr;
    const VariableSet* vars_ = nullptr;
    std::vector<std::size_t> relaxed_;
    std::vector<std::shared_ptr<declib::Form>> rates_, sources_; // rate s and rate s x_ref of each of them
    std::vector<std::shared_ptr<const declib::TopologicalPairing>> pairings_; // null for a boundary variable, which has no energy
};

} // namespace gemina
