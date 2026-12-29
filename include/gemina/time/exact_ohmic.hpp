/**
 * @file exact_ohmic.hpp
 * @brief Ohmic conduction as an exact step of its own.
 */
#pragma once

#include <string>

#include "gemina/time/integrator.hpp"

namespace gemina {

/**
 * @brief `exact-ohmic`: the metric bracket `dissipative-em` with `conductivity` alone, solved exactly
 *        (DissipativeEM::advance()).
 *
 * For a `split` group whose only term is `dissipative-em`. D decays exponentially and its energy heats the medium, so the
 * energy is conserved to round-off and no step is too long for stability. The method has no keys.
 */
class ExactOhmic final : public Integrator {
public:
    /// @brief Build from the method's block. @throws ConfigError on any key.
    explicit ExactOhmic(const Config& block) { block.expect_keys({}); }
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "exact-ohmic"; }
    [[nodiscard]] bool variable_step() const override { return true; }
    [[nodiscard]] bool uses_tendency() const override { return false; }
    void check(const System& system, const std::string& path) const override;
};

/// @brief Register `exact-ohmic`.
void register_exact_ohmic();

} // namespace gemina
