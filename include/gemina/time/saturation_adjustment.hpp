/**
 * @file saturation_adjustment.hpp
 * @brief The phase changes of moist shallow water as a step of their own.
 */
#pragma once

#include <string>

#include "gemina/time/integrator.hpp"

namespace gemina {

/**
 * @brief `saturation-adjustment`: backward Euler for the metric bracket
 *        `phase-change` alone, solved cell by cell
 *        (PhaseChangeBracket::advance()).
 *
 * For a `split` group whose only term is `phase-change`. Energy and water
 * are conserved to round-off for any step and any number of iterations.
 * With `tau: 0` in the bracket the step takes every cell to saturation, or
 * to dry air when its condensed water does not suffice.
 *
 * YAML (`saturation-adjustment` block): `iterations` (4), the number of
 * Newton iterations.
 */
class SaturationAdjustment final : public Integrator {
public:
    /// @brief Build from the method's block. @throws ConfigError on bad keys.
    explicit SaturationAdjustment(const Config& block);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "saturation-adjustment"; }
    [[nodiscard]] bool variable_step() const override { return true; }
    [[nodiscard]] bool uses_tendency() const override { return false; }
    void check(const System& system, const std::string& path) const override;

private:
    int iterations_ = 4;
};

/// @brief Register `saturation-adjustment`.
void register_saturation_adjustment();

} // namespace gemina
