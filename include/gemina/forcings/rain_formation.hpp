/**
 * @file rain_formation.hpp
 * @brief Conversion of cloud water into rain.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/forcing.hpp"

namespace gemina {

/**
 * @brief `rain-formation`: cloud above a threshold turns into rain,
 *
 *     Qr_t = rate max(Qc - threshold h, 0),   Qc_t = -Qr_t.
 *
 * It conserves the water of every cell and changes neither the energy nor
 * the entropy of the model (cloud and rain hold the same latent energy and
 * the entropy `moist-shallow-water` reads the vapour only), so it is a
 * forcing and not a metric bracket. An explicit method needs
 * dt < 1 / rate. Rain does not fall out of the layer.
 *
 * In a step with a `step_limiter` it is part of the bounded stage: it comes
 * after the transport and takes no more cloud than that leaves, or with
 * `equilibrium: cap` than what is above the threshold then, for any dt.
 *
 * YAML: `rate` (required, per second), `threshold` (1e-4, a mixing ratio).
 */
class RainFormation final : public Forcing {
public:
    /// @brief Build from the forcing's block. @throws ConfigError on bad parameters.
    RainFormation(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::string name() const override { return "rain-formation"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"h", "Qc", "Qr"}; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH) const override;
    [[nodiscard]] bool limits_to_budget() const override { return true; }
    [[nodiscard]] std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& dH,
                                                             const StateExprs& budget, bool caps) const override;

private:
    Real rate_ = 0, threshold_ = 1e-4;
    std::size_t ih_ = 0, ic_ = 0, ir_ = 0;
};

} // namespace gemina
