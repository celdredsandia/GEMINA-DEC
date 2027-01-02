/**
 * @file shallow_water_entropy.hpp
 * @brief An entropy of thermal shallow water that is a function of the buoyancy.
 */
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gemina/system/functional.hpp"

namespace gemina {

/**
 * @brief `shallow-water`: an entropy of (dry) thermal shallow water,
 *
 *     S_tot = sum_c h_c eta(s_c),   s = S / h,
 *
 *     ideal-gas-like:    eta = g ln(s / g),                            dS_tot/dS = g / s,
 *     zerroukat-allen:   eta = (g / alpha) (1 - exp(alpha (1 - s / g))),   dS_tot/dS = exp(alpha (1 - s / g)).
 *
 * The total of S (`total-entropy` with `variable: S`) is an entropy of the
 * equations too, but a linear one: mixing water of different
 * buoyancy does not raise it. These do, because eta is concave. They are the ones of
 * MoistShallowWaterEntropy without vapour.
 *
 * With `ideal-gas-like` the equations over a flat bottom are those of an ideal gas with gamma = 2, of the density h, the
 * pressure h S / 2 and the temperature h s / (2 g), and the energy is a convex function of h, m and h eta. It needs
 * s > 0.
 *
 * S_tot is conserved by the Poisson brackets to truncation error.
 *
 * YAML: `family` (`ideal-gas-like`, the default, or `zerroukat-allen`), `g` (9.80616, the buoyancy where eta is 0)
 * and `alpha` (20, `zerroukat-allen` only).
 */
class ShallowWaterEntropy final : public Entropy {
public:
    /// @brief Build from the `entropy` block. @throws ConfigError on bad keys.
    ShallowWaterEntropy(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"h", "S"}; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] Unit unit() const override { return Unit::value("S") * Unit::length(ctx_->dim()); }
    void bind(const VariableSet& vars) override;
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;

private:
    std::shared_ptr<const DecContext> ctx_;
    bool ideal_gas_ = true;
    Real g_ = 9.80616, alpha_ = 20;
    std::size_t ih_ = 0, iS_ = 0;
};

} // namespace gemina
