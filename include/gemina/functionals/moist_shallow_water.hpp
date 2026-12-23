/**
 * @file moist_shallow_water.hpp
 * @brief Thermodynamics of moist thermal shallow water: the saturation curve and the entropy it belongs to.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/functional.hpp"

namespace gemina {

class ThermalShallowWaterHamiltonian;

/**
 * @brief The saturation mixing ratio of Zerroukat and Allen,
 *
 *     q_sat(pi, s) = q0 H0 / (2 pi) exp(alpha (1 - s / g)),   pi = dH/dS = H / 2 + b,
 *
 * a function of the buoyancy s and of pi, half the depth H plus the
 * topography b: over a flat bottom q0 H0 / H exp(alpha (1 - s / g)). It is
 * the curve on which the affinity of condensation of `moist-shallow-water`
 * vanishes (MoistShallowWaterEntropy).
 *
 * Keys: `q0` (0.002), `H0` (750), `g` (9.80616), `alpha` (20).
 */
struct SaturationCurve {
    Real q0 = 0.002;     ///< saturation mixing ratio at depth H0 and buoyancy g
    Real H0 = 750;       ///< reference depth
    Real g = 9.80616;    ///< reference buoyancy
    Real alpha = 20;     ///< sensitivity to the buoyancy

    /// @brief Read the keys from @p block (other keys are not looked at), with their values in the variables
    ///        of @p ctx (DecContext::scaled()). @throws ConfigError unless all are positive.
    [[nodiscard]] static SaturationCurve from(const Config& block, const DecContext& ctx);
    /// @brief q_sat(@p pi, @p s).
    [[nodiscard]] Real operator()(Real pi, Real s) const;
    /// @brief q_sat as a value-wise node.
    [[nodiscard]] declib::Expr operator()(const declib::Expr& pi, const declib::Expr& s) const;
    /// @brief exp(alpha (1 - s / g)) as a value-wise node.
    [[nodiscard]] declib::Expr exponential(const declib::Expr& s) const;
};

/**
 * @brief `moist-shallow-water`: the total entropy of moist thermal shallow water,
 *
 *     S_tot = sum_c h_c eta(s_c, q_c),   s = S / h,   q_v = Qv / h,
 *     eta   = (g / alpha) (1 - y) - L / (q0 H0) q_v^2,   y = exp(alpha (1 - s / g)),
 *
 * of the buoyancy density S = h s and the water densities, with L the
 * latent energy per mass of vapour (`latent_energy` of the
 * `moist-thermal-shallow-water` Hamiltonian, whose energy holds
 * -L sum Qv). Its derivatives
 *
 *     dS_tot/dS = y,   dS_tot/dQv = -2 L q_v / (q0 H0),   dS_tot/dQc = dS_tot/dQr = 0
 *
 * give the temperature T = pi / y (pi = dH/dS) and the affinity of
 * condensed water turning into vapour,
 *
 *     A = dS_tot/dQv - dS_tot/dQc + L / T = 2 L / (q0 H0) (q_sat(pi, s) - q_v),
 *
 * so the entropy of a closed cell is largest at saturation. S_tot is a
 * nonlinear function of conserved densities: the Poisson brackets conserve
 * it with the edge values that are made for it (`entropy-conserving` in
 * `curl-form` and `lie-poisson`, entropy_conserving_buoyancy()), and to
 * truncation error otherwise.
 *
 * YAML: `family` (`zerroukat-allen`, the only one) and the keys of
 * SaturationCurve. Needs the moist Hamiltonian with a positive
 * `latent_energy`.
 */
class MoistShallowWaterEntropy final : public Entropy {
public:
    /// @brief Build from the `entropy` block. @throws ConfigError on bad keys.
    MoistShallowWaterEntropy(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"h", "S", "Qv", "Qc", "Qr"}; }
    void bind_energy(const Hamiltonian& H) override;
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] Unit unit() const override { return Unit::value("S") * Unit::length(ctx_->dim()); }
    void bind(const VariableSet& vars) override;
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;

    /// @brief The saturation curve.
    [[nodiscard]] const SaturationCurve& saturation() const noexcept { return curve_; }
    /// @brief L, the latent energy of vapour (after bind_energy()).
    [[nodiscard]] Real latent_energy() const noexcept { return L_; }

    /**
     * @brief The value s_e of the buoyancy on an edge between two cells for
     *        which the transports of h, S and the water densities conserve
     *        S_tot, with arithmetic means for the mixing ratios:
     *
     *     s_e = g - (g / alpha) ln I(y_1, y_2)
     *         = (s_1 + s_2) / 2 - (g / alpha) (d coth d - 1),   d = alpha (s_1 - s_2) / (2 g),
     *
     * I(a, b) = (b^b / a^a)^(1/(b - a)) / e the identric mean. @p mean is
     * the mean and @p jump the difference of s (either sign) per edge.
     */
    [[nodiscard]] declib::Expr entropy_conserving_buoyancy(const declib::Expr& mean, const declib::Expr& jump) const;

private:
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    SaturationCurve curve_;
    Real L_ = 0;
    std::size_t ih_ = 0, iS_ = 0, iv_ = 0;
};

/// @brief @p S as a MoistShallowWaterEntropy. @throws ConfigError (at @p path, saying that @p what needs it) otherwise.
[[nodiscard]] const MoistShallowWaterEntropy& moist_entropy(const Entropy* S, const std::string& path,
                                                            const std::string& what);

} // namespace gemina
