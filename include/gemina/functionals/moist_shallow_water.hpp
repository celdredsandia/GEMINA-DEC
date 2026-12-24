/**
 * @file moist_shallow_water.hpp
 * @brief Thermodynamics of moist thermal shallow water: the saturation curve and the entropy it belongs to.
 */
#pragma once

#include <functional>
#include <memory>
#include <string>
#include <vector>

#include "gemina/system/functional.hpp"

namespace gemina {

class ThermalShallowWaterHamiltonian;

/**
 * @brief The saturation mixing ratio, a function of the buoyancy s and of
 *        pi = dH/dS = H / 2 + b, half the depth H plus the topography b.
 *
 * It is the curve on which the affinity of condensation of
 * `moist-shallow-water` vanishes (MoistShallowWaterEntropy), one per family of
 * that entropy:
 *
 *     zerroukat-allen:  q_sat = q0 H0 / (2 pi) exp(alpha (1 - s / g)),
 *     ideal-gas-like:   q_sat = q0 exp(alpha (H0 g / (2 pi s) - 1)).
 *
 * Both are q0 at the depth H0 and the buoyancy g over a flat bottom, and
 * change there by the factor exp(-alpha ds / g) with s. The first is that of
 * Zerroukat and Allen, over a flat bottom q0 H0 / H exp(alpha (1 - s / g)). The
 * second is the exponential of the latent energy over a temperature
 * proportional to pi s, so it is alpha times as sensitive to the depth.
 *
 * Keys: `family` (`zerroukat-allen`), `q0` (0.002), `H0` (750), `g` (9.80616), `alpha` (20).
 */
struct SaturationCurve {
    /// @brief The families of the entropy.
    enum class Family { ZerroukatAllen, IdealGasLike };
    Real q0 = 0.002;     ///< saturation mixing ratio at depth H0 and buoyancy g
    Real H0 = 750;       ///< reference depth
    Real g = 9.80616;    ///< reference buoyancy
    Real alpha = 20;     ///< sensitivity to the buoyancy
    Family family = Family::ZerroukatAllen; ///< the entropy it belongs to

    /// @brief Read the keys from @p block (other keys are not looked at), with their values in the variables
    ///        of @p ctx (DecContext::scaled()). @throws ConfigError unless all are positive.
    [[nodiscard]] static SaturationCurve from(const Config& block, const DecContext& ctx);
    /// @brief q_sat(@p pi, @p s).
    [[nodiscard]] Real operator()(Real pi, Real s) const;
    /// @brief q_sat as a value-wise node.
    [[nodiscard]] declib::Expr operator()(const declib::Expr& pi, const declib::Expr& s) const;
    /// @brief -d ln q_sat / ds at fixed pi as a value-wise node.
    [[nodiscard]] declib::Expr log_slope(const declib::Expr& pi, const declib::Expr& s) const;
    /// @brief dS_tot/dS = pi / T of the entropy, exp(alpha (1 - s / g)) or g / s, as a value-wise node.
    [[nodiscard]] declib::Expr entropy_slope(const declib::Expr& s) const;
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
 * so the entropy of a closed cell is largest at saturation.
 *
 * That is the family `zerroukat-allen`. The family `ideal-gas-like` is
 *
 *     eta = g ln(s / g) - R q_v (ln(q_v / q_*) - 1),   R = 2 L / (alpha H0),   q_* = q0 exp(-alpha),
 *     dS_tot/dS = g / s,   dS_tot/dQv = -R ln(q_v / q_*),   T = pi s / g,   A = R ln(q_sat / q_v),
 *
 * with its own saturation curve (SaturationCurve). It needs s > 0. The logarithm is that of
 * max(q_v, 1e-30), so the affinity of dry air is large and finite.
 *
 * S_tot is a
 * nonlinear function of conserved densities: the Poisson brackets conserve
 * it with the edge values that are made for it (`entropy-conserving` in
 * `curl-form` and `lie-poisson`, entropy_conserving_buoyancy()), and to
 * truncation error otherwise.
 *
 * YAML: `family` (`zerroukat-allen`, the default, or `ideal-gas-like`) and the keys of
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

    /// @brief A map from two cells to the edge between them: the mean or the difference (either sign) of their values.
    using EdgeMap = std::function<declib::Expr(const declib::Expr&)>;

    /**
     * @brief The value s_e of the buoyancy @p s on an edge between two cells for
     *        which the transports of h, S and the water densities conserve
     *        S_tot, with vapour_edge_value() for the mixing ratios:
     *
     *     s_e = g - (g / alpha) ln I(y_1, y_2)
     *         = (s_1 + s_2) / 2 - (g / alpha) (d coth d - 1),   d = alpha (s_1 - s_2) / (2 g),
     *
     * I(a, b) = (b^b / a^a)^(1/(b - a)) / e the identric mean, and for `ideal-gas-like`
     * s_e = s_1 s_2 / M(s_1, s_2), M(a, b) = (a - b) / ln(a / b) the logarithmic mean.
     */
    [[nodiscard]] declib::Expr entropy_conserving_buoyancy(const declib::Expr& s, const EdgeMap& mean, const EdgeMap& jump) const;
    /// @brief The value of the mixing ratio @p q of vapour that goes with it: the arithmetic mean, or the
    ///        logarithmic one for `ideal-gas-like`. The entropy does not depend on other ratios, which take any value.
    [[nodiscard]] declib::Expr vapour_edge_value(const declib::Expr& q, const EdgeMap& mean, const EdgeMap& jump) const;
    /**
     * @brief The mobility k of vapour on an edge, for which k times the difference of dS_tot/dQv is minus that of
     *        q_v: q0 H0 / (2 L), or the logarithmic mean of @p q over R.
     */
    [[nodiscard]] declib::Expr vapour_mobility(const declib::Expr& q, const EdgeMap& mean, const EdgeMap& jump) const;
    /// @brief The mobility k in a cell for which k A = q_sat - q_v, from @p q_sat and @p q.
    [[nodiscard]] declib::Expr reaction_mobility(const declib::Expr& q_sat, const declib::Expr& q) const;
    /// @brief 1 / R, the mobility of condensed water per unit of its mixing ratio: alpha H0 / (2 L), and H0 / (2 L) for
    ///        `zerroukat-allen`, where the mobility of vapour is that at q_v = q0.
    [[nodiscard]] Real condensate_mobility() const;

private:
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    SaturationCurve curve_;
    Real L_ = 0;
    Real dry_ = 1e-30; // mixing ratios below this one have its logarithm
    std::size_t ih_ = 0, iS_ = 0, iv_ = 0;
};

/// @brief @p S as a MoistShallowWaterEntropy. @throws ConfigError (at @p path, saying that @p what needs it) otherwise.
[[nodiscard]] const MoistShallowWaterEntropy& moist_entropy(const Entropy* S, const std::string& path,
                                                            const std::string& what);

} // namespace gemina
