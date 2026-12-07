/**
 * @file viscous_regularization.hpp
 * @brief A thermodynamically compatible viscous regularization (Guermond-Popov style) as a metric bracket.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

/**
 * @brief `viscous-regularization`: Guermond and Popov's viscous
 *        regularization of the Euler equations, written for the mass
 *        density rho, the momentum density m and the entropy density s as a
 *        metric bracket in Onsager form.
 *
 * The bracket is a sum of channels, each a force Phi_k, linear in the
 * gradient of a functional, and a nonnegative weight W_k:
 *
 *     (A, G) = sum_k sum Phi_k(dA) W_k Phi_k(dG),
 *
 * and the tendency is M(x; dH) dS. Every force vanishes on dH, so energy is
 * conserved exactly, (S, S) >= 0, and the bracket is symmetric. With
 * point values at the cell centers (dA = (a_rho, a_m, a_s), u = m / rho,
 * T = dH/ds, [.] the jump across a face, mean the mean of the two cells):
 *
 * - **mass** (Guermond-Popov's kappa grad rho, with the momentum flux
 *   kappa grad rho (x) u): on every face,
 *
 *       Phi = [a_rho] + mean(u) . [a_m] - mean(a_s) / mean(T) [mu],
 *
 *   with mu = dU/drho evaluated at dH. At dH, [B_rho] + mean(u) . [u] = [mu]
 *   exactly, so the force vanishes; the mass flux Y carries the momentum
 *   flux mean(u) Y, a face flux, so total momentum is conserved (a force
 *   with u inside the jump would not conserve it). The weight is |f| / h kappa theta with theta chosen per face
 *   so that the flux for G = dS is exactly -kappa [rho] / h, capped at
 *   rho T / c^2 (the value that gives this flux for isentropic variations)
 *   and zero where the force and [rho] disagree in sign.
 * - **momentum** (rho nu grad u), `stress: velocity-jump` (default): on every
 *   face and for every component k,
 *
 *       Phi = [a_m,k] - mean(a_s) / mean(T) [u_k],
 *
 *   weight |f| / h rho nu mean(T). The stencil is compact, so the odd-even
 *   modes of centered transport are damped.
 *   `stress: symmetric-gradient` (rho nu grad^s u, rotation invariant): at
 *   every cell center Phi = grad^s a_m - (a_s / T) grad^s u with grad^s the
 *   symmetric part of DecLib++'s VelocityGradient (centered, one-sided at
 *   non-periodic boundaries), weight |cell| rho nu T. Its centered gradient
 *   does not see odd-even modes.
 * - **entropy** (heat conduction epsilon rho c_v grad T): on every face,
 *
 *       Phi = Tg [a_s / T],
 *
 *   with Tg = sqrt(T_1 T_2) the geometric mean, so that Tg^2 [1/T] = -[T]
 *   for any temperature jump; weight |f| / h epsilon C, with C = T (ds/dT)
 *   at fixed rho (rho c_v for an ideal gas).
 *
 * The temperature-weighted mean mean(a_s) / mean(T) of a_s / T keeps the
 * entropy carried by the mass and momentum fluxes bounded across strong
 * temperature jumps; any mean that reproduces 1 for a_s = T keeps every force
 * zero on dH.
 *
 * The entropy density receives the dissipated energy, so the entropy grows
 * by (S, S) = sum_k sum W_k Phi_k(dS)^2 >= 0 whenever T > 0. Boundary faces
 * carry no diffusive flux.
 *
 * **Coefficients.** One base viscosity nu per cell sets kappa = `mass` nu,
 * nu_m = `momentum` nu and epsilon = `entropy` nu (default multipliers 1;
 * 0 switches a channel off). The coefficients are computed in prepare()
 * and frozen while the bracket is applied, so symmetry, positivity and
 * degeneracy hold however they are computed. `coefficient.type`:
 *
 * - `wavespeed`: nu = c_max h (|u| + c), first order and robust
 *   (`c_max`, default 0.5);
 * - `entropy-viscosity`: nu = min(c_max h (|u| + c), c_E h^2 R / n), with a
 *   residual R per cell and a normalization n = max |q - mean q| of the
 *   quantity q whose residual it is (`c_E`, default 8, chosen on Sod's
 *   problem). Time derivatives come from the Poisson part of the tendency
 *   and fluxes from a centered divergence. `residual`:
 *   - `energy` (default): q = E, R = |dE/dt + div((E + p) u)|. With s a
 *     prognostic variable, E(rho, m, s) is the nonlinear function whose
 *     local balance the discrete Lie-Poisson bracket does not keep at shocks.
 *   - `specific-entropy`: q = sigma = s / rho, R = |d sigma/dt + u . grad sigma|
 *     with u . grad sigma = div(sigma u) - sigma div u. Large wherever sigma
 *     jumps: at contacts, and at shocks only in proportion to their entropy
 *     jump.
 *   - `entropy-function`: q = eta = rho (sigma - sigma_0)^2 with sigma_0 the
 *     mean specific entropy, R = |d eta/dt + div(eta u)|. (The residual of s
 *     itself vanishes identically, since the bracket advances s by its own
 *     flux divergence.)
 *   - a list, such as `[energy, specific-entropy]`: the largest normalized
 *     residual R / n of the list, so shocks (energy) and contacts (entropy)
 *     both switch the viscosity on.
 * - `constant`: nu = `value`.
 *
 * `face`: the face viscosity is the `mean` of nu over the two cells
 * (default) or the larger value, `max` (Rusanov's local maximum).
 *
 * `limiter` (default `none`) scales the face viscosity of each channel by a
 * factor in [0, 1], frozen in prepare() like nu, so the bracket stays
 * symmetric and dissipative:
 *
 * - `minbee`, `van-leer`, `van-albada`: 1 - min(L(j_- / j), L(j_+ / j)),
 *   with j the jump of an indicator q across the face, j_-, j_+ the jumps
 *   across the faces before and after it along the same axis, and L the
 *   limiter clipped to [0, 1] (minbee r, van Leer 2r / (1 + r), van Albada
 *   (r^2 + r) / (r^2 + 1)). Smooth monotone data is barely diffused; local
 *   extrema, discontinuities and faces next to a boundary keep the full
 *   viscosity.
 * - `jameson`: min(1, `switch_scale` max(psi_1, psi_2)) over the two cells,
 *   psi = |q_- - 2 q + q_+| / (q_- + 2 q + q_+) along the face's axis
 *   (one-sided next to a boundary), `switch_scale` default 4 (best of 1, 4,
 *   10, 30 on Sod's problem).
 * - `compression`: max(psi_1, psi_2) with psi = (div u)^2 / ((div u)^2 +
 *   |curl u|^2 + (t (|u| + c) / h)^2) where div u < 0 and 0 elsewhere
 *   (`compression_threshold` t, default 0.01), from the centered velocity
 *   gradient: full viscosity in shocks, none in expansions, and a Ducros
 *   factor against vortices.
 *
 * `limiter_variable` picks the indicator q of the ratio limiters and of
 * `jameson`: `energy` (total energy density, default of the ratio limiters),
 * `density`, `pressure` (default of `jameson`), or `channel`: density for
 * the mass channel, each velocity component (the largest factor) for the
 * momentum channel (pressure with `jameson`) and temperature for the entropy
 * channel. `face: max` and the limiters need `stress: velocity-jump`.
 *
 * h is the smallest cell width. Needs a FluidHamiltonian (such as
 * `compressible-euler`), the `lie-poisson` momentum m, and
 * `twisted-on-primal`.
 *
 * YAML: `coefficient` (block above), `mass`, `momentum`, `entropy`
 * (channel multipliers), `stress` (`velocity-jump` or `symmetric-gradient`).
 *
 * Statistics: `max_viscosity` (the largest nu of the last application) and,
 * with a limiter, `mean_limiter_factor` (the mean factor over the interior
 * faces and the three channels).
 */
class ViscousRegularization final : public MetricBracket {
public:
    /// @brief Build from the bracket block. @throws ConfigError on bad keys or values.
    ViscousRegularization(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~ViscousRegularization() override;

    [[nodiscard]] std::string name() const override { return "viscous-regularization"; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void prepare(const State& x, const Gradient& dH, const State& poisson) const override;
    void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const override;
    void statistics(const State& x, StatsRow& row) const override;

    /// @brief The base viscosity nu per cell of the last prepare() (for tests).
    [[nodiscard]] const std::vector<Real>& viscosity() const noexcept { return nu_; }
    /// @brief The limiter value phi per local face of the last prepare(); the face viscosity
    ///        is scaled by 1 - phi. Empty without a limiter (for tests).
    [[nodiscard]] const std::vector<Real>& limiter() const noexcept { return phi_; }

private:
    enum class Coefficient { Wavespeed, EntropyViscosity, Constant };
    enum class Stress { VelocityJump, SymmetricGradient };
    enum class Limiter { None, Minbee, VanLeer, VanAlbada, Jameson, Compression };
    enum class Indicator { Energy, Density, Pressure, Channel };
    enum class Residual { Energy, SpecificEntropy, EntropyFunction };
    struct Ops;

    /// Lowers nu_ to the entropy viscosity c_E h^2 R / n where that is smaller.
    void residual_viscosity(const State& x, const State& poisson, const Gradient& dH, const CellThermodynamics& th) const;
    /// The limiter factors of the three channels (Ops::fac), from @p th and the frozen velocity.
    void limit(const CellThermodynamics& th) const;
    /// The largest limiter factor over the cell indicators @p qs, per face, into @p out.
    void indicator_factor(const std::vector<std::vector<Real>>& qs, declib::Form& out) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient coefficient_ = Coefficient::Wavespeed;
    Stress stress_ = Stress::VelocityJump;
    Limiter limiter_ = Limiter::None;
    Indicator indicator_ = Indicator::Energy;
    std::vector<Residual> residuals_;
    bool face_max_ = false;
    Real switch_scale_ = 4, compression_threshold_ = 0.01;
    Real c_max_ = 0.5, c_E_ = 8, value_ = 0;
    Real w_mass_ = 1, w_momentum_ = 1, w_entropy_ = 1;
    const FluidHamiltonian* fluid_ = nullptr;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    mutable std::vector<Real> nu_;
    mutable Real max_nu_ = 0;
    mutable std::vector<Real> phi_;
    mutable Real mean_factor_ = 1;
};

} // namespace gemina
