/**
 * @file viscous_regularization.hpp
 * @brief A thermodynamically compatible viscous regularization (Abgrall-Busto-Dumbser, Svärd) as a metric bracket.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

class LiePoissonBracket;

/**
 * @brief `viscous-regularization`: a thermodynamically compatible viscous
 *        regularization of the Euler equations for the mass density rho,
 *        the momentum density m and the entropy density s, as a metric
 *        bracket in Onsager form.
 *
 * The bracket is a sum of channels, each a force Phi_k, linear in the
 * gradient of a functional, and a nonnegative weight W_k:
 *
 *     (A, G) = sum_k sum Phi_k(dA) . W_k Phi_k(dG),
 *
 * and the tendency is M(x; dH) dS. Every force vanishes on dH, so energy is
 * conserved exactly, (S, S) >= 0, and the bracket is symmetric. Point values
 * live at the cell centers (dA = (a_rho, a_m, a_s), u = m / rho, T = dH/ds,
 * r = dH/drho, g = r + |u|^2 / 2 the chemical potential); [.] is the jump
 * across a face and mean the arithmetic mean of its two cells.
 *
 * This is the Abgrall-Busto-Dumbser regularization in the metriplectic form
 * (F, G) = int eps T sum_j (D_j F)^T A^-1 (D_j G), D_j F = d_j F_q - F_s / T d_j dH,
 * which is common diffusion eps Lap (rho, m, E) of the conservative
 * variables (Svärd's model), with the stress chosen by `stress`. Every
 * channel reads the cell values of the conservative-variable gradient
 *
 *     phi = (a_rho - r a_s / T,  a_m - u a_s / T,  a_s / T),
 *
 * (phi = (0, 0, 1) on dH, so jumps of phi vanish on dH cell by cell, and
 * phi = (-r/T, -u/T, 1/T), the entropy variables, on dS). One face
 * viscosity eps (block `coefficient`) is shared by every channel, as the
 * continuous bracket requires. The face mobilities are secant (BFGS) updates of the
 * inverse entropy Hessian K^-1 at the face (the mean of the two cells' K^-1):
 * L = L0 - L0 z z^T L0 / (z^T L0 z) + d d^T / (z^T d), with z the jump of the
 * entropy variables and d the jump of the matching conservative variables,
 * so that L z = d exactly. L is symmetric positive definite because the
 * entropy is strictly concave (z^T d > 0); where the jump is too small to
 * resolve z^T d, L = L0.
 *
 * - `stress: symmetric` (default; rotation invariant): two channels.
 *   - **mass and internal energy**: forces
 *
 *         X_rho = [phi_rho] + mean(u) . [phi_m] + K [phi_E],   X_E = [phi_E],
 *
 *     K = |mean(u)|^2 - mean(|u|^2) / 2, so that on dS the forces are exactly
 *     the jumps of the entropy variables (-g/T, 1/T) of rho and the internal
 *     energy density rho e. Weight |f| / h eps L with L the 2 x 2 secant
 *     mobility: the mass flux is exactly eps [rho] / h and the internal-energy
 *     flux eps [rho e] / h (Guermond-Popov with equal mass and thermal
 *     diffusivities). The momentum and the kinetic energy are carried by
 *     mean(u) and K on the face, so momentum is conserved.
 *   - **stress** tau = `stress_factor` eps rho grad^s u (default factor 1,
 *     Guermond-Popov's stress, equal to the full-gradient stress eps rho grad u in
 *     one dimension): on a face normal to axis b, the face gradient G of a
 *     cell vector field w has the normal derivatives d_b w_k from the compact
 *     jump [w_k] / h_b and the tangential derivatives d_k w_b from the face
 *     mean of DecLib++'s VelocityGradient (centered, one-sided at
 *     non-periodic boundaries). The force is the b-th row of the symmetric
 *     part, Psi_k = sym(G(a_m))_kb - mean(a_s) / mean(T) sym(G(u))_kb, so
 *     that summing the faces of every axis counts each entry of grad^s once;
 *     weight |cell| factor eps mean(rho) mean(T). The compact normal jumps
 *     damp every odd-even mode, and a rigid rotation has zero stress.
 * - `stress: full`: the Abgrall-Busto-Dumbser bracket itself, one channel with forces
 *   [phi] and the (n + 2) x (n + 2) secant mobility, so the tendency is
 *   exactly the discrete eps Lap_h (rho, m, E) (the full velocity-gradient
 *   stress eps rho grad u).
 * - `heat_flux` (block, default none): Svärd's extra heat conduction
 *   div(kappa grad T) in the energy equation, the face channel
 *   Phi = Tg [a_s / T] with Tg = sqrt(T_1 T_2) (Tg^2 [1/T] = -[T], so the
 *   energy flux is exactly kappa [T] / h), weight |f| / h kappa. `type`:
 *   `scaled`, kappa = `coefficient` eps rho c_v; `prandtl`,
 *   kappa = eps rho c_p (1 - Pr) / Pr (Svärd's choice with mu = rho eps;
 *   `prandtl` Pr in (0, 1], default 0.72); `constant`, kappa = `value`.
 *
 * The entropy density receives the dissipated energy, so the
 * entropy grows by (S, S) = sum_k sum W_k Phi_k(dS)^2 >= 0 whenever T > 0.
 * Boundary faces carry no diffusive flux.
 *
 * **Coefficients.** One base viscosity nu = eps per cell. The coefficients are computed in prepare()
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
 * `limiter` (default `none`) scales the face viscosity by a factor in
 * [0, 1], frozen in prepare() like nu, so the bracket stays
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
 * `density` or `pressure` (default of `jameson`).
 *
 * h is the smallest cell width. Needs a FluidHamiltonian (such as
 * `compressible-euler`), the `lie-poisson` momentum m, and
 * `twisted-on-primal`.
 *
 * YAML: `coefficient` (block above), `stress` (`symmetric` or `full`),
 * `stress_factor` (symmetric only, default 1), `heat_flux` (`type`,
 * `coefficient`, `prandtl`, `value`).
 *
 * Statistics: `max_viscosity` (the largest nu of the last application) and,
 * with a limiter, `mean_limiter_factor` (the mean factor over the interior
 * faces).
 */
class ViscousRegularization final : public MetricBracket {
public:
    /// @brief Build from the bracket block. @throws ConfigError on bad keys or values.
    ViscousRegularization(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~ViscousRegularization() override;

    [[nodiscard]] std::string name() const override { return "viscous-regularization"; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_poisson(const std::vector<const PoissonBracket*>& brackets) override;
    void prepare(const State& x, const Gradient& dH, const State& poisson) const override;
    void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const override;
    void statistics(const State& x, StatsRow& row) const override;

    /// @brief The base viscosity nu per cell of the last prepare() (for tests).
    [[nodiscard]] const std::vector<Real>& viscosity() const noexcept { return nu_; }
    /// @brief The limiter value phi per local face of the last prepare(); the face viscosity
    ///        is scaled by 1 - phi. Empty without a limiter (for tests).
    [[nodiscard]] const std::vector<Real>& limiter() const noexcept { return phi_; }
    /// @brief The mean and the smallest theta of the convex limiter over the interior faces, and the number of
    ///        cells whose low-order update left the invariant set, at the last prepare() (for tests).
    [[nodiscard]] Real mean_theta() const noexcept { return mean_theta_; }
    [[nodiscard]] Real min_theta() const noexcept { return min_theta_; }
    [[nodiscard]] Real low_order_violations() const noexcept { return low_order_violations_; }

private:
    enum class Coefficient { Wavespeed, EntropyViscosity, Constant };
    enum class Stress { Symmetric, Full };
    enum class Heat { None, Scaled, Prandtl, Constant };
    enum class Limiter { None, Minbee, VanLeer, VanAlbada, Jameson, Compression, SecondDifference };
    enum class Indicator { Energy, Density, Pressure };
    enum class Residual { Energy, SpecificEntropy, EntropyFunction };
    struct Ops;

    /// Lowers nu_ to the entropy viscosity c_E h^2 R / n where that is smaller.
    void residual_viscosity(const State& x, const State& poisson, const Gradient& dH, const CellThermodynamics& th) const;
    /// The limiter factor of the face viscosity (Ops::fac), from @p th and the frozen velocity.
    void limit(const CellThermodynamics& th) const;
    /// target: guermond-popov: the flux difference from the Lie-Poisson bracket, the channels at factor 1, the
    /// convex limiter and the final face factors; @p nuf is the face viscosity of the coefficient block.
    void prepare_target(const State& x, const Gradient& dH, const State& poisson, const CellThermodynamics& th,
                        const declib::Form& nuf) const;
    /// The convex limiter's theta per face (Ops::theta), from the fluxes at factor 1 and the Poisson tendency.
    void convex_limit(const State& x, const State& poisson) const;
    /// The face mobilities and weights of the channels for the face viscosity @p nuf.
    void prepare_channels(const CellThermodynamics& th, const declib::Form& nuf) const;
    /// The tendency of the mass, internal-energy and stress channels for the physical gradient
    /// values (gr, gm, gs).
    void apply_channels(const std::vector<Real>& gr, const std::vector<Real>& gm, const std::vector<Real>& gs,
                        std::vector<Real>& drho, std::vector<Real>& dm, std::vector<Real>& ds) const;
    /// The heat channel Phi = Tg [a_s / T] with the face weights Went, into @p ds.
    void apply_heat(const std::vector<Real>& gs, std::vector<Real>& ds) const;
    /// The largest limiter factor over the cell indicators @p qs, per face, into @p out.
    void indicator_factor(const std::vector<std::vector<Real>>& qs, declib::Form& out) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient coefficient_ = Coefficient::Wavespeed;
    Stress stress_ = Stress::Symmetric;
    Heat heat_ = Heat::None;
    Real stress_factor_ = 1, heat_coefficient_ = 1, prandtl_ = 0.72, heat_value_ = 0;
    Limiter limiter_ = Limiter::None;
    Indicator indicator_ = Indicator::Energy;
    std::vector<Residual> residuals_;
    bool face_max_ = false;
    Real switch_scale_ = 4, compression_threshold_ = 0.01;
    Real c_max_ = 0.5, c_E_ = 8, value_ = 0;
    bool gp_target_ = false, convex_limiter_ = false;
    const LiePoissonBracket* lp_ = nullptr;
    const FluidHamiltonian* fluid_ = nullptr;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    mutable std::vector<Real> nu_;
    mutable Real max_nu_ = 0;
    mutable std::vector<Real> phi_;
    mutable Real mean_factor_ = 1;
    mutable Real mean_theta_ = 1, min_theta_ = 1, low_order_violations_ = 0;
};

} // namespace gemina
