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
 *       Phi = [a_rho + u . a_m - |u|^2 / (2 T) a_s] - mean(a_s) / mean(T) [mu],
 *
 *   with mu = dU/drho, the first bracket evaluated at dH. The mass flux
 *   carries the momentum u times itself, so mass diffusion leaves u
 *   unchanged. The weight is |f| / h kappa theta with theta chosen per face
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
 *   residual R per cell and a normalization n (`c_E`, default 8, chosen on Sod's problem). The
 *   residual is a strategy; `residual: energy` (the only one so far) is the
 *   local residual of total energy conservation,
 *   R = |dE/dt + div((E + p) u)|, with dE/dt from the Poisson part of the
 *   tendency (the chain rule of the energy density) and a centered flux
 *   divergence, and n = max |E - mean E|;
 * - `constant`: nu = `value`.
 *
 * h is the smallest cell width. Needs a FluidHamiltonian (such as
 * `compressible-euler`), the `lie-poisson` momentum m, and
 * `twisted-on-primal`.
 *
 * YAML: `coefficient` (block above), `mass`, `momentum`, `entropy`
 * (channel multipliers), `stress` (`velocity-jump` or `symmetric-gradient`).
 *
 * Statistics: `max_viscosity` (the largest nu of the last application).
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

private:
    enum class Coefficient { Wavespeed, EntropyViscosity, Constant };
    enum class Stress { VelocityJump, SymmetricGradient };
    struct Ops;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient coefficient_ = Coefficient::Wavespeed;
    Stress stress_ = Stress::VelocityJump;
    Real c_max_ = 0.5, c_E_ = 8, value_ = 0;
    Real w_mass_ = 1, w_momentum_ = 1, w_entropy_ = 1;
    const FluidHamiltonian* fluid_ = nullptr;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    mutable std::vector<Real> nu_;
    mutable Real max_nu_ = 0;
};

} // namespace gemina
