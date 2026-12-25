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
 *     damp every odd-even mode, and a rigid rotation has zero stress. On a
 *     mapped grid (DecContext::mapped()) the face has the physical unit
 *     normal n and the unit vector t from the first cell's centroid to the
 *     second's at distance l: G = Gbar + (D - Gbar t) t^T with Gbar the face
 *     mean of the cell gradients and D = [w] / l, and Psi = sym(G) n; the
 *     weights use |f| / l, the cell volumes and widths (DecContext::cell_widths()).
 *     The face means of every channel are taken of the point values (face_mean_operator()).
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
 * **Coefficients.** One base viscosity nu = eps per cell. The coefficients are computed at the state and
 * gradient of every evaluation. They do not depend on the
 * entropy gradient dS the bracket acts on, so symmetry, positivity and degeneracy hold however they are
 * computed. `derivatives`: `exact` differentiates them (that of the active branch), the default where they are formulas of
 * a few cells: the types `wavespeed` and `constant` with the limiter `none`, `jameson` or
 * `second-difference`. `frozen` holds them in derivatives (frozen_values()), for a cheaper and sparser linearization; it is
 * the only choice for the other types and limiters and for `target: guermond-popov`. The tendency is the same.
 *
 * `speed`: the wave speed in what follows is |u| + c (`absolute`, the default), or with `relative`
 * sqrt(c^2 + the squared jumps of u to the neighbours, averaged over the two of an axis), which is the same in every frame
 * that moves with a constant velocity (not with `target: guermond-popov`). `coefficient.type`:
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
 * [0, 1], so the bracket stays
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
 * - `second-difference`: max(psi_1, psi_2) over the two cells with
 *   psi = |j_+ - j_-| / (|j_+| + |j_-|), j_-, j_+ the jumps of q across the
 *   cell's two faces along the face's axis (1 with a single interior face),
 *   the largest over q = rho, p and the Mach numbers u_k / c. Linear data
 *   gets none of the viscosity, local extrema and steps all of it.
 *
 * `limiter_variable` picks the indicator q of the ratio limiters and of
 * `jameson`: `energy` (total energy density, default of the ratio limiters),
 * `density` or `pressure` (default of `jameson`).
 *
 * **Guermond-Popov target** (`target: guermond-popov`, with `stress: full`;
 * default `diffusion`, the bracket above). The flux of the bracket on dS
 * through a face becomes, at factor c = 1,
 *
 *     F_c - F* - |f| W [U],    W = c_max max(|u| + c) over the two cells,
 *
 * with U = (rho, m, E), F_c the mean of the two cells' Euler fluxes and F*
 * the flux of the Lie-Poisson bracket with Gibbs-Duhem face means
 * (LiePoissonBracket::conservative_fluxes(), the entropy-conservative
 * two-point flux). The Poisson and the metric part together are then the
 * local Lax-Friedrichs scheme of Guermond and Popov, in flux form for
 * (rho, m, E), with the entropy advanced by (E_t - B rho_t - u . m_t) / T.
 * The flux difference F_c - F* is added to the diffusive flux |f| W [U]
 * before the secant update, so the mobility stays symmetric positive
 * definite and reproduces the sum where it produces entropy, z . d > 0 (it
 * does whenever W bounds the wave speeds of the face's Riemann problem;
 * elsewhere the face falls back to the mean mobility L0). The viscosity of
 * a face is h_b W with h_b the cell width across it, and its factor is
 *
 *     c = 1 - theta (1 - c_H),    c_H = min(1, eps / (h W)),
 *
 * with eps the face viscosity of the `coefficient` block (`wavespeed` or
 * `entropy-viscosity`, with `face: max`, and any `limiter`): c_H = 1 gives
 * the low-order scheme, c_H = 0 the Lie-Poisson fluxes alone.
 *
 * `convex_limiter: true` computes theta in [0, 1] per face (1 without it) so
 * that the invariant set {rho >= 0, s >= sigma_min rho}, sigma_min the
 * smallest specific entropy of a cell and its face neighbours, is kept in
 * (rho, m, s): with tau the largest forward-Euler step of the low-order
 * scheme in a cell, tau sum_f 2 |f| W_f = |cell|, the update x + tau R of
 * the cell is the mean over its 2 n faces of the low-order update minus
 * 2 n tau theta_f a_f, a_f = (1 - c_H) (flux at factor 1), and theta_f is
 * the largest value for which every such term of both cells of the face
 * satisfies the two (linear) constraints. The low-order update satisfies
 * them when W bounds the wave speeds (Guermond and Popov's theorem for
 * (rho, m, E), and concavity of s for the entropy rate above). Then every
 * forward-Euler step dt <= tau, and every SSP Runge-Kutta step, keeps the
 * set: the factor uses no time step. The Poisson part of the
 * tendency enters the low-order update; boundary terms of open faces do
 * not. The limiter bounds the specific entropy from below only.
 *
 * Inside a step of an integrator that announces its sweeps (step_sweep();
 * `energy-conserving` with `solver: sweeps`) the limiter bounds the step
 * instead, with the step's dt: the flux of a sweep through a face is
 * Phi0 + theta (Phi - Phi0), Phi the flux of the sweep (Lie-Poisson plus
 * c_H times the flux at factor 1) and Phi0 the low-order flux of the state
 * and gradient at the start of the step. theta_f is the largest value for
 * which U0 + dt d(Phi0) + 2 n dt theta_f (Phi - Phi0)_f keeps rho > 0 and
 * E - |m|^2 / (2 rho) >= U_int(rho, sigma_min rho) in both cells of the
 * face, U = (rho, m, E) being formed from the fluxes only; c_H and sigma_min
 * are those of the start of the step, and from the fourth sweep on theta can
 * only decrease. The entropy rate of the limited part is the one that the
 * energy flux implies. The bounds hold in every sweep for
 * dt sum_f 2 |f| W_f <= |cell|.
 *
 * `low_order_substeps: K` (default 1; needs `convex_limiter: true`) lifts
 * that limit on dt. When the step is longer than the budget above, the
 * low-order update becomes up to K forward-Euler steps of the local
 * Lax-Friedrichs scheme (flux: the mean of the two cells' Euler fluxes plus
 * |f| W [U], W = c_max max(|u| + c)), each within the budget of its own
 * state and as few as the step needs, and Phi0 the time average of their
 * fluxes, so the step stays one flux-form update. Every substep keeps
 * rho > 0 and the smallest specific entropy of a cell and its face
 * neighbours, so sigma_min is then taken over the cells within as many
 * neighbours as there were substeps. A substep whose state has no
 * temperature is taken again with half its length. If K substeps within
 * their budgets do not cover the step, the bounds are not guaranteed: the
 * last substep takes the rest of the step (or, where that leaves the
 * equation of state, the update stays the single step of the start
 * state), and the cells outside the set are counted in
 * `low_order_violations`. A step within the budget is not changed by the
 * key.
 *
 * h is the smallest cell width. Needs a FluidHamiltonian (such as
 * `compressible-euler`), the `lie-poisson` momentum m, and
 * `twisted-on-primal`.
 *
 * YAML: `coefficient` (block above), `stress` (`symmetric` or `full`),
 * `stress_factor` (symmetric only, default 1), `heat_flux` (`type`,
 * `coefficient`, `prandtl`, `value`), `target` (`diffusion` or
 * `guermond-popov`), `convex_limiter` (default false),
 * `low_order_substeps` (default 1), `point_jacobians` (`cached` or
 * `on-the-fly`, default cached: the first derivatives of the graph's point
 * nodes).
 *
 * Statistics: `max_viscosity` (the largest nu, of the last application where it is frozen),
 * with a limiter `mean_limiter_factor` (the mean factor over the interior
 * faces), and with the convex limiter `mean_limiter_theta`,
 * `min_limiter_theta` and `low_order_violations` (the number of cells whose
 * low-order update left the invariant set, which the limiter cannot repair);
 * with `low_order_substeps` above 1, `low_order_substeps`, the number of
 * substeps of the last step.
 */
class ViscousRegularization final : public MetricBracket {
public:
    /// @brief Build from the bracket block. @throws ConfigError on bad keys or values.
    ViscousRegularization(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~ViscousRegularization() override;

    [[nodiscard]] std::string name() const override { return "viscous-regularization"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_poisson(const std::vector<const PoissonBracket*>& brackets) override;
    /**
     * @brief The bracket as an expression graph with exact first and second derivatives in x and dH
     *        (piecewise: the branch of each face's secant update). With `derivatives: frozen` the face viscosity (the
     *        coefficient block: base, residuals, face value, limiter) is a frozen node, or a constant with
     *        `coefficient.type: constant` and no limiter. With `target: guermond-popov` it is exact in dS
     *        and every coefficient is frozen.
     */
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;
    /// @brief With `target: guermond-popov`: true, and the next evaluation is sweep @p sweep of a
    ///        step of size @p dt (see the class description); a negative @p sweep ends the step.
    bool step_sweep(int sweep, Real dt) const override;
    /// @brief Inside a step with the convex limiter: true if every cell of @p x has rho > 0 and a specific
    ///        entropy of at least the step's bound sigma_min less ln(2) c_v (half the bound's temperature
    ///        for an ideal gas).
    [[nodiscard]] bool step_admissible(const State& x) const override;

    /// @brief The base viscosity nu per cell of the last evaluation (point values; for tests). With exact derivatives:
    ///        of the last statistics().
    [[nodiscard]] const declib::Form& viscosity() const noexcept;
    /// @brief The limiter's factor of the face viscosity per face, as viscosity() (1 without a limiter and on
    ///        boundary faces; for tests).
    [[nodiscard]] const declib::Form& limiter_factor() const noexcept;
    /// @brief The mean and the smallest theta of the convex limiter over the interior faces, and the number of
    ///        cells whose low-order update left the invariant set, at the last evaluation (for tests).
    [[nodiscard]] Real mean_theta() const noexcept { return mean_theta_; }
    [[nodiscard]] Real min_theta() const noexcept { return min_theta_; }
    [[nodiscard]] Real low_order_violations() const noexcept { return low_order_violations_; }
    /// @brief The number of substeps of the low-order update of the last step (`low_order_substeps`; for tests).
    [[nodiscard]] int low_order_substeps() const noexcept { return substeps_; }

private:
    enum class Coefficient { Wavespeed, EntropyViscosity, Constant };
    enum class Stress { Symmetric, Full };
    enum class Heat { None, Scaled, Prandtl, Constant };
    enum class Limiter { None, Minbee, VanLeer, VanAlbada, Jameson, Compression, SecondDifference };
    enum class Indicator { Energy, Density, Pressure };
    enum class Residual { Energy, SpecificEntropy, EntropyFunction };
    struct Ops;
    struct Target;
    struct Fields;
    struct Viscosity;
    struct Chain;

    /// The keys `speed` and `derivatives` of the coefficient block @p c.
    void read_speed_and_derivatives(const Config& c);
    /// With exact derivatives: nu and the limiter's factor at @p x, for statistics().
    void evaluate_coefficients(const State& x) const;
    /// @p e on the space of the mass density (the same cells).
    [[nodiscard]] declib::Expr on_cells(const declib::Expr& e) const;
    /// The mean over the faces inside the domain (1 without one).
    [[nodiscard]] Real interior_mean(const declib::Form& face) const;
    [[nodiscard]] Fields fields(const StateExprs& x, const GradientExprs& dH) const;
    /// The coefficient block: base, residuals, face value and limiter.
    [[nodiscard]] Viscosity viscosity_expression(const Fields& q, const StateExprs& x, const StateExprs& poisson) const;
    /// The largest normalized residual R / n of the entropy viscosity, per cell.
    [[nodiscard]] declib::Expr residual(const Fields& q, const StateExprs& x, const StateExprs& poisson) const;
    /// The limiter's factor of the face viscosity.
    [[nodiscard]] declib::Expr limiter_factor(const Fields& q, const declib::Expr& wave_speed) const;
    /// The face viscosity of `target: diffusion`: an expression, a frozen node or a constant.
    [[nodiscard]] declib::Expr face_viscosity(const Fields& q, const StateExprs& x, const StateExprs& poisson) const;
    /// The point values of ViscousCellKernel, and the chain rule's.
    [[nodiscard]] std::vector<declib::Expr> cell_values(const Fields& q, Chain& chain) const;
    /// `stress: full`: the inputs of the face kernel but the weight.
    [[nodiscard]] std::vector<declib::Expr> full_inputs(const Fields& q, const Chain& chain,
                                                        const std::vector<declib::Expr>& cell) const;
    /// `stress: full`: the jumps of the gradient (gr, gm, gs) in the conservative variables.
    [[nodiscard]] std::vector<declib::Expr> full_forces(const Chain& chain, const declib::Expr& gr, const declib::Expr& gm,
                                                        const declib::Expr& gs) const;
    /// The rates of (rho, m, s) from the rates @p P of (rho, m, E).
    void from_conservative(const Chain& chain, const std::vector<declib::Expr>& P, declib::Expr& drho, declib::Expr& dm,
                           declib::Expr& ds) const;
    /// `target: diffusion`: the mass, energy, stress and heat channels for the face viscosity @p nuf on the physical
    /// gradient values (gr, gm, gs).
    void diffusion_channels(const Fields& q, const declib::Expr& nuf, const declib::Expr& gr, const declib::Expr& gm,
                            const declib::Expr& gs, declib::Expr& drho, declib::Expr& dm, declib::Expr& ds) const;

    // target: guermond-popov (viscous_target.cpp).
    void bind_target();
    void target_channels(const StateExprs& x, const GradientExprs& dH, const StateExprs& poisson, const declib::Expr& gr,
                         const declib::Expr& gm, const declib::Expr& gs, declib::Expr& drho, declib::Expr& dm,
                         declib::Expr& ds) const;
    /// The frozen coefficients @p out of target_channels() at a point: the fluxes at factor 1, the convex limiter and
    /// the final face factors.
    void prepare_target(const State& x, const Gradient& dH, const State& poisson, const std::vector<declib::Form*>& out) const;
    /// The means of the two cells' Euler fluxes of (rho, m, E), from point values.
    [[nodiscard]] std::vector<declib::Expr> central_fluxes(const std::vector<declib::Expr>& u, const declib::Expr& density,
                                                           const declib::Expr& energy, const declib::Expr& pressure) const;
    /// The largest forward-Euler step of the low-order scheme per cell, for the face weights @p base = |f| W.
    [[nodiscard]] declib::Expr low_order_budget(const declib::Expr& base) const;
    /// The smallest of the cell values @p v over every cell and its face neighbours.
    [[nodiscard]] declib::Expr neighbour_min(const declib::Expr& v) const;
    /// The convex limiter's theta per face from the fluxes at factor 1 (@p A) and the Poisson tendency.
    void convex_limit(const State& x, const State& poisson, const declib::MultiForm& A) const;
    /// The limiter inside a step (step_sweep()): freezes c_H at the start state and sets theta per face and
    /// the flux the limiter adds from the step's own low-order update.
    void step_limit(const State& x, const Gradient& dH, const State& poisson, const declib::MultiForm& A) const;
    /// `low_order_substeps`: replaces the low-order flux and rate of the step that starts at @p x by those
    /// of forward-Euler substeps within the low-order scheme's budget (@p budget at @p x), and widens the entropy bound.
    void subcycle_low_order(const State& x, Real budget) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient coefficient_ = Coefficient::Wavespeed;
    Stress stress_ = Stress::Symmetric;
    Heat heat_ = Heat::None;
    Real stress_factor_ = 1, heat_coefficient_ = 1, prandtl_ = 0.72, heat_value_ = 0;
    Limiter limiter_ = Limiter::None;
    Indicator indicator_ = Indicator::Energy;
    std::vector<Residual> residuals_;
    bool face_max_ = false, relative_speed_ = false, exact_ = true;
    Real switch_scale_ = 4, compression_threshold_ = 0.01;
    Real c_max_ = 0.5, c_E_ = 8, value_ = 0;
    bool gp_target_ = false, convex_limiter_ = false;
    int low_order_substeps_ = 1;
    const LiePoissonBracket* lp_ = nullptr;
    const Hamiltonian* H_ = nullptr;
    const FluidHamiltonian* fluid_ = nullptr; ///< the same object
    const VariableSet* vars_ = nullptr;
    PointJacobians point_jacobians_ = PointJacobians::Cached;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    mutable Real mean_theta_ = 1, min_theta_ = 1, low_order_violations_ = 0;
    mutable int substeps_ = 1;
};

} // namespace gemina
