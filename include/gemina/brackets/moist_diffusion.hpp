/**
 * @file moist_diffusion.hpp
 * @brief Heat conduction and vapour diffusion as a metric bracket of moist shallow water.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

class MoistShallowWaterEntropy;
class ShallowWaterCells;
struct CellPairs;

/**
 * @brief `moist-diffusion`: conduction of heat, diffusion of vapour and their
 *        cross effects between neighbouring cells, for the curl form and
 *        the Lie-Poisson form alike.
 *
 * With pi = dH/dS, beta[A] = (dA/dS) / pi, the temperature
 * T = pi / (dS/dS) and [.] the difference over an edge between two cells,
 * the forces of a gradient are
 *
 *     X_heat[A] = [beta[A]],   X_a[A] = [dA/dQa]   (a = vapour, cloud, rain),
 *
 * and the bracket without cross effects is a sum over the edges, of length
 * |f| and with the distance l between the two cells,
 *
 *     (A, G) = sum_e sum_a K_a X_a[A] X_a[G],
 *     K_heat = (|f| / l) h_e kappa T_1 T_2,   K_vapour = (|f| / l) h_e D k_e,
 *
 * with h_e the mean depth of the two cells and k_e the mobility of vapour
 * (MoistShallowWaterEntropy::vapour_mobility()), q0 H0 / (2 L) for the family
 * `zerroukat-allen`. All forces vanish on the
 * energy (beta[H] = 1, dH/dQv = -L), so energy, vapour and h are conserved
 * and entropy never falls. The fluxes are exact on every edge: T_1 T_2 [1/T] = -[T]
 * and k_e [dS/dQv] = -[q_v], so
 *
 *     S_t  = (1 / pi) div(h kappa grad T),     Qv_t = div(h D grad q_v),
 *
 * heat conduction down the temperature, and Fick's law. At uniform depth and for `zerroukat-allen`
 * grad T = T (alpha / g) grad s, so conduction diffuses the buoyancy s with
 * the diffusivity kappa alpha T / (g pi).
 *
 * **Cross effects.** With the scaled forces y_a = sqrt(K_a) X_a the full bracket is
 *
 *     (A, G) = sum_e sum_ab C_ab y_a[A] y_b[G]
 *              + sum_c |c| sum_ab C'_ab ( ybar_ay[A] ybar_bx[G] - ybar_ax[A] ybar_by[G] ),
 *
 * C symmetric with unit diagonal and C' antisymmetric. C_ab (`correlations`)
 * couples the flux of one quantity to the gradient of another: heat and vapour are the
 * Soret and Dufour effects, two kinds of water cross-diffusion. C'_ab
 * (`odd_correlations`) is the transport that depends on the sense of rotation: the flux of a is
 * perpendicular to the force of b, J_a = C'_ab sqrt(K_a K_b) z x X_b. ybar_x and ybar_y are the means of
 * y / sqrt(l |f|) over the two edges of a cell normal to x and to y, so every corner of a cell joins one edge of each kind.
 * If the Hermitian matrix C + i C' is positive semidefinite (checked at
 * construction) so is the bracket, for any state: a corner sees
 * the scaled forces with constant coefficients. The Soret flux of vapour, for one, is
 * -C h sqrt(kappa D k) grad(T) / T.
 *
 * Neither entropy depends on cloud and rain, so they have no diffusive
 * force of their own and do not diffuse; they move by the forces of heat and vapour.
 * Their K_a = (|f| / l) h_e D_a k' q_a, with q_a the harmonic mean over the two
 * cells and k' MoistShallowWaterEntropy::condensate_mobility(), vanishes where one cell has none.
 * Their root in y_a, and that of vapour for `ideal-gas-like`, is sqrt(K_a) sqrt(q_a / (q_a + q_trace)) with `trace_ratio` q_trace: linear in
 * q_a where little is left, so that the fluxes have derivatives there. It is never more than sqrt(K_a), so the bracket stays positive.
 *
 * Nothing passes through a wall. Through an open side pass the fluxes of the next face inside, which boundary_expression() adds
 * outside of the symmetric bracket.
 *
 * Needs the `moist-thermal-shallow-water` Hamiltonian, the entropy
 * `moist-shallow-water` and pi > 0 (checked at the start). An explicit
 * integrator needs a step below about l^2 / (4 max(D, kappa alpha T / (g pi)))
 * in two dimensions.
 *
 * With a `step_limiter` that keeps the water of the Poisson bracket
 * non-negative (StepLimiter), the bracket is scaled inside a step on every edge by
 * a factor in [0, 1] (declib::FluxLimiter) so that no more water
 * diffuses out of a cell than the transport leaves there, and no more heat than makes S vanish where the limiter
 * bounds S.
 * With `equilibrium: cap` of the limiter an exchange over one of the 2 dim edges of a cell also goes at most
 * 1 / (2 dim) of the way to equal temperatures or mixing ratios of its two cells after the transport, and rests
 * where that would drive
 * them apart. The entropy is then not lowered by a step of any size. Every kind has a factor of its own, t_a, also on its force in the fluxes
 * of the others, so the matrix of an edge is diag(t) L diag(t) and more on the diagonal: symmetric and positive. Heat is limited
 * before vapour and vapour before cloud and rain, each with the factors of those before it. Where heat and vapour are coupled they have one
 * more factor together, which stops them where the entropy they produce would change its sign, to first order; with a C' between
 * the two that is the entropy of all edges of a cell.
 *
 * YAML: `conductivity` (kappa) and `vapour_diffusivity` (D), both >= 0 with
 * default 0, at least one positive; `cloud_diffusivity`, `rain_diffusivity`
 * (D_a >= 0, for the cross effects only); `correlations` and `odd_correlations`, maps from pairs `<a>_<b>` of
 * `heat`, `vapour`, `cloud`, `rain`, in this order, to numbers in [-1, 1]. `odd_correlations` need dim 2. `trace_ratio` >= 0, a mixing
 * ratio, 1e-3 q0 of the entropy by default.
 *
 * Statistics: `entropy_production_moist-diffusion`, (S, S) at the state, and
 * the ranges over the cells of what the bracket evens out: `min_temperature`
 * and `max_temperature` of T, `min_vapour` and `max_vapour` of q_v. With bounded steps `max_diffusion_number`, the
 * largest
 * D dt / l^2 over the edges and over heat (D = kappa alpha T / (g pi)) and vapour, and `capped_edges`, the number
 * of edges where an exchange stopped
 * at its equilibrium, both in the last sweep of the last step.
 */
class MoistDiffusionBracket final : public MetricBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys.
    MoistDiffusionBracket(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~MoistDiffusionBracket() override;

    [[nodiscard]] std::string name() const override { return "moist-diffusion"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void bind_poisson(const std::vector<const PoissonBracket*>& brackets) override;
    [[nodiscard]] bool limits_to_budget() const override { return bounded_; }
    [[nodiscard]] std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& dH,
                                                             const GradientExprs& dS, const StateExprs& budget) const override;
    void adjust_initial_state(State& x) const override;
    /// @brief The tendency above, linear in @p dS, with exact derivatives.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    /// @brief The flux through open sides, that through the next edge inside. stage_expression() has it in its sum.
    [[nodiscard]] std::vector<declib::Expr> boundary_expression(const StateExprs& x, const GradientExprs& dH,
                                                                const GradientExprs& dS) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    /// Heat, vapour, cloud and rain.
    static constexpr std::size_t kinds = 4;
    using Matrix = std::array<std::array<Real, kinds>, kinds>;
    /// The edges normal to x and to y, for the odd transport.
    struct Corners;

    /// Read `correlations` or `odd_correlations` into @p C, with C_ba = @p sign C_ab.
    void read(const Config& block, Real sign, Matrix& C) const;
    /// K_a X_a on the edges without cross effects, null for what has no force.
    [[nodiscard]] std::array<declib::Expr, kinds> forces(const GradientExprs& dH, const GradientExprs& dS) const;
    [[nodiscard]] std::array<declib::Expr, kinds> coefficients(const StateExprs& x, const GradientExprs& dH) const;
    /// The mixing ratio of the water @p a on the edges, the harmonic mean of the two cells.
    [[nodiscard]] declib::Expr ratio(const StateExprs& x, std::size_t a) const;
    /// h_e |f| / l.
    [[nodiscard]] declib::Expr edge_weight(const StateExprs& x) const;
    /// What fluxes() gives: the fluxes, those without C', bounds of their sizes whatever the factors are, or K_a X_a.
    enum class Part { All, Even, Bound, Own };
    /// Factors on the edges for every kind, null for 1.
    using Factors = std::array<declib::Expr, kinds>;
    /// The fluxes into the cells with the cross effects, with the factors @p theta on the forces of the other kinds.
    [[nodiscard]] std::array<declib::Expr, kinds> fluxes(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                                                         Part part, const Factors& theta = {}) const;
    /// The roots of the coefficients @p K that the cross effects have: less than sqrt(K_a) where there is little of a water.
    [[nodiscard]] std::array<declib::Expr, kinds> roots(const StateExprs& x, const std::array<declib::Expr, kinds>& K) const;
    /// The tendency of the fluxes @p J.
    [[nodiscard]] std::vector<declib::Expr> tendency(const std::array<declib::Expr, kinds>& J, const GradientExprs& dH) const;
    /// What the fluxes J bring through open sides.
    [[nodiscard]] std::vector<declib::Expr> through_sides(const std::array<declib::Expr, kinds>& J, const GradientExprs& dH) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    std::array<Real, kinds> D_{};               // conductivity and diffusivities
    Matrix C_{}, odd_{};
    Real trace_ = 0;                            // mixing ratio below which the cross effects of a water fade out
    bool coupled_ = false, rotates_ = false;    // C is not the identity; C' is not zero
    bool joined_ = false, twisted_ = false;     // heat and vapour are coupled at all; by C'
    std::array<std::size_t, kinds> index_{};    // of S, Qv, Qc, Qr
    std::vector<std::size_t> moving_;           // the kinds of water that a flux can move
    const MoistShallowWaterEntropy* S_ = nullptr;
    std::unique_ptr<ShallowWaterCells> cells_;
    std::unique_ptr<CellPairs> edges_;
    std::unique_ptr<Corners> corners_;
    bool bounded_ = false;                                // the Poisson bracket's limiter keeps the moving water >= 0
    std::shared_ptr<const declib::FluxLimiter> limiter_;
    bool caps_ = false;                                   // an exchange stops at its equilibrium
    std::vector<std::size_t> limited_;                    // the kinds with a budget: moving_, and heat if S has one
    std::shared_ptr<declib::Form> number_, capped_;       // for the statistics: diffusion number, 1 where capped
    ScalarNodes stats_;
};

} // namespace gemina
