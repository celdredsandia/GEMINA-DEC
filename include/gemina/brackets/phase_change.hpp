/**
 * @file phase_change.hpp
 * @brief Condensation and evaporation as a metric bracket of moist shallow water.
 */
#pragma once

#include <map>
#include <memory>
#include <string>
#include <vector>

#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

class CellDivergence;
class MoistShallowWaterEntropy;
class ShallowWaterCells;
class ThermalShallowWaterHamiltonian;

/**
 * @brief `phase-change`: the reactions between vapour and cloud and between
 *        vapour and rain, with their latent heat, cell by cell.
 *
 * With pi = dH/dS, the latent energy L of the Hamiltonian and
 * beta[A] = (dA/dS) / pi, the bracket is a sum over the reactions r,
 *
 *     (A, G) = sum_c sum_r Lambda_r N_r[A] N_r[G],
 *     N_cloud[A] = dA/dQv - dA/dQc + L beta[A],
 *     N_rain[A]  = dA/dQv - dA/dQr + L beta[A],
 *
 * and the tendency is, with the rates J_r = Lambda_r N_r[S] (mass of
 * vapour formed per cell and time),
 *
 *     Qv_t = J_cloud + J_rain,  Qc_t = -J_cloud,  Qr_t = -J_rain,  S_t = (L / pi) (J_cloud + J_rain).
 *
 * N_r[H] = 0, so energy is conserved, N_r[S] is the affinity of the
 * reaction, so entropy never falls, and the water of every cell is
 * conserved; all three hold to round-off for any Lambda_r >= 0.
 *
 * With the entropy `moist-shallow-water` and
 * Lambda_r = h m_r k / tau_r, k the mobility for which k N_r[S] = q_sat - q_v
 * (MoistShallowWaterEntropy::reaction_mobility(), q0 H0 / (2 L) for the family
 * `zerroukat-allen`), the rates are linear relaxations to
 * saturation,
 *
 *     J_r = h m_r (q_sat - q_v) / tau_r,
 *
 * where m_r limits evaporation to the condensed water there is:
 * m_cloud = 1 where q_v >= q_sat (condensation) and
 * min(1, q_c / (q_sat - q_v)) elsewhere; m_rain = 0 where q_v >= q_sat
 * (vapour does not condense on rain) and min(1, q_r / (q_sat - q_v))
 * elsewhere.
 *
 * **Cross effects** (`coupling`). The two reactions couple to each other with
 * -1 <= c <= 1,
 *
 *     (A, G) = sum_c sum_rs Lambda_rs N_r[A] N_s[G],   Lambda_rs = c min(m_r, m_s) h k / sqrt(tau_r tau_s) for r != s,
 *
 * (c sqrt(Lambda_r Lambda_s) where m_r = m_s, and never more than that; it ends linearly where a water runs out, as the
 * reactions themselves do, while the root of m_r m_s has a slope without a bound there)
 * and to the divergence of the flow with a time t_r, which replaces N_r[A] by
 *
 *     N_r[A] - L t_r (div u[A] - beta[A] div u),
 *
 * u[A] the velocity that the gradient stands for (u[H] = u, zero for the entropy). Then
 *
 *     J_r = h m_r (q_sat (1 + t_r div u) - q_v) / tau_r
 *
 * for `zerroukat-allen` and c = 0: with t_r > 0 converging flow lowers the saturation value and
 * condenses. The momentum equation gets the gradient of the viscous pressure p = -L sum_r t_r J_r / |c|, whose
 * work heats the fluid, (1 / pi) L sum_r t_r J_r div u in S_t. Energy, water and the
 * sign of the entropy production hold as before, for any c in [-1, 1] and any t_r. With t_r the switches m_r go by the sign
 * of q_sat - q_v + k (L / T) t_r div u instead of that of q_sat - q_v, and condensation is limited to the vapour
 * there is. The matrix entry of the two reactions has the further factor min(1, d_rain / |d_cloud|), 0 for d_rain <= 0, of
 * the distances d_r = q_sat (1 + t_r div u) - q_v, 1 for equal times: the rate of rain would jump at d_rain = 0 without it.
 * Nothing exerts a stress along a wall. The coupling to the flow needs a rectilinear mesh of dimension 2 for the curl form.
 *
 * With a `step_limiter` that keeps the water of the Poisson bracket non-negative
 * (StepLimiter), the rate J_r is limited in every cell inside a step so that a
 * reaction takes no more cloud, rain or vapour than transport and diffusion
 * leave there (coupled reactions by the same factor, without the caps below); condensation takes its latent energy from S, which
 * counts likewise where the limiter bounds S. With `equilibrium: cap` of the limiter a reaction also stops at
 * saturation of the cell that transport and
 * diffusion leave, the rain where the cloud's reaction leaves it, and rests where transport carried the cell across
 * saturation. The
 * entropy of a cell is then not lowered by a step of any size. Of coupled reactions each stops where its water ends, and both
 * together where the vapour that they form reaches saturation, since the entropy depends on that sum alone; with a coupling to the
 * flow, where the entropy they produce would change its sign to first order.
 *
 * For the iteration of the step to settle with reactions faster than the step, a sweep does not take the rate of the
 * middle of the step as it is but solves for it in every cell, linear in the vapour and the water it moves (settled());
 * where the iteration settles that is the same rate. Coupled reactions have several such solutions where
 * one water feeds the other. They take three implicit steps inside the step instead (coupled()), from the cell that the transport
 * leaves, the last one the longest. Nothing of the sweep before enters but the transport. Reactions coupled to the flow take
 * the same steps, and what the flow drives on top is linear in its divergence and ends half way to where its pressure would stop the flow.
 *
 * `tau: 0` is the limit of instantaneous relaxation. It has no tendency;
 * advance() and the integrator `saturation-adjustment` in a `split` group
 * of its own take it as a step, without `coupling`, and with `equilibrium: cap` a bounded step goes to saturation in each sweep.
 *
 * YAML: `condensation: {tau: ...}` (cloud and vapour) and
 * `rain_evaporation: {tau: ...}`, one of them or both, each `tau` a time
 * >= 0; `coupling: {reactions: c, condensation: t, rain_evaporation: t}` (all 0), t in units of time;
 * `initial_relative_humidity` (unset): r >= 0 sets the initial
 * vapour from the discrete cell means, Qv = r h q_sat(pi, S / h), in place
 * of the cell integral of the initial condition's, so with r = 1 no cell
 * starts off saturation by truncation error.
 *
 * Needs the `moist-thermal-shallow-water` Hamiltonian, the entropy
 * `moist-shallow-water` and pi > 0 (checked at the start: the topography
 * may not lie deeper than half the depth below its zero level).
 *
 * Statistics: `entropy_production_phase-change`, (S, S) at the state, when
 * every tau is positive. With bounded steps `max_reaction_number`, the largest step over the time in which a
 * reaction reaches saturation, tau / (1 + (L / pi) |d q_sat / ds|), and `capped_cells`, the number of cells where
 * one stopped there,
 * both in the last sweep of the last step.
 */
class PhaseChangeBracket final : public MetricBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys.
    PhaseChangeBracket(std::shared_ptr<const DecContext> ctx, const Config& block);

    ~PhaseChangeBracket() override;

    [[nodiscard]] std::string name() const override { return "phase-change"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void bind_poisson(const std::vector<const PoissonBracket*>& brackets) override;
    [[nodiscard]] bool limits_to_budget() const override { return bounded_; }
    [[nodiscard]] std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& dH,
                                                             const GradientExprs& dS, const StateExprs& budget) const override;
    [[nodiscard]] std::string tendency_obstacle() const override;
    /// @brief None where the reactions stop at saturation: `tau: 0` then goes there in every sweep.
    [[nodiscard]] std::string step_obstacle() const override;
    /// @brief Why advance() does not cover this bracket (a `coupling`), or empty.
    [[nodiscard]] std::string advance_obstacle() const;
    void adjust_initial_state(State& x) const override;
    /// @brief The tendency above as value-wise expressions, linear in @p dS; reactions with tau = 0 are left out.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;

    /**
     * @brief Advance the phase changes alone by @p dt with backward Euler, the reactions one after the other.
     *
     * h, the velocity and pi do not change, so every reaction is one scalar
     * equation per cell, for the vapour e that condenses per unit of mass
     * (e < 0 where condensed water q evaporates):
     *
     *     q_v - e - q_sat(pi, s - (L / pi) e) = (tau / dt) e,   e >= -q / (1 + tau / dt),
     *     q_v -> q_v - e,   q -> q + e,   s -> s - (L / pi) e,
     *
     * and e <= 0 for rain. It is solved with @p iterations Newton
     * iterations from e = 0, which converge monotonically from the first
     * one on. The update conserves the energy and the water of the cell for
     * any e, so for any number of iterations, and at the solution the
     * entropy has risen for every dt. With tau = 0 the step is a saturation
     * adjustment, and one iteration of it is the linearized one of
     * Zerroukat and Allen.
     */
    void advance(State& x, Real dt, int iterations) const;

private:
    /// A reaction between vapour and a condensed phase.
    struct Reaction {
        std::string key;        // YAML block and name in messages
        std::string variable;   // the condensed water
        bool condenses = false; // vapour can turn into this phase
        std::size_t index = 0;
        Real tau = 0;
        Real bulk = 0;          // the time t_r of its coupling to div u
    };
    /// The rate J_r per cell as an expression linear in dS, and the force N_r[dS].
    struct Rate {
        declib::Expr J, N;
        declib::Expr slope, depletion; // dJ / d(q_sat - q_v), and dJ / dq of the water where that limits J, for settled()
        declib::Expr cross; // the part of J that the other reaction drives
        declib::Expr shift, lift; // what the coupling to the flow adds to q_sat, and that per divergence; null without one
        declib::Expr distance; // the force as q_sat - q_v, without the shift
    };
    /// With @p in_stage the switches m_r of uncoupled reactions go by the force, which is then not linear in @p dS.
    [[nodiscard]] std::vector<Rate> rates(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS, bool in_stage) const;

    /// The vapour that condenses per unit of mass (< 0 where water evaporates) until q_v = q_sat(pi, s) + @p shift.
    [[nodiscard]] declib::Expr condensate(const declib::Expr& pi, const declib::Expr& s, const declib::Expr& qv,
                                          const declib::Expr& shift) const;
    /// The vapour that the reactions form in a sweep, @p F at its own state, corrected so that the iteration settles for
    /// any step: @p left and @p end are Qv and the reactions' water after the transport and at the end that the sweep starts from.
    [[nodiscard]] std::vector<declib::Expr> settled(const std::vector<Rate>& rate, const std::vector<declib::Expr>& F,
                                                    const std::vector<declib::Expr>& left, const std::vector<declib::Expr>& end,
                                                    const declib::Expr& h1, const declib::Expr& response,
                                                    const declib::ScalarExpr& dt) const;
    /// From 0 for a step @p dt that is short for the reactions to 1 for a long one, with its square.
    [[nodiscard]] declib::Expr lateness(const declib::Expr& dt) const;
    /// The vapour that the reactions form in a step, from small steps in every cell. @p distance is q_sat - q_v and
    /// @p middle the depth and the reactions' water in the middle of the step, @p shifts (or none) the Rate::shift, the others as in settled().
    [[nodiscard]] std::vector<declib::Expr> coupled(const declib::Expr& distance, const std::vector<declib::Expr>& shifts,
                                                    const std::vector<declib::Expr>& middle,
                                                    const std::vector<declib::Expr>& left, const std::vector<declib::Expr>& end,
                                                    const declib::Expr& h1, const declib::Expr& saturation,
                                                    const declib::Expr& response, const declib::ScalarExpr& dt) const;
    /// The tendency of the reactions with the rates @p J (empty ones are zero).
    [[nodiscard]] std::vector<declib::Expr> tendency(const StateExprs& x, const GradientExprs& dH,
                                                     const std::vector<declib::Expr>& J) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    std::vector<Reaction> reactions_;
    Real coupling_ = 0;                      // c
    std::unique_ptr<ShallowWaterCells> cells_;
    std::unique_ptr<CellDivergence> divergence_; // if a reaction couples to it
    Real initial_rh_ = -1; // < 0: keep the initial condition's vapour
    std::size_t ih_ = 0, iS_ = 0, iv_ = 0, size_ = 0;
    declib::SpacePtr space_;                     // of h
    const ThermalShallowWaterHamiltonian* H_ = nullptr;
    const MoistShallowWaterEntropy* S_ = nullptr;
    bool bounded_ = false;                             // the Poisson bracket's limiter keeps the water >= 0
    bool keeps_buoyancy_ = false, caps_ = false;       // S has a budget; reactions stop at saturation
    std::shared_ptr<declib::Form> number_, capped_;    // for the statistics: step over reaction time, 1 where capped
    ScalarNodes stats_;
    mutable std::map<int, declib::ComposedPtr> steps_; // advance() by number of iterations
    mutable std::vector<declib::Form> ratios_;         // tau / dt per reaction, the last arguments of the graphs
};

} // namespace gemina
