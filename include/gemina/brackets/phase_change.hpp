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

class MoistShallowWaterEntropy;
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
 * Lambda_r = h m_r q0 H0 / (2 L tau_r) the rates are linear relaxations to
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
 * With a `step_limiter` that keeps the water of the Poisson bracket non-negative
 * (StepLimiter), Lambda_r is scaled in every cell inside a step so that a
 * reaction takes no more cloud, rain or vapour than transport and diffusion
 * leave there. The bracket stays symmetric and positive.
 *
 * `tau: 0` is the limit of instantaneous relaxation. It has no tendency;
 * advance() and the integrator `saturation-adjustment` in a `split` group
 * of its own take it as a step.
 *
 * YAML: `condensation: {tau: ...}` (cloud and vapour) and
 * `rain_evaporation: {tau: ...}`, one of them or both, each `tau` a time
 * >= 0; `initial_relative_humidity` (unset): r >= 0 sets the initial
 * vapour from the discrete cell means, Qv = r h q_sat(pi, S / h), in place
 * of the cell integral of the initial condition's, so with r = 1 no cell
 * starts off saturation by truncation error.
 *
 * Needs the `moist-thermal-shallow-water` Hamiltonian, the entropy
 * `moist-shallow-water` and pi > 0 (checked at the start: the topography
 * may not lie deeper than half the depth below its zero level).
 *
 * Statistics: `entropy_production_phase-change`, (S, S) at the state, when
 * every tau is positive.
 */
class PhaseChangeBracket final : public MetricBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys.
    PhaseChangeBracket(std::shared_ptr<const DecContext> ctx, const Config& block);

    [[nodiscard]] std::string name() const override { return "phase-change"; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void bind_poisson(const std::vector<const PoissonBracket*>& brackets) override;
    bool step_sweep(int sweep, Real dt) const override;
    [[nodiscard]] bool limits_to_budget() const override { return bounded_; }
    void limit_step(const State& Y, const Gradient& dH, const Gradient& dS, const State& budget) const override;
    [[nodiscard]] std::string tendency_obstacle() const override;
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
    };
    /// The rate J_r per cell as an expression linear in dS, and N_r[dS].
    struct Rate {
        declib::Expr J, N;
    };
    /// @p e of the dual of a density as point values in the layout of h.
    [[nodiscard]] declib::Expr point_values(const declib::Expr& e) const;
    [[nodiscard]] std::vector<Rate> rates(const StateExprs& x, const declib::Expr& pi, const GradientExprs& dS) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    std::vector<Reaction> reactions_;
    Real initial_rh_ = -1; // < 0: keep the initial condition's vapour
    std::size_t ih_ = 0, iS_ = 0, iv_ = 0, size_ = 0;
    const ThermalShallowWaterHamiltonian* H_ = nullptr;
    const MoistShallowWaterEntropy* S_ = nullptr;
    declib::OpPtr to_h_;                     // the dual of h -> h, value by value
    std::unique_ptr<declib::Form> sign_;     // pairing signs of h (null when they are all 1)
    bool bounded_ = false;                             // the Poisson bracket's limiter keeps the water >= 0
    std::vector<std::shared_ptr<declib::Form>> theta_; // the factor on Lambda_r in every cell, 1 outside a step
    mutable declib::ComposedPtr limiter_graph_;        // the factors, of (x, dH/dS, dS, the budget, dt)
    std::unique_ptr<declib::Form> dt_;
    mutable int sweep_ = -1;
    ScalarNodes stats_;
    mutable std::map<int, declib::ComposedPtr> steps_; // advance() by number of iterations
    mutable std::vector<declib::Form> ratios_;         // tau / dt per reaction, the last arguments of the graphs
};

} // namespace gemina
