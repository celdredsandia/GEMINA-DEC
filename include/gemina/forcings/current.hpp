/**
 * @file current.hpp
 * @brief An external (prescribed) current density driving Maxwell's equations.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "gemina/ic/scalar_field.hpp"
#include "gemina/forcings/current_source.hpp"
#include "gemina/system/forcing.hpp"

namespace gemina {

/**
 * @brief `current`: the external current density J of Ampère's law,
 *        D_t += -J, as a forcing outside the brackets.
 *
 * J is a twisted 2-form (the charge flux through the dual faces of the
 * primal edges, in the layout of D):
 *
 *     J(x, t) = amplitude g(t) profile(x) direction,
 *
 * discretized as face fluxes of the vector field, the way the initial D is.
 * The current changes the energy at the rate dH/dt = -<J, E> (the work done
 * on the current) and the free charge dD at the rate -dJ.
 *
 * YAML: `amplitude` (default 1), `direction` (three components, default
 * [0, 0, 1]), `profile` (a scalar profile block, see make_scalar_field();
 * default 1 everywhere), `time` (`shape`: `constant` (default), `sine`
 * g = sin(2 pi `frequency` t + `phase`) with an optional smooth turn-on
 * `ramp`, `gaussian-pulse` g = exp(-((t - `center`) / `width`)^2), or
 * `ricker`, its derivative; see CurrentSource). On a domain with conducting
 * walls the wall constraint removes the current on the wall edges, like D.
 * Needs the variable D (the `born-infeld` bracket) and a Hamiltonian whose
 * gradient in D is E (`maxwell`).
 *
 * **Budgets.** The forcing adds two accumulators to the state, both
 * twisted 2-forms in the layout of D and zero at the start:
 *
 *     Q_J' = J                      (the charge the current has carried),
 *     W_J' = sigma J E  dof by dof  (sum W_J = int <J, E> dt, its work),
 *
 * with sigma the pairing signs of D. The integrator advances them with the
 * same stages as D, so D + Q_J does not feel the current: d(D + Q_J) is
 * constant to round-off for any method whose updates combine tendencies,
 * and H + sum W_J stays at its initial value to the integrator's accuracy
 * (exactly what the brackets alone would keep). They are statistics only:
 * no bracket or functional reads them.
 *
 * **Staggered integrators.** J depends only on t, so the forcing joins the
 * substeps of Yee, Störmer-Verlet and their compositions: a substep that
 * moves D over an interval of length h with midpoint t adds -h J(t) to D
 * (Yee's J^{n+1/2}) and h J(t) to Q_J, and adds h sigma J(t) E to W_J with E
 * at the mean of D before and after the substep. The fourth-order methods
 * (`yee` and `stormer-verlet` with order 4, `leapfrog-me4`) also take J'
 * and J'' (exact derivatives of g); Q_J then takes the same combination of
 * J, J', J'' that the update gave -D, and W_J integrates sigma J E over the
 * update's interval by two-point Gauss, with D from its cubic Taylor
 * series about the interval.
 *
 * Statistics: `current_power` -<J, E> (the rate of change of the energy
 * due to the current), `current_work` sum W_J (the energy the current has
 * taken out), `energy_balance` (H + sum W_J - H_0) / |H_0|,
 * `current_charge` max |d Q_J| (the largest charge the current has moved
 * into a dual cell, with the opposite sign), and `charge_balance`
 * max |d(D + Q_J) - d D_0| over the dual cells away from conducting walls
 * (the walls' surface charge changes on its own, as for `charge_drift`):
 * the change of the free charge that the external current does not
 * explain, zero to round-off unless Ohmic or thermoelectric conduction
 * (`dissipative-em`) moves charge too.
 */
class CurrentForcing final : public Forcing {
public:
    /// @brief Build from the forcing's block. @throws ConfigError on bad parameters.
    CurrentForcing(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~CurrentForcing() override;

    [[nodiscard]] std::string name() const override { return "current"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"D"}; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void initialized(const State& x) override;
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void apply(Real t, const State& x, State& xdot) const override;
    /// @brief D_t = -g J, Q_J_t = g J, W_J_t = g sigma J E as a graph: g J and g sigma J are parameters, E the
    ///        energy gradient in D read in the layout of D.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH) const override;
    /// @brief Refill g J and g sigma J for time @p t.
    void set_time(Real t) const override;
    [[nodiscard]] bool depends_on_time() const override { return true; }
    [[nodiscard]] bool staggered() const override { return true; }
    void substep(const std::vector<std::size_t>& group, Real t, Real h, const State& before, State& x) const override;
    void derivative(Real t, int k, State& out) const override;
    void accumulate(const std::vector<std::size_t>& group, const ForcingInterval& update, State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

    /// @brief g(t), the time factor (times the amplitude).
    [[nodiscard]] Real time_factor(Real t) const;
    /// @brief The @p k-th derivative of g at @p t (k = 0, 1, 2; any k for constant and an unramped sine).
    [[nodiscard]] Real time_derivative(Real t, int k) const;
    /// @brief The spatial pattern of J (its value at g = 1), in the space of D.
    [[nodiscard]] const declib::Form& pattern() const { return *pattern_; }

private:
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    CurrentSource src_;
    const Hamiltonian* H_ = nullptr;
    const VariableSet* vars_ = nullptr;
    std::size_t iD_ = 0, iQ_ = 0, iW_ = 0;
    std::unique_ptr<declib::Form> pattern_;  // J at g = 1, zero on wall edges
    std::unique_ptr<declib::Form> spattern_; // sigma J at g = 1 (the work density per unit E)
    std::unique_ptr<declib::Form> gJ_, gsJ_;  // g(t) J and g(t) sigma J, parameters of expression()
    declib::OpPtr E_as_D_;                   // the energy gradient in D read in the layout of D
    std::unique_ptr<declib::Form> charge0_;  // d D at the start
    std::unique_ptr<declib::Form> interior_; // 1 on dual cells away from walls (null if periodic)
    declib::OpPtr div_;
    std::unique_ptr<Gradient> g_;
    Real H0_ = 0;
    std::shared_ptr<const declib::TopologicalPairing> pair_;
};

} // namespace gemina
