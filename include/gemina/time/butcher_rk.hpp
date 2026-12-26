/**
 * @file butcher_rk.hpp
 * @brief Explicit Runge-Kutta methods from a tableau.
 */
#pragma once

#include <vector>

#include "gemina/system/metriplectic.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/tableaux.hpp"

namespace gemina {

/**
 * @brief An explicit Runge-Kutta method.
 *
 * Methods with a Shu-Osher form (the SSP methods) step in that form, so each
 * stage is a convex combination of forward Euler steps and inherits their
 * positivity and TVD properties. The others step in Butcher form, one rhs
 * evaluation per stage plus axpy on the MultiForm. DEC tendencies are
 * explicit with diagonal stars, so no stage needs a linear solve. Every
 * stage value and the new state pass through System::constrain() at their
 * own time.
 *
 * The step of a system that limits Euler steps (System::limits_euler_steps(),
 * such as a bracket with a `step_limiter`) keeps the bounds of its stages:
 * each stage derivative F(u^(k)) is that of a limited step of the largest
 * size with which it is used, and every u^(k) + s F(u^(k)) with a smaller s is
 * a mean of the two ends of that step.
 *
 * With `close_energy: velocity` one factor on the velocity brings the energy
 * of the new state to that of the old one plus the work of the forcings, which
 * the weights of the method integrate to its order. That moves the state by
 * the energy error, so the order stays, and it changes no density.
 */
class ButcherRK final : public Integrator {
public:
    /// @brief Integrator for @p tableau.
    explicit ButcherRK(Tableau tableau, bool close_energy = false);
    void check(const System& system, const std::string& path) const override;
    /// @brief `energy_closure`, the factor on the velocity less 1, with `close_energy: velocity`.
    void statistics(StatsRow& row) const override;
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return tableau_.name; }
    [[nodiscard]] Real stability_hint() const override { return tableau_.imaginary_stability; }
    [[nodiscard]] bool variable_step() const override { return true; }
    [[nodiscard]] bool applies_constraints() const override { return true; }
    /// @brief True for the methods with a Shu-Osher form. The step given for a stage derivative is the largest of
    ///        those that use it: what keeps convex bounds over it keeps them over the smaller ones.
    [[nodiscard]] bool steps_by_euler() const override { return !euler_.empty(); }
    [[nodiscard]] bool records() const override { return true; }
    /// @brief The tableau.
    [[nodiscard]] const Tableau& tableau() const noexcept { return tableau_; }

private:
    void allocate(const State& x);
    void step_butcher(const System& system, State& x, Real t, Real dt);
    void step_shu_osher(const System& system, State& x, Real t, Real dt);

    /// Adds @p dt times the power of the forcings at @p u to their work in the step.
    void add_work(Real dt, const State& u, Real t);

    Tableau tableau_;
    std::vector<std::vector<Real>> powers_; // per stage, for System::begin_stage()
    bool close_energy_;
    Real closure_ = 0;
    Real work_ = 0;                           // of the forcings in the step
    const MetriplecticSystem* sys_ = nullptr; // of the step, with close_energy_
    std::vector<bool> forcing_terms_;         // of the step, empty if there are none
    std::unique_ptr<State> force_;
    std::unique_ptr<Gradient> grad_;
    std::unique_ptr<declib::Form> target_; // the energy to close to, on the tape
    std::vector<Real> euler_; // per stage derivative, its Euler step over dt; empty if the method has none
    std::vector<State> k_;  // stage derivatives F(u^(j))
    std::vector<State> u_;  // Shu-Osher stage values
    std::unique_ptr<State> y_;
};

} // namespace gemina
