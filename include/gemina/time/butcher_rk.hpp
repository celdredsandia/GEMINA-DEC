/**
 * @file butcher_rk.hpp
 * @brief Explicit Runge-Kutta methods from a tableau.
 */
#pragma once

#include <vector>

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
 */
class ButcherRK final : public Integrator {
public:
    /// @brief Integrator for @p tableau.
    explicit ButcherRK(Tableau tableau);
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return tableau_.name; }
    [[nodiscard]] Real stability_hint() const override { return tableau_.imaginary_stability; }
    [[nodiscard]] bool variable_step() const override { return true; }
    [[nodiscard]] bool applies_constraints() const override { return true; }
    /// @brief True for the methods with a Shu-Osher form. The step given for a stage derivative is the largest of
    ///        those that use it: what keeps convex bounds over it keeps them over the smaller ones.
    [[nodiscard]] bool steps_by_euler() const override { return !euler_.empty(); }
    /// @brief The tableau.
    [[nodiscard]] const Tableau& tableau() const noexcept { return tableau_; }

private:
    void allocate(const State& x);
    void step_butcher(const System& system, State& x, Real t, Real dt);
    void step_shu_osher(const System& system, State& x, Real t, Real dt);

    Tableau tableau_;
    std::vector<std::vector<Real>> powers_; // per stage, for System::begin_stage()
    std::vector<Real> euler_; // per stage derivative, its Euler step over dt; empty if the method has none
    std::vector<State> k_;  // stage derivatives F(u^(j))
    std::vector<State> u_;  // Shu-Osher stage values
    std::unique_ptr<State> y_;
};

} // namespace gemina
