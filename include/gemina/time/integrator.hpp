/**
 * @file integrator.hpp
 * @brief Time integrators and their registry.
 */
#pragma once

#include <memory>
#include <string>

#include "gemina/core/config.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief Advances a System by one step.
 *
 * Integrators live in GEMINA-DEC (DecLib++ does not wrap TS). They act on the
 * MultiForm state through the System interface only.
 */
class Integrator {
public:
    virtual ~Integrator() = default;
    /// @brief Advance @p x from time @p t to @p t + @p dt.
    virtual void step(const System& system, State& x, Real t, Real dt) = 0;
    /// @brief The method's name, as in YAML.
    [[nodiscard]] virtual std::string name() const = 0;
    /// @brief Largest stable dt * (wavespeed / h) for pure transport, if known (0 = unknown); used to warn.
    [[nodiscard]] virtual Real stability_hint() const { return 0; }
    /// @brief Whether consecutive steps may have different lengths (`timestepping.adaptive`). One-step
    ///        methods without state between steps can; the staggered integrators cannot.
    [[nodiscard]] virtual bool variable_step() const { return false; }

    /**
     * @brief True when the integrator calls System::constrain() on every
     *        stage value and on the new state, so it can step a constrained
     *        system (System::constrained()).
     */
    [[nodiscard]] virtual bool applies_constraints() const { return false; }

    /**
     * @brief False for an integrator that does not step System::rhs() itself:
     *        a splitting, or a method made for one process. The others refuse
     *        a system with a System::tendency_obstacle().
     */
    [[nodiscard]] virtual bool uses_tendency() const { return true; }

    /**
     * @brief True when the integrator announces its sweeps to the brackets
     *        (MetriplecticSystem::step_sweep()), so that it can advance one that
     *        bounds the step (PoissonBracket::limits_steps()). The methods with
     *        steps_by_euler() advance one as well.
     */
    [[nodiscard]] virtual bool announces_sweeps() const { return false; }

    /**
     * @brief True when every stage is a convex combination of forward Euler
     *        steps and the integrator gives their sizes to
     *        System::set_euler_step(), so that it can advance a system that
     *        limits them (System::limits_euler_steps()).
     */
    [[nodiscard]] virtual bool steps_by_euler() const { return false; }

    /// @brief True when the integrator can record() its steps.
    [[nodiscard]] virtual bool records() const { return false; }
    /**
     * @brief Record the next steps on @p tape, for their derivatives, until this is called with null. The values of the
     *        steps do not change. The steps throw if the system cannot be recorded (System::record()).
     * @throws Error unless records().
     */
    void record(StepTape* tape)
    {
        if (tape && !records()) throw Error(name() + " cannot record its steps, so they have no derivatives");
        tape_ = tape;
    }

    /**
     * @brief Check that the integrator can step @p system.
     * @throws ConfigError (naming @p path) for an unsupported system, so a bad
     *         combination fails when the run is built, not at its first step.
     */
    virtual void check(const System& system, const std::string& path) const { (void)system, (void)path; }

    /// @brief Append the integrator's diagnostics of its last step (solver iterations, residuals) to @p row.
    virtual void statistics(StatsRow& row) const { (void)row; }

    /**
     * @brief Append diagnostics of the state @p x at time @p t as this
     *        integrator, stepping with @p dt, sees it, to @p row.
     *
     * The staggered integrators add `shadow_energy`, the quadratic form they
     * conserve exactly on linear systems (see docs/theory/shadow-energy.md).
     * Called before the first step too, so an integrator with internal state
     * builds what its first step would build.
     */
    virtual void state_statistics(const System& system, const State& x, Real t, Real dt, StatsRow& row) const
    {
        (void)system, (void)x, (void)t, (void)dt, (void)row;
    }

protected:
    /// @brief Has a system record on the tape during a step.
    class Recording {
    public:
        Recording(const System& system, StepTape* tape) : system_(tape ? &system : nullptr)
        {
            if (system_) system_->record(tape);
        }
        ~Recording()
        {
            if (system_) system_->record(nullptr);
        }
        Recording(const Recording&) = delete;
        Recording& operator=(const Recording&) = delete;

    private:
        const System* system_;
    };
    StepTape* tape_ = nullptr; ///< record()
};

/// @brief Registry of integrators, keyed by `timestepping.method`; factories get the method's own block.
using IntegratorRegistry = Registry<Integrator, const Config&>;

/**
 * @brief The checks every integrator needs: Integrator::check(), and a
 *        ConfigError (naming @p path) when @p system is constrained and the
 *        integrator does not apply constraints, or has a tendency_obstacle()
 *        that the integrator would leave out, or limits Euler steps and the
 *        integrator neither is made of them nor announces its sweeps.
 */
void check_integrator(const Integrator& integrator, const System& system, const std::string& path);

/// @brief Register ButcherRK under every tableau name, `kinnmark-gray`, the diagonally implicit methods, the
///        staggered integrators, `energy-conserving`, `split` and `saturation-adjustment`.
void register_builtin_integrators();

} // namespace gemina
