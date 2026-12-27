/**
 * @file system.hpp
 * @brief The semi-discrete system that integrators advance.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <declib/forms/form.hpp>

#include "gemina/core/errors.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

class StepTape;

/**
 * @brief A semi-discrete system x_t = f(t, x) on a VariableSet.
 *
 * Every model implements it (the prescribed-velocity tracer model now, and the
 * metriplectic systems built from brackets, Hamiltonians, entropies and forcings).
 * Integrators see only this interface.
 */
class System {
public:
    virtual ~System() = default;

    /// @brief True when the model can run in scaled variables (the `scales` block). False by default.
    [[nodiscard]] virtual bool supports_scales() const { return false; }

    /// @brief True when the model takes cells of different sizes (`mesh.layout`, DecContext::uniform_cells()).
    ///        False by default.
    [[nodiscard]] virtual bool supports_layouts() const { return false; }

    /// @brief The prognostic variables.
    [[nodiscard]] virtual const VariableSet& variables() const = 0;

    /// @brief Set @p x from the fields of @p ic. @throws ConfigError if @p ic lacks a needed field.
    virtual void initialize(const InitialCondition& ic, State& x) const = 0;

    /// @brief Fill @p x with the exact solution at time @p t, if known. Returns false if not.
    virtual bool exact_state(const InitialCondition& ic, Real t, State& x) const
    {
        (void)ic, (void)t, (void)x;
        return false;
    }

    /**
     * @brief True when the exact solution is known at some times only (a flow
     *        map known at multiples of its period): exact_state() then
     *        returns false at the other times, and the run reports the errors
     *        as NaN there.
     */
    [[nodiscard]] virtual bool exact_at_some_times_only() const { return false; }

    /**
     * @brief Add the errors at time @p t of fields that are not variables, against the exact solution of @p ic
     *        (called only where exact_state() has one), as columns `error_*`. None by default.
     */
    virtual void field_errors(const InitialCondition& ic, Real t, const State& x, StatsRow& row) const
    {
        (void)ic, (void)t, (void)x, (void)row;
    }

    /// @brief False for a variable that exact_state() leaves unset (no error is reported for it).
    [[nodiscard]] virtual bool has_exact_variable(std::size_t var) const
    {
        (void)var;
        return true;
    }

    /// @brief Overwrite @p xdot with the tendency f(t, x).
    virtual void rhs(Real t, const State& x, State& xdot) const = 0;

    /**
     * @brief Why rhs() leaves a part of the model out, or empty (the
     *        default): an instantaneous process that only an integrator made
     *        for it advances. check_integrator() refuses such a system for
     *        an integrator that steps rhs().
     */
    [[nodiscard]] virtual std::string tendency_obstacle() const { return {}; }
    /// @brief The same for an integrator that announces its sweeps (Integrator::announces_sweeps()).
    [[nodiscard]] virtual std::string step_obstacle() const { return tendency_obstacle(); }

    /**
     * @brief True when the system imposes constraints on its state (strong
     *        boundary values) through constrain().
     *
     * Integrators that do not call constrain() on every stage value
     * (Integrator::applies_constraints()) refuse such a system.
     */
    [[nodiscard]] virtual bool constrained() const { return false; }

    /**
     * @brief Impose the system's constraints at time @p t on @p x (overwrite
     *        the constrained values, for instance inflow boundary values).
     *
     * Integrators that apply constraints call it on every stage value and on
     * the new state. Does nothing by default.
     */
    virtual void constrain(Real t, State& x) const { (void)t, (void)x; }

    /**
     * @brief The next calls of constrain(), rhs() and linearizations are for one stage of a
     *        Runge-Kutta step of size @p dt from time @p t, until end_stage().
     *
     * Time-dependent boundary data taken at the times of the stages lower the order of a method.
     * What keeps it (Carpenter, Gottlieb, Abarbanel and Don, 1995) is the value that the method
     * itself gives a cell that follows the data \f$g(t)\f$ as a linear autonomous system does,
     * \f[ g_i = \sum_{m=0}^{p} (A^m \mathbf 1)_i\, \Delta t^m\, g^{(m)}(t) . \f]
     * Does nothing by default: the data are then those at the time of each call.
     *
     * @param powers The numbers \f$(A^m \mathbf 1)_i\f$ of the stage for m = 0 to the order p.
     */
    virtual void begin_stage(Real t, Real dt, const std::vector<Real>& powers) const { (void)t, (void)dt, (void)powers; }
    /// @brief The calls after this one are for the times they name.
    virtual void end_stage() const {}

    /**
     * @brief True when rhs() depends on the size of the forward Euler step that uses it, as a flux
     *        limiter does. Only integrators made of such steps can advance the system
     *        (Integrator::steps_by_euler()), and they call set_euler_step() first.
     */
    [[nodiscard]] virtual bool limits_euler_steps() const { return false; }

    /// @brief The size of the Euler step that the next calls of rhs() are for, and 0 after the last one. Does nothing by default.
    virtual void set_euler_step(Real dt) const { (void)dt; }

    /**
     * @brief Record what rhs() and the other evaluations do on @p tape, until this is called with null.
     *        Integrator::record() has the integrator call it around its steps.
     * @throws Error if the system cannot be recorded, which is the default.
     */
    virtual void record(StepTape* tape) const
    {
        if (tape) throw Error("this model does not record its steps, so they have no derivatives");
    }

    /// @brief A bound on the fastest signal speed (sum over axes of |u_a|), for CFL-based steps.
    [[nodiscard]] virtual Real max_wavespeed(Real t, const State& x) const = 0;

    /// @brief Append this system's diagnostics of @p x to @p row.
    virtual void statistics(Real t, const State& x, StatsRow& row) const = 0;

    /**
     * @brief Refuse a run kind (`timestepping`, `steady`, `eigen`) that this
     *        system cannot do, with a ConfigError naming a key of @p config
     *        (the whole run configuration). Accepts every kind by default.
     */
    virtual void check_run_kind(const std::string& kind, const Config& config) const { (void)kind, (void)config; }

    /// @brief Fields that do not change during a run (such as material coefficients), written once to
    ///        `fields.h5` under their names by every run kind, after initialize().
    [[nodiscard]] virtual std::vector<std::pair<std::string, declib::Form>> static_fields() const { return {}; }

    /// @brief Fields computed from the state @p x (such as a vorticity), written to `fields.h5` under
    ///        their names at every output time of a time-stepping run.
    [[nodiscard]] virtual std::vector<DiagnosticField> diagnostic_fields(const State& x) const
    {
        (void)x;
        return {};
    }
};

/// @brief Registry of models, keyed by `model.type`; factories get the context and the `model` block.
using SystemRegistry = Registry<System, std::shared_ptr<const DecContext>, const Config&>;

} // namespace gemina
