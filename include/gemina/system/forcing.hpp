/**
 * @file forcing.hpp
 * @brief Forcings: right-hand-side terms outside the bracket structure.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

class Hamiltonian;
class StageGraph;

/**
 * @brief One update of a fourth-order staggered method, as a staggered
 *        forcing's accumulators see it (Forcing::accumulate()).
 *
 * The update moved a group of the bracket over [a, b]. Its pure forcing
 * part was c[0] r + c[1] r' + c[2] r'' with r the forcing's tendency on
 * the group at time tq (the rest of the forcing's part lies in the range
 * of the bracket's tendency f_g). The group's trajectory over [a, b] is
 * the cubic sum_k taylor[k] (s - t0)^k / k!, accurate to the method's order.
 */
struct ForcingInterval {
    Real a = 0;                           ///< start of the interval
    Real b = 0;                           ///< end of the interval
    Real tq = 0;                          ///< time of the forcing's derivatives in the update
    std::array<Real, 3> c{};              ///< coefficients of r, r', r'' in the update
    Real t0 = 0;                          ///< center of the Taylor series
    std::array<const State*, 4> taylor{}; ///< the group's value and first three time derivatives at t0
};

/**
 * @brief Physics that is not metriplectic, added to the tendency (DIMSWE's ForcingBase).
 *
 * A forcing breaks the bracket guarantees by design. It is a term of its own
 * (named by its YAML type), so a split integrator can advance the brackets
 * and each forcing separately, and the brackets keep their exact properties.
 */
class Forcing {
public:
    virtual ~Forcing() = default;
    /// @brief YAML type name, also the term's name in split integrators.
    [[nodiscard]] virtual std::string name() const = 0;
    /// @brief True when every dimensional key and statistic is scaled (DecContext::scaled(), Unit), so that a
    ///        run may have a `scales` block. False by default: such a run then refuses the component.
    [[nodiscard]] virtual bool supports_scales() const { return false; }
    /// @brief Names of the state variables the forcing reads or changes.
    [[nodiscard]] virtual std::vector<std::string> required_variables() const = 0;
    /**
     * @brief Variables the forcing introduces: accumulators it integrates
     *        (Role::Diagnostic), zero at the start and without an exact
     *        solution. Empty by default.
     */
    [[nodiscard]] virtual std::vector<StateVariable> variables() const { return {}; }
    /// @brief Look up variables and build operators; @p H is the model's Hamiltonian (for shared fields).
    virtual void bind(const VariableSet& vars, const Hamiltonian& H) = 0;
    /// @brief @p xdot += f(t, x), by hand, for a forcing without an expression(); a forcing with one is only
    ///        a graph, and the default throws.
    virtual void apply(Real t, const State& x, State& xdot) const
    {
        (void)t, (void)x, (void)xdot;
        throw Error("forcing '" + name() + "' is an expression graph; it has no hand-written apply()");
    }
    /**
     * @brief f(t, x) as expressions of the state @p x, one per state
     *        variable (an empty entry is zero), or an empty list when the
     *        forcing has no expression graph (the system then calls apply()
     *        as one hand-written node).
     *
     * @p dH is the gradient of the Hamiltonian at @p x as expressions (one
     * per variable), for forcings that read the energy's intensities (the
     * work of a current on E). Data that depend on time are parameters of
     * the graph, which set_time() refills before each evaluation. Empty by
     * default.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH) const
    {
        (void)x, (void)dH;
        return {};
    }
    /**
     * @brief True for a forcing that takes part in a bounded stage (BoundedStage) by stage_expression(). It must not do
     *        work, because the energy of the stage is counted as that of the brackets, nor depend on t. The system adds the other
     *        forcings to the stage without any limit.
     */
    [[nodiscard]] virtual bool limits_to_budget() const { return false; }
    /**
     * @brief f(t, x) in a bounded stage, which takes no more than there is.
     * @param stage  The graph of the stage, with its start and its step dt.
     * @param x      The state of the coefficients.
     * @param dH     The energy gradient of the stage.
     * @param budget What the transport leaves of every variable; dt times the result may take that away and no more.
     * @param caps   True to stop at the equilibrium of the forcing, if it has one (`step_limiter: {equilibrium: cap}`).
     */
    [[nodiscard]] virtual std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x, const GradientExprs& dH,
                                                                     const StateExprs& budget, bool caps) const
    {
        (void)stage, (void)x, (void)dH, (void)budget, (void)caps;
        return {};
    }
    /// @brief Bring the time-dependent parameters of expression() to time @p t. The default does nothing.
    virtual void set_time(Real t) const { (void)t; }
    /// @brief True for a forcing that set_time() changes. False by default.
    [[nodiscard]] virtual bool depends_on_time() const { return false; }

    /**
     * @brief True when staggered integrators can advance the forcing with
     *        the brackets: its tendency on the bracket's variables depends
     *        only on t, and it writes no other variables than those and its
     *        own accumulators. False by default.
     */
    [[nodiscard]] virtual bool staggered() const { return false; }
    /**
     * @brief The forcing's part of a staggered substep that moved the
     *        variables @p group of the bracket over an interval of length
     *        @p h with midpoint @p t: @p before is the state before the
     *        substep and @p x the state after the bracket's update, which the
     *        forcing completes (its tendency on @p group at time @p t, and its
     *        accumulators, times @p h). Only called when staggered() is true.
     */
    virtual void substep(const std::vector<std::size_t>& group, Real t, Real h, const State& before, State& x) const
    {
        (void)group, (void)t, (void)h, (void)before, (void)x;
    }
    /**
     * @brief @p out += the @p k-th time derivative (k = 0, 1, 2) at time
     *        @p t of the forcing's tendency on the bracket's variables, for
     *        the fourth-order staggered methods. Only called when
     *        staggered() is true; the default throws.
     */
    virtual void derivative(Real t, int k, State& out) const;
    /**
     * @brief Advance the forcing's accumulators over one update of a
     *        fourth-order staggered method that moved the variables @p group
     *        (see ForcingInterval). Only called when staggered() is true.
     */
    virtual void accumulate(const std::vector<std::size_t>& group, const ForcingInterval& update, State& x) const
    {
        (void)group, (void)update, (void)x;
    }
    /**
     * @brief Adjust the discretized initial state before the run starts (for
     *        example to set a field from the discrete cell means of others).
     *        Called once, before initialized() and before the initial energy is recorded.
     */
    virtual void adjust_initial_state(State& x) const { (void)x; }
    /// @brief An `initial-conditions` block `{name, params}` for a state that the forcing needs, or null for that of the run.
    [[nodiscard]] virtual Config reference_state() const { return {}; }
    /// @brief The discretized reference_state(), or the initial state after the adjustments. Called once, before initialized().
    virtual void set_reference(const State& x) { (void)x; }
    /// @brief Called once with the initial state (for example to record initial budgets).
    virtual void initialized(const State& x) { (void)x; }
    /// @brief Extra statistics at time @p t (for example a conserved total).
    virtual void statistics(Real t, const State& x, StatsRow& row) const { (void)t, (void)x, (void)row; }
};

/// @brief Forcings by `model.forcings[i].type`.
using ForcingRegistry = Registry<Forcing, std::shared_ptr<const DecContext>, const Config&>;

} // namespace gemina
