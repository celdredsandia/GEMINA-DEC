/**
 * @file bracket.hpp
 * @brief Poisson and metric brackets, written as their actions on gradients.
 */
#pragma once

#include <memory>
#include <string>
#include <utility>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/errors.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/system/bounded_stage.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

class InitialCondition;

class Hamiltonian;
class Entropy;

/**
 * @brief A Poisson bracket {A, G} = <dA, J(x) dG>, given by the action of J.
 *
 * J(x) is skew in the pairing: <a, J b> = -<b, J a> for all gradients a, b.
 * The bracket declares the variables it introduces (its momentum or field
 * variables); the model builder collects them into the VariableSet and then
 * calls bind().
 */
class PoissonBracket {
public:
    virtual ~PoissonBracket() = default;

    /// @brief YAML type name.
    [[nodiscard]] virtual std::string name() const = 0;
    /// @brief True when every dimensional key and statistic is scaled (DecContext::scaled(), Unit), so that a
    ///        run may have a `scales` block. False by default: such a run then refuses the component.
    [[nodiscard]] virtual bool supports_scales() const { return false; }

    /// @brief Variables this bracket introduces into the state.
    [[nodiscard]] virtual std::vector<StateVariable> variables() const = 0;

    /// @brief Look up variable indices and build operators once the variable set is complete.
    virtual void bind(const VariableSet& vars) = 0;

    /**
     * @brief Called after bind() with the model's energy, for brackets whose
     *        frozen weights read its thermodynamics. The default ignores it.
     */
    virtual void bind_energy(const Hamiltonian& H) { (void)H; }
    /**
     * @brief Called with the model's entropy (bound), when it has one, before
     *        expression(): for brackets whose transported values conserve
     *        that entropy. The default ignores it.
     */
    virtual void bind_entropy(const Entropy& S) { (void)S; }

    /**
     * @brief Freeze the state-dependent parts of J at (@p x, @p frozen).
     *
     * Upwind sides and WENO weights inside the bracket are taken from the
     * state and from the gradient @p frozen (dH, or an averaged gradient in
     * the energy-conserving methods), never from the argument of apply(), so
     * that <a, J b> = -<b, J a> holds exactly for any a and b. The system
     * calls it before apply(). The default does nothing.
     */
    virtual void prepare(const State& x, const Gradient& frozen) const { (void)x, (void)frozen; }

    /**
     * @brief @p xdot += J(x) @p a, with the parts frozen by the last prepare(): the hand-written bracket,
     *        for a bracket without an expression(). A bracket with one is only a graph, and the default
     *        throws.
     */
    virtual void apply(const State& x, const Gradient& a, State& xdot) const
    {
        (void)x, (void)a, (void)xdot;
        throw Error("Poisson bracket '" + name() + "' is an expression graph; it has no hand-written apply()");
    }

    /**
     * @brief J(x; frozen) a as expressions, one per state variable (an empty
     *        entry is zero), or an empty list when the bracket has no
     *        expression graph.
     *
     * @p x, @p frozen and @p a hold one expression per variable (an empty
     * entry is zero). The upwind sides and reconstruction weights come from
     * @p x and @p frozen only, as for prepare(), so the bracket is skew in
     * @p a for every @p x and @p frozen. Without an expression the system
     * calls prepare() and apply() inside its graphs, as one hand-written
     * node (hand_written_nodes()). Empty by default.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& frozen,
                                                               const GradientExprs& a) const
    {
        (void)x, (void)frozen, (void)a;
        return {};
    }
    /**
     * @brief The boundary term of open_boundary() as expressions, for a
     *        bracket with expression(): an empty list when it has none.
     *        Empty by default.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> boundary_expression(const StateExprs& x,
                                                                        const GradientExprs& frozen) const
    {
        (void)x, (void)frozen;
        return {};
    }
    /// @brief True when the bracket keeps bounds inside a step (stage_expression()). Only an integrator that announces
    ///        its sweeps (MetriplecticSystem::step_sweep()) can then advance it. False by default.
    [[nodiscard]] virtual bool limits_steps() const { return false; }
    /// @brief True when the bracket's limiter keeps the variable @p var non-negative inside a step.
    [[nodiscard]] virtual bool keeps_positive(std::size_t var) const
    {
        (void)var;
        return false;
    }
    /// @brief True when the sources of a bounded step (phase changes, diffusion) stop at their equilibrium.
    ///        False by default.
    [[nodiscard]] virtual bool caps_sources() const { return false; }
    /**
     * @brief J(x; @p g) @p g in a bounded stage (BoundedStage), for a bracket with limits_steps(): expression() with
     *        transported ratios for which the step from StageGraph::start() stays in its bounds.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x,
                                                                     const GradientExprs& g) const
    {
        (void)stage;
        return expression(x, g, g);
    }
    /**
     * @brief The donor-cell substeps that the stage evaluated last needs (StageGraph::substeps()); 1 by default.
     * @throws Error if no number of them keeps the bounds.
     */
    [[nodiscard]] virtual int stage_substeps() const { return 1; }

    /// @brief True when J does not depend on the state.
    [[nodiscard]] virtual bool state_independent() const { return false; }

    /**
     * @brief Two groups of variable indices for partitioned (staggered) integrators.
     *
     * When non-empty, (J a) restricted to group g reads only the components
     * of @p a that belong to the other group. Empty when the bracket has no
     * such structure.
     */
    [[nodiscard]] virtual std::vector<std::vector<std::size_t>> partition() const { return {}; }

    /**
     * @brief Overwrite the components of @p xdot in group @p g with (J a) restricted to that group.
     * Only called when partition() is non-empty.
     */
    virtual void apply_group(std::size_t g, const State& x, const Gradient& a, State& xdot) const
    {
        (void)g, (void)x, (void)a, (void)xdot;
    }

    /// @brief Called once with the initial state (for example to record initial constraints).
    virtual void initialized(const State& x) { (void)x; }

    /**
     * @brief @p xdot += the boundary term of the open faces of the domain
     *        (`transmissive` and `inflow` in `mesh.boundaries`), at the state
     *        @p x with energy gradient @p dH.
     *
     * The term is not part of J: it is the flux through the open faces,
     * which the bracket keeps closed. Returns false (and adds nothing) when
     * the bracket has no open faces. The default has none.
     */
    virtual bool open_boundary(const State& x, const Gradient& dH, State& xdot) const
    {
        (void)x, (void)dH, (void)xdot;
        return false;
    }

    /**
     * @brief The exterior state of the `inflow` boundary segment @p segment
     *        (DecContext::boundary_segments()): @p g, the state discretized one
     *        cell beyond that face (so the boundary cells of @p g hold the
     *        exterior cells), and its energy gradient @p dg. Called once at the
     *        start, and before each right-hand side for a `moving` segment
     *        (so it is const, like the right-hand side). The default ignores it.
     */
    virtual void set_inflow_state(std::size_t segment, const State& g, const Gradient& dg) const
    {
        (void)segment, (void)g, (void)dg;
    }

    /**
     * @brief True for a bracket that evaluates the fields of the exterior state on the face itself: the system then calls
     *        set_inflow_source() instead of discretizing that state for set_inflow_state().
     */
    [[nodiscard]] virtual bool reads_inflow_source() const { return false; }
    /// @brief The state @p source that enters through the `inflow` segment @p segment, at time @p t (see reads_inflow_source()).
    virtual void set_inflow_source(std::size_t segment, const InitialCondition& source, Real t) const
    {
        (void)segment, (void)source, (void)t;
    }
    /**
     * @brief True for a bracket that also reads the exterior state inside the domain: the system then calls
     *        set_inflow_states() instead of set_inflow_state().
     */
    [[nodiscard]] virtual bool reads_state_inside() const { return false; }
    /// @brief True for such a bracket whose velocity has the components along the axes of the mesh: the state beyond the face is turned.
    [[nodiscard]] virtual bool velocity_along_mesh() const { return false; }
    /**
     * @brief As set_inflow_state(), with the exterior state discretized in the domain itself (@p inner, @p d_inner)
     *        and one cell beyond the face (@p outer, @p d_outer), so that their mean belongs to the face.
     */
    virtual void set_inflow_states(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                                   const Gradient& d_outer) const
    {
        (void)segment, (void)inner, (void)d_inner, (void)outer, (void)d_outer;
    }

    /// @brief Extra statistics (for example constraint residuals).
    virtual void statistics(const State& x, StatsRow& row) const { (void)x, (void)row; }

    /// @brief Fields computed from the state @p x for System::diagnostic_fields(). None by default.
    [[nodiscard]] virtual std::vector<DiagnosticField> diagnostic_fields(const State& x) const
    {
        (void)x;
        return {};
    }
};

/**
 * @brief A metric bracket (A, G) = <dA, M(x; dH) dG>, symmetric, positive and degenerate on H.
 */
class MetricBracket {
public:
    virtual ~MetricBracket() = default;
    /// @brief YAML type name.
    [[nodiscard]] virtual std::string name() const = 0;
    /// @brief True when every dimensional key and statistic is scaled (DecContext::scaled(), Unit), so that a
    ///        run may have a `scales` block. False by default: such a run then refuses the component.
    [[nodiscard]] virtual bool supports_scales() const { return false; }
    /// @brief Variables the bracket introduces: accumulators of what crosses the boundary (Role::Diagnostic), zero at the start. Empty by default.
    [[nodiscard]] virtual std::vector<StateVariable> variables() const { return {}; }
    /// @brief Look up variable indices and build operators once the variable set is complete; @p H is the model's energy.
    virtual void bind(const VariableSet& vars, const Hamiltonian& H) = 0;
    /**
     * @brief Called after bind() with the model's Poisson brackets (bound, with their energy), for
     *        metric brackets whose fluxes are defined relative to the fluxes of a Poisson bracket.
     *        The default ignores them.
     */
    virtual void bind_poisson(const std::vector<const PoissonBracket*>& brackets) { (void)brackets; }
    /**
     * @brief Called after bind() with the model's entropy (bound), for
     *        brackets whose coefficients read its thermodynamics at the
     *        state. The gradient dS stays the argument the bracket is linear
     *        in. The default ignores it.
     */
    virtual void bind_entropy(const Entropy& S) { (void)S; }
    /**
     * @brief Why the bracket has no tendency, or empty (the default): an
     *        instantaneous process, which only an integrator made for it
     *        advances (`saturation-adjustment`). The text starts with the
     *        configuration key. expression() then leaves the process out.
     */
    [[nodiscard]] virtual std::string tendency_obstacle() const { return {}; }
    /// @brief The same for an integrator that announces its sweeps (step_sweep()).
    [[nodiscard]] virtual std::string step_obstacle() const { return tendency_obstacle(); }
    /// @brief Adjust the discretized initial state before the run starts (as Forcing::adjust_initial_state(),
    ///        before the forcings). The default does nothing.
    virtual void adjust_initial_state(State& x) const { (void)x; }
    /**
     * @brief Freeze the state-dependent coefficients of M before apply():
     *        @p x the state, @p dH the energy gradient M is degenerate on, and
     *        @p poisson the Poisson part of the tendency at @p x (for
     *        residual-based coefficients). The system calls it before every
     *        apply(); the default does nothing.
     */
    virtual void prepare(const State& x, const Gradient& dH, const State& poisson) const
    {
        (void)x, (void)dH, (void)poisson;
    }
    /**
     * @brief Announce that the next evaluation of the bracket is sweep @p sweep
     *        (from 0) of an iteration for one time step of size @p dt, for
     *        brackets whose limiter bounds the step itself. Sweep 0 is
     *        evaluated at the state at the start of the step with its own
     *        energy gradient; later sweeps at a state inside the step with an
     *        averaged gradient. A negative @p sweep ends the step: the
     *        coefficients are then again independent of any step. Returns true if the
     *        bracket uses the announcement; the default does not.
     */
    virtual bool step_sweep(int sweep, Real dt) const
    {
        (void)sweep, (void)dt;
        return false;
    }
    /**
     * @brief True when the bracket keeps densities non-negative inside a bounded step
     *        by what the brackets before it leave (stage_expression()). False by default.
     */
    [[nodiscard]] virtual bool limits_to_budget() const { return false; }
    /**
     * @brief The bracket in a bounded stage (BoundedStage), for one with limits_to_budget(): expression() scaled so
     *        that it takes no more than @p budget out of a cell in the step, the
     *        state after the Poisson brackets and the metric brackets
     *        before this one less a margin for round-off (nothing where it is
     *        negative).
     */
    [[nodiscard]] virtual std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x,
                                                                     const GradientExprs& dH, const GradientExprs& dS,
                                                                     const StateExprs& budget) const
    {
        (void)stage, (void)budget;
        return expression(x, dH, dS, {});
    }
    /**
     * @brief Inside a step announced with step_sweep(): true if @p x is in
     *        the set the bracket's limiter keeps in this step, decided for
     *        all ranks together. The outputs of the sweeps are; an iteration
     *        that extrapolates from them asks before it uses such a state as
     *        the input of a sweep. True by default and outside a step.
     */
    [[nodiscard]] virtual bool step_admissible(const State& x) const
    {
        (void)x;
        return true;
    }
    /**
     * @brief M(x; dH) dS as expressions, one per state variable (an empty
     *        entry is zero), or an empty list when the bracket has no
     *        expression graph (the system then calls prepare() and apply()
     *        as one hand-written node). @p poisson is the Poisson part of the
     *        tendency, as for prepare(). Empty by default.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                               const GradientExprs& dS, const StateExprs& poisson) const
    {
        (void)x, (void)dH, (void)dS, (void)poisson;
        return {};
    }
    /**
     * @brief What crosses the boundary, as expressions to add to the tendency, or an empty list (the default).
     *
     * It is not part of M, which stays symmetric, positive and closed. @p tendency is M(x; dH) dS (expression()), which a condition on the
     * boundary may take back there.
     */
    [[nodiscard]] virtual std::vector<declib::Expr> boundary_expression(const StateExprs& x, const GradientExprs& dH, const StateExprs& tendency) const
    {
        (void)x, (void)dH, (void)tendency;
        return {};
    }
    /**
     * @brief @p xdot += M(x; dH) @p dS, with the coefficients frozen by the last prepare(): the
     *        hand-written bracket, for a bracket without an expression(). A bracket with an expression is only a
     *        graph, and the default throws.
     */
    virtual void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const
    {
        (void)x, (void)dH, (void)dS, (void)xdot;
        throw Error("metric bracket '" + name() + "' is an expression graph; it has no hand-written apply()");
    }
    /// @brief Extra statistics.
    virtual void statistics(const State& x, StatsRow& row) const { (void)x, (void)row; }
};

/// @brief Poisson brackets by `model.poisson_brackets[i].type`.
using PoissonBracketRegistry = Registry<PoissonBracket, std::shared_ptr<const DecContext>, const Config&>;
/// @brief Metric brackets by `model.metric_brackets[i].type`.
using MetricBracketRegistry = Registry<MetricBracket, std::shared_ptr<const DecContext>, const Config&>;
/// @brief Hamiltonians by `model.hamiltonian.type`.
using HamiltonianRegistry = Registry<Hamiltonian, std::shared_ptr<const DecContext>, const Config&>;
/// @brief Entropies by `model.entropy.type`.
using EntropyRegistry = Registry<Entropy, std::shared_ptr<const DecContext>, const Config&>;

} // namespace gemina
