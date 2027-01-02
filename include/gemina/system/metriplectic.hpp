/**
 * @file metriplectic.hpp
 * @brief MetriplecticSystem: x_t = sum_i J_i(x) dH + sum_j M_j(x; dH) dS, assembled from YAML.
 */
#pragma once

#include <algorithm>
#include <array>
#include <functional>
#include <map>
#include <memory>
#include <string>
#include <tuple>
#include <vector>

#include <declib/operators/composed.hpp>
#include <declib/operators/composed_functional.hpp>

#include "gemina/system/bracket.hpp"
#include "gemina/system/forcing.hpp"
#include "gemina/system/functional.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/step_tape.hpp"
#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief A system whose variables split into two groups, each group's tendency
 *        depending only on the other group (x_0' = f_0(x_1), x_1' = f_1(x_0)).
 *
 * Staggered integrators (Störmer-Verlet, Yee, compositions,
 * modified-equation leapfrog) need this structure.
 */
class PartitionedSystem {
public:
    virtual ~PartitionedSystem() = default;
    /// @brief True when the system has the structure (some systems only have it for some configurations).
    [[nodiscard]] virtual bool is_partitioned() const = 0;
    /// @brief The variable indices of group @p g (0 or 1).
    [[nodiscard]] virtual const std::vector<std::size_t>& group(std::size_t g) const = 0;
    /// @brief Overwrite the components of group @p g in @p xdot with f_g(x).
    virtual void group_tendency(std::size_t g, const State& x, State& xdot) const = 0;
    /// @brief True when f_0 and f_1 are linear (needed by the modified-equation leapfrog).
    [[nodiscard]] virtual bool is_linear() const = 0;
    /// @brief Why the system is not partitioned, for error messages.
    [[nodiscard]] virtual std::string partition_obstacle() const = 0;
    /// @brief True when forcings take part in the substeps (see Forcing::staggered()).
    [[nodiscard]] virtual bool forced() const { return false; }
    /**
     * @brief Complete a substep of group @p g over an interval of length @p h
     *        with midpoint @p t: @p before is the state before it, @p x the
     *        state after the group's bracket update. Adds the forcings' part.
     */
    virtual void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x) const
    {
        (void)g, (void)t, (void)h, (void)before, (void)x;
    }
    /// @brief @p out += the @p k-th time derivative of the forcings' tendency at @p t (Forcing::derivative()).
    virtual void forcing_derivative(Real t, int k, State& out) const { (void)t, (void)k, (void)out; }
    /// @brief Advance the forcings' accumulators over a fourth-order update of group @p g (Forcing::accumulate()).
    virtual void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x) const
    {
        (void)g, (void)update, (void)x;
    }
    /// @brief The variables the forcings introduced (accumulators), in neither group.
    [[nodiscard]] virtual std::vector<std::size_t> forcing_variables() const { return {}; }
};

/**
 * @brief The semi-discrete metriplectic system of a model.
 *
 * YAML (`model` block, `type: metriplectic` or no type):
 * - `poisson_brackets`: list of bracket blocks, each with its `type`,
 * - `metric_brackets`: list of metric bracket blocks (optional),
 * - `hamiltonian`: block with its `type`,
 * - `entropy`: block with its `type` (required with metric brackets),
 * - `variables`: `{tracers: [{name, degree, orientation}, ...]}`, passive tracers,
 * - `forcings`: list of forcing blocks, each with its `type`.
 *
 * The brackets declare their momentum or field variables, the Hamiltonian
 * and the entropy their active quantities, `variables.tracers` the passive
 * ones; every component then checks the variables it reads and binds to the
 * assembled VariableSet.
 *
 * The right-hand side is a sum of terms: `model` (the brackets, and the
 * boundary term of open faces, see boundary_term()) and one per forcing,
 * named by its type. rhs_terms() evaluates a subset, which is what
 * split integrators advance separately. A split integrator may also name a
 * metric bracket by its type, which takes the bracket out of `model`
 * (select_terms()). A set of terms is a vector of flags: `model`, the
 * forcings and, optionally, one flag per metric bracket; without the last,
 * `model` has every metric bracket.
 *
 * **Expression graphs.** Every evaluation goes through DecLib++
 * expression graphs, built once after the components are bound: one
 * declib::ComposedOperator per term set (rhs(), rhs_terms()), for the
 * bracket part at frozen gradients (rhs_frozen()), for each group of a
 * partitioned bracket (group_tendency()) and for the boundary term. A
 * component with an expression (Functional::expression(),
 * PoissonBracket::expression(), MetricBracket::expression(),
 * Forcing::expression()) enters as its graph: the energy and entropy as
 * declib::ComposedFunctional%s whose gradients are reverse sweeps of
 * their graphs. A component without one enters as a hand-written node
 * (hand_written_nodes()) that calls its prepare() and apply() as before.
 * The system is a LinearizableSystem when every component of a term set
 * has an expression: the linearization is the graph's exact Jacobian, so
 * implicit integrators accept the model (linearization_obstacle() names
 * the components that keep it from that otherwise). The model's energy,
 * entropy and boundary rates in statistics() are scalar nodes of the
 * same graphs.
 */
class MetriplecticSystem final : public System, public PartitionedSystem, public LinearizableSystem {
public:
    /// @brief Assemble from the `model` block.
    MetriplecticSystem(std::shared_ptr<const DecContext> ctx, const Config& model);

    /// @brief True: the constructor refuses the components that do not support scales.
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    void field_errors(const InitialCondition& ic, Real t, const State& x, StatsRow& row) const override
    {
        H_->field_errors(ic, t, x, row);
    }
    [[nodiscard]] bool has_exact_variable(std::size_t var) const override
    {
        return !is_accumulator(var) && !vars_[var].boundary && H_->exact_variable(var);
    }
    /// @brief True for a variable that a forcing introduced (an accumulator).
    [[nodiscard]] bool is_accumulator(std::size_t var) const
    {
        return std::find(accumulators_.begin(), accumulators_.end(), var) != accumulators_.end();
    }
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;
    /// @brief The diagnostic fields of the Poisson brackets.
    [[nodiscard]] std::vector<DiagnosticField> diagnostic_fields(const State& x) const override;

    /// @brief Overwrite @p xdot with the selected terms (index 0 = `model`, then the forcings in order).
    void rhs_terms(Real t, const State& x, State& xdot, const std::vector<bool>& terms) const;
    /// @brief The graph of rhs_terms() for @p terms (built on first use): arguments the state variables.
    [[nodiscard]] const declib::ComposedOperator& tendency_graph(const std::vector<bool>& terms) const;
    /// @brief The components without an expression graph that the terms @p terms use (empty when there are none).
    [[nodiscard]] std::vector<std::string> hand_written_components(const std::vector<bool>& terms) const;
    /// @brief The linearization of rhs_terms() at (@p t, @p x): the exact Jacobian of tendency_graph().
    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x, const std::vector<bool>& terms) const;
    /// @brief The graph's Linearization::Approximate of rhs_terms() at (@p t, @p x): sparse once assembled.
    [[nodiscard]] declib::MultiOpPtr approximate_linearization(Real t, const State& x,
                                                               const std::vector<bool>& terms) const;
    /// @brief True when linearization() for @p terms is dense once assembled (ComposedOperator::has_dense_jacobian()).
    [[nodiscard]] bool dense_linearization(const std::vector<bool>& terms) const;
    /// @brief Why rhs_terms() for @p terms has no linearization, or empty.
    [[nodiscard]] std::string linearization_obstacle(const std::vector<bool>& terms) const;
    /// @brief True when rhs_terms() for @p terms is linear in the state.
    /**
     * @brief Exact when every node of the tendency graph of @p terms has an
     *        exact derivative; Approximate otherwise (the graph's Approximate
     *        linearization: frozen upwind sides and reconstruction weights,
     *        a Picard linearization of the Lie-Poisson bracket).
     */
    [[nodiscard]] LinearizationQuality linearization_quality(const std::vector<bool>& terms) const;
    [[nodiscard]] bool linear(const std::vector<bool>& terms) const;
    /// @brief True when rhs_terms() for @p terms does not depend on time (no forcing, no moving inflow).
    [[nodiscard]] bool autonomous(const std::vector<bool>& terms) const;

    // LinearizableSystem (every term)
    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override
    {
        return linearization(t, x, all_terms());
    }
    [[nodiscard]] declib::MultiOpPtr approximate_linearization(Real t, const State& x) const override
    {
        return approximate_linearization(t, x, all_terms());
    }
    [[nodiscard]] bool dense_linearization() const override { return dense_linearization(all_terms()); }
    /// @brief Exact, or Approximate when a node of the graph has no exact derivative (frozen upwinding and weights).
    [[nodiscard]] LinearizationQuality linearization_quality() const override
    {
        return linearization_quality(all_terms());
    }
    [[nodiscard]] bool linear() const override { return linear(all_terms()); }
    [[nodiscard]] bool autonomous() const override { return autonomous(all_terms()); }
    [[nodiscard]] std::string linearization_obstacle() const override { return linearization_obstacle(all_terms()); }
    /// @brief Term names: `model`, then the forcings' types.
    [[nodiscard]] const std::vector<std::string>& term_names() const noexcept { return term_names_; }
    /// @brief Every term switched on.
    [[nodiscard]] std::vector<bool> all_terms() const;
    /**
     * @brief The terms named in @p names: `model`, forcings and metric
     *        brackets by type. `model` stands for the Poisson brackets and
     *        every metric bracket whose type is not in @p separate (the
     *        types that a split integrator names in any of its groups).
     * @throws ConfigError (naming @p path) for an unknown name.
     */
    [[nodiscard]] std::vector<bool> select_terms(const std::vector<std::string>& names, const std::string& path,
                                                 const std::vector<std::string>& separate = {}) const;
    /// @brief @p terms with one flag per metric bracket at the end (those of `model` if @p terms has none).
    [[nodiscard]] std::vector<bool> expand_terms(std::vector<bool> terms) const;
    /// @brief @p terms without `model` and the metric brackets.
    [[nodiscard]] std::vector<bool> forcing_terms(const std::vector<bool>& terms) const;
    /// @brief forcing_terms() without those that a bounded stage of @p terms contains (Forcing::limits_to_budget()); all of
    ///        them without limits_steps(). An integrator that announces its steps adds these itself.
    [[nodiscard]] std::vector<bool> forcings_outside_stage(const std::vector<bool>& terms) const;
    /// @brief The name of entry @p i of expand_terms(): `model`, or the type of a forcing or metric bracket.
    [[nodiscard]] std::string term_name(std::size_t i) const;
    /// @brief The metric brackets that @p terms selects.
    [[nodiscard]] std::vector<const MetricBracket*> metric_brackets(const std::vector<bool>& terms) const;
    /// @brief MetricBracket::tendency_obstacle() of the first of the metric brackets of @p terms that has one, or empty.
    [[nodiscard]] std::string tendency_obstacle(const std::vector<bool>& terms) const;
    [[nodiscard]] std::string tendency_obstacle() const override { return tendency_obstacle(all_terms()); }
    /// @brief MetricBracket::step_obstacle(), likewise.
    [[nodiscard]] std::string step_obstacle(const std::vector<bool>& terms) const;
    [[nodiscard]] std::string step_obstacle() const override { return step_obstacle(all_terms()); }
    /// @brief True when the model has forcings.
    [[nodiscard]] bool has_forcings() const noexcept { return !forcings_.empty(); }

    /// @brief xdot = sum_i J_i(Y) g + sum_j M_j(Y; g) sigma, the bracket part with frozen gradients.
    void rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot) const
    {
        rhs_frozen(Y, g, sigma, xdot, all_terms());
    }
    /// @brief rhs_frozen() with the metric brackets of @p terms only (@p sigma may be null when there are none).
    void rhs_frozen(const State& Y, const Gradient& g, const Gradient* sigma, State& xdot,
                    const std::vector<bool>& terms) const;

    /**
     * @brief Announce that the next rhs_frozen() is sweep
     *        @p sweep (from 0) of an iteration for one step of size @p dt from
     *        @p x0 (MetricBracket::step_sweep()); with limits_steps() it evaluates the bounded_stage().
     *        A negative @p sweep ends the step. Returns true if a bracket
     *        limits inside the step. Of the metric brackets only those of
     *        @p terms are told. @p end is the end of the step that the
     *        sweep starts from, without what forcings add to it (null: @p x0).
     *        Both must stay until the next call.
     */
    bool step_sweep(int sweep, Real dt, const State& x0, const std::vector<bool>& terms, const State* end = nullptr) const;
    /**
     * @brief The bounded stage of the brackets that @p terms selects and of its forcings with limits_to_budget(), for a system with limits_steps(): its graph has the
     *        derivatives of a step.
     */
    [[nodiscard]] BoundedStage& bounded_stage(const std::vector<bool>& terms) const;
    [[nodiscard]] BoundedStage& bounded_stage() const { return bounded_stage(all_terms()); }
    /// @brief The same for the stages of explicit methods (BoundedStage::Kind::Euler), which rhs() evaluates after
    ///        set_euler_step().
    [[nodiscard]] BoundedStage& euler_stage(const std::vector<bool>& terms) const;
    [[nodiscard]] BoundedStage& euler_stage() const { return euler_stage(all_terms()); }
    [[nodiscard]] bool limits_euler_steps() const override { return limits_steps(); }
    /// @brief With limits_steps() and @p dt > 0 the next rhs() is that of a bounded Euler step of size @p dt, plus the forcings,
    ///        until it is set to 0 again.
    void set_euler_step(Real dt) const override { euler_step_ = dt; }
    /// @brief True when a Poisson bracket needs an integrator that announces its sweeps or its Euler steps (PoissonBracket::limits_steps()).
    [[nodiscard]] bool limits_steps() const;
    /// @brief True when Hamiltonian::close_energy() is available.
    [[nodiscard]] bool can_close_energy() const;
    /// @brief Bring the energy of @p x to @p target by a factor on its velocity (Hamiltonian::close_energy());
    ///        returns the factor less 1.
    ///        @p recorded is @p target on the tape, for a step that is recorded (record_energy()).
    Real close_energy(Real target, State& x, declib::Form* recorded = nullptr) const;
    /// @brief Every graph that is evaluated goes on @p tape, until this is called with null. @throws Error with open boundaries.
    void record(StepTape* tape) const override;
    /// @brief One number, for record_energy() and record_work().
    [[nodiscard]] declib::Form make_number() const;
    /// @brief @p energy = H(@p x) on the tape.
    void record_energy(const State& x, declib::Form& energy) const;
    /// @brief @p energy += @p dt <@p force, @p g> on the tape.
    void record_work(Real dt, const State& force, const Gradient& g, declib::Form& energy) const;
    /// @brief True when the Hamiltonian can restore the cells' energy balance (Hamiltonian::has_local_energy()).
    [[nodiscard]] bool has_local_energy() const;
    /// @brief Hamiltonian::restore_local_energy() of the model's energy.
    Real restore_local_energy(const State& x0, const Gradient& g, State& x) const;
    /// @brief Hamiltonian::admissible() of the model's energy and, inside a step, MetricBracket::step_admissible()
    ///        of the metric brackets of @p terms.
    [[nodiscard]] bool admissible(const State& x, const std::vector<bool>& terms) const;
    [[nodiscard]] bool admissible(const State& x) const { return admissible(x, all_terms()); }
    /// @brief Hamiltonian::state_weights() of the model's energy.
    void state_weights(const State& x, State& w) const;

    /**
     * @brief Overwrite @p beta with the boundary term of the open faces
     *        (`transmissive`, `inflow`), the part of the tendency outside the
     *        brackets. Returns false when the model has none.
     */
    bool boundary_term(const State& x, State& beta) const;
    /// @brief Discretize every variable from the fields of @p ic at time 0 (no side effects).
    void discretize_state(const InitialCondition& ic, State& x) const;
    /// @brief Discretize every variable from the fields of @p ic at time @p t; false if a field is not defined then.
    bool discretize_state_at(const InitialCondition& ic, Real t, State& x) const;
    /// @brief Bring the exterior states of the `moving` inflow segments to time @p t (once per time).
    void update_inflow(Real t) const;

    /// @brief H(x).
    [[nodiscard]] Real energy(const State& x) const;
    /// @brief S(x), or 0 without an entropy.
    [[nodiscard]] Real entropy(const State& x) const;
    /// @brief Gradient of H (the reverse sweep of its graph when the Hamiltonian has an expression).
    void energy_gradient(const State& x, Gradient& g) const;
    /// @brief The energy as a functional graph, or null when the Hamiltonian has no expression.
    [[nodiscard]] const declib::ComposedFunctionalPtr& energy_functional() const noexcept { return Hf_; }
    /// @brief Gradient of S (zero without an entropy).
    void entropy_gradient(const State& x, Gradient& g) const;
    /// @brief True when the model has metric brackets.
    [[nodiscard]] bool has_metric() const noexcept { return !metric_.empty(); }
    /// @brief Largest polynomial degree of H and, when @p terms has metric brackets, S; -1 if either is not a
    ///        polynomial.
    [[nodiscard]] int functional_degree(const std::vector<bool>& terms) const;
    [[nodiscard]] int functional_degree() const { return functional_degree(all_terms()); }
    /// @brief The Hamiltonian.
    [[nodiscard]] const Hamiltonian& hamiltonian() const noexcept { return *H_; }
    /// @brief The metric brackets, in the order of `model.metric_brackets`.
    [[nodiscard]] const std::vector<std::unique_ptr<MetricBracket>>& metric_brackets() const noexcept { return metric_; }
    /// @brief The entropy, or null.
    [[nodiscard]] const Entropy* entropy_functional() const noexcept { return S_.get(); }
    /// @brief The Poisson brackets, in the order of `model.poisson_brackets`.
    [[nodiscard]] const std::vector<std::unique_ptr<PoissonBracket>>& poisson_brackets() const noexcept { return poisson_; }

    /// @brief <a, P J(x) P b> summed over the Poisson brackets, P the Hamiltonian's constraint, through the
    ///        brackets' graphs (for tests: skew symmetry, the energy's Casimir property).
    [[nodiscard]] Real poisson_bilinear(const State& x, const Gradient& a, const Gradient& b) const;
    /// @brief <a, P M(x; dH(x)) P b> summed over the metric brackets, P the Hamiltonian's constraint, through
    ///        the brackets' graphs with a zero Poisson tendency (for tests: symmetry, positivity, degeneracy).
    [[nodiscard]] Real metric_bilinear(const State& x, const Gradient& a, const Gradient& b) const;
    /// @brief Sum of <x_i, g_i> over the variables: the pairing of a state with a gradient.
    [[nodiscard]] Real pair(const State& x, const Gradient& g) const;

    // PartitionedSystem
    [[nodiscard]] bool is_partitioned() const override { return partitioned_ && open_obstacle_.empty() && metric_.empty() && forcings_staggered(all_terms()); }
    [[nodiscard]] bool forced() const override { return is_partitioned() && !forcings_.empty(); }
    void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x) const override
    {
        forcing_substep(g, t, h, before, x, all_terms());
    }
    /// @brief forcing_substep() with the forcings selected by @p terms.
    void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x,
                         const std::vector<bool>& terms) const;
    void forcing_derivative(Real t, int k, State& out) const override { forcing_derivative(t, k, out, all_terms()); }
    void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x) const override
    {
        forcing_accumulate(g, update, x, all_terms());
    }
    [[nodiscard]] std::vector<std::size_t> forcing_variables() const override { return accumulators_; }
    /// @brief forcing_derivative() with the forcings selected by @p terms.
    void forcing_derivative(Real t, int k, State& out, const std::vector<bool>& terms) const;
    /// @brief forcing_accumulate() with the forcings selected by @p terms.
    void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x,
                            const std::vector<bool>& terms) const;
    /// @brief True when every forcing selected by @p terms can join staggered substeps.
    [[nodiscard]] bool forcings_staggered(const std::vector<bool>& terms) const;
    /// @brief True when the Poisson bracket alone is partitioned (metric brackets and forcings aside).
    [[nodiscard]] bool brackets_partitioned() const noexcept { return partitioned_; }
    /// @brief Why open boundaries keep a partitioned bracket from the staggered methods, or empty.
    [[nodiscard]] const std::string& open_obstacle() const noexcept { return open_obstacle_; }
    [[nodiscard]] const std::vector<std::size_t>& group(std::size_t g) const override { return groups_.at(g); }
    void group_tendency(std::size_t g, const State& x, State& xdot) const override;
    [[nodiscard]] bool is_linear() const override { return linear_; }
    static constexpr const char* kMetricObstacle =
        "staggered integrators do not advance metric brackets; use a split integrator with each of them in a group of its own";
    [[nodiscard]] std::string partition_obstacle() const override
    {
        if (!open_obstacle_.empty()) return open_obstacle_;
        if (partitioned_ && !metric_.empty()) return kMetricObstacle;
        if (partitioned_ && !forcings_staggered(all_terms()))
            return "the model has a forcing that depends on the state, which staggered methods do not advance; use "
                   "a split integrator";
        return obstacle_;
    }

private:
    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    std::vector<std::unique_ptr<PoissonBracket>> poisson_;
    std::vector<std::unique_ptr<MetricBracket>> metric_;
    std::unique_ptr<Hamiltonian> H_;
    std::unique_ptr<Entropy> S_;
    std::vector<std::unique_ptr<Forcing>> forcings_;
    std::vector<std::size_t> accumulators_; // variables introduced by forcings
    std::vector<std::string> term_names_;
    /// Each variable's pairing with its dual space (the boundary pairing for a boundary variable).
    std::vector<std::function<Scalar(const declib::Form&, const declib::Form&)>> pairings_;
    std::unique_ptr<Gradient> scratch_dH_, scratch_dS_;
    std::vector<std::vector<std::size_t>> groups_;
    std::vector<std::size_t> all_;
    bool partitioned_ = false, linear_ = false;
    std::string obstacle_;
    std::string open_obstacle_;
    mutable Real H0_ = 0;
    mutable bool have_H0_ = false;
    // Inflow segments and the sources of their exterior states.
    struct Inflow {
        std::size_t segment = 0;
        const InitialCondition* source = nullptr;
        bool moving = false;
        std::string name;
        mutable Real speed = 0; // largest characteristic speed of the exterior state
    };
    void set_inflow(const Inflow& in, Real t) const;
    mutable std::vector<Inflow> inflows_;
    mutable std::vector<std::unique_ptr<InitialCondition>> inflow_sources_;
    mutable bool any_moving_ = false;
    mutable Real inflow_time_ = 0;
    mutable std::unique_ptr<State> inflow_scratch_, inflow_inside_;
    mutable std::unique_ptr<Gradient> inflow_dH_, inflow_inside_dH_;
    mutable std::pair<const InitialCondition*, Real> inflow_inside_of_{}; // the source and time of inflow_inside_

    // Expression graphs (see the class comment).
    struct PoissonExprs {
        StateExprs tendency, boundary;
    };
    void build_graphs();
    [[nodiscard]] PoissonExprs poisson_exprs(std::size_t b, const GradientExprs& frozen, const GradientExprs& a) const;
    [[nodiscard]] StateExprs metric_exprs(std::size_t k, const GradientExprs& dH, const GradientExprs& dS,
                                          const StateExprs& poisson) const;
    [[nodiscard]] StateExprs forcing_exprs(std::size_t f) const;
    [[nodiscard]] GradientExprs functional_gradient(const Functional& F, const declib::ComposedFunctionalPtr& graph,
                                                    const std::string& name, const std::vector<std::size_t>* vars) const;
    [[nodiscard]] StateExprs constrained(const StateExprs& v, const std::vector<std::size_t>& vars) const;
    /// The metric brackets of @p metric (one flag each) with dS, and the Poisson brackets if @p poisson; or the
    /// boundary part.
    [[nodiscard]] StateExprs bracket_part(const GradientExprs& frozen, const GradientExprs* dS, bool boundary,
                                          bool poisson, const std::vector<bool>& metric) const;
    /// The entries of expand_terms(@p terms) that belong to the metric brackets.
    [[nodiscard]] std::vector<bool> metric_flags(const std::vector<bool>& terms) const;
    /// The metric brackets @p metric at frozen gradients, and the Poisson brackets if @p poisson (built on first use).
    [[nodiscard]] const declib::ComposedOperator& frozen_graph(const std::vector<bool>& metric, bool poisson) const;
    /// The tendency of a bounded stage with the metric brackets @p metric and the forcings @p forced.
    [[nodiscard]] StateExprs stage_exprs(StageGraph& stage, const StateExprs& x, const GradientExprs& g, const GradientExprs& sigma,
                                         const std::vector<bool>& metric,
                                         const std::vector<bool>& forced) const;
    [[nodiscard]] declib::MultiForm& scratch(bool gradient) const;
    void evaluate(const declib::ComposedOperator& G, const std::vector<const declib::Form*>& in,
                  const std::vector<declib::Form*>& out) const;
    std::shared_ptr<GraphEpoch> epoch_ = std::make_shared<GraphEpoch>();
    StateExprs x_;                  // argument leaves: the state
    GradientExprs g_, sigma_;       // argument leaves: frozen energy and entropy gradients
    GradientExprs dH_, dS_;         // gradients of the energy and entropy at x_
    declib::ComposedFunctionalPtr Hf_, Sf_;
    StateExprs model_, boundary_;   // the `model` term and its boundary part, at x_
    std::vector<StateExprs> forcing_terms_;
    std::vector<std::string> hand_written_poisson_, hand_written_metric_, hand_written_forcing_;
    std::string hand_written_energy_;
    bool hand_written_constraint_ = false; // the Hamiltonian's constraint has no expression graph
    mutable std::map<std::vector<bool>, declib::ComposedPtr> term_graphs_;
    mutable std::map<std::vector<bool>, declib::ComposedPtr> frozen_graphs_;
    [[nodiscard]] BoundedStage& stage(const std::vector<bool>& terms, BoundedStage::Kind kind) const;
    /// The tendency of a bounded Euler step from @p x, without forcings_outside_stage().
    void bounded_rhs(const State& x, State& xdot, const std::vector<bool>& terms) const;
    /// Per forcing, whether the bounded stage of @p terms contains it.
    [[nodiscard]] std::vector<bool> stage_forcings(const std::vector<bool>& terms) const;
    mutable std::map<std::tuple<BoundedStage::Kind, std::vector<bool>, std::vector<bool>>, std::unique_ptr<BoundedStage>> stages_;
    /// The sweep of the step that a Poisson bracket bounds: from start, with the end that it starts from.
    struct Sweep {
        const State* start = nullptr;
        const State* end = nullptr;
        Real dt = 0;
        int number = 0;
    };
    mutable Sweep sweep_;
    mutable std::unique_ptr<Gradient> no_sigma_; // of a stage without metric brackets
    mutable Real euler_step_ = 0;                // set_euler_step()
    mutable std::unique_ptr<Gradient> euler_g_, euler_sigma_;
    mutable std::unique_ptr<State> euler_forcing_;
    /// The gradient of a functional as a graph of the state, on the tape and with the values of @p F.
    void record_gradient(const declib::ComposedFunctionalPtr& F, const GradientExprs& gradient, declib::ComposedPtr& graph,
                         const State& x, Gradient& g) const;
    mutable StepTape* tape_ = nullptr;           // record()
    mutable declib::ComposedPtr energy_gradient_graph_, entropy_gradient_graph_, energy_graph_, work_graph_, closure_graph_;
    mutable StateExprs closed_;                  // the outputs of closure_graph_, empty for what does not change
    mutable std::unique_ptr<declib::Form> power_; // scratch of record_work()
    declib::ComposedPtr boundary_graph_;
    mutable declib::ComposedPtr bilinear_graph_;        // poisson_bilinear(), built on first use
    mutable declib::ComposedPtr metric_bilinear_graph_; // metric_bilinear(), built on first use
    std::array<declib::ComposedPtr, 2> group_graphs_;
    declib::ComposedFunctionalPtr boundary_energy_rate_;
    std::vector<std::pair<std::size_t, declib::ComposedFunctionalPtr>> boundary_mass_rates_;
    mutable std::vector<std::unique_ptr<declib::MultiForm>> scratch_;
    mutable std::vector<char> poisson_open_;
    mutable Real t_ = 0; // time of the current evaluation, read by hand-written forcings
};

/**
 * @brief A MetriplecticSystem restricted to some of its terms, for split integrators.
 *
 * rhs() evaluates the selected terms only; everything else forwards to the
 * full system. It is partitioned when the Poisson bracket is and `model` is selected
 * without a metric bracket.
 */
class TermSubsystem final : public System, public PartitionedSystem, public LinearizableSystem {
public:
    /// @brief The terms @p terms of @p system (held by reference).
    TermSubsystem(const MetriplecticSystem& system, std::vector<bool> terms);

    [[nodiscard]] const VariableSet& variables() const override { return sys_.variables(); }
    void initialize(const InitialCondition& ic, State& x) const override { sys_.initialize(ic, x); }
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override { return sys_.exact_state(ic, t, x); }
    [[nodiscard]] bool has_exact_variable(std::size_t var) const override { return sys_.has_exact_variable(var); }
    void rhs(Real t, const State& x, State& xdot) const override { sys_.rhs_terms(t, x, xdot, terms_); }
    void record(StepTape* tape) const override { sys_.record(tape); }
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override { return sys_.max_wavespeed(t, x); }
    void statistics(Real t, const State& x, StatsRow& row) const override { sys_.statistics(t, x, row); }

    /// @brief The full system.
    [[nodiscard]] const MetriplecticSystem& base() const noexcept { return sys_; }
    /// @brief The selected terms (MetriplecticSystem::expand_terms(): `model`, the forcings, the metric brackets).
    [[nodiscard]] const std::vector<bool>& terms() const noexcept { return terms_; }
    /// @brief True when no forcing is selected.
    [[nodiscard]] bool brackets_only() const;
    [[nodiscard]] std::string tendency_obstacle() const override { return sys_.tendency_obstacle(terms_); }
    [[nodiscard]] std::string step_obstacle() const override { return sys_.step_obstacle(terms_); }
    [[nodiscard]] bool limits_euler_steps() const override { return terms_.at(0) && sys_.limits_steps(); }
    void set_euler_step(Real dt) const override { sys_.set_euler_step(dt); }

    [[nodiscard]] bool is_partitioned() const override
    {
        return partition_obstacle().empty();
    }
    [[nodiscard]] bool forced() const override { return is_partitioned() && !brackets_only(); }
    void forcing_substep(std::size_t g, Real t, Real h, const State& before, State& x) const override
    {
        sys_.forcing_substep(g, t, h, before, x, terms_);
    }
    void forcing_derivative(Real t, int k, State& out) const override { sys_.forcing_derivative(t, k, out, terms_); }
    void forcing_accumulate(std::size_t g, const ForcingInterval& update, State& x) const override
    {
        sys_.forcing_accumulate(g, update, x, terms_);
    }
    [[nodiscard]] std::vector<std::size_t> forcing_variables() const override { return sys_.forcing_variables(); }
    [[nodiscard]] const std::vector<std::size_t>& group(std::size_t g) const override { return sys_.group(g); }
    void group_tendency(std::size_t g, const State& x, State& xdot) const override { sys_.group_tendency(g, x, xdot); }
    [[nodiscard]] bool is_linear() const override { return sys_.is_linear(); }
    [[nodiscard]] std::string partition_obstacle() const override;
    // LinearizableSystem (the selected terms)
    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override
    {
        return sys_.linearization(t, x, terms_);
    }
    [[nodiscard]] declib::MultiOpPtr approximate_linearization(Real t, const State& x) const override
    {
        return sys_.approximate_linearization(t, x, terms_);
    }
    [[nodiscard]] bool dense_linearization() const override { return sys_.dense_linearization(terms_); }
    [[nodiscard]] LinearizationQuality linearization_quality() const override
    {
        return sys_.linearization_quality(terms_);
    }
    [[nodiscard]] bool linear() const override { return sys_.linear(terms_); }
    [[nodiscard]] bool autonomous() const override { return sys_.autonomous(terms_); }
    [[nodiscard]] std::string linearization_obstacle() const override { return sys_.linearization_obstacle(terms_); }

private:
    const MetriplecticSystem& sys_;
    std::vector<bool> terms_;
};

/**
 * @brief The metriplectic system behind @p system (itself or a TermSubsystem's
 *        base), or null, and whether only its brackets are being advanced.
 */
struct MetriplecticTarget {
    const MetriplecticSystem* system = nullptr;
    bool brackets_only = false;
    std::vector<bool> terms; ///< the terms advanced (MetriplecticSystem::expand_terms())
};

/// @brief See MetriplecticTarget.
[[nodiscard]] MetriplecticTarget metriplectic_target(const System& system);

} // namespace gemina
