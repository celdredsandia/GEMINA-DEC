/**
 * @file bounded_stage.hpp
 * @brief The Euler step that keeps bounds, as one expression graph.
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>
#include <utility>
#include <vector>

#include <declib/forms/global_space.hpp>
#include <declib/operators/composed.hpp>
#include <declib/operators/composed_functional.hpp>

#include "gemina/system/graph.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief The graph of a bounded stage while it is built: what a bracket reads there besides the state and the
 *        gradients, and what it leaves for the brackets after it, for the next sweep and for the statistics.
 *
 * PoissonBracket::stage_expression() and MetricBracket::stage_expression() receive one.
 */
class StageGraph {
public:
    /**
     * @brief The leaves for the variables @p vars; densities move in at most @p substeps donor-cell substeps.
     * @param euler True for a forward Euler step, which nothing iterates: the end is the start, and every evaluation is free.
     */
    StageGraph(const VariableSet& vars, int substeps, bool euler = false);

    /// @brief The state at the start of the step.
    [[nodiscard]] const StateExprs& start() const noexcept { return start_; }
    /// @brief The end of the step that the sweep starts from, without what forcings add to it.
    [[nodiscard]] const StateExprs& end() const noexcept { return end_; }
    /// @brief The size of the step.
    [[nodiscard]] const declib::ScalarExpr& dt() const noexcept { return dt_; }
    /// @brief The donor-cell substeps of the transport (PoissonBracket::stage_substeps()).
    [[nodiscard]] int substeps() const noexcept { return substeps_; }
    /// @brief True for a forward Euler step from start(): the rates are those of the start, not of the middle of a step.
    [[nodiscard]] bool euler() const noexcept { return euler_; }

    /// @brief @p now in the sweeps that are free, and in the later ones what it was in the last of these.
    [[nodiscard]] declib::Expr held(const declib::Expr& now, const std::string& name);
    /**
     * @brief Factors on @p space that do not increase after the free sweeps.
     * @param factor Gives them from the largest that are allowed: 1 in a free sweep, then those of the sweep before.
     */
    [[nodiscard]] declib::Expr decreasing(const declib::SpacePtr& space, const std::string& name,
                                          const std::function<declib::Expr(const declib::Expr& largest)>& factor);
    /// @brief Write the values of @p e into @p into in every evaluation, for checks and statistics.
    void watch(const declib::Expr& e, std::shared_ptr<declib::Form> into);
    /// @brief Keep the part @p trace of the density @p variable, against round-off, from the brackets that follow.
    void withhold(std::size_t variable, const declib::Expr& trace) { traces_.at(variable) = trace; }
    /// @brief What withhold() was told, one entry per variable (empty for nothing).
    [[nodiscard]] const StateExprs& traces() const noexcept { return traces_; }

private:
    friend class BoundedStage;
    StateExprs start_, end_, traces_;
    declib::Expr dt_leaf_, free_leaf_;
    declib::ScalarExpr dt_, free_, not_free_;
    int substeps_;
    bool euler_;
    std::vector<declib::Expr> before_, after_; // the history: arguments and results
    std::vector<std::pair<declib::Expr, std::shared_ptr<declib::Form>>> watched_;
};

/**
 * @brief The bracket part of a system over a step of size dt from a state x_0, with densities that stay in
 *        their bounds (StepLimiter): one map
 *
 *     (x_0, x_1, Y, g, sigma, history, dt, free) -> ((x - x_0) / dt, history),
 *
 * with coefficients at any state Y and any gradients g of the energy and sigma of the entropy. The bounds hold for
 * every value of these.
 *
 * The transport comes first, then every metric bracket in its order takes no more than what the ones before it leave.
 * All of it is one expression graph (graph()), so the stage has a tangent and an adjoint in all its inputs, dt included,
 * with the derivatives of the active branches of the limiters (declib::Linearization::Piecewise). They stay bounded in cells
 * without water, except with cross effects between water variables (`coupling`, `correlations`, `odd_correlations`).
 *
 * x_1 is the end of the step that the sweep starts from, which only the reactions read; at x_1 = x_0 they start from
 * nothing. The history is what makes the sweeps of `energy-conserving` settle: factors that must not increase and
 * upwind sides that must not change. With free = 1, as in the first sweeps and for a stage on its own, it is not read.
 *
 * The stages of explicit methods (Kind::Euler) are forward Euler steps from x_0 with the coefficients at x_0,
 *
 *     (x_0, g, sigma, dt) -> (x - x_0) / dt,
 *
 * without a history. As the contents are linear in the step, the tendency keeps the bounds for every shorter step too.
 */
class BoundedStage {
public:
    /// @brief A sweep of an iteration for a step, or a forward Euler step.
    enum class Kind { Sweep, Euler };
    /// @brief Builds the tendency in the leaves of @p stage, the state @p x and the gradients @p g and @p sigma.
    using Build = std::function<StateExprs(StageGraph& stage, const StateExprs& x, const GradientExprs& g, const GradientExprs& sigma)>;
    /// @brief Applies a graph (MetriplecticSystem's, which moves the counter of the hand-written nodes).
    using Apply = std::function<void(const declib::ComposedOperator& graph, const std::vector<const declib::Form*>& in,
                                     const std::vector<declib::Form*>& out)>;
    /// @brief The substeps that the last evaluation needed. @throws Error if no number of them is enough.
    using Substeps = std::function<int()>;

    /// @brief The first sweep, counted from 0, that is not free.
    static constexpr int settle_sweep = 3;

    BoundedStage(const VariableSet& vars, Build build, Apply apply, Substeps needed, Kind kind = Kind::Sweep);

    /// @brief @p xdot = the tendency of sweep @p sweep (from 0) of a step.
    void evaluate(int sweep, Real dt, const State& start, const State& end, const State& Y, const Gradient& g,
                  const Gradient& sigma, State& xdot);
    /// @brief @p xdot = the tendency of a forward Euler step of size @p dt from @p start (Kind::Euler).
    void evaluate(Real dt, const State& start, const Gradient& g, const Gradient& sigma, State& xdot);

    /**
     * @brief The graph with @p substeps donor-cell substeps.
     *
     * Its arguments are the components of x_0, x_1, Y, g and sigma, the history, and dt and free (1 or 0), each one number of a
     * declib::GlobalSpace; with Kind::Euler those of x_0, g and sigma, and dt. Its outputs are the tendency, the new history
     * and the watched fields.
     */
    [[nodiscard]] const declib::ComposedOperator& graph(int substeps = 1);
    /// @brief The inputs of graph() for a free stage, in the order above; they refer to the arguments and to this object.
    [[nodiscard]] std::vector<const declib::Form*> inputs(Real dt, const State& start, const State& end, const State& Y,
                                                          const Gradient& g, const Gradient& sigma);
    /// @brief The inputs of graph() for a forward Euler step (Kind::Euler).
    [[nodiscard]] std::vector<const declib::Form*> inputs(Real dt, const State& start, const Gradient& g, const Gradient& sigma);

private:
    struct Graph {
        declib::ComposedPtr op;
        std::vector<std::shared_ptr<declib::Form>> watched;
    };
    const Graph& at(int substeps);
    std::vector<const declib::Form*> inputs(bool free, Real dt, const State& start, const State& end, const State& Y,
                                            const Gradient& g, const Gradient& sigma);
    /// Applies the graph to @p in, again with more substeps where it needs them.
    void apply(const std::vector<const declib::Form*>& in, State& xdot);

    Kind kind_;
    const VariableSet* vars_;
    Build build_;
    Apply apply_;
    Substeps needed_;
    std::map<int, Graph> graphs_; // by substeps
    int substeps_ = 1;            // of this step
    std::vector<declib::Form> before_, after_;
    std::unique_ptr<declib::Form> dt_, free_;
};

} // namespace gemina
