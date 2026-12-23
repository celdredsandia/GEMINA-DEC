/**
 * @file graph.hpp
 * @brief Helpers for the DecLib++ expression graphs of a model: leaves,
 *        sums, and hand-written components as graph nodes.
 */
#pragma once

#include <cstdint>
#include <functional>
#include <memory>
#include <map>
#include <string>
#include <vector>

#include <declib/operators/composed.hpp>
#include <declib/operators/composed_functional.hpp>

#include "gemina/core/types.hpp"

namespace gemina {

/// @brief One expression per state variable, in VariableSet order (an empty Expr is zero).
using StateExprs = std::vector<declib::Expr>;

/// @brief One expression per state variable in its dual space (an empty Expr is zero).
using GradientExprs = std::vector<declib::Expr>;

/**
 * @brief A counter of the evaluations of a system's graphs.
 *
 * A hand-written component inside a graph (hand_written_nodes()) computes
 * all its outputs at once and gives one per node; it computes again when
 * the counter has moved. The system moves it before every evaluation at a
 * new point (a new state, time, frozen gradient or step announcement), and
 * every graph evaluated under one count is evaluated at the same point.
 */
class GraphEpoch {
public:
    /// @brief The current count.
    [[nodiscard]] std::uint64_t value() const noexcept { return value_; }
    /// @brief Start a new evaluation.
    void next() const noexcept { ++value_; }

private:
    mutable std::uint64_t value_ = 1;
};

/// @brief Fill @p out (persistent forms) from @p in, the values of the inputs.
using HandWrittenFunction =
    std::function<void(const std::vector<const declib::Form*>& in, const std::vector<declib::Form*>& out)>;

/**
 * @brief The outputs of a hand-written function of several forms, as nodes of an expression graph.
 *
 * Node @c i has every entry of @p inputs as its inputs (empty entries are
 * not allowed) and the value of @p out[i] after @p f has run. @p f runs
 * once per count of @p epoch, when the first of the nodes is evaluated, and
 * may read data outside its inputs (time, frozen coefficients, boundary
 * data) that the system holds fixed during one count. The nodes have no
 * derivatives: an exact Jacobian names the node (@p name) and refuses, and
 * an approximate one throws. This is how a component whose graph is not
 * written yet (it keeps its hand-written apply()) joins a system's graph.
 *
 * @p out must outlive the nodes.
 */
[[nodiscard]] std::vector<declib::Expr> hand_written_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                                           std::vector<declib::Form*> out, HandWrittenFunction f,
                                                           std::shared_ptr<const GraphEpoch> epoch);

/**
 * @brief Coefficients computed from several forms by a hand-written function, as nodes of an
 *        expression graph whose derivatives are frozen.
 *
 * Like hand_written_nodes(), node @c i has every entry of @p inputs as its inputs and the value of
 * @p out[i] after @p f has run, and @p f fills every output at once. @p f must depend on its inputs
 * only: it runs again when one of them has changed (a new vector or a new state, decided on all
 * ranks together). The nodes are frozen coefficients, like the upwind sides and weights of a
 * transport: they have no exact derivative, and an approximate Jacobian holds them at their values
 * (a Picard linearization), so a component built on them has an approximate linearization.
 *
 * With @p epoch, @p f also runs again when the counter has moved: for a function that depends on something
 * else than its inputs (the sweep of a step, MetricBracket::step_sweep()), whose owner moves the counter when
 * that changes.
 *
 * @p out must outlive the nodes.
 */
[[nodiscard]] std::vector<declib::Expr> frozen_nodes(std::string name, const std::vector<declib::Expr>& inputs,
                                                     std::vector<declib::Form*> out, HandWrittenFunction f,
                                                     std::shared_ptr<const GraphEpoch> epoch = nullptr);

/**
 * @brief The values of @p coefficients as frozen nodes: coefficients that are expressions of the state, which
 *        approximate Jacobians hold fixed as for frozen_nodes(). @p seen, when given, receives the values each
 *        time they are computed (for statistics).
 */
[[nodiscard]] std::vector<declib::Expr>
frozen_values(std::string name, const std::vector<declib::Expr>& coefficients,
              std::function<void(const std::vector<const declib::Form*>& values)> seen = {});

/**
 * @brief While an object of this class lives, the nodes of frozen_nodes() and frozen_values() keep the values they last
 *        computed, whatever their inputs (a block that has not run yet still runs once).
 *
 * For tests: the tendency with its frozen coefficients held is the map whose exact derivatives
 * the approximate Jacobian and its second-order adjoints are, so Taylor tests of them run under a
 * hold. Every rank must hold together. Holds nest.
 */
class HoldFrozenNodes {
public:
    HoldFrozenNodes();
    ~HoldFrozenNodes();
    HoldFrozenNodes(const HoldFrozenNodes&) = delete;
    HoldFrozenNodes& operator=(const HoldFrozenNodes&) = delete;
    /// @brief Whether a hold is active.
    [[nodiscard]] static bool active() noexcept;
};

/**
 * @brief The sum of the non-empty entries of @p terms, in order
 *        (((t_0 + t_1) + t_2) + ...), or the constant zero of @p space when all are empty.
 */
[[nodiscard]] declib::Expr sum_of_terms(const std::vector<declib::Expr>& terms, const declib::SpacePtr& space);

/// @brief The constant zero of @p space.
[[nodiscard]] declib::Expr zero_expr(const declib::SpacePtr& space);

/// @brief @p e, or the constant zero of @p space if @p e is empty.
[[nodiscard]] declib::Expr or_zero(const declib::Expr& e, const declib::SpacePtr& space);

/**
 * @brief Scalar nodes of a component's statistics: the value at a state of a scalar graph of the state
 *        leaves, built once per key (and again for a state of another space).
 *
 * A component keeps one as a member and calls it from statistics(); @p build receives one argument leaf
 * per state variable, in VariableSet order. Reductions (sum_of, max_of, min_of) and pairings are scalar
 * nodes, so statistics read no vector by hand.
 */
class ScalarNodes {
public:
    Real operator()(const State& x, const std::string& key,
                    const std::function<declib::ScalarExpr(const StateExprs& x)>& build) const;

private:
    mutable std::map<std::string, declib::ComposedFunctionalPtr> graphs_;
    mutable declib::MultiSpacePtr space_;
    mutable StateExprs leaves_;
};

/**
 * @brief Graphs that compute forms from states and gradients outside the tendency (point values, weights,
 *        a cell's energy balance), built once per key.
 *
 * The companion of ScalarNodes for forms: @p build receives one list of argument leaves per element of
 * @p args, each with one leaf per component, and returns the expressions of the outputs. The result
 * stays valid until the next call with the same key.
 */
class FormNodes {
public:
    using Build = std::function<std::vector<declib::Expr>(const std::vector<StateExprs>& args)>;
    /// @throws Error with the message of a point kernel that has no value somewhere, on every rank.
    const declib::MultiForm& operator()(const std::vector<const declib::MultiForm*>& args, const std::string& key,
                                        const Build& build) const;

private:
    struct Graph {
        declib::ComposedPtr op;
        std::vector<declib::MultiSpacePtr> spaces;
        std::unique_ptr<declib::MultiForm> x, y;
    };
    mutable std::map<std::string, Graph> graphs_;
};

} // namespace gemina
