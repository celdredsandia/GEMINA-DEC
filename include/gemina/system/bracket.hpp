/**
 * @file bracket.hpp
 * @brief Poisson and metric brackets, written as their actions on gradients.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/registry.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/io/statistics.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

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

    /// @brief Variables this bracket introduces into the state.
    [[nodiscard]] virtual std::vector<StateVariable> variables() const = 0;

    /// @brief Look up variable indices and build operators once the variable set is complete.
    virtual void bind(const VariableSet& vars) = 0;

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

    /// @brief @p xdot += J(x) @p a, with the parts frozen by the last prepare().
    virtual void apply(const State& x, const Gradient& a, State& xdot) const = 0;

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

    /// @brief Extra statistics (for example constraint residuals).
    virtual void statistics(const State& x, StatsRow& row) const { (void)x, (void)row; }
};

/**
 * @brief A metric bracket (A, G) = <dA, M(x; dH) dG>, symmetric, positive and degenerate on H.
 */
class MetricBracket {
public:
    virtual ~MetricBracket() = default;
    /// @brief YAML type name.
    [[nodiscard]] virtual std::string name() const = 0;
    /// @brief Look up variable indices and build operators once the variable set is complete.
    virtual void bind(const VariableSet& vars) = 0;
    /// @brief @p xdot += M(x; dH) @p dS.
    virtual void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const = 0;
    /// @brief Extra statistics.
    virtual void statistics(const State& x, StatsRow& row) const { (void)x, (void)row; }
};

class Hamiltonian;
class Entropy;

/// @brief Poisson brackets by `model.poisson_brackets[i].type`.
using PoissonBracketRegistry = Registry<PoissonBracket, std::shared_ptr<const DecContext>, const Config&>;
/// @brief Metric brackets by `model.metric_brackets[i].type`.
using MetricBracketRegistry = Registry<MetricBracket, std::shared_ptr<const DecContext>, const Config&>;
/// @brief Hamiltonians by `model.hamiltonian.type`.
using HamiltonianRegistry = Registry<Hamiltonian, std::shared_ptr<const DecContext>, const Config&>;
/// @brief Entropies by `model.entropy.type`.
using EntropyRegistry = Registry<Entropy, std::shared_ptr<const DecContext>, const Config&>;

} // namespace gemina
