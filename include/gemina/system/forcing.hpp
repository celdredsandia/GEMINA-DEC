/**
 * @file forcing.hpp
 * @brief Forcings: right-hand-side terms outside the bracket structure.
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

class Hamiltonian;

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
    /// @brief @p xdot += f(t, x).
    virtual void apply(Real t, const State& x, State& xdot) const = 0;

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
    /// @brief Called once with the initial state (for example to record initial budgets).
    virtual void initialized(const State& x) { (void)x; }
    /// @brief Extra statistics at time @p t (for example a conserved total).
    virtual void statistics(Real t, const State& x, StatsRow& row) const { (void)t, (void)x, (void)row; }
};

/// @brief Forcings by `model.forcings[i].type`.
using ForcingRegistry = Registry<Forcing, std::shared_ptr<const DecContext>, const Config&>;

} // namespace gemina
