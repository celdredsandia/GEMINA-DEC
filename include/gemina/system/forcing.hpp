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
    /// @brief Called once with the initial state (for example to record initial budgets).
    virtual void initialized(const State& x) { (void)x; }
    /// @brief Extra statistics at time @p t (for example a conserved total).
    virtual void statistics(Real t, const State& x, StatsRow& row) const { (void)t, (void)x, (void)row; }
};

/// @brief Forcings by `model.forcings[i].type`.
using ForcingRegistry = Registry<Forcing, std::shared_ptr<const DecContext>, const Config&>;

} // namespace gemina
