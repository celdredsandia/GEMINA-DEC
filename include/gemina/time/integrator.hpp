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
};

/// @brief Registry of integrators, keyed by `timestepping.method`; factories get the method's own block.
using IntegratorRegistry = Registry<Integrator, const Config&>;

/// @brief Register ButcherRK under every tableau name, and `kinnmark-gray` (stages and order in its block).
void register_builtin_integrators();

} // namespace gemina
