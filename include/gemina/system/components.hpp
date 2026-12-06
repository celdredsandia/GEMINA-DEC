/**
 * @file components.hpp
 * @brief Registration of the built-in models, initial conditions and integrators.
 */
#pragma once

#include <string>

namespace gemina {

/// @brief Fill every registry with the built-in components. Idempotent.
void register_builtin_components();

/// @brief A human-readable list of every registered component, for `gemina-run --list-components`.
[[nodiscard]] std::string describe_components();

} // namespace gemina
