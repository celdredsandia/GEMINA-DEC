/**
 * @file form_values.hpp
 * @brief The owned values of a form as numbers on the host.
 */
#pragma once

#include <vector>

#include "gemina/core/types.hpp"

namespace gemina {

/// @brief A copy of the owned values of @p f, in the order of its global vector.
[[nodiscard]] std::vector<Real> local_values(const declib::Form& f);

} // namespace gemina
