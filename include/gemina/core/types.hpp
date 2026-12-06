/**
 * @file types.hpp
 * @brief Basic types shared across GEMINA-DEC.
 */
#pragma once

#include <declib/declib.hpp>

namespace gemina {

using Real = declib::Real;
using Scalar = declib::Scalar;

/// @brief The prognostic state: one form per variable, in one monolithic PETSc vector.
using State = declib::MultiForm;
/// @brief Functional derivatives: one form per variable, in the dual spaces of the state.
using Gradient = declib::MultiForm;

} // namespace gemina
