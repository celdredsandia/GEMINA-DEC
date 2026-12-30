/**
 * @file conduction_factors.hpp
 * @brief The coefficients of a step of D' = a - r D with a constant source a.
 */
#pragma once

#include <declib/forms/form.hpp>

#include "gemina/core/types.hpp"

namespace gemina {

/// @brief How a step solves D' = a - r D.
enum class Conduction {
    Exact,   ///< exactly, for a constant a
    Midpoint ///< with D at the mean of its two ends (the semi-implicit Yee step)
};

/**
 * @brief The coefficients of a step of length h of D' = a - r D, dof by dof, as functions of z = r h.
 *
 * D(h) = decay D(0) + gain h a. The heat int_0^h r D . E dt, with E linear in D, is
 * dd D(0) . E(0) + 2 da D(0) . h E(a) + aa h^2 a . E(a). With Conduction::Exact
 *
 *     decay = e^-z,             gain = (1 - e^-z) / z,
 *     dd = (1 - e^-2z) / 2,     da = (1 - e^-z)^2 / (2 z),     aa = (z - 2 (1 - e^-z) + (1 - e^-2z) / 2) / z^2,
 *
 * and with Conduction::Midpoint, where the heat is z D . E at the mean of the ends,
 *
 *     decay = (1 - z/2) / (1 + z/2),     gain = 1 / (1 + z/2),
 *     dd = z g^2,     da = z g^2 / 2,     aa = z g^2 / 4,     g = gain.
 *
 * Both are free of cancellation for small z, where decay and gain tend to 1 and the heat to zero.
 */
struct ConductionFactors {
    declib::Form decay, gain, dd, da, aa;
};

/// @brief The factors for the rates @p rate >= 0 and the step @p h.
[[nodiscard]] ConductionFactors conduction_factors(const declib::Form& rate, Real h, Conduction how);

} // namespace gemina
