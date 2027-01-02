/**
 * @file dual.hpp
 * @brief DecLib++'s dual numbers for forward differentiation of per-entry kernels: Dual (one direction, first
 *        order) and HyperDual (two directions and their mixed second-order part).
 *
 * Kernels written as templates over the number type run in Real for values, in Dual for Jacobian
 * columns and in HyperDual for second derivatives (point_nodes()). Comparisons are left to the
 * caller: branch on value(x), so that every type takes the same branch.
 */
#pragma once

#include <declib/kernel/dual.hpp>

#include "gemina/core/types.hpp"

namespace gemina {

using declib::kernel::compose;
using declib::kernel::Dual;
using declib::kernel::HyperDual;
using declib::kernel::value;

} // namespace gemina
