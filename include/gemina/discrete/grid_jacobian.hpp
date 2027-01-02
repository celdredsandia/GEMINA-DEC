/**
 * @file grid_jacobian.hpp
 * @brief The Jacobian of the map of a grid at a point.
 */
#pragma once

#include <array>
#include <span>

#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief A 3x3 matrix, by rows.
using Matrix3 = std::array<std::array<Real, 3>, 3>;

/// @brief The Jacobian of the map of @p ctx, in 3D, at the point @p x of the grid, by central differences of DecContext::image(). The identity on
///        the grids whose map is known at the vertices only (`rough` and `perturbed-line`).
[[nodiscard]] Matrix3 grid_jacobian(const DecContext& ctx, std::span<const Real> x);

/// @brief The outward unit normal of the face @p side of @p axis at its point @p x, in 3D, also where the face is curved.
[[nodiscard]] std::array<Real, 3> face_normal(const DecContext& ctx, int axis, int side, std::span<const Real> x);

} // namespace gemina
