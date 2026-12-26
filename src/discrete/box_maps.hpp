/**
 * @file box_maps.hpp
 * @brief The maps of a box behind `mesh.geometry`: `stretched`, `wavy`, `sheared` and `rough` (private header).
 */
#pragma once

#include <array>
#include <span>
#include <vector>

#include <declib/stag/axis_grid.hpp>

#include "gemina/discrete/dec_context.hpp"

namespace gemina::detail {

/// The reference box and its cells.
struct ReferenceBox {
    std::vector<PetscInt> cells;
    std::vector<Real> lengths, origin;
    std::vector<bool> periodic;
    std::vector<declib::stag::AxisLayout> layout;

    /// The vertices and cells along @p axis.
    [[nodiscard]] declib::stag::AxisGrid axis(int a) const
    {
        const auto i = static_cast<std::size_t>(a);
        return declib::stag::AxisGrid::make(static_cast<int>(cells[i]), periodic[i], layout[i], origin[i], lengths[i]);
    }
};

/// The image and the derivative of the coordinate @p x along @p axis of a `stretched` box.
Real stretched(const MeshGeometry& g, const ReferenceBox& box, int axis, Real x);
Real stretched_derivative(const MeshGeometry& g, const ReferenceBox& box, int axis, Real x);

/// The point of a `wavy` or `sheared` box at the reference point @p xi (one point), and the row-major Jacobian there.
void box_map(const MeshGeometry& g, const ReferenceBox& box, std::span<const Real> xi, std::span<Real> x);
void box_jacobian(const MeshGeometry& g, const ReferenceBox& box, std::span<const Real> xi, std::span<Real> J);

/**
 * The vertices of a `rough` box, x fastest, with the last plane of every axis. The shift of a vertex depends on
 * the seed, its global number and the coordinate only, so the grid is the same on any number of ranks.
 */
std::vector<Real> rough_vertices(const MeshGeometry& g, const ReferenceBox& box);

} // namespace gemina::detail
