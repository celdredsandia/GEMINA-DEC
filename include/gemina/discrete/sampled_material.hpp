/**
 * @file sampled_material.hpp
 * @brief Coefficients of a medium as weights of the Hodge stars that sample them at points.
 */
#pragma once

#include <functional>
#include <span>

#include <declib/geometry/material.hpp>
#include <declib/operators/hodge_star.hpp>

#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief How a coefficient is averaged where it jumps: the arithmetic mean on edges in the interface, whose tangential
///        E is continuous, and the harmonic one on faces in it, whose normal B is.
enum class InterfaceMean { Arithmetic, Harmonic };

/// @brief A coefficient as a function of position.
using PointFunction = std::function<Real(std::span<const Real>)>;

/**
 * @brief The function @p f of position with its jumps averaged.
 *
 * On grids that keep the box (DecContext::keeps_box()) it reads the mean of @p f over the eight points a hair away: the
 * value itself where @p f is smooth, and the mean of the two sides on an interface, where the edges and faces of a grid
 * plane have their midpoints. On the others it reads @p f itself. The arithmetic mean is linear in @p f.
 */
[[nodiscard]] PointFunction sampled_function(const DecContext& ctx, PointFunction f, InterfaceMean mean);

/// @brief sampled_function() as a material. What @p f refers to must live as long as the material.
[[nodiscard]] declib::MaterialPtr sampled_material(const DecContext& ctx, PointFunction f, InterfaceMean mean);

/**
 * @brief Averages of discontinuous coefficients over the cells of a grid, wherever the jumps are.
 *
 * An edge and its dual face span a box: one cell width along every axis, with the midpoint of the edge in its centre
 * (cut off at the walls). Where a coefficient jumps inside that box, the average along axis i is that of a layered medium,
 * the harmonic mean along i of the arithmetic means across: the flux through the dual face is continuous along the edge,
 * and the field along the edge is continuous across the face. The same holds for a face and its dual edge. So the star has
 * the fraction of the cell on each side of the interface in it, and an interface normal to an axis keeps second order
 * anywhere. An interface at an angle to the axes does not (the average of a tilted interface has entries off the diagonal).
 *
 * Where nothing jumps the coefficient is read at the point, so the order of a star in smooth media does not suffer.
 * A jump is found by halving the distance between two points that differ.
 *
 * The boxes are those of the reference grid, whose axes the map takes to orthogonal directions (orthogonal()); elsewhere
 * and for cells that are not `uniform-primal` applies() is false.
 */
class CellAverage {
public:
    /// @brief The averages on the grid of @p ctx, which must live as long as these and their materials.
    explicit CellAverage(const DecContext& ctx) : ctx_(&ctx) {}

    /// @brief Whether the grid has such boxes and the star @p star reads a coefficient at the midpoints of edges and faces
    ///        (`diagonal`, `averaged` and `collocation`). The others integrate it over cells with the shape of the fields.
    [[nodiscard]] static bool applies(const DecContext& ctx, const declib::HodgeOptions& star);

    /// @brief The averages of @p f along the three axes for the box around @p x.
    void layered(const PointFunction& f, std::span<const Real> x, std::span<Real> average) const;

    /**
     * @brief Averages of a conductivity @p sigma in a medium of permittivity @p eps, linear in @p sigma.
     *
     * The current through the dual face is sigma E at the face: the arithmetic mean of sigma over the face, times the field
     * there for a given integral of E along the edge (the layered average of eps over its mean on the face).
     */
    void conduction(const PointFunction& sigma, const PointFunction& eps, std::span<const Real> x, std::span<Real> average) const;

    /// @brief A tensor with the averages that @p averages writes at a point, diagonal along the axes of the grid. @p reading:
    ///        FieldKind::OneForm for a coefficient between E and D, FieldKind::NMinusOneForm between H and B.
    [[nodiscard]] declib::MaterialPtr material(std::function<void(std::span<const Real>, std::span<Real>)> averages,
                                               declib::FieldKind reading) const;

private:
    struct Box;
    [[nodiscard]] bool box(std::span<const Real> x, const PointFunction& f, Box& b) const;
    const DecContext* ctx_;
};

} // namespace gemina
