#pragma once

#include "declib/declib.hpp"

#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/**
 * @brief Change the exterior values of the velocity @p X so that nothing crosses the slip walls.
 *
 * The extrusion needs the normal velocity at every face it sweeps. Where @p X has no value on a wall (a flux or a
 * vector on the dual complex, whose points lie half a cell off), DecLib++ interpolates between the values on both
 * sides, and the result is only as small as the error of the interpolation: forms leak through the wall. Here the
 * outermost value each such stencil reads beyond a slip wall is replaced by the one with which the interpolated
 * normal velocity is zero. For a velocity whose normal component vanishes at the wall the change is of the order of
 * the interpolation, and only the stencil at the wall itself reads that value, so the order stays. (At velocity
 * order 6 the product terms are interpolated with order 4: the second value beyond the wall changes too, by
 * \f$O(h^4)\f$, and the first face inside reads it with a small weight.)
 *
 * Does nothing on periodic axes, at faces of other segments, and when @p X has its normal values on the walls.
 *
 * @param X              The velocity: a twisted \f$(n-1)\f$-form or a tangent-valued straight 0-form, with its
 *                       exterior values set.
 * @param velocity_order The order of the scheme's interpolation (2, 4 or 6).
 * @param carrier        On mapped meshes: the scheme moves scalar densities with ExtrusionOptions::geometric_carrier,
 *                       which interpolates physical fluxes instead of reference velocities.
 * @param read           What the scheme reads in place of @p X, LieDerivative::averaged_velocity(); null for @p X itself.
 */
void close_slip_walls(declib::Form& X, const DecContext& ctx, int velocity_order, bool carrier = false,
                      const declib::LinearOperator* read = nullptr);

} // namespace gemina
