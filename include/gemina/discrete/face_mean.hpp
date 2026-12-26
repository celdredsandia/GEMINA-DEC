/**
 * @file face_mean.hpp
 * @brief Arithmetic face means of cell values.
 */
#pragma once

#include "gemina/core/types.hpp"

namespace gemina {

/**
 * @brief The face mean (phi_A + phi_B) / 2 of cell point values phi on the
 *        faces between two cells, as a linear operator; on boundary faces
 *        the value of the cell inside.
 *
 * It reads values, not geometry: the same on rectilinear and mapped grids.
 * The operator is a declib::StencilOperator, so that graphs fuse it and its
 * transpose with the operators around them.
 *
 * @param C The density space (twisted scalar n-forms on primal cells).
 * @param F The face space (twisted (n-1)-forms on primal faces, the range of
 *          the interior product on @p C).
 * @throws declib::Error for spaces without one value per cell and face.
 */
[[nodiscard]] declib::OpPtr face_mean_operator(declib::SpacePtr C, declib::SpacePtr F);

} // namespace gemina
