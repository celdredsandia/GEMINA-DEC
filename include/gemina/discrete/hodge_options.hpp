/**
 * @file hodge_options.hpp
 * @brief The choice of a Hodge star from a configuration block, and the mass matrix of any star.
 */
#pragma once

#include <string>
#include <vector>

#include <declib/operators/hodge_star.hpp>
#include <declib/operators/linear_operator.hpp>

#include "gemina/core/config.hpp"

namespace gemina {

/**
 * @brief Read a `hodge_star` block (a null block: the diagonal star).
 *
 * Keys:
 *
 * - `scheme`: `diagonal`, `metric-averaged`, `discrete-geometric`, `galerkin`, `high-order` or `collocation`
 *   (declib::HodgeScheme);
 * - `order`: 2 (the default: Whitney forms), 4 or 6 for `galerkin`; 4 (the default) or 6 for `high-order` and
 *   `collocation`;
 * - `variant`: `pam` (the default), `full` or `sbp`, for `high-order`;
 * - `metric_stencil`: `averaged` (the default), `collocated` or `split`, for `collocation`.
 *
 * Every pair's sparse star is the one from primal forms, so that mass_matrix() is sparse on the primal complex.
 * @param more Further keys of the block, which the caller reads itself.
 * @throws ConfigError for unknown keys and values, and for keys that the scheme does not take.
 */
[[nodiscard]] declib::HodgeOptions read_hodge_options(const Config& block, const std::vector<std::string>& more = {});

/**
 * @brief The symmetric positive definite matrix \f$M\f$ of the inner product \f$\int \alpha\wedge\star\beta\f$ on
 *        @p space with the star @p options (of @p material, when given), as an operator from @p space to its own
 *        coefficients: the star's mass matrix without the pairing signs.
 * @throws declib::TypeError where the star does not exist (few cells, a narrow stencil, the wrong geometry).
 */
[[nodiscard]] declib::OpPtr mass_matrix(const declib::SpacePtr& space, const declib::HodgeOptions& options,
                                        declib::MaterialPtr material = nullptr);

/**
 * @brief The diagonal star of the @f$n@f$-forms of @p space, the cell integrals over the measures of the cells, on every grid
 *        (the diagonal scheme of DecLib++ refuses those that are not orthogonal, where the discrete geometric one is the same).
 */
[[nodiscard]] declib::OpPtr point_value_star(const declib::SpacePtr& space, bool orthogonal);

/// @brief mass_matrix() of the star @p star, from the space of its forms.
[[nodiscard]] declib::OpPtr mass_matrix_of(const declib::HodgeStar& star);

/// @brief The diagonal of the matrix of @p A, which maps a space to itself.
[[nodiscard]] declib::Form diagonal_of(const declib::OpPtr& A);

} // namespace gemina
