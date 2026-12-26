/**
 * @file hodge_measures.hpp
 * @brief A norm that does not depend on the scheme's Hodge star, angles between subspaces of forms, and a small dense
 *        eigensolver.
 */
#pragma once

#include <utility>
#include <vector>

#include <declib/operators/linear_operator.hpp>

#include "gemina/core/types.hpp"
#include "gemina/discrete/hodge_options.hpp"

namespace gemina {

/**
 * @brief The \f$L^2\f$ norm \f$\sqrt{e^T M e}\f$ of forms with the mass matrix \f$M\f$ of one chosen star without a
 *        material, so that the errors of two schemes are measured alike.
 *
 * With `galerkin` of order 6 the forms are integrated exactly after an interpolation by splines of degree 5, so the
 * norm is that of the continuous form up to an error far below the errors it measures.
 */
class CommonNorm {
public:
    /// @throws declib::TypeError where the star does not exist on the grid.
    CommonNorm(const declib::SpacePtr& space, const declib::HodgeOptions& star) : mass_(mass_matrix(space, star)) {}

    /// @brief \f$\sqrt{e^T M e}\f$.
    [[nodiscard]] Real operator()(const declib::Form& e) const;
    /// @brief The matrix \f$M\f$.
    [[nodiscard]] const declib::OpPtr& mass() const noexcept { return mass_; }

private:
    declib::OpPtr mass_;
};

/// @brief The eigenvalues of the symmetric matrix @p a (n x n), ascending, and its orthonormal eigenvectors: that of
///        eigenvalue j is `second[j]`. Jacobi's method, for small matrices.
[[nodiscard]] std::pair<std::vector<Real>, std::vector<std::vector<Real>>> symmetric_eigen(int n, std::vector<Real> a);

/**
 * @brief The largest principal angle, in radians, between the span of @p e and that of @p u in the inner product of
 *        @p M: \f$\sin\theta = \max_{x \in \mathrm{span}\,e} \|x - Px\| / \|x\|\f$ with the projection \f$P\f$ on the
 *        span of @p u.
 *
 * It comes from the part of @p e outside the span of @p u, so that small angles are not lost to round-off.
 * @param e Linearly independent forms.
 * @param u \f$M\f$-orthonormal forms, at least as many.
 * @return NaN if @p e is linearly dependent (a mode the grid does not resolve).
 */
[[nodiscard]] Real largest_angle(const std::vector<declib::Form>& e, const std::vector<declib::Form>& u,
                                 const declib::OpPtr& M);

} // namespace gemina
