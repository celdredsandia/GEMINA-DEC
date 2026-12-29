/**
 * @file layered_spectrum.hpp
 * @brief Exact eigenvalues of the weighted Hodge Laplacian on a box whose coefficients form layers, or are constant.
 *
 * The nonzero eigenvalues of
 * \f$L_w u = w_k^{-1}\delta(w_{k+1} du) + d(w_{k-1}^{-1}\delta(w_k u))\f$ are those of the coexact family
 * \f$C_k\f$ of \f$w_k^{-1}\delta w_{k+1} d\f$ and of \f$C_{k-1}\f$, whose derivatives are the exact eigenforms. In a
 * box with coefficients that depend on one axis only, each family separates into scalar problems
 * \f$-(p u')' + q u = \lambda r u\f$ along that axis, one per transverse wave vector. See
 * docs/theory/hodge-laplacian.md.
 */
#pragma once

#include <functional>
#include <vector>

#include "gemina/ic/manufactured_form.hpp"

namespace gemina {

/// @brief One layer of a 1D problem \f$-(p u')' + q u = \lambda r u\f$ with constant coefficients.
struct Layer1D {
    Real height = 0; ///< Thickness.
    Real p = 1;      ///< Positive.
    Real q = 0;      ///< Nonnegative.
    Real r = 1;      ///< Positive.
};

/**
 * @brief The eigenvalues \f$\le\f$ @p cutoff of \f$-(p u')' + q u = \lambda r u\f$ over @p layers, ascending, with
 *        \f$u\f$ and \f$p u'\f$ continuous.
 *
 * Between walls the function vanishes (essential) or \f$p u'\f$ does (natural). The angle \f$\theta\f$ of
 * \f$(u, p u')\f$ at the far wall increases with \f$\lambda\f$ and passes one multiple of \f$\pi\f$ per zero of
 * \f$u\f$, so the \f$j\f$-th eigenvalue is found by bisection and none is missed. On a periodic axis the matrix
 * \f$T\f$ of one period turns every start vector by an angle in \f$[\psi - \alpha, \psi + \alpha]\f$, and
 * eigenvalues \f$2m - 1\f$ and \f$2m\f$ are where its largest and its smallest value reach \f$2\pi m\f$. Both are
 * simple roots, also for double eigenvalues, where the trace of \f$T\f$ has a double one.
 */
[[nodiscard]] std::vector<Real> layered_eigenvalues(const std::vector<Layer1D>& layers, const AxisBoundary& boundary,
                                                    Real cutoff);

/// @brief Weights of a layered medium: the factor of \f$w_j\f$ on the basis component @p mask in @p layer.
using LayerWeight = std::function<Real(int j, unsigned mask, std::size_t layer)>;

/**
 * @brief The @p count lowest eigenvalues of \f$L_w\f$ on \f$k\f$-forms of @p box, with multiplicity.
 *
 * @param box The box with the conditions of the solved form.
 * @param degree The degree \f$k\f$.
 * @param count Number of eigenvalues.
 * @param axis The axis across the layers.
 * @param heights Thickness of each layer from the low end; they add up to the side of the box.
 * @param weight Diagonal weights. @p weight is called for \f$j = k-1, k, k+1\f$ within \f$[0, n]\f$.
 * @return The eigenvalues; empty if the problem does not separate, which happens in 3D for 1- and 2-forms with
 *         tensors that differ between the two axes along the layers.
 */
[[nodiscard]] std::vector<Real> layered_spectrum(const BoxDomain& box, int degree, int count, int axis,
                                                 const std::vector<Real>& heights, const LayerWeight& weight);

/**
 * @brief The @p count lowest eigenvalues of \f$L_w\f$ on \f$k\f$-forms of a periodic @p box with constant weights,
 *        with multiplicity.
 *
 * Every wave vector \f$q\f$ of the box gives the eigenvalues of the symbol of \f$L_w\f$, a symmetric pencil of the
 * size of the number of components. Takes full tensors.
 * @param box A periodic box.
 * @param degree The degree \f$k\f$.
 * @param count Number of eigenvalues.
 * @param weight The symmetric positive definite matrix of \f$w_j\f$ on the basis components (row-major), for
 *        \f$j = k-1, k, k+1\f$ within \f$[0, n]\f$.
 */
[[nodiscard]] std::vector<Real> plane_wave_spectrum(const BoxDomain& box, int degree, int count,
                                                    const std::function<std::vector<Real>(int j)>& weight);

} // namespace gemina
