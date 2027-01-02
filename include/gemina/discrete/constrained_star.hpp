/**
 * @file constrained_star.hpp
 * @brief The map from a dual-hosted D to a primal-hosted E for any Hodge star, with E = 0 on essential walls.
 */
#pragma once

#include <vector>

#include <declib/forms/form_space.hpp>
#include <declib/geometry/material.hpp>
#include <declib/operators/hodge_star.hpp>
#include <declib/operators/linear_operator.hpp>

namespace gemina {

/**
 * @brief The operator \f$S\f$ from a dual-hosted form \f$D\f$ to the primal-hosted form \f$E = SD\f$ with
 *        \f$D = w\star E\f$, whose dofs on the walls vanish as an essential condition.
 *
 * Let \f$M\f$ be the symmetric positive definite matrix of the star of @p options with the weight \f$w\f$, on the
 * primal complex, \f$P\f$ the projection that zeroes the dofs of \f$E\f$ on the walls and \f$s\f$ the signs of the
 * duality pairing. Then
 *
 * \f[ (P M P)\,E = P s D, \qquad E = P E . \f]
 *
 * This is what a finite element method does. It differs from \f$E = P M^{-1} s D\f$ where \f$M\f$ couples dofs on
 * the walls to interior ones; that formula conserves energy too, but not to the order of
 * the star (on a non-orthogonal grid its order falls to one or less). Which side of the pair is a sparse matrix
 * (declib::HodgeOptions::sparse_from) decides how \f$S\f$ is applied:
 *
 * - Complex::Primal: \f$M\f$ is sparse, and each application is a solve with \f$PMP\f$ (conjugate gradients with
 *   Jacobi, or DecLib++'s exact tensor-product solve without walls where it has one);
 * - Complex::Dual: \f$\tilde M = M^{-1}\f$ is sparse and \f$E = P s\tilde M (D + r)\f$, where \f$r\f$ lives on the
 *   walls and makes \f$E\f$ vanish there: a solve on the wall dofs only, and none where \f$\tilde M\f$ does not couple
 *   them to the others.
 *
 * \f$S\f$ is symmetric in the pairing, so \f$\tfrac12\langle D, SD\rangle\f$ is an energy with the gradient
 * \f$SD\f$. Value and gradient of the energy ask for the same solve: the last one is kept and
 * reused for any multiple of its right-hand side.
 *
 * @param from     The space of D, hosted on the dual complex.
 * @param to       The space of E, its dual space.
 * @param options  The star; for the collocation star its mass matrix is used (CollocationVariant::Mass).
 * @param material The weight w (null: 1).
 * @param walls    The boundary regions where E vanishes (none: no condition).
 * @param extra    A symmetric positive semidefinite operator from @p to to its own coefficients that is added to M, or null.
 *                 Needs Complex::Primal.
 * @throws declib::TypeError where the star does not exist, and Error when a solve fails.
 */
[[nodiscard]] declib::OpPtr constrained_star(const declib::SpacePtr& from, const declib::SpacePtr& to,
                                             const declib::HodgeOptions& options, declib::MaterialPtr material,
                                             const std::vector<declib::BoundaryRegion>& walls, declib::OpPtr extra = nullptr);

} // namespace gemina
