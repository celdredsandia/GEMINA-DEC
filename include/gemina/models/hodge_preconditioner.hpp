/**
 * @file hodge_preconditioner.hpp
 * @brief Auxiliary-space preconditioner of the mixed Hodge Laplacian, for large contrasts and anisotropy in 3D.
 */
#pragma once

#include <string>

#include <declib/operators/hodge_star.hpp>
#include <petscksp.h>

#include "gemina/models/hodge_problem.hpp"

namespace gemina {

/**
 * @brief Precondition HodgeProblem::mixed_positive_operator() by the inner products of the spaces of its unknowns.
 *
 * The preconditioner is block diagonal, with the blocks
 * \f[ H_\sigma = M_{k-1} + \alpha^{-1} D^T M_k D, \qquad H_u = \alpha M_k + D^T M_{k+1} D \f]
 * (Arnold, Falk and Winther 2006; Mardal and Winther 2011), where \f$\alpha\f$ is about the lowest eigenvalue. The
 * iterations then depend neither on the grid nor on the coefficients. Each block is solved roughly by CG. Its
 * preconditioner is the same block of the star @p low, a sparse matrix. The two are equivalent with the constants of their
 * mass matrices, cell by cell, whatever the contrast: both have the kernel of \f$D\f$, and both grow with the masses. (A lumped
 * Schur complement does not have this property: the codifferential of one star does not vanish where that of the other
 * does.) The sparse block is inverted roughly by hypre: BoomerAMG for 0-forms, AMS for 1-forms and ADS for 2-forms in 3D
 * (Hiptmair and Xu 2007; Kolev and Vassilevski 2009, 2012). For n-forms it is a mass matrix, where Jacobi is enough.
 *
 * The options of the blocks have the prefixes `<prefix>space_sigma_` and `<prefix>space_<u>_`.
 *
 * @param ksp The solver, with its operators set: a `MATNEST` of the blocks of mixed_positive_operator(), essential
 *        conditions eliminated. Its preconditioner becomes a `PCSHELL`.
 * @param problem The problem, with a star that is not diagonal.
 * @param low The star of the sparse blocks.
 * @param uname The name of the second component.
 * @throws Error without hypre (auxiliary_space_available()).
 */
void set_auxiliary_space_preconditioner(KSP ksp, const HodgeProblem& problem, const declib::HodgeOptions& low, const std::string& uname);

/// @brief True if PETSc was built with hypre.
[[nodiscard]] bool auxiliary_space_available() noexcept;

} // namespace gemina
