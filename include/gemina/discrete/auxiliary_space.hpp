/**
 * @file auxiliary_space.hpp
 * @brief hypre's multigrid methods for D^T M D + M on the forms of any degree.
 */
#pragma once

#include <string>

#include <declib/forms/form_space.hpp>
#include <declib/operators/linear_operator.hpp>
#include <petscpc.h>

namespace gemina {

/// @brief True if PETSc was built with hypre.
[[nodiscard]] bool auxiliary_space_available() noexcept;

/**
 * @brief Make @p pc the hypre method for a sparse D^T M D + M on the forms of degree @p degree of @p space: BoomerAMG for
 *        0-forms, AMS for 1-forms, ADS for 2-forms in 3D (Hiptmair and Xu 2007; Kolev and Vassilevski 2009, 2012), and Jacobi
 *        for n-forms and for a PETSc without hypre.
 *
 * @param pc     The preconditioner.
 * @param space  The space; its dofs are the integrals over the cells of its complex.
 * @param degree The degree of its forms.
 * @param prefix The options prefix of @p pc, for defaults that the options database may override.
 */
void set_auxiliary_space_pc(PC pc, const declib::SpacePtr& space, int degree, const std::string& prefix);

/**
 * @brief One cycle of set_auxiliary_space_pc() as an operator: an approximate inverse of @p A, symmetric where @p A is.
 *
 * @param A      A sparse positive definite operator D^T M D + M from a space to itself; its matrix is assembled here.
 * @param prefix The options prefix of the preconditioner.
 * @param mass   M alone, or null. With it the method is Jacobi where the diagonal of @p A is nowhere more than 100 times that of
 *               M: conjugate gradients then take a few dozen cheap iterations.
 */
[[nodiscard]] declib::OpPtr auxiliary_space_inverse(const declib::OpPtr& A, const std::string& prefix, const declib::OpPtr& mass = nullptr);

} // namespace gemina
