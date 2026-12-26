/**
 * @file solver_cost.hpp
 * @brief What a solver's matrices and inner solvers cost, for the `cost` output of steady and eigen runs.
 */
#pragma once

#include <vector>

#include <declib/operators/linear_operator.hpp>
#include <petscksp.h>

namespace gemina {

/// @brief The stored nonzeros of @p A over all ranks, blocks of a nested matrix included (0 without a stored matrix).
[[nodiscard]] double stored_nonzeros(Mat A);

/// @brief The nonzeros of the assembled matrix of @p A.
[[nodiscard]] double assembled_nonzeros(const declib::OpPtr& A);

/// @brief The total Krylov iterations so far of the solvers of the blocks of @p ksp's field split (empty without one).
[[nodiscard]] std::vector<double> block_iterations(KSP ksp);

} // namespace gemina
