/**
 * @file steady.hpp
 * @brief Optional interfaces of a System for steady and eigen runs: its own steady problem, its symmetric form.
 */
#pragma once

#include <memory>
#include <vector>

#include <declib/operators/multi_operator.hpp>
#include <declib/solvers/linear_solver.hpp>

#include "gemina/system/system.hpp"

namespace gemina {

/**
 * @brief A model whose steady equation has a better form than rhs = 0.
 *
 * SteadyRun solves steady_problem() instead of the generic nonlinear
 * problem built from rhs() and the linearization (the Hodge Laplacian's
 * symmetric system `K u = W f`, with its boundary data as the constant part
 * of an affine operator). The problem's unknowns have the layout of the
 * state: SteadyRun copies the solution into the state as it is.
 */
class SteadySystem {
public:
    virtual ~SteadySystem() = default;
    /// @brief The steady problem at time @p t, on spaces with the state's layout.
    [[nodiscard]] virtual std::shared_ptr<declib::LinearProblem> steady_problem(Real t) const = 0;

    /**
     * @brief Adjust the solver's options before the solve: the defaults of
     *        its `KSP` and preconditioner (`options.ksp_type`,
     *        `options.pc_type`, or `-<options.prefix>...` entries that the
     *        options database does not set yet) and the matrix type. Does
     *        nothing by default.
     */
    virtual void steady_solver_options(declib::LinearSolverOptions& options) const { (void)options; }

    /**
     * @brief Finish the solution @p x (already in the state's layout) before
     *        it is constrained and reported: pick the part in the null space,
     *        for instance. Does nothing by default.
     */
    virtual void steady_solution(Real t, State& x) const { (void)t, (void)x; }
};

/**
 * @brief A model whose linearization is a symmetric form: \f$-f_x = W^{-1} K\f$
 *        with \f$K\f$ symmetric and \f$W\f$ symmetric positive definite.
 *
 * EigenRun then solves the generalized Hermitian problem
 * \f$K v = \lambda W v\f$ (real eigenvalues, \f$W\f$-orthonormal modes)
 * instead of the non-Hermitian standard problem \f$-f_x v = \lambda v\f$.
 * Essential conditions of the operators' domain spaces are homogeneous: the
 * eigensolver works on the values they leave free.
 */
class SymmetricSystem {
public:
    virtual ~SymmetricSystem() = default;
    /// @brief \f$K\f$, on spaces with the state's layout.
    [[nodiscard]] virtual declib::MultiOpPtr stiffness(Real t) const = 0;
    /// @brief \f$W\f$, on the same spaces.
    [[nodiscard]] virtual declib::MultiOpPtr mass(Real t) const = 0;
    /**
     * @brief The eigenvalues of the continuous problem that the lowest @p count
     *        discrete ones approximate, in increasing order with their
     *        multiplicities; empty when the model does not know them.
     */
    [[nodiscard]] virtual std::vector<Real> exact_eigenvalues(std::size_t count) const
    {
        (void)count;
        return {};
    }
};

} // namespace gemina
