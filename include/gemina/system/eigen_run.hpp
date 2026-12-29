/**
 * @file eigen_run.hpp
 * @brief An eigen run: the eigenpairs of the model's linearization, with DecLib++'s EigenSolver.
 */
#pragma once

#include <string>
#include <vector>

#include "gemina/system/run.hpp"

namespace gemina {

/**
 * @brief The eigenpairs of \f$-f_x v = \lambda v\f$ at the initial state
 *        nearest a target (by default the lowest ones).
 *
 * The configuration has an `eigen` block (and no `timestepping` or `steady`
 * block; see ModelRun for the shared sections). Keys: `count` (wanted
 * pairs, default 6; `all` for the whole spectrum of a SymmetricSystem of at most 5,000 unknowns),
 * `which` (default `nearest`; `fastest-growing` for the modes of a model without a symmetric form that grow
 * fastest, by the largest real part of \f$f_x\f$, from an exact or piecewise linearization), `dense_size`
 * (`fastest-growing`: the largest problem solved with LAPACK, default 1500),
 * `target` (the shift, default -1: below the spectrum of
 * a positive operator, so the lowest eigenvalues), `time` (default 0),
 * `tol` (default 1e-11), `max_iterations` (eigensolver restarts, default
 * 1000), `complete_eigenspaces` (default true: every copy of the last
 * wanted eigenvalue), `check_multiplicity` (default true), `write_modes`
 * (default true, but false with `count: all`), `write_matrix` (default false: also write the assembled \f$f_x\f$ to
 * `matrix.petsc`, in PETSc's binary format; `count: 0` then writes it and solves nothing) and `cost` (default false). The PETSc
 * options prefix is `eigen_` (the shift-and-invert solve: `eigen_st_`).
 *
 * A model that is a SymmetricSystem gives \f$K\f$ and \f$W\f$ with
 * \f$-f_x = W^{-1} K\f$, and the run solves the generalized Hermitian
 * problem \f$K v = \lambda W v\f$; any other model needs a linearization
 * (LinearizableSystem), and the run solves the non-Hermitian problem
 * \f$-f_x v = \lambda v\f$. DecLib++ must be built with SLEPc
 * (declib::EigenSolver::available()); otherwise an `eigen` block is a
 * ConfigError.
 *
 * Output: one statistics row (`time`, the model's statistics,
 * `eigenpairs` found, `converged`, `iterations`, `size`,
 * `max_eigenvalue_error` when the model knows its exact eigenvalues, `growth_rate` with `fastest-growing` and
 * `max_residual`; with `cost` also `setup_seconds` (assembly), `solve_seconds` and `nonzeros`, those of the
 * assembled \f$K\f$ and \f$W\f$), the group `/spectrum` in `statistics.h5` with the
 * datasets `index`, `eigenvalue`, `imaginary`, `residual`
 * (\f$\|K v - \lambda W v\| / (\max_j |\lambda_j|\, \|W v\|)\f$ on the
 * free values, relative to the spectrum's scale so that a zero eigenvalue
 * has one too; with \f$A = -f_x\f$ and \f$W = I\f$ for a non-symmetric
 * model) and, when the model knows them, `exact` and `error`
 * (\f$|\lambda - \lambda_{exact}| / \max(1, |\lambda_{exact}|)\f$), and the
 * columns of SymmetricSystem::describe_modes(); the modes as
 * forms `mode_<i>` (and `mode_<i>_imaginary` for complex pairs) of every
 * variable, named `<var>_mode_<i>`, in `fields.h5`.
 */
class EigenRun final : public ModelRun {
public:
    /// @brief Assemble the run. @throws ConfigError for any problem in @p config.
    EigenRun(MPI_Comm comm, const Config& config, std::string config_path = "");
    ~EigenRun() override;

    /// @brief Solve and write all output. @throws Error if fewer than `count` pairs converge.
    void run() override;

    /// @brief Real parts of the eigenvalues of the last run(), nearest the target first (`fastest-growing`: fastest first, so increasing).
    [[nodiscard]] const std::vector<Real>& eigenvalues() const noexcept { return values_; }
    /// @brief Imaginary parts.
    [[nodiscard]] const std::vector<Real>& imaginary() const noexcept { return imaginary_; }
    /// @brief Relative residuals of the pairs.
    [[nodiscard]] const std::vector<Real>& residuals() const noexcept { return residuals_; }
    /// @brief The exact eigenvalue of each computed one (NaN without one; empty when the model knows none).
    [[nodiscard]] const std::vector<Real>& exact_eigenvalues() const noexcept { return exact_values_; }
    /// @brief What the model says of its modes: the columns of SymmetricSystem::describe_modes() in `/spectrum`.
    [[nodiscard]] const std::vector<std::pair<std::string, std::vector<double>>>& description() const noexcept
    {
        return description_;
    }
    /// @brief Mode @p i of the last run() (real part), as a state.
    [[nodiscard]] const State& mode(std::size_t i) const { return modes_.at(i); }

private:
    int count_ = 6;
    Real target_ = -1, tol_ = 1e-11;
    int max_iterations_ = 1000;
    bool complete_ = true, check_multiplicity_ = true, all_ = false, write_modes_ = true, cost_ = false, growing_ = false, write_matrix_ = false;
    int dense_size_ = 1500;
    std::vector<Real> values_, imaginary_, residuals_, exact_values_;
    std::vector<State> modes_;
    std::vector<std::pair<std::string, std::vector<double>>> description_;
};

} // namespace gemina
