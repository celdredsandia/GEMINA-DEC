/**
 * @file steady_run.hpp
 * @brief A steady run: the state with rhs(t, x) = 0.
 */
#pragma once

#include <string>

#include "gemina/system/run.hpp"

namespace gemina {

/**
 * @brief Finds the steady state of the model, \f$f(t_0, x) = 0\f$, from the
 *        initial state as the first guess.
 *
 * The configuration has a `steady` block (and no `timestepping` or `eigen`
 * block; see ModelRun for the shared sections). Keys: `time` (\f$t_0\f$,
 * default 0), `rtol` (default 1e-10), `atol` (default 1e-12) and
 * `max_iterations` (default 50) and `cost` (default false). The PETSc options prefix is `steady_`.
 *
 * A model that is a SteadySystem gives its own linear problem, solved by a
 * DecLib++ LinearSolver; any other model needs a linearization
 * (LinearizableSystem), and the generic problem is the NonlinearProblem of
 * its tendency with that linearization as Jacobian, solved by Newton's
 * method in a DecLib++ NonlinearSolver with the model's null space.
 *
 * Output: one statistics row (`time`, the model's statistics, the errors
 * against the exact solution as in a time run, `nonlinear_iterations`,
 * `linear_iterations`, `residual` = \f$\|f(t_0, x)\|_2\f$ and `converged`),
 * with `cost` also `setup_seconds` (assembly and factorizations), `solve_seconds`, `nonzeros` (of the solver's matrix)
 * and `block_<i>_iterations` (the inner solver's total for each block of a field split; for a SteadySystem only),
 * the solution in `fields.h5` (and the exact solution in `exact.h5` with
 * `output.exact_fields`).
 */
class SteadyRun final : public ModelRun {
public:
    /// @brief Assemble the run. @throws ConfigError for any problem in @p config.
    SteadyRun(MPI_Comm comm, const Config& config, std::string config_path = "");
    ~SteadyRun() override;

    /// @brief Solve and write all output. @throws Error if the solve does not converge.
    void run() override;

    /// @brief Newton iterations of the last run() (1 for a linear problem).
    [[nodiscard]] long nonlinear_iterations() const noexcept { return nonlinear_iterations_; }
    /// @brief Krylov iterations of the last run().
    [[nodiscard]] long linear_iterations() const noexcept { return linear_iterations_; }

private:
    void solve();

    Real rtol_ = 1e-10, atol_ = 1e-12;
    int max_iterations_ = 50;
    long nonlinear_iterations_ = 0, linear_iterations_ = 0;
    bool converged_ = false, cost_ = false;
    std::vector<std::pair<std::string, double>> cost_row_;
};

} // namespace gemina
