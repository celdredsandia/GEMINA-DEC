/**
 * @file dirk.hpp
 * @brief Diagonally implicit Runge-Kutta methods for LinearizableSystem.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <declib/solvers/linear_solver.hpp>
#include <declib/solvers/nonlinear_solver.hpp>

#include "gemina/system/linearizable.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/maxwell_stage.hpp"

namespace gemina {

/// @brief A diagonally implicit Runge-Kutta method (A lower triangular, diagonal included).
struct ImplicitTableau {
    std::string name;                 ///< YAML name.
    int stages = 0;                   ///< Number of stages s.
    int order = 0;                    ///< Classical order.
    std::vector<std::vector<Real>> A; ///< Butcher matrix (s x s, lower triangular).
    std::vector<Real> b;              ///< Weights.
    std::vector<Real> c;              ///< Nodes (row sums of A).
    std::string description;          ///< One line for --list-components.
};

/**
 * @brief Look up a diagonally implicit method by YAML name: `implicit-midpoint`,
 *        `crank-nicolson`, `sdirk2`, `sdirk3`.
 * @throws ConfigError if @p name is unknown.
 */
[[nodiscard]] ImplicitTableau implicit_tableau(const std::string& name);

/// @brief Names of all diagonally implicit methods.
[[nodiscard]] std::vector<std::string> implicit_tableau_names();

/**
 * @brief A diagonally implicit Runge-Kutta method.
 *
 * Stage i solves Y_i - h F(t_i, Y_i) = R_i with h = dt a_ii and
 * R_i = x + dt sum_{j<i} a_ij K_j (after System::constrain() at t_i), then
 * K_i = (Y_i - R_i) / h; a stage with a_ii = 0 evaluates K_i = F(t_i, R_i).
 * The new state is x + dt sum_i b_i K_i, constrained at t + dt.
 *
 * The stage equations go through DecLib++'s problem interfaces, with the
 * tendency as a declib::NonlinearOperator on the state (options prefix `time_`):
 * - a linear system solves (I - h J) Y_i = R_i as a declib::LinearProblem
 *   (one Krylov solve per stage); an autonomous one keeps the problem, so
 *   the matrix and preconditioner, while h is unchanged;
 * - Maxwell's equations alone are a solve for E, for any Hodge star (MaxwellStage);
 * - otherwise a declib::NonlinearProblem with coefficients sigma = 1,
 *   tau = -h solves Y_i - h F(t_i, Y_i) = R_i by Newton's method: an `Exact`
 *   or `Piecewise` linearization is its Jacobian, an `Approximate` one
 *   preconditions Jacobian-free Newton-Krylov, or with `jacobian: picard`
 *   is the Jacobian itself (a Picard iteration on the frozen linearization).
 * Matrices are monolithic AIJ unless `-time_declib_mat_type` chooses
 * another type; the Krylov method is GMRES, and a state of several
 * components gets DecLib++'s field split by component.
 * A stage that does not converge throws Error with the solver's reasons.
 *
 * YAML (the method's block, all keys optional):
 * `{rtol: 1e-10, atol: 1e-12, max_iterations: 100, jacobian: newton}` (`jacobian`:
 * `newton` or `picard`).
 */
class DiagonallyImplicitRK final : public Integrator {
public:
    /// @brief Solver tolerances of the stage equations.
    struct Options {
        Real rtol = 1e-10;       ///< Relative tolerance on the residual norm.
        Real atol = 1e-12;       ///< Absolute tolerance on the residual norm.
        int max_iterations = 100; ///< Newton iterations per stage.
        bool picard = false;      ///< Iterate with the linearization as the Jacobian, also when it is approximate.
    };

    DiagonallyImplicitRK(ImplicitTableau tableau, Options options);
    ~DiagonallyImplicitRK() override;
    DiagonallyImplicitRK(const DiagonallyImplicitRK&) = delete;
    DiagonallyImplicitRK& operator=(const DiagonallyImplicitRK&) = delete;

    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return tableau_.name; }
    [[nodiscard]] bool variable_step() const override { return true; }
    [[nodiscard]] bool applies_constraints() const override { return true; }
    /// @throws ConfigError unless @p system is a LinearizableSystem.
    void check(const System& system, const std::string& path) const override;
    /// @brief `nonlinear_iterations` and `linear_iterations`, summed over the stages of the last step.
    void statistics(StatsRow& row) const override;

    /// @brief The tableau.
    [[nodiscard]] const ImplicitTableau& tableau() const noexcept { return tableau_; }
    /**
     * @brief Number of stage operators built since the integrator was built:
     *        the linear problems I - h J of a linear system, the
     *        linearizations of a nonlinear one (refilled at every Newton step).
     */
    [[nodiscard]] long assemblies() const noexcept { return assemblies_ + (maxwell_ ? maxwell_->assemblies() : 0); }

private:
    void setup(const System& system, const LinearizableSystem& lin, const State& x);
    void solve_stage(Real ti, Real h);
    void solve_linear_stage(Real ti, Real h);
    void solve_nonlinear_stage(Real ti, Real h);
    [[noreturn]] void diverged(Real ti, const char* what, int reason, int ksp_reason, Real residual) const;

    ImplicitTableau tableau_;
    std::vector<std::vector<Real>> powers_; // per stage, for System::begin_stage()
    Options opt_;
    const System* system_ = nullptr;
    const LinearizableSystem* lin_ = nullptr;
    std::vector<State> k_;          // stage derivatives K_i
    std::unique_ptr<State> rhs_;    // R_i
    std::unique_ptr<State> y_;      // the stage value Y_i
    std::string mat_type_;          // matrix type of the stage solvers
    // Nonlinear systems: Y - h F(t_i, Y) = R_i, F given by its action.
    declib::NonlinearProblemPtr nonlinear_;
    std::unique_ptr<declib::NonlinearSolver> newton_;
    // Linear systems: (I - h J) Y = R_i, kept while h (and, if not autonomous, t_i) is unchanged.
    std::unique_ptr<MaxwellStage> maxwell_; // Maxwell's equations: one solve for E
    std::unique_ptr<declib::LinearSolver> krylov_;
    bool have_linear_ = false;
    Real ti_ = 0, h_ = 0;
    Real linear_h_ = 0, linear_t_ = 0; // h and t_i of the linear problem
    long nonlinear_iterations_ = 0, linear_iterations_ = 0;
    long assemblies_ = 0;
    std::string callback_error_;
};

/// @brief Register `implicit-midpoint`, `crank-nicolson`, `sdirk2` and `sdirk3`.
void register_implicit_integrators();

} // namespace gemina
