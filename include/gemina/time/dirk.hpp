/**
 * @file dirk.hpp
 * @brief Diagonally implicit Runge-Kutta methods for LinearizableSystem.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <petscsnes.h>

#include "gemina/system/linearizable.hpp"
#include "gemina/time/integrator.hpp"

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
 * The stage equations are solved by a PETSc SNES (options prefix `time_`)
 * on the monolithic state vector, with the matrix I - h J assembled from
 * LinearizableSystem::linearization():
 * - a linear system takes one Krylov solve per stage (`SNESKSPONLY`), and an
 *   autonomous one reuses the matrix and preconditioner while h is unchanged;
 * - an `Exact` or `Piecewise` linearization gives Newton's method with the
 *   assembled matrix;
 * - an `Approximate` one gives Jacobian-free Newton-Krylov, the assembled
 *   matrix preconditioning the finite-difference Jacobian.
 * The default Krylov method is GMRES with ILU (block Jacobi in parallel).
 * A stage that does not converge throws Error with the SNES and KSP reasons.
 *
 * YAML (the method's block, all keys optional):
 * `{rtol: 1e-10, atol: 1e-12, max_iterations: 100}`.
 */
class DiagonallyImplicitRK final : public Integrator {
public:
    /// @brief Solver tolerances of the stage equations.
    struct Options {
        Real rtol = 1e-10;       ///< Relative tolerance on the residual norm.
        Real atol = 1e-12;       ///< Absolute tolerance on the residual norm.
        int max_iterations = 100; ///< Newton iterations per stage.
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
    /// @brief Number of times I - h J was assembled since the integrator was built.
    [[nodiscard]] long assemblies() const noexcept { return assemblies_; }

private:
    void setup(const System& system, const LinearizableSystem& lin, const State& x);
    void solve_stage(Real ti, Real h);
    void assemble_preconditioner(Vec y, Mat P);
    static PetscErrorCode residual(SNES snes, Vec y, Vec r, void* ctx);
    static PetscErrorCode jacobian(SNES snes, Vec y, Mat A, Mat P, void* ctx);

    ImplicitTableau tableau_;
    Options opt_;
    const System* system_ = nullptr;
    const LinearizableSystem* lin_ = nullptr;
    std::vector<State> k_;          // stage derivatives K_i
    std::unique_ptr<State> rhs_;    // R_i
    std::unique_ptr<State> y_;      // the iterate, as a State
    std::unique_ptr<State> f_;      // F(t_i, y)
    SNES snes_ = nullptr;
    Vec sol_ = nullptr;
    Vec res_ = nullptr;
    Mat mf_ = nullptr;              // matrix-free Jacobian (Approximate linearizations)
    Mat P_ = nullptr;               // assembled I - h J
    Real ti_ = 0, h_ = 0;
    Real assembled_h_ = 0;          // h of the matrix reused for linear autonomous systems
    long nonlinear_iterations_ = 0, linear_iterations_ = 0;
    long assemblies_ = 0;
    std::string callback_error_;
};

/// @brief Register `implicit-midpoint`, `crank-nicolson`, `sdirk2` and `sdirk3`.
void register_implicit_integrators();

} // namespace gemina
