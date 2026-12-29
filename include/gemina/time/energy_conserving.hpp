/**
 * @file energy_conserving.hpp
 * @brief Cohen-Hairer energy-conserving collocation methods for metriplectic systems.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <declib/solvers/nonlinear_solver.hpp>

#include "gemina/system/metriplectic.hpp"
#include "gemina/time/collocation.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/staggered.hpp"

namespace gemina {

/**
 * @brief The energy-conserving collocation family of Cohen and Hairer (2011),
 *        "Linear energy-preserving integrators for Poisson systems".
 *
 * With nodes c_1..c_s, Lagrange basis l_j and the stage polynomial
 * u(tau) = x + dt sum_j (int_0^tau l_j) K_j, the stages solve
 * K_i = J(Y_i) g_i + M(Y_i; g_i) sigma_i, Y_i = u(c_i),
 * g_i = (1/b_i) int_0^1 l_i(tau) grad H(u(tau)) dtau (sigma_i likewise with S),
 * and x <- u(1). Since J is skew and the metric brackets annihilate grad H,
 * H(u(1)) = H(x) exactly when the integrals are exact, so energy changes
 * only by the solver tolerance. Gauss nodes give order 2s (s = 1 is the
 * average vector field method), Lobatto nodes order 2s - 2.
 *
 * The integrals use Gauss-Legendre quadrature with `quadrature_points`
 * points; `auto` picks ceil(p s / 2) for functionals of polynomial degree p,
 * which is exact.
 *
 * YAML (`timestepping.energy-conserving` block):
 * - `stages` (1): s,
 * - `nodes` (`gauss`): `gauss` or `lobatto` (s = 2..5),
 * - `quadrature_points` (`auto`): an integer or `auto`,
 * - `solver` (`newton`): `newton` (Jacobian-free Newton-Krylov on the stacked stages through
 *   DecLib++'s NonlinearProblem, options prefix `ec_`), `picard` (fixed point) or `sweeps` (below),
 * - `sweeps` (`converged`): with `solver: sweeps`, `converged` or the
 *   number of sweeps of every step,
 * - `anderson` (0): with `solver: sweeps`, the depth of the Anderson
 *   acceleration of the sweeps (0 to 10; 0 is the plain iteration),
 * - `close_energy` (`velocity` where the model has it, else `none`): with
 *   `solver: sweeps`, what closes the energy of a step that did not converge (below),
 * - `rtol` (1e-12; 1e-10 with `sweeps`), `atol` (1e-14), `max_iterations` (50),
 * - `forcings` (`none`): `none` refuses a model with forcings (advance them
 *   with a split integrator); `midpoint` adds the forcings to every stage,
 *   evaluated at the stage state Y_i and time t + c_i dt. For s = 1 Gauss
 *   (the average vector field method) that is the implicit midpoint rule.
 *   The forcing is outside the bracket structure, so the energy then
 *   changes by dt sum_i b_i <g_i, f(Y_i)>, the forcing's work with the
 *   averaged gradient. With a `step_limiter` a forcing that takes no more
 *   than there is (Forcing::limits_to_budget()) is part of the bounded sweep.
 *
 * `solver: sweeps` (s = 1 with a Gauss node) iterates
 * x^{k+1} = x + dt F(Y^k; g^k) as `picard` does. The brackets are told the
 * sweep and the step (MetriplecticSystem::step_sweep())
 * so that they can limit inside it. A step that does not converge in
 * `max_iterations` sweeps is accepted and counted. How the energy is kept after a finite
 * number of sweeps depends on the model:
 * - With Hamiltonian::has_local_energy() (compressible-euler) every sweep
 *   ends by replacing the entropy of every cell by the one its energy
 *   balance gives (Hamiltonian::restore_local_energy()), which is an
 *   identity at the fixed point. Every sweep conserves the energy to
 *   round-off for any number of sweeps and quadrature points. The iteration
 *   has converged when the change of an iterate is below rtol (|x| + q) +
 *   atol, q the entropy scale that restore_local_energy() returns.
 * - With Hamiltonian::can_close_energy() (the shallow water models) one
 *   factor on the velocity, or on the momentum, brings the energy at the end of the step to
 *   that of its start plus the work of the forcings, after a fixed number of
 *   sweeps, in a step that did not converge, and always where the quadrature of the averaged gradients is
 *   not exact (the energy of the momentum is not a polynomial). The number must be at least 3: with
 *   less the iteration is unstable for waves. Every density keeps its
 *   total and its bounds; the circulation and the potential vorticity
 *   change by the factor. `close_energy: none` leaves the energy error of the
 *   iteration. The iteration has converged when the change
 *   of an iterate is below rtol |x| + atol in the norm of
 *   Hamiltonian::state_weights().
 *
 * `anderson: m` chooses the input of a sweep from the last m + 1 sweeps
 * instead of taking the last output: with f_j = g_j - x_j the change of
 * sweep j from its input x_j to its output g_j, the next input is
 * g_k - sum_j gamma_j (g_{j+1} - g_j), gamma the least-squares solution of
 * f_k = sum_j gamma_j (f_{j+1} - f_j) over the last m differences in the
 * norm of Hamiltonian::state_weights(). The first three sweeps run plain,
 * an input outside the model's domain or far outside the bounds of a
 * limiter (MetriplecticSystem::admissible()) is
 * replaced by the last output, and the step always ends with the output
 * of a sweep, so what holds for every sweep (the energy balance, a
 * limiter's bounds) holds for the accelerated step. Only the number of
 * sweeps to convergence changes; with a limiter that keeps a history
 * inside the step the converged states of the two iterations can differ
 * by more than the tolerance.
 *
 * Statistics: `solver_iterations` and `solver_residual` of the last step,
 * with `solver: sweeps` `solver_unconverged`, the number of such steps
 * so far, with a closed energy `energy_closure`, the factor of the last step less 1, and with `anderson` `solver_fallbacks`, the number of inputs
 * replaced so far.
 */
class EnergyConserving final : public Integrator {
public:
    /// @brief Method parameters.
    struct Options {
        int stages = 1;
        std::string nodes = "gauss";
        int quadrature_points = 0; ///< 0 = auto
        std::string solver = "newton";
        int sweeps = 0; ///< `solver: sweeps`: the number of sweeps, 0 = until converged
        int anderson = 0; ///< `solver: sweeps`: depth of the Anderson acceleration, 0 = plain sweeps
        bool close_energy = true; ///< `close_energy: velocity`, for a model that has it
        Real rtol = 1e-12;
        Real atol = 1e-14;
        int max_iterations = 50;
        bool forcings = false; ///< `forcings: midpoint`
    };

    explicit EnergyConserving(Options options);
    ~EnergyConserving() override;
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "energy-conserving"; }
    [[nodiscard]] bool variable_step() const override { return true; }
    [[nodiscard]] bool announces_sweeps() const override { return opt_.solver == "sweeps"; }
    /// @brief With `solver: sweeps` without `anderson`: a step has the derivative of the sweeps that it took.
    [[nodiscard]] bool records() const override { return opt_.solver == "sweeps" && opt_.anderson == 0; }
    void check(const System& system, const std::string& path) const override;
    /// @brief Adds `solver_iterations` (of the last step) and `solver_residual` (its final residual norm).
    void statistics(StatsRow& row) const override;

    /// @brief Classical order: 2s with Gauss nodes, 2s - 2 with Lobatto nodes.
    [[nodiscard]] int order() const noexcept;
    /// @brief The collocation nodes.
    [[nodiscard]] const std::vector<Real>& nodes() const noexcept { return basis_.nodes(); }
    /// @brief Number of quadrature points for a functional of polynomial degree @p degree (or the explicit choice).
    [[nodiscard]] int quadrature_points(int degree) const;

private:
    void setup(const MetriplecticSystem& sys, const State& x);
    void stage_tendencies(); // F_i(K) for the current K_, into F_
    void solve_picard();
    void solve_newton();
    void scale_increment();
    void solve_sweeps();
    void setup_fixed_point(const declib::MultiSpacePtr& space);
    declib::NonlinearSolveResult solve_fixed_point();
    void sweep(const declib::MultiForm& k, declib::MultiForm& y);
    void close_energy(State& x, Real start);
    [[nodiscard]] Real weighted_norm(const declib::MultiForm& y);
    static PetscErrorCode fixed_point_converged(SNES snes, PetscInt it, PetscReal xnorm, PetscReal snorm,
                                                PetscReal fnorm, SNESConvergedReason* reason, void* ctx);
    void pack(const std::vector<State>& stages, declib::MultiForm& k) const;
    void unpack(const declib::MultiForm& k, std::vector<State>& stages) const;

    Options opt_;
    LagrangeBasis basis_;
    std::vector<Real> b_;
    std::vector<std::vector<Real>> A_;
    QuadratureRule quad_;
    std::vector<std::vector<Real>> U_; // U_[q][j] = int_0^{tau_q} l_j
    std::vector<std::vector<Real>> W_; // W_[q][i] = w_q l_i(tau_q) / b_i

    const MetriplecticSystem* sys_ = nullptr;
    const State* x_ = nullptr;
    Real dt_ = 0, t_ = 0;
    std::vector<bool> terms_;         // the terms of the system being stepped
    std::vector<bool> quad_terms_;    // the terms quad_ was chosen for
    std::vector<bool> forcing_terms_; // the forcing terms advanced with the stages (empty: none)
    std::vector<State> K_, F_, Kold_;
    std::vector<Gradient> G_, S_;
    std::unique_ptr<State> u_;
    std::unique_ptr<Gradient> grad_;
    std::unique_ptr<State> grad_force_; // forcing tendency scratch
    std::unique_ptr<declib::Form> target_; // the energy to close to, on the tape
    // solver: newton: the stage equations K - Phi(K) = 0 on the stacked stages.
    declib::NonlinearProblemPtr problem_;
    std::unique_ptr<declib::NonlinearSolver> solver_;
    std::unique_ptr<declib::MultiForm> kstack_;
    declib::MultiSpacePtr stacked_;
    // solver: picard and sweeps: K = g(K) by DecLib++'s fixed-point iteration (plain or Anderson).
    declib::NonlinearProblemPtr fp_problem_;
    std::unique_ptr<declib::NonlinearSolver> fp_solver_;
    std::unique_ptr<declib::MultiForm> fp_x_;
    int evaluations_ = 0;            // evaluations of g in the current solve
    Real out_norm_ = 0, out_scale_ = 0; // of the last output: its norm, and the sweep's entropy scale
    mutable bool local_energy_ = true; // solver: sweeps: the model restores the energy of every cell; set by check()
    std::unique_ptr<State> end_;     // solver: sweeps: the end of the step that a sweep starts from, without forcings
    std::unique_ptr<State> change_;  // solver: sweeps without it: change of the iterate and scratch
    Real change_norm_ = 0;
    bool exact_quadrature_ = true;   // of the averaged gradients
    Real closure_ = 0;               // the factor on the velocity of the last step, less 1
    int iterations_ = 0;
    Real residual_ = 0;
    Real unconverged_ = 0; // steps of solver: sweeps that ended at max_iterations
    std::shared_ptr<State> weight_;         // Anderson: weights of the least-squares norm
    std::unique_ptr<State> work_;           // scratch of the admissibility check
    Real fallbacks_ = 0;                    // Anderson: extrapolated inputs outside the domain, replaced
    bool have_old_ = false;
    std::string callback_error_;
    StepKey key_;
};

/// @brief An EnergyConserving integrator from its YAML block (keys as documented there).
[[nodiscard]] std::unique_ptr<Integrator> make_energy_conserving(const Config& block);

/// @brief Register `energy-conserving`.
void register_energy_conserving_integrators();

} // namespace gemina
