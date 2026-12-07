/**
 * @file energy_conserving.hpp
 * @brief Cohen-Hairer energy-conserving collocation methods for metriplectic systems.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <petscsnes.h>

#include "gemina/system/metriplectic.hpp"
#include "gemina/time/collocation.hpp"
#include "gemina/time/integrator.hpp"
#include "gemina/time/staggered.hpp"

namespace gemina {

class EnergyCoordinates;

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
 * **Energy coordinates** (`coordinates: energy`, fluid models whose
 * Hamiltonian provides EnergyCoordinates, such as `compressible-euler`): the
 * method is applied to the same semi-discrete system written in
 * (rho, m, E), as for ButcherRK. There H = sum_i E_i is linear, its gradient
 * is constant, and the collocation method above is the classical collocation
 * Runge-Kutta method (Gauss: Gauss-Legendre, s = 1 the implicit midpoint
 * rule; Lobatto: Lobatto IIIA, s = 2 the trapezoidal rule). Energy is then
 * conserved exactly and cell by cell (a linear invariant), with no quadrature,
 * for any nonlinearity of the Hamiltonian. `scheme: sspirk3` replaces the
 * collocation tableau by the optimal two-stage third-order SSP SDIRK method.
 * The implicit midpoint and trapezoidal rules have SSP coefficient 2 and
 * `sspirk3` 1 + sqrt(3): when a forward Euler step in energy coordinates
 * keeps the solution in a convex set (the invariant domain) for
 * dt <= dt_FE, so does a step of these methods for dt <= C dt_FE. Gauss
 * with s >= 2 and Lobatto with s >= 3 have negative coefficients (C = 0).
 * See docs/theory/bound-preserving-energy-conservation.md. Stage states that
 * leave the domain (nonpositive density or internal energy) are reported to
 * the Newton line search as domain errors, so it backtracks.
 *
 * **Entropy floor** (`entropy_floor: local|global`, energy coordinates
 * only): the stage states are recovered with s = max(s(U), sigma_min rho)
 * (this changes where the tendency is evaluated, not the energy of the
 * step), and so is the new state, which is the only place the floor adds
 * energy. sigma_min is the local or global bound of the old state, as for
 * ButcherRK.
 *
 * YAML (`timestepping.energy-conserving` block):
 * - `coordinates` (`state`): `state` or `energy`,
 * - `scheme` (`collocation`): `collocation` or `sspirk3` (energy coordinates only),
 * - `entropy_floor` (`none`): `none`, `local` or `global` (energy coordinates only),
 * - `stages` (1): s,
 * - `nodes` (`gauss`): `gauss` or `lobatto` (s = 2..5),
 * - `quadrature_points` (`auto`): an integer or `auto`,
 * - `solver` (`newton`): `newton` (matrix-free Newton-Krylov through SNES,
 *   options prefix `ec_`) or `picard` (fixed point),
 * - `rtol` (1e-12), `atol` (1e-14), `max_iterations` (50).
 *
 * Statistics: `solver_iterations`, `solver_residual`; in energy coordinates
 * with a floor also `entropy_floor_cells` (cells floored in the new state of
 * the last step), `stage_floor_cells` (in its converged stage states) and
 * `entropy_floor_energy` (energy the floor has added since the start).
 */
class EnergyConserving final : public Integrator {
public:
    /// @brief Method parameters.
    struct Options {
        int stages = 1;
        std::string nodes = "gauss";
        int quadrature_points = 0; ///< 0 = auto
        std::string solver = "newton";
        Real rtol = 1e-12;
        Real atol = 1e-14;
        int max_iterations = 50;
        bool energy_coordinates = false;
        std::string scheme = "collocation"; ///< or "sspirk3" (energy coordinates)
        enum class Floor { None, Local, Global } floor = Floor::None;
    };

    explicit EnergyConserving(Options options);
    ~EnergyConserving() override;
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "energy-conserving"; }
    void check(const System& system, const std::string& path) const override;
    /// @brief Adds `solver_iterations` (of the last step) and `solver_residual` (its final residual norm).
    void statistics(StatsRow& row) const override;

    /// @brief Classical order: 2s with Gauss nodes, 2s - 2 with Lobatto nodes, 3 for sspirk3.
    [[nodiscard]] int order() const noexcept;
    /// @brief The SSP coefficient of the tableau (0 when it has a negative coefficient).
    [[nodiscard]] Real ssp_coefficient() const;
    /// @brief The Runge-Kutta matrix of the stages.
    [[nodiscard]] const std::vector<std::vector<Real>>& a() const noexcept { return A_; }
    /// @brief The Runge-Kutta weights.
    [[nodiscard]] const std::vector<Real>& b() const noexcept { return b_; }
    /// @brief The collocation nodes.
    [[nodiscard]] const std::vector<Real>& nodes() const noexcept { return basis_.nodes(); }
    /// @brief Number of quadrature points for a functional of polynomial degree @p degree (or the explicit choice).
    [[nodiscard]] int quadrature_points(int degree) const;

private:
    void setup(const MetriplecticSystem& sys, const State& x);
    void stage_tendencies(); // F_i(K) for the current K_, into F_
    /// Energy coordinates: F_i = energy rates of rhs(x(Y_i)); returns false when a stage state
    /// leaves the domain (collective).
    bool stage_tendencies_energy(std::size_t* floored = nullptr);
    /// The abscissa sum_j a_ij of stage @p i.
    [[nodiscard]] Real c_stage(std::size_t i) const
    {
        Real c = 0;
        for (const Real a : A_[i]) c += a;
        return c;
    }
    void step_energy(const System& system, State& x, Real t, Real dt);
    void finish_energy(const System& system, State& x, Real t, Real dt); // recover s, floor, bookkeeping
    void solve_ssp(State& x);
    void ssp_form();
    bool tendency_energy(const State& y, Real t, State& f, std::size_t& floored);
    [[nodiscard]] std::size_t global_count(std::size_t n) const;
    void solve_picard();
    void solve_newton();
    void pack(const std::vector<State>& stages, Vec v) const;
    void unpack(Vec v, std::vector<State>& stages) const;
    static PetscErrorCode residual(SNES snes, Vec k, Vec r, void* ctx);

    Options opt_;
    LagrangeBasis basis_;
    std::vector<Real> b_;
    std::vector<std::vector<Real>> A_;
    QuadratureRule quad_;
    std::vector<std::vector<Real>> U_; // U_[q][j] = int_0^{tau_q} l_j
    std::vector<std::vector<Real>> W_; // W_[q][i] = w_q l_i(tau_q) / b_i

    const MetriplecticSystem* sys_ = nullptr;
    const State* x_ = nullptr;
    Real dt_ = 0;
    std::vector<State> K_, F_, Kold_;
    std::vector<Gradient> G_, S_;
    std::unique_ptr<State> u_;
    std::unique_ptr<Gradient> grad_;
    SNES snes_ = nullptr;
    Vec kvec_ = nullptr, rvec_ = nullptr;
    Mat jmf_ = nullptr;
    int iterations_ = 0;
    Real residual_ = 0;
    bool have_old_ = false;
    // Energy coordinates.
    const EnergyCoordinates* coords_ = nullptr;
    std::unique_ptr<State> e0_;      // the old state in energy coordinates
    std::unique_ptr<State> y_;       // a stage state
    std::vector<State> Y_;           // SSP iterates of the stage states
    Real ssp_r_ = 0;                 // SSP coefficient C (the Shu-Osher radius)
    std::vector<Real> ssp_v_;        // Shu-Osher weights of the old state, rows 1..s+1
    std::vector<std::vector<Real>> ssp_p_; // Shu-Osher weights of the forward Euler steps
    std::vector<Real> bound_;        // specific entropy floor of the old state
    Real t_ = 0;
    std::size_t floored_ = 0, stage_floored_ = 0;
    Real floor_energy_ = 0;
    MPI_Comm comm_ = MPI_COMM_NULL;
    std::string callback_error_;
    StepKey key_;
};

/// @brief An EnergyConserving integrator from its YAML block (keys as documented there).
[[nodiscard]] std::unique_ptr<Integrator> make_energy_conserving(const Config& block);

/// @brief Register `energy-conserving`.
void register_energy_conserving_integrators();

} // namespace gemina
