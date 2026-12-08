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
 * - `solver` (`newton`): `newton` (matrix-free Newton-Krylov through SNES,
 *   options prefix `ec_`) or `picard` (fixed point),
 * - `rtol` (1e-12), `atol` (1e-14), `max_iterations` (50),
 * - `forcings` (`none`): `none` refuses a model with forcings (advance them
 *   with a split integrator); `midpoint` adds the forcings to every stage,
 *   evaluated at the stage state Y_i and time t + c_i dt. For s = 1 Gauss
 *   (the average vector field method) that is the implicit midpoint rule.
 *   The forcing is outside the bracket structure, so the energy then
 *   changes by dt sum_i b_i <g_i, f(Y_i)>, the forcing's work with the
 *   averaged gradient.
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
        bool forcings = false; ///< `forcings: midpoint`
    };

    explicit EnergyConserving(Options options);
    ~EnergyConserving() override;
    void step(const System& system, State& x, Real t, Real dt) override;
    [[nodiscard]] std::string name() const override { return "energy-conserving"; }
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
    Real dt_ = 0, t_ = 0;
    std::vector<bool> forcing_terms_; // the forcing terms advanced with the stages (empty: none)
    std::vector<State> K_, F_, Kold_;
    std::vector<Gradient> G_, S_;
    std::unique_ptr<State> u_;
    std::unique_ptr<Gradient> grad_;
    std::unique_ptr<State> grad_force_; // forcing tendency scratch
    SNES snes_ = nullptr;
    Vec kvec_ = nullptr, rvec_ = nullptr;
    Mat jmf_ = nullptr;
    int iterations_ = 0;
    Real residual_ = 0;
    bool have_old_ = false;
    std::string callback_error_;
    StepKey key_;
};

/// @brief An EnergyConserving integrator from its YAML block (keys as documented there).
[[nodiscard]] std::unique_ptr<Integrator> make_energy_conserving(const Config& block);

/// @brief Register `energy-conserving`.
void register_energy_conserving_integrators();

} // namespace gemina
