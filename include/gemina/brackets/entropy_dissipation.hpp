/**
 * @file entropy_dissipation.hpp
 * @brief Rusanov-type dissipation in entropy variables, with WENO-reconstructed jumps, as a metric bracket.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/bracket.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

/**
 * @brief `entropy-dissipation`: the dissipation of a Rusanov (local
 *        Lax-Friedrichs) flux, written in the entropy variables of the
 *        conservative Euler system and applied to reconstructed jumps, as a
 *        metric bracket for the Lie-Poisson variables (rho, m, s).
 *
 * A gradient dA = (a_rho, a_m, a_s) of the Lie-Poisson variables is the
 * gradient in the conservative variables (rho, m, E) given by the chain rule
 * ds = (dE - u . dm - B_rho drho) / T at the frozen state:
 *
 *     A~ = (a_rho - a_s B_rho / T,  a_m - a_s u / T,  a_s / T).
 *
 * At dH it is the constant (0, 0, 1), at the total momentum it is the
 * constant (0, e, 0), and at dS it is the entropy variables v. On every face
 * the force is the reconstructed jump <<A~>> = A~_R - A~_L of each
 * component (`reconstruction`: `jump`, the plain jump [A~]; `weno3`, the
 * difference of the third-order WENO values reconstructed from the two
 * sides, with the nonlinear weights of each component frozen at the entropy
 * variables v, so that the reconstructed jump is linear in A~:
 *
 *     <<q>>_f = [q]_f - (w_L j_- + w'_L [q]_f) / 2 - (w_R j_+ + w'_R [q]_f) / 2,
 *
 * with j_-, j_+ the jumps on the neighbouring faces along the face normal,
 * w' = 1 - w the weights of the centred and w of the one-sided stencil.
 * Where v is smooth the weights are near (2/3, 1/3) and <<v>> is the third
 * difference -(j_- - 2[v] + j_+) / 6; at a jump the one-sided weights
 * vanish and <<v>> = [v]). The weight is
 *
 *     W = c / 2 |f| lambda (dU/dv)
 *
 * with lambda the larger of |u| + c over the two cells, dU/dv the positive
 * definite Jacobian of the conservative variables in the entropy variables
 * at the mean state (Barth's matrix divided by the gas constant), and c the
 * `coefficient` (default 1). For the plain jump and a small jump, the flux
 * W <<v>> is the Rusanov dissipation c lambda / 2 [U].
 *
 * Reconstructed jumps of a constant vanish, so the bracket is degenerate on
 * H and conserves mass, momentum and energy; the cell updates of (rho, m, E)
 * are differences of face fluxes (local conservation), and s follows by the
 * chain rule. (S, S) = sum <<v>> . W <<v>> >= 0 for any frozen weights. With
 * WENO the reconstructed jump is small where v is smooth (high-order
 * dissipation) and the full jump at a discontinuity (the ENO/TeCNO
 * mechanism of Fjordholm, Mishra and Tadmor), so it pairs with the
 * Gibbs-Duhem face means of `lie-poisson`, whose centered transport has no
 * upwinding of its own.
 *
 * Slip-wall faces dissipate against the mirror state of the cell inside
 * (normal momentum reversed): with A_m = G_m - u G_s / T the momentum part
 * of the gradient in conservative variables, the jump against the mirror is
 * 2 (A_m . n) n and the momentum update y = w (A_m . n) n, w = c |f| lambda
 * rho T of the cell. This is symmetric positive semi-definite, vanishes on
 * dH (A_m = u - u = 0 there), and is a force normal to the wall. Transmissive and inflow faces, and slip-wall segments of a mixed
 * face, carry no dissipation. On a mapped grid |f| and n are the physical
 * face area and unit normal.
 *
 * With c = 1, explicit Runge-Kutta steps need CFL about 0.1; with c = 1/2
 * next to a `viscous-regularization` bracket, CFL 0.3 runs.
 *
 * With `linearization: path` (ideal gas), dU/dv is instead averaged along the
 * straight path between the entropy variables of the two cells (three-point
 * Gauss-Legendre), the state at each point recovered from (mu, T): then
 * W [v] is the Rusanov flux c lambda / 2 [U] up to the quadrature error also
 * for large jumps, where the mean-state matrix can move mass across a pure
 * temperature jump (a blast) and drive the temperature negative.
 *
 * YAML: `reconstruction` (jump | weno3, default weno3), `coefficient`
 * (default 1), `weno_epsilon` (default 1e-6, relative to the largest
 * squared jump of each component), `linearization` (mean | path, default
 * mean), `point_jacobians` (cached | on-the-fly, default cached: the first
 * derivatives of the graph's point nodes). Needs compressible Euler (an ideal gas: dU/dv uses gamma = 1 + p /
 * (rho e)).
 */
class EntropyDissipation final : public MetricBracket {
public:
    EntropyDissipation(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~EntropyDissipation() override;

    [[nodiscard]] std::string name() const override { return "entropy-dissipation"; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void prepare(const State& x, const Gradient& dH, const State& poisson) const override;
    /**
     * @brief The bracket as an expression graph with exact first and second derivatives in x and dH, apart
     *        from its viscosity coefficients, one frozen node: the scale c / 2 |f| lambda, the WENO3 weights
     *        of the reconstructed jumps and the wall weights c |f| lambda rho T.
     */
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    /// @brief True: without an expression(), apply() is linear in dS with the coefficients of prepare()
    ///        (frozen linear graph nodes).
    [[nodiscard]] bool frozen_linear() const override { return true; }
    void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const override;

private:
    struct Ops;
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    bool weno_ = true, path_mean_ = false;
    Real coefficient_ = 1, eps_ = 1e-6;
    const FluidHamiltonian* fluid_ = nullptr;
    bool ideal_ = true; // ideal gas: the closed-form dU/dv of Barth; otherwise the general one
    std::size_t irho_ = 0, im_ = 0, is_ = 0;
    const VariableSet* vars_ = nullptr;
    PointJacobians point_jacobians_ = PointJacobians::Cached;
    std::unique_ptr<Ops> ops_;
};

} // namespace gemina
