/**
 * @file fourth_order_regularization.hpp
 * @brief Metric bracket on second differences: hyperdiffusion of (rho, m, s) that keeps the total energy.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/functionals/thermodynamics.hpp"
#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace gemina {

/**
 * @brief Fourth-order dissipation of the Lie-Poisson compressible Euler equations.
 *
 * With x = (rho, m, s) per volume, the gradient dH = (B, u, T) and L the
 * undivided second difference along an axis, the force of a gradient a and
 * the tendency are, summed over the axes,
 *
 *     Phi(a) = a_s L dH - T L a,       Q = w L x (L x . Phi(a)),
 *     x_t = -L (T Q) + (0, 0, Q . L dH).
 *
 * The mobility w Lx Lx^T is symmetric and has rank one, and w >= 0, so for
 * any arguments the bracket conserves energy (Phi(dH) = 0) and produces
 * entropy. L removes affine fields, so mass, momentum, angular momentum and
 * the motion of the center of mass are exact as well.
 *
 * The weight is w = nu psi(z) / (T b) with
 *
 * - b = Lx . H_xx Lx, the second derivative of the energy density, from the
 *   equation of state;
 * - z = Lx . L dH / b, near 1 where the flow is smooth;
 * - psi(z) = 1 / z above z = 1/10, and a cubic with one continuous
 *   derivative that reaches 0 at z = 0 below it. Where psi = 1 / z the
 *   tendency on dS is -L (nu L x) and the heating that returns its energy;
 * - nu = strength * speed / h per axis, speed = sqrt(c^2 + the squared jumps of u to
 *   the neighbours, averaged over the two of an axis), the same in every frame
 *   that moves with a constant velocity.
 *
 * Everything is a graph of stencil operators and nothing is frozen, so the
 * derivatives are those of the active branch of psi (piecewise).
 *
 * There is no limiter: the bracket can overshoot at jumps, where
 * `viscous-regularization` is needed. An explicit integrator needs a step
 * below about 2.5 h / (dim * speed) at the default strength.
 *
 * Only periodic rectilinear meshes. YAML: `strength` (1/16, >= 0; at 1/16 a
 * wave of two cells decays at the rate speed / h per axis) and
 * `point_jacobians`.
 *
 * Statistics: `entropy_production_fourth-order-regularization`, (S, S), and
 * `max_fourth_order_rate`, the largest nu.
 */
class FourthOrderRegularization final : public MetricBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys or values, or an unsupported mesh.
    FourthOrderRegularization(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~FourthOrderRegularization() override;

    [[nodiscard]] std::string name() const override { return "fourth-order-regularization"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override { S_ = &S; }
    /// @brief The tendency above, linear in @p dS.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    struct Ops;
    struct Fields;

    /// @p e on the space of the mass density (the same cells).
    [[nodiscard]] declib::Expr on_cells(const declib::Expr& e) const;
    /// The values per cell of a gradient (a_rho, a_m by component, a_s).
    [[nodiscard]] std::vector<declib::Expr> gradient_values(const GradientExprs& a) const;
    [[nodiscard]] Fields fields(const StateExprs& x) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Real strength_ = 1.0 / 16;
    PointJacobians point_jacobians_ = PointJacobians::Cached;
    const Hamiltonian* H_ = nullptr;
    const FluidHamiltonian* fluid_ = nullptr; ///< the same object
    const Entropy* S_ = nullptr;
    const VariableSet* vars_ = nullptr;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    ScalarNodes stats_;
};

} // namespace gemina
