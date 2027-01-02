/**
 * @file shallow_water_viscosity.hpp
 * @brief Shear and bulk viscosity as a metric bracket of thermal shallow water.
 */
#pragma once

#include <memory>
#include <string>

#include "gemina/system/bracket.hpp"

namespace gemina {

class ShallowWaterCells;

/**
 * @brief `shallow-water-viscosity`: the viscous stress of thermal and moist
 *        shallow water and the heat it makes, for the curl form and the
 *        Lie-Poisson form.
 *
 * With u[A] the velocity that a gradient stands for (u[H] = u), D its
 * symmetric gradient, pi = dH/dS, beta[A] = (dA/dS) / pi and the
 * temperature T = pi / (dS/dS), the bracket is
 *
 *     (A, G) = sum h T (2 nu E[A] : E[G] + lambda tr E[A] tr E[G]),
 *     E[A]   = D(u[A]) - beta[A] D(u),
 *
 * and the tendency is the divergence of the stress and its heating,
 *
 *     h u_t = div tau,   S_t = (tau : grad u) / pi,   tau = h (2 nu D(u) + lambda (div u) I).
 *
 * E[H] = 0, so energy is conserved, and entropy never falls. The temperature
 * drops out of the tendency; it only sets the rate of entropy.
 *
 * **`curl-form`**: u[A] = (dA/dv) / h_e, which is *v on the energy. On the
 * staggered grid the strain has three parts, each an exterior derivative
 * of the velocity, the last two with the sign of its y component flipped
 * (eps):
 *
 *     div u and u_x - v_y at the mass points,   v_x + u_y at the vorticity points,
 *     2 D : D = (div u)^2 + (u_x - v_y)^2 + (v_x + u_y)^2.
 *
 * At a vorticity point beta is the mean over the four cells around it, and
 * the weight is such that its stress is nu h_v (v_x + u_y), h_v the depth
 * of the potential vorticity. Needs a rectilinear mesh.
 *
 * **`lie-poisson`**: u[A] = dA/dm. D sits on the faces (FaceStrain): normal
 * derivatives from the two cells beside a face, tangential ones from
 * cell-centered gradients. Shear viscosity therefore damps every odd-even mode
 * of the velocity, a shear wave two cells long at half the exact rate. The
 * bulk part takes the centered divergence of a cell, which does not see
 * such modes. Needs a rectilinear mesh too.
 *
 * **Walls** let no fluid through and exert no stress along them (free slip),
 * the natural condition of the bracket. In the curl form the vorticity points
 * on a wall have no weight. With `twisted-on-primal` its velocity along the
 * walls, `v_wall`, on which the energy does not depend, takes the viscous
 * tendency that leaves the vorticity on the wall as it is, the one of a wall
 * without stress. In the Lie-Poisson form the normal strain at a wall is taken
 * over the half cell beside it, with u . n = 0 on the wall (Walls::Slip).
 *
 * **Open sides.** The flux of momentum through the side is that through the next face inside, with its work.
 * boundary_expression() adds it, outside of the symmetric bracket, and the statistics of the boundary hold it. The
 * strain beside the side is that of the cells inside, so a uniform strain exerts no force anywhere.
 *
 * Any entropy with dS/dS > 0 works: `moist-shallow-water`, or
 * `total-entropy` with `variable: S` for dry flows. pi > 0 is checked at
 * the start. An explicit integrator needs a step below about
 * dx^2 / (4 (2 nu + lambda)) in two dimensions.
 *
 * YAML: `nu` (>= 0, the shear viscosity) and `lambda` (>= 0, the bulk
 * viscosity, default 2 nu: the value for a column of a fluid with isotropic
 * viscosity), one of them positive; constants in units of length^2 / time.
 *
 * Statistics: `entropy_production_shallow-water-viscosity`, (S, S) at the
 * state.
 */
class ShallowWaterViscosity final : public MetricBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys.
    ShallowWaterViscosity(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~ShallowWaterViscosity() override;

    [[nodiscard]] std::string name() const override { return "shallow-water-viscosity"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void adjust_initial_state(State& x) const override;
    /// @brief The tendency above, linear in @p dS, with exact derivatives.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    /// @brief The stress on open sides, that of the flow next to them.
    [[nodiscard]] std::vector<declib::Expr> boundary_expression(const StateExprs& x, const GradientExprs& dH,
                                                                const GradientExprs& dS) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    struct CurlForm;
    struct LiePoisson;
    /// expression(), or boundary_expression() with @p sides.
    [[nodiscard]] std::vector<declib::Expr> tendency(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS, bool sides) const;
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Real nu_ = 0, lambda_ = 0;
    std::size_t momentum_ = 0; // v or m
    const Entropy* S_ = nullptr;
    std::unique_ptr<ShallowWaterCells> cells_;
    std::unique_ptr<CurlForm> curl_;  // one of the two
    std::unique_ptr<LiePoisson> lie_;
};

} // namespace gemina
