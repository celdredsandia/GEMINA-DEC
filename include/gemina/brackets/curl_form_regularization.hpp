/**
 * @file curl_form_regularization.hpp
 * @brief The second- and fourth-order regularization of thermal shallow water in the curl form.
 */
#pragma once

#include <array>
#include <memory>
#include <string>
#include <vector>

#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

class CurlFormForce;
class CurlFormStress;
class ShallowWaterCells;
struct CellPairs;

/**
 * @brief `fourth-order-regularization` and `second-order-regularization` for the variables (v, h, S) and (v, h, S, Q) of
 *        `curl-form` (FourthOrderRegularization builds it where the velocity is a 1-form).
 *
 * The bracket is a sum of two, and each keeps the energy by itself and never lowers the entropy. The depth does not change: waves of
 * the surface are damped through the divergence of their velocity. With pi = dH/dS, eta_S = de/dS for the density e of the entropy,
 * beta[A] = (dA/dS) / pi, u[A] = (dA/dv) / h_e, the local speed
 * c^2 = P S + the squares of (w div u) and (w curl u), and w the smallest width of a cell:
 *
 * **Velocity, order 4.** On the edges, with D the Laplacian of a velocity (the gradient of its divergence and the curl of its
 * vorticity),
 *
 *     (A, G) = sum_e |f| l h T nu E[A] E[G],   E[A] = D u[A] - beta[A] D u,   nu = velocity_strength c w^3,
 *     h u_t = -D^T (h nu D u),   S_t = h nu |D u|^2 / pi.
 *
 * A wave of two cells along an axis decays at the rate 16 velocity_strength c / w. Uniform velocities and rigid rotation have no force.
 *
 * **Velocity, order 2.** The stress and the heating of ShallowWaterViscosity with lambda = 0 and the shear viscosity
 * velocity_strength c w: rate 4 velocity_strength c / w for a shear wave of two cells, and twice that for one of the divergence.
 *
 * **Buoyancy.** `variable` names what is evened out with the mixing ratios q, sigma = e / h (`entropy`, the default) or S / h
 * (`buoyancy`). With L the second difference along an axis in a cell (order 4, summed over the axes), or the difference over an edge (order 2), d = h (L sigma, L q) and g, a the
 * gradients of energy and entropy by (e or S, Q), the force and the tendency are those of FourthOrderRegularization,
 *
 *     Phi(a) = a_s L g - T L a,   p = weight (d . Phi(a)),   x_t = -L^T (T p d) + (p d . L g, 0),
 *
 * with the weight for which T p d is nu d, nu = strength c / w, where d . Phi has the size that it has at uniform depth. Uniform
 * mixing ratios stay uniform, and so does a uniform buoyancy, except for the heating: a lake at rest stays at rest. `total-entropy` of S gives
 * waves of the buoyancy at uniform depth no force (see there).
 *
 * **Limiter** (order 4). One factor per cell multiplies the weight, the largest one for which no part that the cell sends to
 * itself or a neighbour takes sigma (from above up to the heating) or q out of the range of the cells around the receiving one,
 * as in FourthOrderRegularization. Order 2 has no second differences that could do so, and needs none.
 *
 * **Walls** are the slip walls of the curl form. Beside one, edges have no force of order 4, and cells none along the axis across it, since a stencil ends there;
 * the heating and the parts of their neighbours reach them. v_wall, on which the energy does not depend, moves such that the
 * vorticity on the wall stays as it is. Order 2 has walls without stress and without flux.
 *
 * Order 4 runs on rectilinear and stretched meshes, order 2 on rectilinear ones. An explicit integrator needs a step below
 * about 0.6 w / c at the default strengths.
 *
 * YAML: `strength` (1/16, or 1/4 for order 2), `velocity_strength` (the same as `strength`), `variable`, `limiter` (order 4:
 * `relaxed`, `local`, `none`). Statistics as for FourthOrderRegularization.
 */
class CurlFormRegularization final : public MetricBracket {
public:
    /// @brief Build from the bracket's block for @p order 2 or 4. @throws ConfigError on bad keys.
    CurlFormRegularization(std::shared_ptr<const DecContext> ctx, const Config& block, int order);
    ~CurlFormRegularization() override;

    [[nodiscard]] std::string name() const override { return order_ == 2 ? "second-order-regularization" : "fourth-order-regularization"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void adjust_initial_state(State& x) const override;
    /// @brief The tendency above, linear in @p dS, with the derivatives of the active branch.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    struct Ops;
    struct Fields;

    [[nodiscard]] Fields fields(const StateExprs& x, const GradientExprs& dH) const;
    void velocity_part(const StateExprs& x, const Fields& f, const GradientExprs& dH, const GradientExprs& dS,
                       std::vector<declib::Expr>& out) const;
    void density_part(const StateExprs& x, const Fields& f, const GradientExprs& dH, const GradientExprs& dS,
                      std::vector<declib::Expr>& out, std::vector<declib::Expr>* factors) const;
    /// The limiter's factor for what the cells send along @p axis, @p parts per cell of sigma and the ratios.
    [[nodiscard]] declib::Expr limit(const Fields& f, std::size_t axis, const std::vector<declib::Expr>& parts) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    int order_;
    Real strength_, velocity_strength_;
    bool limited_, relaxed_;
    std::string variable_;
    bool nonlinear_ = false; ///< the entropy is not the total of S
    const Entropy* S_ = nullptr;
    std::vector<std::size_t> densities_; ///< S and the water
    std::unique_ptr<ShallowWaterCells> cells_;
    std::unique_ptr<CellPairs> edges_;
    std::unique_ptr<CurlFormForce> force_;
    std::unique_ptr<CurlFormStress> stress_;
    std::unique_ptr<Ops> ops_;
    ScalarNodes stats_;
};

} // namespace gemina
