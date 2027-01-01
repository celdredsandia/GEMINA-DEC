/**
 * @file fourth_order_regularization.hpp
 * @brief Metric bracket on second differences: hyperdiffusion of (rho, m, s), or of (h, m, S) in shallow water, that keeps the
 *        total energy.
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

class CurlFormRegularization;
class ShallowWaterCells;
class ThermalShallowWaterHamiltonian;

/**
 * @brief Fourth-order dissipation of the Lie-Poisson compressible Euler and thermal shallow water equations.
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
 * **Limiter** (`limiter: relaxed`, the default, or `local`). A factor theta in [0, 1] per
 * cell and axis multiplies w. It is the largest one for which no part that
 * the cell sends to itself or a neighbour takes rho out of the range of the
 * receiving cell and its face neighbours, or s / rho below their lowest
 * value, when each cell gives every part an equal share of its room over the
 * step h / speed. It depends on x and dH only, with the parts taken for the
 * total entropy, so the bracket keeps all of the above. A forward Euler step
 * up to h / (2 speed) keeps the bounds if the other tendencies keep them over twice
 * the step; the bracket alone keeps them up to h / speed. Round-off (1e-10 of rho and
 * rho c_v) counts as room.
 *
 * With the strict bounds (`local`) theta jumps at an extremum, which has no
 * room, and Newton's method stalls there. `relaxed` adds two things to the room.
 * The first is the curvature that a cell shares with its neighbours (|minmod| of three second
 * differences): zero beside a jump, and at a smooth extremum more than
 * the bracket changes, so smooth flow is not limited. The second is 2 % of the range
 * of the neighbourhood, so that theta is continuous wherever the state is not uniform; the
 * bracket can pass the bounds beside a jump by that much. The density keeps at least half of the lowest
 * one around it. With `limiter: none` the bracket can overshoot at jumps.
 *
 * The limiter stops the overshoots of this bracket, not those of the
 * transport: shocks need `viscous-regularization` as well. An explicit
 * integrator needs a step below about 2.5 h / (dim * speed) at the default strength.
 *
 * **Boundaries.** At a wall or an open boundary (`transmissive`, `inflow`) the
 * cells beside it have no second difference along that axis, so they have no
 * force there: they are filtered only through the parts that their neighbours
 * send. All of the above holds unchanged, the bounds too; the curvature of such a cell is that of the next one.
 *
 * **Stretched grids** (`mesh.geometry: stretched`). With the distances d-, d+ to the
 * centers of the neighbours, L v = 2 (d- (v+ - v) + d+ (v- - v)) / (d- + d+) also
 * removes affine fields, and the tendency takes its transpose, weighted by the cell volumes. h is the
 * width of the cell along the axis in nu and its smallest width in the limiter's step. All of the above
 * holds, with h the smallest over the cells in the bounds on the step.
 *
 * **Shallow water** (`thermal-shallow-water`, `moist-thermal-shallow-water`, with `lie-poisson`). The depth h takes the
 * place of rho, and `variable` names the density that takes the place of s, which also receives the heating:
 *
 * - `entropy` (the default): the density e = h eta of the model's entropy. Then T = pi / e_S, pi = dH/dS = h / 2 + b, and the
 *   gradients are those by (h, m, e, Q); S_t follows from e_S S_t = e_t - e_h h_t - e_Q Q_t. With
 *   `total-entropy` of S this is S itself.
 * - `buoyancy`: S, with T = pi, whatever the entropy is. The weight is then the one for which the tendency
 *   on dS is -L (nu L x) where the switch is open: z compares Lx . Phi(dS) with its size.
 *
 * The energy is no convex function of S: the energy h |du|^2 + P dh dS of a change has no sign, so nothing that
 * conserves energy and only raises the total of S can damp a wave of the buoyancy at uniform depth. With
 * `total-entropy` such waves are left alone. A concave entropy (`shallow-water`, `moist-shallow-water`) gives
 * them a force, in both variables. The measure b is h |du|^2 + P (s dh^2 + h^2 ds^2 / (2 s)), times e_S for `buoyancy`.
 *
 * The water densities Q of the moist model are diffused with h, so uniform mixing ratios stay uniform. Over a topography
 * b, L h is replaced by L (h + b) and the other densities move with that water, L m + u L b, L S + s L b, ..., so a lake at
 * rest stays at rest. The limiter bounds the surface h + b in place of the depth (which keeps at least half of the lowest one around it),
 * and from both sides the mixing ratios and e / h or S / h (from above up to the heating). pi and s have to be
 * positive at the start.
 *
 * **Curl form.** For a velocity 1-form v (`curl-form`) CurlFormRegularization does the work.
 *
 * **Second order** (`second-order-regularization`, @p order 2). L is the difference over a face and the coefficients (T, a_s, those of b, the
 * speed) are means of its two cells: Phi(a) = mean(a_s) [dH] - mean(T) [a] on each face, x_t = -L^T (T Q) per volume, and the heating
 * goes to both cells in halves. All of the above holds except angular momentum and the motion of the center of mass;
 * h in nu is the distance of the two centers, and the default strength is 1/4. Of a boundary no face takes part.
 *
 * Only rectilinear and stretched meshes. YAML: `strength` (1/16, >= 0; at 1/16 a
 * wave of two cells decays at the rate speed / h per axis), `limiter`
 * (`relaxed`, `local` or `none`), `variable` (shallow water: `entropy` or `buoyancy`) and `point_jacobians` (compressible Euler).
 *
 * Statistics (of order 2 with `second` for `fourth`): `entropy_production_fourth-order-regularization`, (S, S),
 * `max_fourth_order_rate`, the largest nu (with the smallest width of each cell), and with the limiter
 * `min_fourth_order_factor` and `mean_fourth_order_factor`, of theta.
 */
class FourthOrderRegularization final : public MetricBracket {
public:
    /// @brief Build from the bracket's block, for differences of @p order 4 or 2. @throws ConfigError on bad keys or values, or an unsupported mesh.
    FourthOrderRegularization(std::shared_ptr<const DecContext> ctx, const Config& block, int order = 4);
    ~FourthOrderRegularization() override;

    [[nodiscard]] std::string name() const override { return order_ == 2 ? "second-order-regularization" : "fourth-order-regularization"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void adjust_initial_state(State& x) const override;
    /// @brief The tendency above, linear in @p dS.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;

private:
    struct Ops;
    struct Fields;
    struct Rooms;

    /// The second differences of @p axis and their transpose on a stretched grid with the cell volumes @p volume.
    void weigh_differences(std::size_t axis, const declib::Form& volume);
    /// Order 2: the differences over the faces, with the cell volumes @p volume.
    void face_differences(const declib::Form& volume);
    /// @p e on the space of the mass density (the same cells).
    [[nodiscard]] declib::Expr on_cells(const declib::Expr& e) const;
    /// The values per cell of a gradient (a_rho, a_m by component, a_s).
    [[nodiscard]] std::vector<declib::Expr> gradient_values(const GradientExprs& a) const;
    [[nodiscard]] Fields fields(const StateExprs& x) const;
    [[nodiscard]] Fields water_fields(const StateExprs& x) const;
    /// The gradient values @p a by (h, m, S, water) as those by (h, m, the entropy density, water).
    void to_entropy_variable(const Fields& f, std::vector<declib::Expr>& a) const;
    [[nodiscard]] Rooms rooms(const Fields& f) const;
    /// The limiter's factor for the parts of rho, s and the water that a cell sends along @p axis: 2 and twice -1 times
    /// @p parts to itself and its neighbours.
    [[nodiscard]] declib::Expr factor(const Fields& f, const Rooms& room, std::size_t axis,
                                      const std::vector<declib::Expr>& parts) const;
    /// expression(); the limiter's factors per axis are appended to @p factors where that is given.
    [[nodiscard]] std::vector<declib::Expr> evaluate(const StateExprs& x, const GradientExprs& dH, const GradientExprs& dS,
                                                     std::vector<declib::Expr>* factors) const;

    std::shared_ptr<const DecContext> ctx_;
    Config block_;
    std::string path_;
    int order_;
    Real strength_;
    bool limited_ = true, relaxed_ = true;
    PointJacobians point_jacobians_ = PointJacobians::Cached;
    const Hamiltonian* H_ = nullptr;
    const FluidHamiltonian* fluid_ = nullptr; ///< the same object, or
    const ThermalShallowWaterHamiltonian* water_ = nullptr;
    std::string variable_;                    ///< `variable`, empty: not given
    bool nonlinear_ = false;                  ///< shallow water: the entropy is not the total of S
    std::vector<std::size_t> iwater_;         ///< Qv, Qc, Qr of a moist fluid
    std::unique_ptr<ShallowWaterCells> cells_;
    const Entropy* S_ = nullptr;
    const VariableSet* vars_ = nullptr;
    std::size_t im_ = 0, irho_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    ScalarNodes stats_;
    std::unique_ptr<CurlFormRegularization> curl_; ///< does everything where the velocity is a 1-form
};

} // namespace gemina
