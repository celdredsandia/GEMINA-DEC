/**
 * @file shallow_water.hpp
 * @brief The energy of the thermal shallow water equations, dry and moist.
 */
#pragma once

#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gemina/discrete/grid_noise.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

/**
 * @brief `thermal-shallow-water` and `moist-thermal-shallow-water`: the
 *        energy of the thermal shallow water equations, in the momentum
 *        density m of the `lie-poisson` bracket or the velocity v of the
 *        `curl-form` bracket (whichever the model has),
 *
 *     H = integral |m|^2 / (2 h) + h S / 2 + S b        (m),
 *     H = integral h |v|^2 / 2   + h S / 2 + S b        (v),
 *
 * with the fluid depth h, the buoyancy density S = h s (s the buoyancy, g
 * times the relative potential temperature) and the bottom topography b. The
 * gradient in m, h and S is
 *
 *     u = m / h,   B_h = -|u|^2 / 2 + S / 2,   B_S = h / 2 + b,
 *
 * point values at the cell centers (straight 0-forms, the dual of the
 * twisted n-forms h, S and m).
 *
 * In v, a straight 1-form, the kinetic energy is the TRiSK one of DecLib++,
 *
 *     sum_c (h_c / |c|) K_c,   K = Phi(v, *v) / 2,
 *
 * with Phi the topological wedge product (declib::TriskPhi) and * the diagonal Hodge
 * star, and the gradient is
 *
 *     F = h_e *v (the mass flux),   B_h = (K + S / 2) / |c|,   B_S = h / (2 |c|) + b,
 *
 * with h_e the mean depth of the two cells of an edge. This energy is a
 * polynomial of degree 3 in the state, so the energy-conserving
 * integrator's quadrature is exact. `kinetic_energy` takes another K of
 * DecLib++ (declib::PhiScheme), and F is its exact derivative each time: other
 * weights of Phi (`metric`, `blended`), or the mean
 * (1 - beta) K(v) + beta K(v_bar) with v_bar averaged across the flow (`hollingsworth`).
 *
 * On walls with `mesh.grid_mapping: twisted-on-primal` the edges of v that cross a wall
 * carry no flux: v is zero there, a constraint (constrain()) on v, its
 * tendency and F. The energy does not depend on the velocity along those
 * walls, the curl-form's variable `v_wall`; its initial value is the circulation of u along
 * the wall edges.
 *
 * In scaled variables (Scales, the `scales` block) the potential energy has the factor
 * P = 1 / Fr^2: H = integral |m|^2 / (2 h) + P (h S / 2 + S b), and B_S = P (h / 2 + b). P is
 * part of the constant coefficients of the graphs, so they and their derivatives are the same as
 * without scales.
 *
 * h and S are twisted scalar n-forms (cell integrals). The moist version
 * adds the water densities `Qv` (vapour), `Qc` (cloud) and `Qr` (rain) and
 * the latent energy
 *
 *     -L sum_c Qv_c,
 *
 * so water that condenses gains the energy L, which the phase changes
 * (`phase-change`) take from S: condensation lowers the buoyancy, as latent
 * heating does in the equations of Zerroukat and Allen. The brackets
 * conserve every water density, so the latent energy enters nowhere else.
 *
 * YAML: `topography` (default 0), a number or a scalar profile block (see
 * make_scalar_field()); `latent_energy` (L >= 0, default 0; moist only);
 * `kinetic_energy` (with v only), a scheme's name or a block with `scheme`
 * (`combinatorial`, the default, `metric`, `blended` or `hollingsworth`),
 * `blend` (blended: the share of the cells' energy, 0.75) and `cross_weight`
 * (hollingsworth: beta, 0.25), both in [0, 1]; `hodge_star`, a block with `velocity` (with v only) and `density`, each a star
 * as read_hodge_options() reads it (default: diagonal).
 *
 * Hodge stars. The star of the velocity stands in K_c(v) = 1/2 Phi(v, *v)_c and so in the mass flux. That of the densities, with the
 * symmetric matrix M, stands in the potential energy 1/2 S^T M h + b^T S; the depth and the buoyancy of a cell, and the kinetic energy,
 * keep the cell means h_c / |c|. dH/dh = 1/2 M S and dH/dS = 1/2 M h + b stay exact derivatives of the energy for any star, so the
 * brackets conserve it. With the diagonal star a lake of uniform buoyancy over a mountain stays at rest on every mesh, with another
 * one of the densities on uniform meshes only: elsewhere M gives a uniform depth no uniform value.
 *
 * Initial conditions supply the scalars `h`, `S` (and `Qv`, `Qc`, `Qr` when
 * moist) and the velocity vector field `u`; the Hamiltonian discretizes
 * m = h u as cell integrals, or v as the circulations of u along the edges. With an exact solution (has_exact_solution())
 * it also discretizes the scalars at t > 0 from InitialCondition::scalar_at(),
 * so steady and linear exact states give `error_*` statistics for every field.
 *
 * Statistics: `kinetic_energy`, `potential_energy`, `min_h`, `max_h`, `min_buoyancy`, `max_buoyancy` (of S / h), the total
 * momentum `momentum_x`, `momentum_y` (Cartesian components; in v the derivative of the kinetic energy along a uniform
 * velocity, sum of h K_c'(v)), `min_specific_kinetic_energy` (v only: the smallest K_c / |c|, which a star that is not diagonal
 * can make negative), and the shares of the variance at the grid scale `noise_h`, `noise_buoyancy` (GridNoise); moist:
 * `latent_energy`, `total_water`, `total_cloud`, `total_rain`.
 */
class ThermalShallowWaterHamiltonian final : public Hamiltonian {
public:
    /// @brief Build from the `hamiltonian` block. @throws ConfigError on a 3D mesh or bad keys.
    ThermalShallowWaterHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block, bool moist);

    /// @brief True for the dry energy.
    [[nodiscard]] bool supports_scales() const override { return true; }
    /// @brief h and S. bind() checks that the model has one of the momentum variables m and v.
    [[nodiscard]] std::vector<std::string> required_variables() const override { return {"h", "S"}; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    /// @brief 3 in v (after bind()); the energy in m is not a polynomial.
    [[nodiscard]] int polynomial_degree() const override { return velocity_form_ ? 3 : -1; }
    void statistics(const State& x, StatsRow& row) const override;
    /**
     * @brief The maximum over the cells of the sum over the axes of |u_a|,
     *        plus sqrt(P S / |c|). In v the sum is bounded by sqrt(2) |u| with
     *        |u|^2 = 2 K_c / |c|.
     */
    [[nodiscard]] Real max_wavespeed(const State& x) const override;
    /// @brief sqrt(P S / |c|), the speed of the gravity waves, 0 where S < 0.
    [[nodiscard]] declib::Expr sound_speed(const StateExprs& x) const override;
    bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const override;
    [[nodiscard]] bool can_close_energy() const override { return true; }
    /// @brief The factor alpha on m, or on v and its values along the walls, with (alpha^2 - 1) K = @p change; 1
    ///        where the kinetic energy K is below 1e-12 @p scale.
    Real close_energy(Real change, Real scale, State& x) const override;
    [[nodiscard]] bool closes_energy(Real scale, const State& x) const override { return kinetic_energy(x) > 1e-12 * scale; }
    [[nodiscard]] StateExprs closure_expression(const declib::ScalarExpr& change, const StateExprs& x) const override;
    /// @brief True where h and S are positive in every cell.
    [[nodiscard]] bool admissible(const State& x) const override;
    /// @brief 1 / q^2 with one size q per variable: the mean of h, S and the water, and for m and v the wave speed
    ///        times the mean h, or times the mean width of a cell.
    void state_weights(const State& x, State& w) const override;
    /// @brief Zero v (and F) on the edges that cross a wall.
    void constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const override;
    [[nodiscard]] bool has_constraint() const override { return no_flux_ != nullptr; }
    [[nodiscard]] std::vector<declib::Expr> constraint_expression(const StateExprs& v,
                                                                  const std::vector<std::size_t>& vars) const override;
    /**
     * @brief The energy as a scalar expression,
     *        \f$\tfrac12 \sum_c |m_c|^2 / h_c + \sum_c S_c (\tfrac12 h_c / |c| + b_c)\f$:
     *        value-wise products of the coefficients, with the fiber sum
     *        and copy (declib::fiber_map) between m and h. In v the kinetic
     *        part is \f$\sum_c (h_c / |c|)\, K_c(v)\f$.
     *        Moist, plus \f$-L \sum_c Q_{v,c}\f$.
     */
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;

    /// @brief The topography b as means over the cells of h (a straight 0-form, the dual of h), like the depth h / |c|:
    ///        a fluid at rest with a level surface is balanced on the grid.
    [[nodiscard]] const declib::Form& topography() const { return *b_; }
    /// @brief pi = dH/dS = P (h / (2 |c|) + b) per cell, half the depth plus the topography (P = 1 without
    ///        scales), in the layout of h.
    [[nodiscard]] declib::Expr buoyancy_gradient(const StateExprs& x) const;
    /// @brief The unit of pi and of the temperature, U^2 / g0 (a length without scales).
    [[nodiscard]] static Unit buoyancy_gradient_unit();
    /// @brief True for `moist-thermal-shallow-water`.
    [[nodiscard]] bool moist() const noexcept { return moist_; }
    /// @brief L, the energy per mass that condensation takes from S (0 for the dry energy).
    [[nodiscard]] Real latent_energy() const noexcept { return L_; }
    /// @brief P, the factor of the potential energy: 1 without scales, 1 / Fr^2 with them.
    [[nodiscard]] Real potential_factor() const noexcept { return P_; }
    /// @brief 1 / |cell| at the cell centers, in the layout of h.
    [[nodiscard]] const declib::Form& inverse_volumes() const { return *inv_vol_; }

private:
    [[nodiscard]] declib::Expr kinetic_density(const StateExprs& x) const;   ///< |m_c|^2 / h_c per cell, or 2 K_c h_c / |c|
    [[nodiscard]] declib::Expr squared_speed(const StateExprs& x) const;     ///< 2 K per cell (v only)
    [[nodiscard]] declib::Expr potential_density(const StateExprs& x) const; ///< P S_c (h_c / (2|c|) + b_c)
    [[nodiscard]] declib::Expr depth(const StateExprs& x) const;             ///< h_c / |c|
    /// The cell integrals of a density; |c| times the value on the boundary in a cell that the boundary cuts.
    void discretize_density(const ScalarField& f, declib::Form& out, const std::string& path) const;
    [[nodiscard]] Real kinetic_energy(const State& x) const;
    [[nodiscard]] Real momentum(const State& x, int axis) const;             ///< the total momentum along a Cartesian axis

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    bool moist_ = false;
    Real L_ = 0;
    Real P_ = 1; // 1 / Fr^2 in scaled variables (Scales::potential_factor())
    Config topography_;
    std::optional<declib::PhiOptions> kinetic_; // of `kinetic_energy`, when given
    declib::HodgeOptions velocity_star_, density_star_; // of `hodge_star`
    declib::OpPtr mass_;                                // the matrix of the density star, h -> h, unless it is diagonal
    std::size_t im_ = 0, ih_ = 0, iS_ = 0; // im_: the momentum variable, m or v
    std::size_t iv_ = 0, ic_ = 0, ir_ = 0; // the water densities (moist)
    bool velocity_form_ = false;           // the momentum variable is v
    std::vector<std::string> names_; // variable names, for exact scalar fields
    std::unique_ptr<declib::Form> b_, inv_vol_;
    std::unique_ptr<declib::Form> wall_cells_, inner_cells_; // |c| and 0 on the cells the boundary cuts, 0 and 1 on the others (or null)
    std::unique_ptr<declib::Form> inv_vol_h_, half_inv_vol_h_, b_h_; // 1/|c|, P/(2|c|) and P b in the layout of h
    declib::OpPtr fiber_sum_, fiber_copy_;                // m -> h (sum of components) and h -> m (copy)
    declib::OpPtr star_;                                  // v -> *v
    declib::BilinearPtr phi_;                             // (v, *v) -> h, or null:
    std::shared_ptr<const declib::KineticEnergy> modified_energy_; // K(v) of hollingsworth, which is no Phi(v, *v)
    declib::OpPtr no_flux_, to_flux_, from_flux_;         // 0 on the fluxes through walls (or none), v <-> flux layout
    std::unique_ptr<declib::Form> no_flux_mask_;          // its diagonal
    std::vector<declib::Form> uniform_;                   // the velocity unit_velocity_ along each Cartesian axis, in the form of v
    Real unit_velocity_ = 1;
    GridNoise noise_;                                     // of the cell values
    ScalarNodes stats_;                                   // statistics and the wave speed as scalar graphs
};

} // namespace gemina
