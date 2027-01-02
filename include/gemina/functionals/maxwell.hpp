/**
 * @file maxwell.hpp
 * @brief The Maxwell Hamiltonian of linear media, with perfectly conducting
 *        walls and an optional internal energy.
 */
#pragma once

#include <memory>

#include <declib/operators/hodge_star.hpp>

#include "gemina/discrete/form_measures.hpp"
#include "gemina/discrete/sampled_material.hpp"
#include "gemina/ic/scalar_field.hpp"
#include "gemina/system/functional.hpp"

namespace gemina {

/// @brief The Hodge stars of the electric pair (D, E) and the magnetic pair (B, H).
struct MaxwellStars {
    declib::HodgeOptions electric, magnetic;
    [[nodiscard]] bool diagonal() const { return electric.is_diagonal() && magnetic.is_diagonal(); }
};

/**
 * @brief Read the `hodge_star` block of the `maxwell` energy or the `dissipative-em` bracket: a block as
 *        read_hodge_options() takes it for both pairs, or `{electric: ..., magnetic: ...}`. The electric block also
 *        takes `sparse_side` and `tolerance` (see MaxwellHamiltonian).
 * @throws ConfigError for bad keys and values, and for other stars than the diagonal one off the Yee layout.
 */
[[nodiscard]] MaxwellStars read_maxwell_stars(const Config& block, const DecContext& ctx);

/**
 * @brief `maxwell`: H = 1/2 <D, P star_{1/eps} D> + 1/2 <B, star_{1/mu} B>.
 *
 * E = dH/dD = P star_{1/eps} D (straight 1-form) and H = dH/dB = star_{1/mu} B
 * (twisted 1-form), with DecLib++'s material Hodge stars. P zeroes E on the
 * boundary edges of the non-periodic axes, which makes those walls perfect
 * electric conductors (tangential E = 0). The same mask is the constraint
 * (constrain()) that keeps D zero on the wall edges, so the system advances
 * with P J P, which stays skew: energy is still conserved exactly. Walls need
 * `mesh.grid_mapping: straight-on-primal` (the Yee layout), where E lives on
 * primal edges and D on their dual faces.
 *
 * YAML: `epsilon` and `mu` (default 1), each a number or a scalar profile
 * block (see make_scalar_field()) for a spatially varying medium.
 *
 * **Hodge stars.** `hodge_star` picks the stars: a block as `hodge-laplacian`
 * takes it (read_hodge_options()) for both, or `{electric: ..., magnetic: ...}`
 * with one block each. The default is the diagonal star, for orthogonal
 * grids. With another star E solves (P M P) E = P D, with M the mass
 * matrix of the star times epsilon (see constrained_star()), and D holds what
 * M gives for the edge integrals of E: weighted integrals of the
 * flux, not dual-face fluxes, for the stars that are mass matrices. The electric
 * block also takes `sparse_side` (`primal`: M is sparse and each E is a
 * solve; `dual`: its inverse is sparse and E is explicit but for the wall dofs)
 * and `tolerance` (1e-12), of those solves. Non-diagonal stars need
 * `mesh.grid_mapping: straight-on-primal`, and `high-order` ones constant
 * epsilon and mu.
 *
 * Initial conditions supply the physical fields `E` and `H`; the
 * Hamiltonian discretizes D = eps E and B = mu H as face fluxes. An exact
 * solution of the initial condition is used for errors only in a uniform
 * medium.
 *
 * **Internal energy.** With an `internal_energy` block the state gains the
 * entropy density s, a twisted 3-form (on the dual cells, one per primal
 * vertex, in the Yee layout), and the energy gains
 *
 *     U = sum_i V_i u(s_i / V_i),   u(s) = c T0 exp(s / c),
 *
 * over the dual cells of volume V_i: a medium with the constant volumetric
 * heat capacity c (`heat_capacity`, default 1) whose temperature
 * T = du/ds = T0 exp(s / c) is positive for any s, with s = 0 at
 * T = T0 (`reference_temperature`, default 1). The gradient in s is T, a
 * straight 0-form at the primal vertices; the field equations do not see
 * U, so it matters only to metric brackets such as `dissipative-em`. The
 * initial temperature is the initial condition's scalar `T` when it has
 * one, else T0; s has no exact solution (exact_variable() is false).
 *
 * Statistics: `electric_energy`, `magnetic_energy`, and with an internal
 * energy `internal_energy`, `min_T`, `max_T`.
 *
 * **Momentum.** `momentum: true` adds `momentum_x`, `momentum_y` and `momentum_z`, the components of int D x B dx, as <D, i_a B>
 * with the contraction by the unit vectors a (centered extrusion). In a uniform medium without losses and sources they are
 * constant on a periodic box of equal cells, to round-off in space, for every star, as translation is a symmetry of the grid.
 * What the fields lose to conduction there is the momentum that the medium gains, int (rho E + J x B) dx dt; a wall takes up its
 * pressure, and a medium that varies in space its share.
 */
class MaxwellHamiltonian final : public Hamiltonian {
public:
    /// @brief Build from the `hamiltonian` block. @throws ConfigError unless dim is 3.
    MaxwellHamiltonian(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~MaxwellHamiltonian() override;

    [[nodiscard]] std::vector<std::string> required_variables() const override;
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] int polynomial_degree() const override { return thermal_ ? -1 : 2; }
    /// @brief 2 in the fields, with or without an internal energy.
    [[nodiscard]] int polynomial_degree_in(const std::vector<std::size_t>& group) const override;
    void statistics(const State& x, StatsRow& row) const override;
    /**
     * @brief The largest light speed. With another star than the diagonal one, the speed c for which the largest
     *        frequency of the grid is 2 sqrt(3) c / h with h = DecContext::min_spacing(), as it is for the diagonal
     *        star on cubes: `cfl` then means the same fraction of the largest stable step for every star.
     */
    [[nodiscard]] Real max_wavespeed(const State& x) const override;
    [[nodiscard]] bool separable(const std::vector<std::size_t>& group) const override;
    bool discretize(std::size_t var, const InitialCondition& ic, Real t, declib::Form& out) const override;
    bool discretize_source(std::size_t var, const InitialCondition::VectorFunction& f, declib::Form& out) const override;
    [[nodiscard]] bool exact_variable(std::size_t var) const override { return !(thermal_ && var == is_); }

    /**
     * @brief The errors of E and B, measured alike for every star: `error_fields`, `error_fields_E`,
     *        `error_fields_B` and `error_linf_E`.
     *
     * The differences from the edge integrals of the exact E and the face fluxes of the exact B are measured with
     * the mass matrices of Whitney forms (second-order Galerkin) weighted with epsilon and 1 / mu:
     * e_E^2 = (dE, M_eps dE) and e_B^2 = (dB, M_1/mu dB). The first three columns are sqrt(e_E^2 + e_B^2), e_E and
     * e_B over sqrt(|E|^2 + |B|^2), the same norm of both exact fields: it stays away from zero when one of the two
     * fields of a standing wave passes through zero. `error_linf_E` is the largest error
     * of the mean of E along an edge. Only on the Yee layout.
     */
    void field_errors(const InitialCondition& ic, Real t, const State& x, StatsRow& row) const override;

    /// @brief True when the energy has an internal energy (and the state an entropy density s).
    [[nodiscard]] bool has_internal_energy() const noexcept { return thermal_; }

    /// @brief The permittivity, or nothing where it is a profile.
    [[nodiscard]] std::optional<Real> uniform_permittivity() const
    {
        return eps_.profile ? std::nullopt : std::optional<Real>(eps_.value);
    }
    /// @brief The permittivity at a point.
    [[nodiscard]] Real permittivity(std::span<const Real> x) const { return eps_(x); }
    /// @brief The permeability at a point.
    [[nodiscard]] Real permeability(std::span<const Real> x) const { return mu_(x); }
    /// @brief sqrt(epsilon / mu), or nothing where one of them is a profile.
    [[nodiscard]] std::optional<Real> uniform_admittance() const
    {
        return eps_.profile || mu_.profile ? std::nullopt : std::optional<Real>(std::sqrt(eps_.value / mu_.value));
    }
    /// @brief E of a D, zero on the wall edges.
    [[nodiscard]] declib::Expr electric_field(const declib::Expr& D) const;
    /// @brief Sets a D to zero on the conducting walls; null without any.
    [[nodiscard]] const declib::OpPtr& flux_mask() const noexcept { return wall_mask_D_; }
    /// @brief The map from D to E, before the wall edges are zeroed.
    [[nodiscard]] const declib::OpPtr& electric_star() const noexcept { return starE_; }
    /// @brief The map from B to H.
    [[nodiscard]] const declib::OpPtr& magnetic_star() const noexcept { return starH_; }
    /**
     * @brief The mass matrix M of the electric star on the edges: from an E to D as a covector on them, walls included.
     *
     * `low` is that of the star with the fewest neighbours (diagonal, or Whitney forms where the grid is not orthogonal):
     * sparse, and spectrally equivalent to those of all stars.
     */
    struct EdgeMass {
        declib::OpPtr mass;    ///< M, sparse, or null with `sparse_side: dual`.
        declib::OpPtr low;     ///< The sparse one for preconditioners.
        declib::OpPtr inverse; ///< The map from D to E with `sparse_side: dual`, else null.
    };
    /// @brief The mass matrix with the weight epsilon (@p medium), or 1.
    [[nodiscard]] EdgeMass edge_mass(bool medium = true) const;
    /// @brief That with @p weight in the place of epsilon (null: 1), and @p low for the sparse one.
    [[nodiscard]] EdgeMass edge_mass_of(const declib::MaterialPtr& weight, const declib::MaterialPtr& low) const;
    /// @brief The map from a B to an H with the magnetic star, and that of the star with the fewest neighbours.
    struct FaceStar {
        declib::OpPtr star, low;
    };
    /// @brief The magnetic star with the weight 1 / mu (@p medium), or 1.
    [[nodiscard]] FaceStar face_star(bool medium = true) const;
    /// @brief That with @p weight in the place of 1 / mu (null: 1), and @p low for the sparse one.
    [[nodiscard]] FaceStar face_star_of(const declib::MaterialPtr& weight, const declib::MaterialPtr& low) const;
    /// @brief The star of EdgeMass::low and FaceStar::low.
    [[nodiscard]] declib::HodgeOptions low_order_star() const;
    /**
     * @brief The entropies of the dual cells of the state @p x after each took up the energy @p heat (in the layout of
     *        s): c |V| T grows by it, so s -> s + c V ln(1 + heat / (c |V| T)). Only with an internal energy.
     */
    [[nodiscard]] declib::Expr heated(const StateExprs& x, const declib::Expr& heat) const;
    /// @brief The temperatures of the entropies @p s, in their layout. Only with an internal energy.
    [[nodiscard]] declib::Form temperatures(const declib::Form& s) const;
    /// @brief The entropies, in the layout of s, of the temperatures @p T, whose space shares it: the inverse of temperatures().
    [[nodiscard]] declib::Form entropies(const declib::Form& T) const;
    /// @brief The heat capacities c |V| of the dual cells, in the layout of s. Only with an internal energy.
    [[nodiscard]] declib::Form heat_capacities() const;

    /// @brief The Hodge stars of the energy.
    [[nodiscard]] const MaxwellStars& stars() const noexcept { return stars_; }

    /// @brief True when some axis has perfectly conducting walls.
    [[nodiscard]] bool has_walls() const noexcept { return projection_ != nullptr; }
    /// @brief Zero D (and its gradient E) on the wall edges.
    void constrain(declib::MultiForm& v, const std::vector<std::size_t>& vars) const override;
    [[nodiscard]] bool has_constraint() const override { return wall_mask_ != nullptr; }
    /// @brief constrain() as a graph: the wall mask on D, a diagonal operator.
    [[nodiscard]] std::vector<declib::Expr> constraint_expression(const StateExprs& v,
                                                                  const std::vector<std::size_t>& vars) const override;
    /**
     * @brief The energy as a scalar expression:
     *        1/2 <D, P star_(1/eps) D> + 1/2 <B, star_(1/mu) B> (P the wall
     *        projection, the identity in a periodic box), plus the internal
     *        energy c T0 sum_i |V_i| exp(s_i / (c V_i)) as value-wise nodes
     *        on s when there is one.
     */
    [[nodiscard]] std::optional<declib::ScalarExpr> expression(const StateExprs& x) const override;

private:
    /// The mass matrices of edge_mass() with the weight @p weight, and @p low for the sparse one, times @p factor; no inverse.
    [[nodiscard]] EdgeMass edge_masses(const declib::MaterialPtr& weight, const declib::MaterialPtr& low, Real factor) const;

    struct Coefficient {
        Real value = 1;
        std::unique_ptr<ScalarField> profile;
        [[nodiscard]] Real operator()(std::span<const Real> x) const { return profile ? (*profile)(x) : value; }
    };
    /// The number or profile of @p key (default 1) in the solver's variables; its values have the unit @p unit.
    Coefficient read_coefficient(const Config& block, const std::string& key, const Unit& unit) const;
    std::shared_ptr<const declib::Material> material(const Coefficient& c) const;
    /// exp(s_i / (c V_i)) = T_i / T0 as a value-wise expression of the state leaves.
    [[nodiscard]] declib::Expr exp_s(const StateExprs& x) const;

    /// The profile of @p c (epsilon between E and D, mu between H and B) as the weight of @p star, averaged where it jumps;
    /// null when it is constant.
    declib::MaterialPtr weight(const Coefficient& c, const declib::HodgeOptions& star) const;
    /// D = P star_w E of the edge integrals of the field @p f (any electric star but the diagonal one).
    void weighted_flux(const declib::OpPtr& star, const declib::Form& E, declib::Form& out) const;
    /// The largest frequency of the discrete equations, by power iteration.
    [[nodiscard]] Real largest_frequency() const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Coefficient eps_, mu_;
    std::size_t iD_ = 0, iB_ = 0, is_ = 0;
    bool thermal_ = false;
    Real heat_capacity_ = 1, T0_ = 1;
    std::unique_ptr<declib::Form> volume_; // signed dual-cell volumes in the layout of s
    declib::OpPtr starE_, starH_, projection_;
    std::unique_ptr<declib::Form> wall_mask_; // 0 on wall edges, 1 elsewhere (layout shared by D and E)
    declib::OpPtr wall_mask_D_;               // the mask as a diagonal operator on the space of D
    std::unique_ptr<declib::Form> abs_volume_, inv_cV_; // |V_i| and 1 / (c V_i) in the layout of s
    MaxwellStars stars_;
    bool momentum_ = false;
    declib::OpPtr star_D_, star_J_; // D = eps star E and its version without eps (electric stars but the diagonal)
    declib::OpPtr curl_, dual_curl_; // d on E and on H, for largest_frequency()
    Real speed_ = 1;
    mutable declib::OpPtr norm_E_, norm_B_; // the mass matrices of field_errors(), built on first use
    mutable std::unique_ptr<FormMeasures> edges_;
    mutable Real grid_speed_ = 0; // max_wavespeed() of stars that are not diagonal, computed when first asked
    ScalarNodes stats_;
};

} // namespace gemina
