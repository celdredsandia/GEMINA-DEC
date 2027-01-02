/**
 * @file dissipative_em.hpp
 * @brief Dissipative electrodynamics as a metric bracket in Öttinger form.
 */
#pragma once

#include <memory>
#include <optional>
#include <utility>
#include <string>
#include <vector>

#include "gemina/discrete/conduction_factors.hpp"
#include "gemina/functionals/hall_current.hpp"
#include "gemina/functionals/heat_walls.hpp"
#include "gemina/functionals/maxwell.hpp"
#include "gemina/functionals/transport_coefficient.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

class AbsorbingBoundary;

/**
 * @brief `dissipative-em`: Ohmic conduction, heat conduction, the
 *        thermoelectric cross effect, magnetization and polarization
 *        relaxation for the fields D, B and the entropy density s, as a
 *        metric bracket.
 *
 * The bracket is Öttinger's factorization (A, G) = D(L(dA, dH), L(dG, dH)),
 * a sum over dissipative processes k of
 *
 *     (A, G) = sum_k ( Lambda_k(dA, dH), (C_k / T) Lambda_k(dG, dH) ),
 *
 * with (., .) the L2 inner product of the force's form space (a Hodge star of
 * DecLib++) and every force Lambda_k(a, b) antisymmetric in
 * (a, b), linear in each. With dA = (a_D, a_B, a_s) and dH = (E, H, T):
 *
 * | process | force Lambda_k(dA, dH) | lives on |
 * |---|---|---|
 * | heat conduction (C_qq) | a_s ^ dT - T ^ d a_s | primal edges (straight 1-form) |
 * | Ohmic conduction (C_jj) | a_s ^ E - T ^ a_D | primal edges (straight 1-form) |
 * | magnetization relaxation (C_HH) | a_s ^ dE - T ^ d a_D | primal faces (straight 2-form) |
 * | polarization relaxation (C_EE) | a_s ^ dH - T ^ d a_B | dual faces (twisted 2-form) |
 *
 * Heat and Ohmic conduction share the edges and couple through the
 * thermoelectric coefficient C_qj: the edge weight is the matrix
 * [C_qq C_qj; C_qj C_jj] / T, which must be positive semidefinite.
 *
 * For dA = dS = (0, 0, 1) the forces are (dT, E, dE, dH), and the tendency
 * M(x; dH) dS is
 *
 *     B_t = -d E - d E*,            E* = C_EE star dH,
 *     D_t =  d H + d H* - J*,       H* = -C_HH star dE,
 *                                    J* = C_jj star E + C_qj star dT,
 *     s_t = -d S + Pi,              S  = -C_qq star dT - C_qj star E,
 *
 * (the Poisson part adds the Maxwell terms), with the entropy production
 * T Pi = (dT, E) . C (dT, E) + dE . C_HH dE + dH . C_EE dH >= 0. Every force vanishes at
 * dA = dH, so the bracket is degenerate on H and the total energy is
 * conserved exactly; it is symmetric, and (S, S) >= 0 for any state.
 *
 * **Discretization** (`mesh.grid_mapping: straight-on-primal`, the Yee
 * layout of `born-infeld`). T and a_s are straight 0-forms at the primal
 * vertices (the dual of the twisted 3-form s on the dual cells). The
 * products of a 0-form with a 1- or 2-form are DecLib++'s symmetrized cup
 * product: on an edge, the mean of the two end vertices; on a face, the
 * mean of two opposite corners. The temperature in each weight is averaged
 * by the same product. The polarization force multiplies a straight 0-form
 * by a twisted 2-form, which no DecLib++ wedge does: on the Yee grid the
 * dual face of a primal edge is bounded by the dual cells of the edge's two
 * end vertices, so each dual face is identified with its primal edge (they
 * share their dof layout) and the product is the edge mean of the 0-form,
 * computed with the same cup product. On the field equations the T of the force and
 * the 1/T of the weight cancel exactly: with constant `coefficients: hat`
 * the fields evolve independently of T, as in the continuum. With the diagonal star the weight of
 * each dof is that Hodge star |star_ii| times the coefficient over
 * that averaged T. The products and the stars only rescale dofs, so the
 * bracket is assembled from DecLib++'s exterior derivatives and wedge
 * operators and their transposes, and symmetry, degeneracy and positivity
 * hold to round-off. The tendency of a variable x_v is
 * sigma_v (L_v^T W L g), with sigma_v the pairing signs of its space.
 *
 * **Walls.** On non-periodic axes the walls are perfect electric
 * conductors (the `maxwell` Hamiltonian) and adiabatic: no edge crosses the
 * boundary, so no heat leaves. `heat_walls` gives faces a temperature, a heat flux or a transfer coefficient (HeatWalls). That heat is a
 * term of its own beside the bracket: T_i s_i' gains q_i - b_i T_i, and at a given temperature s_i' = 0, where the heat T_i s_i' of the bracket goes
 * into the wall. The variable `Q_w` adds up what has entered. Ohmic and thermoelectric fluxes get zero
 * weight on the wall edges, where tangential E vanishes, and so does
 * polarization relaxation on the dual faces of those edges, so tangential
 * E + E* stays zero.
 *
 * **Conductivity that varies in space.** `conductivity` is a number or a profile block (see make_scalar_field()), which
 * may be zero in places. A profile is a weight inside the star, so the current is J* = M_sigma E with the order of the star where
 * it is smooth. On an interface of the grid that jumps, the edges take the mean of the two sides, as tangential E is
 * continuous there. It takes no `thermoelectric` coefficient.
 *
 * **Coefficients** (nonnegative scalars, default 0): `heat_conduction`
 * C_qq, `thermoelectric` C_qj, `conductivity` C_jj,
 * `magnetization_relaxation` C_HH, `polarization_relaxation` C_EE. `coefficients`:
 * - `hat` (default): the coefficients are the hatted C of the
 *   electrodynamics notes, used as given.
 * - `ottinger`: Öttinger's coefficients, hatted with the local temperature:
 *   C_qq / T^3, -C_qj / T^2, C_jj / T, C_HH / T, C_EE / T.
 *
 * **Coefficients.** Each of the four, without `thermoelectric`, is a number, a profile or a tensor (TransportCoefficient); the
 * last two are weights inside the stars.
 *
 * **Hall current.** `hall_conductivity` adds J = h x E to the current, h along a strong magnetic field (HallConductivity). In
 * Öttinger's theory it is the antisymmetric part of the coefficient between the forces of the edges (Onsager-Casimir), which
 * makes no entropy and no heat. Where every vertex has its own temperature this part of the bracket with the total entropy is
 * -a_D^T K E, whatever T, with K the skew matrix of h x; that is how it enters, for both values of `temperature`, with zero on the
 * edges of the walls. It needs `coefficients: hat`.
 *
 * **Heat law.** With a constant C_qq the heat flux is -C_qq T dT. `heat_law: fourier` (default: `coefficients`)
 * reads `heat_conduction` as the conductivity kappa of Fourier's law, heat flux -kappa dT, instead: the weight on an
 * edge with the end temperatures T_1 and T_2 is |star| kappa / (T_1 T_2) in place of |star| C_qq / Tbar. With the
 * diagonal star the internal energy then follows the discrete heat equation c T_t = kappa div_h grad_h T exactly.
 * It takes no `thermoelectric` coefficient.
 *
 * **Form of the heat conduction.** `heat_form: weighted` (default) is the bracket above, with a mean temperature inside the
 * star: second order. `heat_form: potential` is T s_t = -L phi(T) with L = d0^T M d0 and phi' the conductivity, as the
 * form -1/2 sum_ij L_ij k_ij T_i T_j (a_i / T_i - a_j / T_j)(g_i / T_i - g_j / T_j), k_ij = (phi_i - phi_j) / (T_i - T_j):
 * symmetric, zero on a = T, and of the order of the star. It is positive where L has no positive entries off the diagonal (the
 * diagonal star) and for `ottinger`, where it is a square; with other stars only for temperatures that the grid resolves.
 *
 * **Hodge star.** `hodge_star`, as the `maxwell` energy takes it (read_maxwell_stars()), picks the stars of the
 * weights: the electric one for the edges and dual faces, the magnetic one for the primal faces. The default is the
 * energy's. A star other than the diagonal one is a mass matrix M, which couples dofs with different temperatures;
 * the weight is then C p M p, with p^2 = 1 / Tbar in the place of |star_ii| C / Tbar. Symmetry, degeneracy and
 * positivity hold as before (to the solver tolerance in the polarization term, a solve with M), but the fields
 * feel the temperature where it varies, by O(h^2). Polarization relaxation uses the inverse of M without the
 * wall edges (constrained_star()). `sparse_side: dual` matters only there: edges and faces always use the primal
 * mass matrix.
 *
 * **Where the temperature sits.** `temperature: edges` (default) is the bracket above, with one temperature per edge
 * and face. `temperature: vertices` gives every part of the star's mass matrix the temperature of one vertex instead:
 * M = sum_v M_v with M_v positive semidefinite (DecLib++'s WeightedMass), and
 *
 *     (A, G) = sum_k sum_v C_k / T_v  (a_s,v F_k - T_v G_k(a))^T M_v (g_s,v F_k - T_v G_k(g)),
 *
 * with F = (dT, E, dE) and G(a) = (d a_s, a_D, d a_D). On the field equations T_v cancels vertex by vertex, so with
 * `coefficients: hat` the current is J* = C_jj M E for any temperature and any star: the fields keep the order of the
 * star. Symmetry, degeneracy, positivity and, vertex by vertex, a nonnegative heat F^T M_v F C_k hold to round-off.
 * The heat goes to the vertices by the shares of WeightedMass. On meshes that are not orthogonal the
 * energy's collocation star enters with the metric stencil `split`, a sum of squares on every mesh. Polarization relaxation has the
 * inverse of M, and f^T M^-1 f = e^T M e with e = M^-1 f: F = M^-1 dH and G(a) = M^-1 d a_B. Fourier's weight is kappa / T_v^2.
 *
 * Needs the `maxwell` Hamiltonian with an `internal_energy` (the entropy
 * density s and its temperature) and the `total-entropy` of s.
 *
 * Statistics: `entropy_production` (S, S) = <dS, M dS>, and with `heat_walls` the heat `wall_heat` that has entered so far.
 */
class DissipativeEM final : public MetricBracket {
public:
    /// @brief Build from the bracket block. @throws ConfigError on bad keys or values.
    DissipativeEM(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~DissipativeEM() override;

    [[nodiscard]] std::string name() const override { return "dissipative-em"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    /// @brief `Q_w`, the heat that has entered through each vertex of the walls, with `heat_walls`.
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    /// @brief The heat through the walls (HeatWalls), which is not part of the bracket.
    [[nodiscard]] std::vector<declib::Expr> boundary_expression(const StateExprs& x, const GradientExprs& dH, const StateExprs& tendency) const override;
    /// @brief Gives the vertices of a wall with a given temperature that temperature.
    void adjust_initial_state(State& x) const override;
    /**
     * @brief M(x; dH) dS as a graph: the forces as wedge and exterior
     *        derivative nodes, the weights as value-wise nodes of the
     *        averaged temperatures, the transposes as transposed wedges and
     *        derivatives, the identification of dual faces with primal
     *        edges as layout identities.
     */
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& dH,
                                                       const GradientExprs& dS, const StateExprs& poisson) const override;
    void statistics(const State& x, StatsRow& row) const override;

    /// @brief Why advance() does not cover this bracket, or empty.
    [[nodiscard]] std::string conduction_obstacle(Conduction how) const;
    /// @brief Why advance_electric() and advance_magnetic() do not cover this bracket, or empty. @p open: with open faces.
    [[nodiscard]] std::string step_obstacle(Conduction how, bool open) const;
    /// @brief Whether the bracket has polarization relaxation, a loss of B: advance_magnetic() then takes the place of
    ///        advance_electric().
    [[nodiscard]] bool relaxes_polarization() const noexcept { return CEE_ > 0; }
    /**
     * @brief Solve the losses of D together with a constant source over @p dt, D' = a - J + d H*, while the lost field energy
     *        heats the medium and the heat is conducted. For the integrators `exact-ohmic` (a = 0) and `leapfrog-ohmic`.
     *
     * The step of D is an ElectricStep with Ohmic conduction, magnetization relaxation and the Hall current. Without the last two, and with the
     * diagonal star, or another star and constant eps and sigma, J = r D dof by dof with r = sigma / eps, and the step is
     * exact or a midpoint rule (conduction_factors()). Else the midpoint rule is a solve for the mean E of the ends, and there is
     * no exact step.
     *
     * The heat int J . E dt of an edge goes to its two end vertices in equal parts, that of a face, int H* . dE dt, to its four
     * corners. Each vertex takes up its heat at constant volume; with heat conduction this is a HeatStep with the heat as a
     * constant source, with the mass matrix of the star. So the energy changes by the work int a . E dt of
     * the source alone, to round-off, for any dt. With the diagonal star every
     * vertex is heated, so the entropy grows; with the others D E of one edge can be negative, as in the bracket. At
     * a varying T the step differs from the bracket by O(h^2): there the ends of an edge share its entropy production
     * equally, not its heat, and with a star that is not diagonal the current feels T (not with `temperature: vertices`).
     * @param x The state, of which D and s advance.
     * @param source The source a, or null.
     * @param open The open faces whose loss K E joins that of the conductor (AbsorbingBoundary), or null. Its energy leaves the
     *        domain and heats nothing.
     * @throws Error where a vertex would lose all its heat.
     */
    void advance_electric(State& x, const declib::Form* source, Real dt, Conduction how, const AbsorbingBoundary* open = nullptr) const;
    /**
     * @brief Solve polarization relaxation together with a constant source of B over @p dt, B' = b - d E*, E* = C_EE star dH, by the
     *        midpoint rule, with the heat as in advance_electric().
     *
     * With M the mass matrix of the edges without epsilon, M_mu that of the faces and C the curl, E* at the mean of the ends
     * solves (M / C_EE + dt/2 C^T M_mu C) E* = C^T M_mu (B + dt b / 2) (ImplicitField), and is zero on the conducting walls. The heat of an
     * edge is dt E* . dH.
     */
    void advance_magnetic(State& x, const declib::Form& source, Real dt) const;
    /// @brief Conduction alone, exactly, without a source: D decays as exp(-sigma dt / eps), and two half steps are one step.
    void advance(State& x, Real dt) const;

private:
    struct Ops;
    struct Step;

    /// Give the vertices the heats @p q (in the layout of s) and conduct heat for @p dt.
    void take_up(State& x, const declib::Form& q, Real dt) const;
    /// The heats of edges and faces (either may be empty) as those of the vertices, in the layout of s.
    [[nodiscard]] declib::Expr share(const declib::Expr& edges, const declib::Expr& faces) const;
    /// The mass matrix of the edges with the weight of heat conduction, and a sparse equivalent, for heat conduction.
    [[nodiscard]] std::pair<declib::OpPtr, declib::OpPtr> heat_mass() const;

    /// The conductivity as a weight for the star @p star, or null for a number.
    [[nodiscard]] declib::MaterialPtr conductivity_weight(const declib::HodgeOptions& star) const;
    /// That of heat conduction.
    [[nodiscard]] declib::MaterialPtr heat_weight(const declib::HodgeOptions& star) const;
    /// The mass matrix M_sigma of the edges with the energy's star. @throws declib::Error where there is none.
    [[nodiscard]] const declib::OpPtr& energy_mass() const;
    /// The tendencies of `temperature: vertices`, before the signs: the terms of s, D (edge layout) and their sums.
    /// @p dHc and @p daB are the curls of H and a_B on the dual faces, in the edge layout; @p yE is the covector of the latter.
    void vertex_terms(const declib::Expr& T, const declib::Expr& E, const declib::Expr& dHc, const declib::Expr& as, const declib::Expr& aD,
                      const declib::Expr& daB, std::vector<declib::Expr>& rs, std::vector<declib::Expr>& rD, declib::Expr& yE) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    bool ottinger_ = false, fourier_ = false, vertices_ = false, potential_ = false;
    Real Cqq_ = 0, Cqj_ = 0, Cjj_ = 0, CHH_ = 0, CEE_ = 0;
    std::optional<MaxwellStars> stars_; // the `hodge_star` block, else the energy's stars
    const Hamiltonian* H_ = nullptr;
    std::size_t iD_ = 0, iB_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
    ScalarNodes stats_; // the entropy production as a scalar graph
    // The coefficients. One that is no number is a weight inside the stars, and C.._ is 1.
    TransportCoefficient heat_, sigma_, magnetization_, polarization_;
    HallConductivity hall_;
    std::unique_ptr<HeatWalls> heat_walls_; // null: adiabatic
    std::size_t iQ_ = 0;                    // Q_w, with heat_walls_
    std::vector<declib::BoundaryRegion> walls_;
    std::size_t variables_ = 0;            // the number of variables
    std::vector<declib::SpacePtr> spaces_;   // their spaces
    mutable std::unique_ptr<Step> step_;     // of advance_electric(), advance_magnetic() and take_up()
};

} // namespace gemina
