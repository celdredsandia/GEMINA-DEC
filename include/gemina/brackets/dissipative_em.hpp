/**
 * @file dissipative_em.hpp
 * @brief Dissipative electrodynamics as a metric bracket in Öttinger form.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include "gemina/system/bracket.hpp"

namespace gemina {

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
 * with (., .) the L2 inner product of the force's form space (DecLib++'s
 * diagonal Hodge star) and every force Lambda_k(a, b) antisymmetric in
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
 * the fields evolve independently of T, as in the continuum. The weight of
 * each dof is the diagonal Hodge star |star_ii| times the coefficient over
 * that averaged T. The products and the stars only rescale dofs, so the
 * bracket is assembled from DecLib++'s exterior derivatives and wedge
 * operators and their transposes, and symmetry, degeneracy and positivity
 * hold to round-off. The tendency of a variable x_v is
 * sigma_v (L_v^T W L g), with sigma_v the pairing signs of its space.
 *
 * **Walls.** On non-periodic axes the walls are perfect electric
 * conductors (the `maxwell` Hamiltonian) and adiabatic: no edge crosses the
 * boundary, so no heat leaves. Ohmic and thermoelectric fluxes get zero
 * weight on the wall edges, where tangential E vanishes, and so does
 * polarization relaxation on the dual faces of those edges, so tangential
 * E + E* stays zero.
 *
 * **Coefficients** (nonnegative scalars, default 0): `heat_conduction`
 * C_qq, `thermoelectric` C_qj, `conductivity` C_jj,
 * `magnetization_relaxation` C_HH, `polarization_relaxation` C_EE. `coefficients`:
 * - `hat` (default): the coefficients are the hatted C of the
 *   electrodynamics notes, used as given.
 * - `ottinger`: Öttinger's coefficients, hatted with the local temperature:
 *   C_qq / T^3, -C_qj / T^2, C_jj / T, C_HH / T, C_EE / T.
 *
 * Needs the `maxwell` Hamiltonian with an `internal_energy` (the entropy
 * density s and its temperature) and the `total-entropy` of s.
 *
 * Statistics: `entropy_production` (S, S) = <dS, M dS>.
 */
class DissipativeEM final : public MetricBracket {
public:
    /// @brief Build from the bracket block. @throws ConfigError on bad keys or values.
    DissipativeEM(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~DissipativeEM() override;

    [[nodiscard]] std::string name() const override { return "dissipative-em"; }
    void bind(const VariableSet& vars, const Hamiltonian& H) override;
    void prepare(const State& x, const Gradient& dH, const State& poisson) const override;
    void apply(const State& x, const Gradient& dH, const Gradient& dS, State& xdot) const override;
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

private:
    struct Ops;
    /// The forces of the gradient @p a into the Ops force scratch.
    void forces(const Gradient& a) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    bool ottinger_ = false;
    Real Cqq_ = 0, Cqj_ = 0, Cjj_ = 0, CHH_ = 0, CEE_ = 0;
    const Hamiltonian* H_ = nullptr;
    const VariableSet* vars_ = nullptr;
    std::size_t iD_ = 0, iB_ = 0, is_ = 0;
    std::unique_ptr<Ops> ops_;
};

} // namespace gemina
