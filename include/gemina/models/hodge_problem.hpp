/**
 * @file hodge_problem.hpp
 * @brief The discrete Hodge Laplacian of the `hodge-laplacian` model: boundary-condition plan, spaces with
 *        their traces, inner-product weights, harmonic forms and the primal and mixed operators.
 *
 * Ported from HodgeLaplacianDEC (`bc_translator`, `discrete_problem`, `assembly`).
 *
 * **Boundary conditions.** An essential face prescribes \f$\mathrm{tr}\,u\f$
 * and \f$\mathrm{tr}\,\delta u\f$, a natural face \f$\mathrm{tr}\star u\f$
 * and \f$\mathrm{tr}\star du\f$. DecLib++ imposes them in one of three ways,
 * depending on the complex that hosts the form:
 *
 * | Host | essential | natural |
 * |---|---|---|
 * | primal | HodgeMechanism::EssentialDofs | HodgeMechanism::ImplicitNatural |
 * | dual | HodgeMechanism::DualBoundaryCells | none: solve for \f$\star u\f$ |
 *
 * For the last cell the problem is solved for \f$v = \star u\f$, a form of
 * degree \f$n-k\f$ and the opposite orientation, hosted on the primal
 * complex, with every face's type swapped (\f$\star\f$ commutes with the
 * Laplacian and swaps essential and natural conditions).
 *
 * **Weights.** \f$W_j\f$ is the diagonal of the \f$L^2\f$ inner product on
 * \f$j\f$-forms: the pairing signs times the diagonal Hodge star. With
 * \f$D_j\f$ the matrix of \f$d\f$, \f$\delta_{j+1} = W_j^{-1} D_j^T W_{j+1}\f$.
 *
 * **Other Hodge stars.** With a star that is not diagonal, the symmetric mass
 * matrices \f$M_j\f$ of the star (mass_matrix()) take the place of \f$W_j\f$ in
 * the inner products and in the mixed operator, whose blocks need no inverse of
 * them. 0-forms keep the primal operator \f$D_0^T M_1 D_0\f$; for \f$k \ge 1\f$ only
 * the mixed one exists. The solved form must be hosted on the primal complex.
 *
 * **Natural data.** Integration by parts leaves \f$\int_F W_i \wedge \star_w u\f$ and
 * \f$\int_F W_i \wedge \star_w du\f$ over each natural face \f$F\f$, with \f$W_i\f$ the basis
 * of the star in use, the diagonal one included: low_load() and load(). The operators,
 * the heat flow and the residuals all take them from there.
 *
 * **Operators.** The primal operator is \f$K = W_k L\f$, either as
 * \f$W_k\f$ times declib::hodge_laplacian() (HodgePrimalOperator::DecLib) or
 * as the product \f$W_k D_{k-1} P W_{k-1}^{-1} D_{k-1}^T W_k + D_k^T W_{k+1}
 * D_k\f$ (HodgePrimalOperator::Composed; \f$P\f$ zeroes the essential values
 * of \f$\sigma\f$). The mixed operator acts on \f$(\sigma, u)\f$ with
 * \f$\sigma = \delta u\f$:
 * \f$\begin{pmatrix} -W_{k-1} & D_{k-1}^T W_k \\ W_k D_{k-1} & D_k^T W_{k+1} D_k \end{pmatrix}\f$,
 * symmetric indefinite; eliminating \f$\sigma\f$ gives \f$K\f$ exactly.
 * The affine versions carry the boundary data of the spaces' conditions as
 * their constant part.
 */
#pragma once

#include <array>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include <declib/forms/form.hpp>
#include <declib/forms/multi_form.hpp>
#include <declib/operators/composed.hpp>
#include <declib/operators/multi_operator.hpp>
#include <declib/solvers/linear_solver.hpp>

#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/hodge_options.hpp"
#include "gemina/ic/manufactured_form.hpp"
#include "gemina/models/hodge_coefficients.hpp"

namespace gemina {

/// @brief How one face's condition is imposed on the solved form.
enum class HodgeMechanism {
    EssentialDofs,    ///< Constrained boundary values of a primal-hosted form (FormSpace::with_essential).
    ImplicitNatural,  ///< A free primal-hosted form; data of \f$\star u\f$ and \f$\star du\f$ in boundary integrals.
    DualBoundaryCells ///< Values of a dual-hosted form on the extended dual boundary cells (its tangential trace).
};

/// @brief Short name (`essential dofs`, `implicit natural`, `dual boundary cells`).
[[nodiscard]] std::string to_string(HodgeMechanism m);

/// @brief The two ways of building the primal operator.
enum class HodgePrimalOperator {
    DecLib,  ///< \f$W_k\f$ times declib::hodge_laplacian().
    Composed ///< The product of \f$D_j\f$ and \f$W_j\f$.
};

/// @brief How the conditions of one face are imposed.
struct HodgeFacePlan {
    int axis = 0, side = 0;           ///< The face.
    declib::BoundaryRegion region = declib::BoundaryRegion::all(); ///< Where it is.
    BoundaryType requested{};         ///< The condition on \f$u\f$.
    BoundaryType imposed{};           ///< The condition on the solved form (swapped on the Hodge-dual route).
    HodgeMechanism mechanism{};       ///< How it is imposed.
};

/// @brief How the conditions of a problem are imposed.
struct HodgePlan {
    declib::FormType requested_type;  ///< Type of \f$u\f$.
    declib::FormType solve_type;      ///< Type of the solved form: \f$u\f$, or \f$\star u\f$ on the Hodge-dual route.
    bool requested_primal = true;     ///< \f$u\f$ is hosted on the primal complex.
    bool primal = true;               ///< The solved form is hosted on the primal complex.
    bool hodge_dual = false;          ///< Solved for \f$\star u\f$.
    std::vector<HodgeFacePlan> faces; ///< One per face of a non-periodic axis.

    /// @brief Decide for @p type on @p ctx's mesh (every non-periodic face essential or natural).
    [[nodiscard]] static HodgePlan make(const DecContext& ctx, const declib::FormType& type);
    /// @brief True if some face uses @p m.
    [[nodiscard]] bool uses(HodgeMechanism m) const;
    /// @brief Multi-line description, for logs.
    [[nodiscard]] std::string describe() const;
};

/// @brief The diagonal of the inner product on @p space: pairing signs times the diagonal star (of
///        @p material, when given).
[[nodiscard]] declib::Form inner_product_weights(const declib::SpacePtr& space, declib::MaterialPtr material = nullptr);

/// @brief \f$\sum_i w_i a_i b_i\f$.
[[nodiscard]] Real weighted_dot(const declib::Form& w, const declib::Form& a, const declib::Form& b);

/**
 * @brief The discrete problem: spaces with the boundary data of an exact solution (or zero data),
 *        weights, the projected source and solution, the harmonic forms and the operators.
 */
class HodgeProblem {
public:
    /**
     * @brief Build for @p type on @p ctx's mesh.
     * @param exact_u The exact \f$u\f$ (its traces become the boundary data and \f$L_w u\f$ the
     *        source); without it every trace is zero.
     * @param coefficients The material coefficients (none: all weights 1). With coefficients that are not
     *        smooth (layers, steps, checkpoints) only \f$\mathrm{tr}\,u\f$ is taken from @p exact_u; the
     *        other traces and the source are zero.
     * @param star The Hodge star of the inner products.
     *        For a solved form on the dual complex it takes the metric on that complex
     *        (on_solved_complex()).
     * @throws Error for the high-order variants with a solved form on the dual complex, and for the `pam` and `full` stars
     *         with nonzero natural data.
     */
    HodgeProblem(std::shared_ptr<const DecContext> ctx, const declib::FormType& type,
                 const std::optional<ManufacturedForm>& exact_u, const HodgeCoefficients& coefficients = {},
                 const declib::HodgeOptions& star = {});
    ~HodgeProblem();
    HodgeProblem(const HodgeProblem&) = delete;
    HodgeProblem& operator=(const HodgeProblem&) = delete;

    [[nodiscard]] const DecContext& context() const noexcept { return *ctx_; }
    [[nodiscard]] const HodgePlan& plan() const noexcept { return plan_; }
    [[nodiscard]] int dimension() const noexcept { return n_; }
    /// @brief Degree of the solved form.
    [[nodiscard]] int degree() const noexcept { return k_; }
    /// @brief The exact solved form (\f$u\f$, or \f$\star u\f$), when known.
    [[nodiscard]] const std::optional<ManufacturedForm>& exact() const noexcept { return exact_; }
    /// @brief The per-axis conditions on the solved form.
    [[nodiscard]] const std::vector<AxisBoundary>& solve_boundary() const noexcept { return solve_boundary_; }

    /// @brief The solved space with its conditions (carrying the exact traces). A dual-hosted form with a star that is
    ///        not diagonal has none: its traces are in low_load() and load().
    [[nodiscard]] const declib::SpacePtr& space() const noexcept { return V_; }
    /// @brief The solved space without conditions.
    [[nodiscard]] const declib::SpacePtr& plain_space() const noexcept { return V0_; }
    /// @brief The solved space with homogeneous conditions on the essential dofs only (eigenproblems).
    [[nodiscard]] const declib::SpacePtr& homogeneous_space() const noexcept { return Vh_; }
    /// @brief Degree \f$k-1\f$ (null for \f$k = 0\f$).
    [[nodiscard]] const declib::SpacePtr& low_space() const noexcept { return V_low_; }
    /// @brief The space of \f$\sigma = \delta u\f$: low_space() with the conditions carrying \f$\mathrm{tr}\,\delta u\f$.
    [[nodiscard]] const declib::SpacePtr& sigma_space() const noexcept { return V_sigma_; }
    /// @brief Degree \f$k+1\f$ (null for \f$k = n\f$).
    [[nodiscard]] const declib::SpacePtr& high_space() const noexcept { return V_high_; }

    /// @brief The continuum weights \f$w_j\f$ of the solved form.
    [[nodiscard]] const HodgeWeights& coefficient_weights() const noexcept { return *weights_; }
    /// @brief Their DecLib++ materials (empty without coefficients).
    [[nodiscard]] const declib::MaterialSet& materials() const noexcept { return materials_; }
    /// @brief The exact solved form with its weighted quantities (needs exact()).
    [[nodiscard]] WeightedForm weighted_exact() const;
    /// @brief True if the exact traces of \f$\delta_w u\f$, \f$\star_w u\f$, \f$\star_w du\f$ and the source are known
    ///        (an exact solution and smooth coefficients).
    [[nodiscard]] bool weighted_data() const noexcept { return data_; }

    /// @brief True for the diagonal star, whose mass matrices are the weights().
    [[nodiscard]] bool diagonal_star() const noexcept { return star_.is_diagonal(); }
    /// @brief @p star with its sparse direction on the complex of the solved form, so that the mass matrices of a
    ///        dual-hosted form are sparse. @throws Error for the high-order variants on the dual complex.
    [[nodiscard]] declib::HodgeOptions on_solved_complex(declib::HodgeOptions star) const;
    /// @brief Write the integrals of @p omega over the dual boundary cells into @p x, as the star reads them. Nothing on
    ///        the primal complex, without walls and for n-forms.
    void set_wall_values(declib::Form& x, const declib::FormFunction& omega) const;
    /// @brief The mass matrix \f$M_j\f$ on the forms of degree \f$j = k-1, k, k+1\f$, on @p space of that degree (its
    ///        plain space when null).
    [[nodiscard]] declib::OpPtr mass_operator(int j, declib::SpacePtr space = nullptr) const;
    /// @brief \f$a^T M_j b\f$, the inner product of two \f$j\f$-forms.
    [[nodiscard]] Real inner(int j, const declib::Form& a, const declib::Form& b) const;
    /// @brief The norm \f$\sqrt{a^T M_j a}\f$ squared.
    [[nodiscard]] Real norm2(int j, const declib::Form& a) const { return inner(j, a, a); }

    /// @brief The diagonal of \f$M_k\f$ (positive): the weights \f$W_k\f$ of the diagonal star.
    [[nodiscard]] const declib::Form& weights() const { return *w_; }
    [[nodiscard]] const declib::Form* low_weights() const { return w_low_.get(); }
    [[nodiscard]] const declib::Form* high_weights() const { return w_high_.get(); }
    /// @brief \f$\Delta u\f$ projected (zero without an exact solution).
    [[nodiscard]] const declib::Form& source() const { return *source_; }
    /// @brief The exact solved form projected (zero without one).
    [[nodiscard]] const declib::Form& solution() const { return *solution_; }
    /// @brief The discrete harmonic forms, \f$W\f$-orthonormal.
    [[nodiscard]] const std::vector<declib::Form>& harmonic() const noexcept { return harmonic_; }
    /// @brief The harmonic forms as a null space on the solved space.
    [[nodiscard]] declib::NullSpace harmonic_null_space() const;

    /// @brief Replace the harmonic part of @p x by that of the exact solution (zero without one).
    void fix_harmonic_part(declib::Form& x) const;
    /// @brief The discrete \f$\delta u\f$ of a solution @p x, with the boundary data (needs \f$k \ge 1\f$).
    [[nodiscard]] declib::Form codifferential_of(const declib::Form& x) const;
    /// @brief The discrete \f$du\f$ of a solution @p x, with the declared trace of a dual-hosted form (needs \f$k < n\f$).
    [[nodiscard]] declib::Form derivative_of(const declib::Form& x) const;

    /// @brief The natural data of \f$\star u\f$: \f$\int W_i \wedge \star_w u\f$ over the natural faces with the
    ///        \f$(k-1)\f$-basis of the star (declib::natural_load), so that \f$M_{k-1}\,\delta u = D^T M_k u\f$ minus
    ///        it. Of a dual-hosted form with a star that is not diagonal: what the wall values of \f$u\f$ and
    ///        \f$\delta u\f$ add. Null without such data.
    [[nodiscard]] const declib::Form* low_load() const { return low_load_.get(); }
    /// @brief The natural data of \f$\star du\f$, likewise: \f$M_k\,\delta du = D^T M_{k+1} D u\f$ minus it.
    [[nodiscard]] const declib::Form* load() const { return load_.get(); }
    /// @brief What the natural data add to \f$\delta u\f$ with the diagonal star (zero without them).
    [[nodiscard]] declib::Form codifferential_data() const;
    /// @brief What the natural data add to \f$\delta du\f$ with the diagonal star (zero without them).
    [[nodiscard]] declib::Form codifferential_of_derivative_data() const;
    /// @brief What the natural data add to \f$L u\f$ with the diagonal star (zero without them).
    [[nodiscard]] declib::Form laplacian_data() const;

    /// @brief The diagonal operator of @p w on @p space, times @p scale.
    [[nodiscard]] static declib::OpPtr weight_operator(const declib::SpacePtr& space, const declib::Form& w, Real scale = 1);

    /// @brief \f$K = W_k L\f$ on @p U (the solved space when null), without boundary data. A star that is not
    ///        diagonal has it for 0-forms only (\f$D^T M_1 D\f$, whatever @p op).
    [[nodiscard]] declib::OpPtr primal_operator(HodgePrimalOperator op, declib::SpacePtr U = nullptr) const;
    /// @brief \f$u \mapsto W_k L u\f$ with the boundary data: affine, linear part primal_operator().
    [[nodiscard]] declib::ComposedPtr primal_affine_operator(HodgePrimalOperator op) const;
    /// @brief The space of \f$(\sigma, u)\f$ (components `sigma`, `u`); @p homogeneous: zero data. Needs \f$k \ge 1\f$.
    [[nodiscard]] declib::MultiSpacePtr mixed_space(bool homogeneous = false) const;
    /// @brief The mixed block operator on mixed_space(@p homogeneous).
    [[nodiscard]] declib::MultiOpPtr mixed_operator(bool homogeneous = false) const;
    /// @brief The mixed operator with the boundary data, on mixed_space(): affine, linear part mixed_operator().
    [[nodiscard]] declib::ComposedPtr mixed_affine_operator() const;
    /// @brief The mixed mass \f$\mathrm{diag}(0, W_k)\f$ on mixed_space(true).
    [[nodiscard]] declib::MultiOpPtr mixed_mass() const;
    /**
     * @brief The mixed equations for the iterative solver, on mixed_space(), with a star that is not diagonal:
     *        \f$\begin{pmatrix} M_{k-1} & -D^T M_k \\ M_k D & D^T M_{k+1} D \end{pmatrix}\f$, mixed_operator() with
     *        its first row negated, so that both diagonal blocks are positive.
     */
    [[nodiscard]] declib::MultiOpPtr mixed_positive_operator() const;
    /// @brief The Schur complement of mixed_positive_operator() with \f$\mathrm{diag}(M_{k-1})\f$ in place of
    ///        \f$M_{k-1}\f$, a sparse preconditioner. With harmonic forms it is shifted by a small multiple of
    ///        \f$M_k\f$, so that it is positive definite. @p star: build it from the mass matrices of that star
    ///        instead of the problem's.
    [[nodiscard]] declib::OpPtr lumped_schur_complement(const std::optional<declib::HodgeOptions>& star = {}) const;
    /// @brief \f$D^T M_1 D\f$ on 0-forms with the mass matrix of @p star, a preconditioner of primal_operator().
    [[nodiscard]] declib::OpPtr primal_preconditioner(const declib::HodgeOptions& star) const;

private:
    [[nodiscard]] const declib::Form& level_weights(int j) const;
    void make_weighted_harmonic(declib::Form& h) const;
    void make_dual_loads(const WeightedForm& we);

    std::shared_ptr<const DecContext> ctx_;
    HodgePlan plan_;
    int n_ = 0, k_ = 0;
    std::optional<ManufacturedForm> exact_;
    std::shared_ptr<const HodgeWeights> weights_;
    declib::MaterialSet materials_;
    declib::HodgeOptions star_;
    std::array<declib::OpPtr, 3> mass_; // M_{k-1}, M_k, M_{k+1} of a star that is not diagonal
    bool data_ = false;
    std::vector<AxisBoundary> solve_boundary_;
    declib::SpacePtr V_, V_traces_, V0_, Vh_, V_low_, V_sigma_, V_high_;
    std::unique_ptr<declib::Form> w_, w_low_, w_high_, p_low_, source_, solution_;
    std::unique_ptr<declib::Form> low_load_, load_; // the natural data of *u and *du (null without them)
    std::vector<declib::Form> harmonic_;
};

} // namespace gemina
