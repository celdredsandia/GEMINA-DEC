/**
 * @file hodge_laplacian.hpp
 * @brief The Hodge Laplacian model: the heat flow u_t = -(L u - f) of a k-form and its steady and eigen problems.
 */
#pragma once

#include <memory>
#include <vector>

#include <declib/operators/composed.hpp>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/form_measures.hpp"
#include "gemina/discrete/hodge_measures.hpp"
#include "gemina/models/hodge_problem.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/steady.hpp"
#include "gemina/system/system.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief `hodge-laplacian`: a \f$k\f$-form \f$u\f$ with
 *        \f$u_t = -(L u - f)\f$, \f$L = d\delta + \delta d\f$ the positive
 *        Hodge Laplacian.
 *
 * The gradient flow of \f$F[u] = \tfrac12 (du, du) + \tfrac12 (\delta u,
 * \delta u) - (f, u)\f$. Run with `steady` for the source problem
 * \f$L u = f\f$, with `eigen` for the spectrum of \f$L\f$ (generalized
 * Hermitian \f$K v = \lambda W v\f$ with the diagonal weights \f$W\f$ of the
 * inner product), or with `timestepping` for the heat equation (implicit
 * methods: the linearization is exact).
 *
 * Model keys:
 *
 * - `variables`: `{u: {degree, orientation}}`, any degree \f$0 \le k \le n\f$,
 *   `straight` or `twisted` (default a straight 0-form);
 * - `source`: `none` (the default), `manufactured` (\f$\Delta u\f$ of the
 *   initial condition's manufactured_form(), as `hodge-manufactured` gives)
 *   or a number (0-forms only);
 * - `formulation`: `primal` (the default; unknown \f$u\f$) or `mixed`
 *   (unknowns \f$(\sigma, u)\f$ with \f$\sigma = \delta u\f$, \f$k \ge 1\f$,
 *   steady and eigen runs only);
 * - `primal_operator`: `declib` (the default; declib::hodge_laplacian()) or
 *   `composed` (the product of \f$d\f$ and the weights), for steady and eigen
 *   runs of the primal formulation;
 * - `coefficients`: material coefficients (HodgeCoefficients): `physics` names them, and each weights
 *   the inner product of one degree, so \f$L\f$ becomes
 *   \f$L_w = w_k^{-1}\delta(w_{k+1} d\,\cdot) + d(w_{k-1}^{-1}\delta(w_k\,\cdot))\f$ (see
 *   HodgeWeights). A manufactured source needs smooth coefficients (constants and `sine` profiles).
 *
 * - `hodge_star`: the Hodge star of every inner product (read_hodge_options()); the diagonal star
 *   without it. Other stars are for steady and eigen runs of forms on the primal complex and need
 *   `formulation: mixed` for \f$k \ge 1\f$.
 * - `measures`: `{common_norm, wall_layer}` (a map, may be empty; off without it), extra output for comparing Hodge
 *   stars. `common_norm` is a `hodge_star` block (default `{scheme: galerkin, order: 6}`), whose mass matrix without
 *   coefficients measures the errors against an exact solution, whatever star solved the problem (CommonNorm);
 *   `wall_layer` (0 to 0.5, default 0: off) splits them. Eigen runs get describe_modes(). It needs a solved form
 *   hosted on the primal complex.
 *
 * Boundaries: every face of a non-periodic axis is `essential`
 * (\f$\mathrm{tr}\,u\f$ and \f$\mathrm{tr}\,\delta u\f$ prescribed) or
 * `natural` (\f$\mathrm{tr}\star u\f$ and \f$\mathrm{tr}\star du\f$), with the
 * data of the initial condition's manufactured form, or zero. See
 * HodgePlan for how each is imposed: a form hosted on the dual complex with
 * a natural face is solved for \f$\star u\f$, and its variable is `star_u`
 * (the de Rham projection of \f$\star u\f$, degree \f$n-k\f$, the opposite
 * orientation).
 *
 * The harmonic forms (constant forms \f$dx^A\f$ that the faces allow) are the
 * kernel of \f$L\f$: a steady solution's harmonic part is that of the
 * manufactured solution, or zero.
 */
class HodgeLaplacian final : public System,
                             public LinearizableSystem,
                             public SteadySystem,
                             public SymmetricSystem {
public:
    /// @brief Build from the `model` block. @throws ConfigError for bad keys, boundaries or variables.
    HodgeLaplacian(std::shared_ptr<const DecContext> ctx, const Config& model);
    ~HodgeLaplacian() override;

    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    /// @brief Primal: \f$f - L u\f$; mixed: the residuals \f$\delta u - \sigma\f$ and \f$f - d\sigma - \delta d u\f$.
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] bool constrained() const override;
    void constrain(Real t, State& x) const override;
    /// @brief 0: a parabolic model has no wave speed (give `timestepping.dt`).
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    /**
     * @brief `<u>_min`, `<u>_max`, `<u>_norm` (\f$\sqrt{u^T W u}\f$) of the solved form `<u>` (`u`
     *        or `star_u`), and with a manufactured source its errors: `error_weighted_<u>` (relative,
     *        in the \f$W\f$ norm), `error_max_<u>` (relative, largest value), and the relative
     *        \f$W\f$-norm errors `error_du` (\f$k < n\f$) and `error_delta_u` (\f$k > 0\f$) of its
     *        derivative and codifferential.
     */
    void statistics(Real t, const State& x, StatsRow& row) const override;
    /// @brief True: the measures and stars come from the grid.
    [[nodiscard]] bool supports_layouts() const override { return true; }
    /// @brief The mixed formulation and stars that are not diagonal have no time stepping.
    void check_run_kind(const std::string& kind, const Config& config) const override;

    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override;
    [[nodiscard]] LinearizationQuality linearization_quality() const override { return LinearizationQuality::Exact; }
    [[nodiscard]] bool linear() const override;
    [[nodiscard]] bool autonomous() const override { return true; }
    /// @brief The harmonic forms (primal formulation).
    [[nodiscard]] declib::NullSpace null_space() const override;

    /// @brief \f$K u = W f\f$ (primal) or the mixed system, boundary data in the constant part.
    [[nodiscard]] std::shared_ptr<declib::LinearProblem> steady_problem(Real t) const override;
    /// @brief CG with algebraic multigrid (primal); FGMRES with the exact Schur complement (mixed); with a
    ///        star that is not diagonal its matrix-free form, preconditioned by multigrid on
    ///        HodgeProblem::lumped_schur_complement().
    void steady_solver_options(declib::LinearSolverOptions& options) const override;
    /// @brief set_auxiliary_space_preconditioner(), for `preconditioner: auxiliary-space`.
    void steady_solver_setup(KSP ksp) const override;
    /// @brief Set the harmonic part to the manufactured solution's (or zero).
    void steady_solution(Real t, State& x) const override;
    /// @brief \f$K\f$ (primal) or the mixed block operator, homogeneous conditions.
    [[nodiscard]] declib::MultiOpPtr stiffness(Real t) const override;
    /// @brief \f$W\f$, or \f$\mathrm{diag}(0, W)\f$ for the mixed formulation.
    [[nodiscard]] declib::MultiOpPtr mass(Real t) const override;
    /// @brief The exact eigenvalues of \f$L_w\f$ on \f$k\f$-forms (exact_spectrum(); none
    ///        for coefficients that are not scalar constants, and for constants off the box).
    [[nodiscard]] std::vector<Real> exact_eigenvalues(std::size_t count, Real target) const override;
    /**
     * @brief With `measures`: `kind` (0 harmonic, 1 exact, 2 coexact), `coexact_share` (\f$\|Du\|^2/\lambda\f$ of a
     *        normalized mode: 0 or 1 up to the solver's tolerance) and, where the exact modes are known, `angle` (the
     *        largest angle in radians between a computed eigenspace and the projected exact one; NaN for an eigenspace
     *        that is not complete). Copies of an eigenvalue that mix the two kinds are separated.
     */
    [[nodiscard]] std::vector<std::pair<std::string, std::vector<double>>>
    describe_modes(const std::vector<Real>& values, Real target, std::vector<State>& modes) const override;
    [[nodiscard]] PetscInt mode_count() const override;
    /// @brief `coefficient_<name>` per coefficient: its value at the centre of every primal n-cell (a
    ///        0-form on the dual complex, rank n for a diagonal tensor), not inverted.
    [[nodiscard]] std::vector<std::pair<std::string, declib::Form>> static_fields() const override;
    /// @brief The material coefficients.
    [[nodiscard]] const HodgeCoefficients& coefficients() const noexcept { return coefficients_; }

    /// @brief How the conditions are imposed.
    [[nodiscard]] const HodgePlan& plan() const noexcept { return plan_; }
    /// @brief The discrete problem (after initialize()).
    [[nodiscard]] const HodgeProblem& problem() const;
    /// @brief The solved space, with the boundary conditions (after initialize()).
    [[nodiscard]] const declib::SpacePtr& space() const { return problem().space(); }
    /// @brief The Hodge star of the inner products.
    [[nodiscard]] const declib::HodgeOptions& hodge_star() const noexcept { return star_; }
    /// @brief True for `formulation: mixed`.
    [[nodiscard]] bool mixed() const noexcept { return mixed_; }

private:
    void build(const InitialCondition* ic) const;
    void add_common_error(StatsRow& row, const std::string& name, int degree, const declib::Form& e,
                          const declib::Form& exact) const;
    [[nodiscard]] std::vector<ExactMode> exact_box_modes(std::size_t count) const;
    [[nodiscard]] declib::MultiForm with_data(const State& x) const;
    [[nodiscard]] std::size_t iu() const noexcept { return mixed_ ? 1 : 0; }

    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    HodgePlan plan_;
    HodgeCoefficients coefficients_;
    HodgeWeights weights_; ///< of the solved form, for the exact spectra
    Config source_;
    std::string path_, uname_;
    bool mixed_ = false;
    declib::HodgeOptions star_;
    HodgePrimalOperator primal_op_ = HodgePrimalOperator::DecLib;
    bool auxiliary_space_ = false; // set_auxiliary_space_preconditioner() in steady runs, not the Schur complement
    // `measures`: the star of the common norm and the layer of cells at the walls that is measured apart.
    std::optional<declib::HodgeOptions> preconditioner_star_; // the star of the preconditioner of steady runs, unless star_
    std::optional<declib::HodgeOptions> common_star_;
    Real wall_layer_ = 0;
    struct CommonMeasure {
        CommonNorm norm;
        declib::Form interior;
    };
    mutable std::array<std::unique_ptr<CommonMeasure>, 3> common_; // of the degrees k-1, k, k+1
    // Built in initialize(), from the initial condition's boundary data and source.
    mutable std::unique_ptr<HodgeProblem> problem_;
    mutable bool manufactured_ = false;
    mutable declib::MultiSpacePtr X_;
    mutable std::unique_ptr<declib::Form> f_;
    mutable std::unique_ptr<declib::MultiForm> lin_point_; ///< where linearization() holds its Jacobian
    mutable declib::ComposedPtr tendency_;
    mutable std::vector<declib::MultiForm> harmonic_states_;
    /// The heat flow of an eigenform (source none): its exact and coexact parts, projected on the
    /// solved space, and their decay rates.
    struct Decay {
        std::unique_ptr<declib::Form> exact_part, coexact_part;
        Real exact_rate = 0, coexact_rate = 0;
    };
    mutable std::optional<Decay> decay_;
    /// @brief The decaying exact solution at @p t into @p u (needs decay_).
    void decaying_solution(Real t, declib::Form& u) const;
};

} // namespace gemina
