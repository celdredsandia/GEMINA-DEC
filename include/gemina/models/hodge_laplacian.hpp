/**
 * @file hodge_laplacian.hpp
 * @brief The Hodge Laplacian model: the heat flow u_t = -(L u - f) and its steady and eigen problems.
 */
#pragma once

#include <memory>
#include <vector>

#include <declib/operators/composed.hpp>

#include "gemina/core/config.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/system/linearizable.hpp"
#include "gemina/system/steady.hpp"
#include "gemina/system/system.hpp"
#include "gemina/variables/variable_set.hpp"

namespace gemina {

/**
 * @brief `hodge-laplacian`: one variable `u`, a 0-form, with
 *        \f$u_t = -(L u - f)\f$, \f$L = \delta d\f$ (the positive Laplacian
 *        \f$-\Delta\f$ on 0-forms).
 *
 * The gradient flow of \f$F[u] = \tfrac12 (du, du) - (f, u)\f$. Run with
 * `steady` for the Poisson problem \f$L u = f\f$, with `eigen` for the
 * spectrum of \f$L\f$ (generalized Hermitian \f$W L v = \lambda W v\f$
 * with the diagonal weights \f$W\f$ of the inner product), or with
 * `timestepping` for the heat equation (implicit methods: the linearization
 * is exact).
 *
 * Model keys: `variables` (`{u: {degree: 0, orientation: straight |
 * twisted}}`; default a straight 0-form) and `source` (`none`, the
 * default; `manufactured`, the initial condition's scalar `source`; or a
 * number). The operator is `declib::hodge_laplacian` of the solved space,
 * a DecLib++ expression with the boundary data as its constant part.
 *
 * Boundaries: every face of a non-periodic axis is `essential` (u
 * prescribed: the initial condition's exact `u`, or zero) or `natural` (the
 * normal derivative prescribed: the initial condition's `grad_u`, or zero),
 * one type per face. A 0-form hosted on the primal complex (a straight
 * 0-form with `grid_mapping: straight-on-primal`) takes both; one hosted on
 * the dual complex takes `essential` faces only.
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
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] bool constrained() const override { return has_essential_dofs_; }
    void constrain(Real t, State& x) const override;
    /// @brief 0: a parabolic model has no wave speed (give `timestepping.dt`).
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    /// @brief `u_min`, `u_max`, `u_norm` (\f$\sqrt{u^T W u}\f$).
    void statistics(Real t, const State& x, StatsRow& row) const override;

    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override;
    [[nodiscard]] LinearizationQuality linearization_quality() const override { return LinearizationQuality::Exact; }
    [[nodiscard]] bool linear() const override;
    [[nodiscard]] bool autonomous() const override { return true; }
    /// @brief The constants, when no face is essential (the Laplacian's kernel).
    [[nodiscard]] declib::NullSpace null_space() const override;

    /// @brief \f$W L u = W f\f$ on the solved space, boundary data in the constant part.
    [[nodiscard]] std::shared_ptr<declib::LinearProblem> steady_problem(Real t) const override;
    /// @brief \f$K = W L\f$ (homogeneous boundary data).
    [[nodiscard]] declib::MultiOpPtr stiffness(Real t) const override;
    /// @brief \f$W\f$, the diagonal of the inner product.
    [[nodiscard]] declib::MultiOpPtr mass(Real t) const override;
    /// @brief The lowest eigenvalues of \f$-\Delta\f$ in the box with the faces' conditions (rectilinear meshes).
    [[nodiscard]] std::vector<Real> exact_eigenvalues(std::size_t count) const override;

    /// @brief The solved space, with the boundary conditions (after initialize()).
    [[nodiscard]] const declib::SpacePtr& space() const noexcept { return V_; }

private:
    void build(const InitialCondition* ic) const;
    [[nodiscard]] declib::MultiForm with_data(const State& x) const;

    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    Config source_;
    std::string path_;
    bool primal_host_ = true, has_essential_dofs_ = false, has_essential_ = false;
    // Built in initialize(), from the initial condition's boundary data and source.
    mutable declib::SpacePtr V_;
    mutable declib::MultiSpacePtr X_;
    mutable std::unique_ptr<declib::Form> f_, w_;
    mutable std::unique_ptr<declib::MultiForm> lin_point_; ///< the state with its data where linearization() holds its Jacobian
    mutable declib::ComposedPtr tendency_, stiffness_affine_;
    mutable declib::OpPtr W_, L_;
    mutable bool flip_ = false; ///< the inner-product weights are negative (an orientation's pairing signs): K and W negated
};

} // namespace gemina
