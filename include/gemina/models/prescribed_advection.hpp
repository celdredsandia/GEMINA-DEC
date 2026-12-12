/**
 * @file prescribed_advection.hpp
 * @brief Tracers advected by a prescribed velocity, the simplest model that exercises the whole stack.
 */
#pragma once

#include <array>
#include <functional>
#include <optional>
#include <memory>
#include <vector>

#include "gemina/discrete/form_measures.hpp"
#include "gemina/ic/form_fields.hpp"
#include "gemina/models/velocity_fields.hpp"
#include "gemina/system/linearizable.hpp"

namespace gemina {

/**
 * @brief Build an ExtrusionScheme from a `transport` block.
 *
 * Keys: `reconstruction` (`centered`, `upwind`, `weno3`, `weno5`; default
 * `upwind`), `velocity_order` (2, 4, 6), `weno_epsilon`, `upwind_switch`
 * (`sign`, `tanh`, `algebraic`) and `switch_width`.
 */
[[nodiscard]] std::shared_ptr<const declib::ExtrusionScheme> make_transport_scheme(const Config& transport);

/**
 * @brief `prescribed-advection`: \f$\partial_t \alpha = -L_X \alpha\f$ for each advected form, with a
 *        prescribed velocity \f$X\f$.
 *
 * Each variable is a k-form of any degree \f$0 \le k \le n\f$, scalar or
 * valued in a trivial, tangent or cotangent bundle, advected by DecLib++'s
 * LieDerivative (with the fiber term of the bundle). The tendency is one
 * DecLib++ expression graph (a ComposedOperator with one argument and one
 * output per variable): rhs() applies it and linearization() is its
 * Jacobian, formed by the chain rule over the graph. For densities (twisted
 * n-forms) \f$L_X q = d\, i_X q\f$ is a flux divergence, so the total mass is
 * conserved to round-off on periodic grids for every reconstruction.
 *
 * The velocity comes from a small registry (make_velocity(): `uniform`,
 * `solid-body`, `vortex`, `deformation`, `compressible`), discretized as a
 * flux (a twisted (n-1)-form, `representation: flux`, the default) or as a
 * straight vector-valued 0-form (`representation: vector`). A time-dependent
 * velocity is discretized again at each time rhs() and linearization() are
 * called with.
 *
 * **Exact solutions** (exact_state()) pull each initial form back by the
 * velocity's inverse flow map and apply the fiber map of the bundle (see
 * pullback()), on periodic grids, at the times where the flow map is known
 * (every time for `uniform`, `solid-body` and `vortex`, multiples of the
 * period for `deformation` and `compressible`).
 *
 * The linearization is exact for the centered and upwind reconstructions
 * and for the differentiable WENO schemes, and a Picard linearization (WENO
 * weights frozen at the state) otherwise.
 *
 * YAML (`model` block):
 * ```yaml
 * type: prescribed-advection
 * velocity: {type: vortex, representation: flux}   # keys of the field inline, see make_velocity()
 * transport: {reconstruction: weno5, velocity_order: 4}
 * variables:
 *   tracers:
 *     - {name: q, degree: 2, orientation: twisted}  # a density
 *     - {name: a, degree: 1, bundle: cotangent}      # bundle: scalar | trivial (with rank) | tangent | cotangent
 * ```
 * Tracer keys: `name`, `degree` (default n), `orientation` (default twisted
 * for degree n, straight otherwise), `bundle` (default scalar), `rank` (trivial
 * bundles, default 1), `fiber_orientation` (cotangent bundles, default straight).
 *
 * Statistics per variable: `mass_<var>` (degree n), `min_<var>`, `max_<var>`
 * and `norm2_<var>` of the coefficients; on rectilinear meshes also
 * `energy_<var>` (\f$\tfrac12 \|\alpha\|_2^2\f$, see FormMeasures) and, for
 * scalar and trivial bundles of degree 0, and of degree n in divergence-free
 * flows, `undershoot_<var>` and `overshoot_<var>`: how far the densities of
 * any fiber component fall below or rise above that component's initial
 * range (0 if they do not).
 */
class PrescribedAdvection final : public System, public LinearizableSystem {
public:
    /// @brief Build from the `model` block.
    PrescribedAdvection(std::shared_ptr<const DecContext> ctx, const Config& model);
    ~PrescribedAdvection() override;

    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    [[nodiscard]] bool exact_at_some_times_only() const override;
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override;
    [[nodiscard]] LinearizationQuality linearization_quality() const override;
    [[nodiscard]] bool linear() const override;
    [[nodiscard]] bool autonomous() const override;

    /// @brief The discrete velocity X (a flux or a vector 0-form), at the last time it was set.
    [[nodiscard]] const declib::Form& velocity_form() const noexcept { return *X_; }
    /// @brief The prescribed velocity field.
    [[nodiscard]] const VelocityField& velocity() const noexcept { return *velocity_; }
    /// @brief The tendency \f$-L_X\f$ of every variable, as one expression graph.
    [[nodiscard]] const declib::ComposedOperator& tendency() const noexcept { return *tendency_; }

private:
    /// Discretize X at @p t (a time-dependent velocity only).
    void set_time(Real t) const;
    /// The initial profile of variable @p i, from form() or scalar() of @p ic; the order of its quadrature.
    [[nodiscard]] std::optional<FormProfile> profile(const InitialCondition& ic, std::size_t i, int& quad_order) const;

    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    std::unique_ptr<VelocityField> velocity_;
    declib::FieldKind velocity_kind_ = declib::FieldKind::NMinusOneForm;
    std::unique_ptr<declib::Form> X_;
    mutable Real t_X_ = 0;
    std::vector<std::shared_ptr<const declib::LieDerivative>> lie_;
    declib::ComposedPtr tendency_;
    std::vector<std::string> field_paths_;
    // Statistics: measures per variable (rectilinear meshes), reference bounds of the densities.
    std::vector<std::unique_ptr<FormMeasures>> measures_;
    std::vector<bool> bounded_;
    mutable std::vector<std::vector<Real>> min0_, max0_;
};

} // namespace gemina
