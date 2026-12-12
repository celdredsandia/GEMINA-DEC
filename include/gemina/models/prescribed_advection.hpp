/**
 * @file prescribed_advection.hpp
 * @brief Tracers advected by a prescribed velocity, the simplest model that exercises the whole stack.
 */
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <vector>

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
 * @brief `prescribed-advection`: q_t = -L_X q for each tracer q, with a fixed vector field X.
 *
 * The velocity is the flux X (a twisted (n-1)-form) of a prescribed vector
 * field u, and each tracer is advected by DecLib++'s LieDerivative. For
 * densities (twisted n-forms) L_X q = d i_X q is a flux divergence, so the
 * total mass of each density is conserved to round-off on periodic grids for
 * every reconstruction.
 *
 * The model is a LinearizableSystem, so the implicit integrators step it:
 * the linearization is -L_X's Jacobian for each tracer (block diagonal). It
 * is exact for the centered and upwind reconstructions, for which the
 * tendency is linear, and a Picard linearization (WENO weights frozen at the
 * state) for WENO and bound-limited reconstructions.
 *
 * YAML (`model` block):
 * ```yaml
 * type: prescribed-advection
 * velocity: {type: uniform, value: [1.0, 0.5]}       # or solid-body (2D): angular_velocity, center
 * transport: {reconstruction: weno5, velocity_order: 4}
 * variables:
 *   tracers:
 *     - {name: q, degree: 2, orientation: twisted}   # degree n (density) or 0 (mixing ratio)
 * ```
 */
class PrescribedAdvection final : public System, public LinearizableSystem {
public:
    /// @brief Build from the `model` block.
    PrescribedAdvection(std::shared_ptr<const DecContext> ctx, const Config& model);

    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override;
    [[nodiscard]] LinearizationQuality linearization_quality() const override;
    [[nodiscard]] bool linear() const override;
    [[nodiscard]] bool autonomous() const override { return true; }

    /// @brief The flux X.
    [[nodiscard]] const declib::Form& flux() const noexcept { return *X_; }

private:
    using VectorField = std::function<void(std::span<const Real>, std::span<Scalar>)>;

    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    std::string velocity_type_;
    std::vector<Real> uniform_;     // uniform velocity
    Real omega_ = 0;                // solid-body angular velocity
    std::vector<Real> center_;      // solid-body centre
    std::unique_ptr<declib::Form> X_;
    std::vector<std::shared_ptr<const declib::LieDerivative>> lie_;
    std::vector<std::string> field_paths_;
};

} // namespace gemina
