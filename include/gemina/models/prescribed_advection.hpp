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
 * @brief The options of an ExtrusionScheme from a `transport` block.
 *
 * Keys:
 * - `reconstruction`: `centered`, `centered4`, `centered6`, `upwind` (the default
 *   of the brackets; `weno5-z` is that of prescribed-advection),
 *   `weno3`, `weno5` (Jiang and Shu's weights), `weno5-z`, `weno7-z`, `teno6`,
 *   the slope limiters `mc`, `koren` and `superbee`, `mp5`, `ppm`,
 *   `weno5-z-bvd` (WENO5-Z sharpened by THINC-BVD) and `barth-jespersen`
 *   (with `stencil: block`);
 * - `stencil` (`pencil`, `block`), `geometric_carrier`, `velocity_order`
 *   (2, 4, 6), `weno_epsilon` (where the weights scale their epsilon with the
 *   data: `weno3`, `weno5`, and the others on blocks);
 * - `upwind_switch` (`sign`, `tanh`, `algebraic`) and `switch_width`, divided
 *   by @p velocity_size, the size of the caller's unit of velocity
 *   (DecContext::size());
 * - the bound limiters `bound` (`none`, `positive`, `monotone`,
 *   `smooth-extrema`), `bound_kappa`, `ratio_bounds` (`local`, `global`,
 *   `relaxed`, `smooth-extrema`), `ratio_neighbourhood` (`axis`, `star`,
 *   `block`), `ratio_band` and `ratio_relaxation`.
 *
 * @p extra_keys are keys of the block that the caller reads, @p velocity_order and
 * @p reconstruction the defaults of the keys of these names.
 * @throws ConfigError with the path of a key that is unknown or has a bad value.
 */
[[nodiscard]] declib::ExtrusionOptions transport_scheme_options(
    const Config& transport, const std::vector<std::string>& extra_keys = {}, Real velocity_size = 1, int velocity_order = 2,
    const std::string& reconstruction = "upwind");

/// @brief The ExtrusionScheme of transport_scheme_options(). @throws ConfigError also for options that DecLib++ refuses.
[[nodiscard]] std::shared_ptr<const declib::ExtrusionScheme> make_transport_scheme(
    const Config& transport, const std::vector<std::string>& extra_keys = {}, Real velocity_size = 1);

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
 * **Forms of the Lie derivative** (`transport.lie_form`):
 * - `cartan` (default): \f$L_X = d\, i_X + i_X\, d\f$ with any
 *   reconstruction. `fiber_term: adjoint` builds the fiber term of
 *   covector-valued twisted n-forms as the adjoint of the transport term
 *   (declib::LieFiber::Adjoint) instead of from the velocity gradient.
 * - `skew`: DecLib++'s SkewLieDerivative, the split form
 *   \f$\tfrac12 (A - M^{-1} A^\dagger M)\f$ of the centered \f$L_X\f$, which
 *   implicit midpoint advances with the energy
 *   \f$\tfrac12 \langle \alpha, M \alpha \rangle\f$ conserved to round-off
 *   on periodic grids. It needs the centered reconstruction and a steady,
 *   divergence-free velocity; on grids with a boundary, primal-hosted
 *   0-forms. Inflow data enter by a SAT penalty (`inflow: sat`, default) or
 *   strongly (`inflow: strong`: constrain() sets the inflow vertices to the
 *   data).
 *
 * **Bounds.** Every tracer must be of the kind that a key of `transport`
 * bounds, else the constructor throws a ConfigError:
 * - `bound: positive` for degree n, `bound: monotone` and `smooth-extrema` for
 *   0-forms (declib::FaceBound);
 * - `density_bounds: {lower, upper, rule, neighbourhood}` for twisted scalar
 *   n-forms: bounds of the density itself, by its neighbours (`rule`, as
 *   `ratio_bounds`) and by numbers (declib::MixingRatio::volume());
 * - `flux_limiter: {lower, upper, rule, neighbourhood}` for twisted scalar
 *   n-forms and a flux velocity: declib::LimitedFlux, which limits the flux
 *   for the Euler step of set_euler_step(), so only for integrators made of
 *   such steps (limits_euler_steps()).
 *
 * **Density-weighted velocities** (`velocity.density`): with a profile
 * block (the keys of make_scalar_field()) X is the mass flux \f$F\f$, the
 * de Rham map of \f$\rho u\f$, and the forms are advected by
 * \f$F / \bar\rho\f$ with \f$\bar\rho\f$ the face density of order
 * `transport.density_order` (2 or 4; declib::LieOptions::density). With
 * `advected` the one tracer, a twisted scalar n-form, is its own density:
 * \f$q \mapsto L_{F/\bar q}\, q\f$, nonlinear in \f$q\f$, with \f$F\f$ from
 * the exact density at each time.
 *
 * **Open boundaries** come from `mesh.boundaries`. An `inflow` face takes
 * its data from a state (the run's initial condition, or the segment's own
 * `state`): the state's profile when not `moving`, and its exact solution
 * (the pullback by the flow) at each stage time when `moving`. The data are
 * written into DecLib++'s exterior values of a copy of the state, read only
 * where the velocity enters, so the tendency is affine in the state and its
 * linearization is the linear part. In a stage of a Runge-Kutta step (begin_stage())
 * `moving` data are those that the method itself would give a cell that follows them, which
 * keeps the order of the method in time; `transport.stage_data: exact` takes the data at the
 * time of the stage instead, which is the default for the skew form (its energy balance) and where a bound is
 * set (the others may leave the range of the data by O(dt^2)). linear() is then false (rhs(t, 0) is
 * not zero), and implicit methods run Newton's method, which converges in
 * one iteration when the linearization is exact. A `transmissive` face takes no data: it
 * is an outflow face, where nothing enters. A `slip-wall` face (the default)
 * is accepted only where the velocity has no normal component. Open
 * boundaries need a rectilinear mesh.
 *
 * **Exact solutions** (exact_state()) pull each initial form back by the
 * velocity's inverse flow map and apply the fiber map of the bundle (see
 * pullback()), at the times where the flow map is known (every time for
 * `uniform`, `solid-body` and `vortex`, multiples of the period for
 * `deformation` and `compressible`), on periodic grids and on open grids
 * whose every face is a slip wall or a `moving` inflow of the run's own
 * state.
 *
 * The linearization is exact for the centered and upwind reconstructions,
 * the skew form and the differentiable WENO schemes, and a Picard
 * linearization (WENO weights frozen at the state) otherwise.
 *
 * YAML (`model` block):
 * ```yaml
 * type: prescribed-advection
 * velocity: {type: vortex, representation: flux}   # keys of the field inline, see make_velocity()
 * # velocity.density: {shape: sine, background: 2}  # or: advected
 * transport: {reconstruction: weno5-z, velocity_order: 4}  # the defaults
 * # velocity_order is 4 by default, 2 with lie_form: skew, density_order with a density, and 2 on open boxes with
 * # mesh.stencil_width below 4 or fiber_term: adjoint
 * # transport keys of the model: lie_form (cartan | skew), fiber_term (gradient | adjoint),
 * # density_order (2 | 4), inflow (sat | strong, skew form only), density_bounds, flux_limiter,
 * # stage_data (consistent | exact)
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
 * and `norm2_<var>` of the coefficients; `mass_rate_<var>` (degree n, open grids:
 * what flows through the boundary), `l1_<var>`, `linf_<var>` and
 * `energy_<var>` (\f$\tfrac12 \|\alpha\|_2^2\f$, see FormMeasures), `linf_d_<var>`
 * (the largest density of \f$d\alpha\f$, zero for closed forms) and, for
 * scalar and trivial bundles of degree 0, and of degree n in divergence-free
 * flows, `undershoot_<var>` and `overshoot_<var>`: how far the densities of
 * any fiber component fall below or rise above that component's initial
 * range (0 if they do not). With the skew form on a grid with a boundary,
 * `boundary_flux_<var>`: the boundary terms of the energy rate
 * (SkewLieDerivative::boundary_energy_rate()).
 */
class PrescribedAdvection final : public System, public LinearizableSystem {
public:
    /// @brief Build from the `model` block.
    PrescribedAdvection(std::shared_ptr<const DecContext> ctx, const Config& model);
    ~PrescribedAdvection() override;

    /// @brief True: volumes, fluxes and reconstructions come from the grid.
    [[nodiscard]] bool supports_layouts() const override { return true; }
    [[nodiscard]] const VariableSet& variables() const override { return vars_; }
    void initialize(const InitialCondition& ic, State& x) const override;
    bool exact_state(const InitialCondition& ic, Real t, State& x) const override;
    [[nodiscard]] bool exact_at_some_times_only() const override;
    void rhs(Real t, const State& x, State& xdot) const override;
    [[nodiscard]] Real max_wavespeed(Real t, const State& x) const override;
    void statistics(Real t, const State& x, StatsRow& row) const override;

    [[nodiscard]] declib::MultiOpPtr linearization(Real t, const State& x) const override;
    [[nodiscard]] LinearizationQuality linearization_quality() const override;
    /// @brief The graph's Linearization::Approximate when linearization() is dense, else linearization().
    [[nodiscard]] declib::MultiOpPtr approximate_linearization(Real t, const State& x) const override;
    /// @brief True for an exact linearization through the domain-mean epsilon of the WENO presets.
    [[nodiscard]] bool dense_linearization() const override;
    [[nodiscard]] bool linear() const override;
    [[nodiscard]] bool autonomous() const override;
    /// @brief True with `transport.flux_limiter`.
    [[nodiscard]] bool limits_euler_steps() const override { return euler_step_ != nullptr; }
    void set_euler_step(Real dt) const override;
    void begin_stage(Real t, Real dt, const std::vector<Real>& powers) const override;
    void end_stage() const override { stage_.reset(); }
    void check_run_kind(const std::string& kind, const Config& config) const override;
    /// @brief The Cartan form \f$L_X\f$ of variable @p i, or null for the skew form.
    [[nodiscard]] const declib::LieDerivative* lie(std::size_t i) const { return lie_.empty() ? nullptr : lie_.at(i).get(); }

    /// @brief The discrete velocity X (a flux or a vector 0-form), at the last time it was set.
    [[nodiscard]] const declib::Form& velocity_form() const noexcept { return *X_; }
    /// @brief The prescribed velocity field.
    [[nodiscard]] const VelocityField& velocity() const noexcept { return *velocity_; }
    /// @brief The tendency \f$-L_X\f$ of every variable, as one expression graph.
    [[nodiscard]] const declib::ComposedOperator& tendency() const noexcept { return *tendency_; }

    [[nodiscard]] bool constrained() const override;
    void constrain(Real t, State& x) const override;

    /**
     * @brief The boundary terms of the energy rate of variable @p i at (@p t, @p x):
     *        SkewLieDerivative::boundary_energy_rate() with the inflow data at @p t.
     *        Nothing unless the skew form runs on a grid with a boundary.
     */
    [[nodiscard]] std::optional<Real> boundary_flux(std::size_t i, Real t, const State& x) const;

    /// @brief The skew form of variable @p i, or null for the Cartan form.
    [[nodiscard]] const declib::SkewLieDerivative* skew(std::size_t i) const
    {
        return skew_.empty() ? nullptr : skew_.at(i).get();
    }

private:
    /// Where a density-weighted velocity takes its density.
    enum class DensityKind { None, Prescribed, Advected };
    /// The data of one inflow segment: its state's profile per variable.
    struct InflowSource {
        const BoundarySegment* segment = nullptr;
        bool moving = false;
        std::vector<std::optional<FormProfile>> profiles; // per variable
    };

    /// Read the bounds of @p transport into @p options and limiter_options_; the carrier of `density_bounds`.
    [[nodiscard]] declib::MixingRatio read_bounds(const Config& transport, declib::ExtrusionOptions& options);
    /// What inflow data a state holds: those at the time t, or a combination of the data at the nodes of a step.
    struct InflowTime {
        Real t = 0;
        Real dt = 0;
        std::vector<Real> weights; // of the nodes t + dt q / p, q = 0..p; empty for the data at t
        bool operator==(const InflowTime&) const = default;
    };
    /// Discretize X at @p t (a time-dependent velocity or an advected density only).
    void set_time(Real t) const;
    /// The velocity (or mass flux) X at @p t into @p X, with its exterior values on open grids.
    /// The flux as d of the velocity's potential, divergence-free to round-off, where the field has one that fits the mesh.
    [[nodiscard]] std::optional<declib::Form> flux_of_potential(Real t) const;
    void discretize_velocity(Real t, declib::Form& X) const;
    /// @p x with the inflow data at @p t in the exterior values, in @p w (or @p x itself on periodic grids).
    [[nodiscard]] const State& with_inflow(Real t, const State& x, State& w, InflowTime& held) const;
    /// Write the inflow data at @p t into the exterior values of @p w.
    void set_inflow(Real t, State& w) const;
    /// Write the data of the calls at @p t (of the stage, if there is one) into @p w, unless it @p held them already.
    void update_inflow(Real t, State& w, InflowTime& held) const;
    /// The data at the nodes t + dt q / p, q = 0..p, of the step that stage_ belongs to, into nodes_.
    void set_nodes() const;
    /// The slip walls, which nothing passes, for DecLib++'s LieDerivative; null without any and on grids too coarse for it.
    [[nodiscard]] std::shared_ptr<const declib::ClosedWalls> closed_walls() const;
    /// Check that the velocity has no normal component on the slip-wall faces.
    void check_slip_walls(const Config& model) const;
    /// The inflow segment (index into inflows_) whose data hold at the exterior point @p x, or -1.
    [[nodiscard]] int inflow_at(std::span<const Real> x) const;
    /// The initial profile of variable @p i, from form() or scalar() of @p ic; the order of its quadrature.
    [[nodiscard]] std::optional<FormProfile> profile(const InitialCondition& ic, std::size_t i, int& quad_order) const;

    std::shared_ptr<const DecContext> ctx_;
    VariableSet vars_;
    std::unique_ptr<VelocityField> velocity_;
    declib::FieldKind velocity_kind_ = declib::FieldKind::NMinusOneForm;
    std::unique_ptr<declib::Form> X_;
    /// The velocity at t = 0, for fields with a time_factor(); made at the first new time.
    mutable std::unique_ptr<declib::Form> X_start_;
    mutable Real t_X_ = 0;
    bool velocity_steady_ = true;
    int velocity_order_ = 0;        ///< Of the scheme's interpolation; 0 until the scheme is known.
    bool carrier_velocity_ = false; ///< The scheme interpolates physical fluxes (close_slip_walls()).
    std::shared_ptr<const declib::ClosedWalls> closed_walls_;             // closed_walls(), with the Cartan form
    std::vector<std::shared_ptr<const declib::LieDerivative>> lie_;       // Cartan form
    std::vector<std::shared_ptr<const declib::SkewLieDerivative>> skew_;  // skew form
    declib::SkewInflow skew_inflow_ = declib::SkewInflow::Sat;
    declib::ComposedPtr tendency_;
    // The flux limiter's bounds, and the Euler step it limits for (null without one).
    declib::LimitedFluxOptions limiter_options_;
    std::unique_ptr<declib::Form> euler_step_;
    mutable Real dt_euler_ = 0;
    // Density-weighted velocity.
    DensityKind density_ = DensityKind::None;
    std::unique_ptr<ScalarField> density_profile_;
    std::unique_ptr<declib::Form> rho_;
    mutable std::optional<FormProfile> advected_profile_;
    // Open boundaries.
    bool open_ = false;
    bool moving_ = false;
    bool exact_open_ = true;
    mutable std::vector<InflowSource> inflows_;
    mutable std::vector<std::unique_ptr<InitialCondition>> segment_states_;
    mutable std::vector<int> segment_inflow_; // per segment: index into inflows_, or -1
    mutable std::unique_ptr<State> w_, wj_, wa_; // the state with inflow data, for rhs(), linearization() and
                                                 // approximate_linearization()
    mutable InflowTime t_w_, t_wj_, t_wa_;
    // Data of Runge-Kutta stages: the stage at hand, if any, and the data at the nodes of its step.
    bool stage_data_ = false;
    mutable std::optional<InflowTime> stage_;
    mutable std::vector<std::pair<Real, State>> nodes_;
    mutable bool have_inflow_ = false;
    std::vector<std::string> field_paths_;
    // Statistics: measures per variable and of its exterior derivative, reference bounds of the densities.
    std::vector<std::unique_ptr<FormMeasures>> measures_, d_measures_;
    std::vector<declib::OpPtr> d_;
    std::vector<bool> bounded_;
    mutable std::vector<std::vector<Real>> min0_, max0_;
};

} // namespace gemina
