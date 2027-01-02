/**
 * @file lie_poisson.hpp
 * @brief The Lie-Poisson bracket for a momentum density and advected forms.
 */
#pragma once

#include <array>
#include <functional>
#include <limits>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "gemina/brackets/step_limiter.hpp"
#include "gemina/brackets/transport_options.hpp"
#include "gemina/discrete/grid_noise.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"
#include "gemina/system/point_nodes.hpp"

namespace declib {
class LieDerivative;
}

namespace gemina {

namespace detail {
class BalancedCoriolis;
}

/**
 * @brief `lie-poisson`: the Lie-Poisson bracket of a momentum density m and
 *        every advected quantity of the model, with optional Coriolis force.
 *
 * m is a twisted n-form with straight cotangent fibers (a momentum density
 * on the primal cells under `twisted-on-primal`), and u = dH/dm a straight
 * vector-valued 0-form collocated with it. For a gradient (w, B_a) the action is
 *
 *     m_t = -A w + sum_a T_a^+ B_a - rho f x w,
 *     a_t = -T_a w,
 *
 * where T_a w = L_w a and A w = L_w m are DecLib++'s Lie derivatives
 * (declib::LieDerivative), linearized in the direction w with their upwind
 * sides and WENO weights frozen at the prepared state and gradient
 * (LieDerivative::vector_field_jacobian(), see prepare()), and ^+ is the
 * pairing adjoint. Every block appears with its negative adjoint, so
 * <a, J b> = -<b, J a> exactly for every reconstruction, and the transport
 * of each quantity is exactly cancelled in the energy budget by its diamond
 * term T_a^+ B_a. At w = u, T_a u = L_u a and A u = L_u m, the Lie
 * derivatives DecLib++ applies.
 *
 * Upwind switch. In shallow water (a model with the depth h) the reconstructions but the centered ones and `upwind` have a
 * smooth switch (`algebraic`) by default, since the force of the bracket has the face values of the transport and jumps with
 * their upwind side. Its width is 5% of the largest speed of the initial state, at least 0.2% of its largest wave speed
 * (initialized()). `upwind_switch: sign` is the sharp switch, `switch_width` a width of one's own.
 *
 * Momentum advection (`momentum_advection`):
 * - `adjoint-fiber` (default): LieFiber::Adjoint, A = K_m - K_m^+ with
 *   K_m w = d i_w m, which is skew already.
 * - `velocity-gradient`: LieFiber::Gradient, A = K_m + (grad w)^T m, applied
 *   as its skew part 1/2 (A - A^+).
 *
 * Every variable of the model other than m that is a scalar k-form is
 * advected: the Hamiltonian's active quantities and the passive tracers.
 *
 * YAML: `transport` (scheme block, see make_transport_scheme(); default
 * upwind), `per_variable` (map from a variable name to its own scheme block),
 * `momentum_advection`, `coriolis` (2D: f, a number or a scalar profile; 3D:
 * the vector 2 Omega), `coriolis_force` (2D: `balanced`, with the means over the faces that the pressure force has, for each `velocity_order`, so that
 * disturbances of a balanced flow do not grow, or `pointwise`, in the cell; both do no work. The default is balanced for shallow water without
 * open boundaries, else pointwise), `density` (the variable whose density multiplies the
 * Coriolis force; default h, else rho), `mixing_ratios` (map from a density
 * a to {carrier, lower, upper}: a is transported as a mixing ratio
 * sigma = a / rho of the carrier density rho, DecLib++'s MixingRatio, so
 * that with a bounded scheme (`bound: positive`, `ratio_bounds`) forward
 * Euler keeps lower <= sigma <= upper and the local ratio bounds; the
 * carrier is the frozen copy of rho, so J stays skew and energy-exact), or
 * `entropy-conserving`.
 *
 * Entropy-conserving ratios (`mixing_ratios: entropy-conserving`, moist
 * shallow water with the entropy `moist-shallow-water`). Every density a
 * other than h is transported by the mass flux of h, with the scheme of h,
 * times a centered two-point value of a / h on the face,
 *
 *     T_a w = d (sigma_a P i_w h),
 *
 * the mean of the two cells for every density but S and Qv, for Qv
 * MoistShallowWaterEntropy::vapour_edge_value(), and for S
 * MoistShallowWaterEntropy::entropy_conserving_buoyancy(). The brackets then
 * conserve the total entropy exactly in the semi-discrete system for any
 * mass flux. The schemes of the other densities are not used. Not with open
 * boundaries or `face_means: gibbs-duhem`.
 *
 * Periodic and bounded meshes. On a bounded mesh the forms must live on the
 * primal cells (`twisted-on-primal`), and `velocity_order` is 2 or 4, the
 * same for m and every density. Inside the bracket every boundary face is closed:
 * the fluxes of the transport are projected onto the faces inside the
 * domain (DecLib++'s boundary_projection()), T_a w = d P i_w a, so no
 * quantity crosses the boundary through J and J stays exactly skew. That is
 * the `slip-wall` boundary.
 *
 * Cells beside a wall (`wall_cells`). The force of a cell is the mean of the forces of its two faces across each axis, and
 * the closed face has none: with `compatible` such a cell gets half of the pressure force, and flows along a wall
 * converge at first order. With `corrected` (default in shallow water, not for `face_means: gibbs-duhem` of other models) the velocity w
 * is replaced by w + n (n . w) there, n the normal of the wall, in the fluxes T_a, in K_m and in their upwind sides,
 * so by adjointness the face inside counts fully in the force: J stays skew, and energy, mass and the bounds
 * hold as before. The flux through the first face inside, whose velocity falls to zero at the wall, is then 5/4 of
 * its value: an error of the size of the cell in one flux, which leaves reflections second order.
 * With `velocity_order: 4` the map mixes the velocities of the first three cells such that the force of every cell is exact where it is
 * linear (check_velocity_orders(), build_fourth_order_wall_cells()); in 1D and 2D.
 *
 * The other boundary types of `mesh.boundaries` add a boundary term outside the bracket (see open_boundary()):
 *
 * - `transmissive`: the exterior state is the zero-gradient extrapolation of
 *   the interior (a copy of the boundary cell);
 * - `inflow`: the exterior state is the initial condition (or the
 *   segment's own `state`) evaluated one cell beyond the boundary, at the
 *   initial time or, for a `moving` segment, at each stage time
 *   (set_inflow_state()).
 *
 * A face of the domain may be split into segments of different types
 * (DecContext::segments()); each boundary face of the grid takes the type of
 * the first segment that contains its centre.
 *
 * On an open face f of the boundary cell c, with outward normal n, area
 * |f|, the exterior (ghost) state g and the normal velocity
 * u_f = (u_c + u_g) . n / 2, the term adds what the bracket would give
 * with g as a neighbouring cell, with upwind values (c where u_f >= 0, g
 * otherwise; with `open_values: faces`, the default in shallow water, the
 * values in the face from that side, see detail::OpenValues):
 *
 *     a_c   -= |f| a_up u_f                                  (every density a),
 *     m_c   -= |f| m_up u_f
 *              + n |f| / 2 sum_a a_up (B_a,c - B_a,g)        (diamond terms)
 *              + n |f| / 2 sum_k m_up,k (u_c,k - u_g,k),     (fiber term)
 *
 * with densities per unit volume. For `velocity-gradient` the closed bracket
 * then takes, in the cells beside an open side, half the difference to the
 * cell inside for the outward derivative of w; the fiber term adds the half
 * to the exterior state. With `velocity_order: 4` the differences of w across
 * a side in its first two cells take the exterior value too, see
 * build_first_faces(). With `open_condition: characteristic`, the default in
 * shallow water, the velocity and
 * the energy derivative of the exterior state are those with which the face
 * takes from outside only the waves that travel inward, see
 * detail::OpenWaves. The energy then changes by <dH, term>, which the
 * statistics record. Open boundaries need a Hamiltonian whose gradient is
 * pointwise (each cell's gradient reads only that cell), as for shallow
 * water and compressible Euler, and only densities as advected quantities.
 *
 * Bounded ratios (`step_limiter`, shallow water, with open faces for `velocity_order: 2`). Keeps
 * the ratios a / h of the densities in bounds inside the steps of
 * `energy-conserving` with `solver: sweeps`, see StepLimiter: the face value
 * of a is then the mass flux of h times a limited ratio, in the flux and in
 * the diamond term, so the energy balance is not affected.
 *
 * Gibbs-Duhem face means (`face_means: gibbs-duhem`, compressible Euler and shallow water with
 * centered transport). The centered face values of rho, s and m are replaced
 * by face values that satisfy, on every face f between cells A and B,
 *
 *     rho_f [mu]_f + s_f [T]_f = [p]_f,     m_f = rho_f mean(u)_f,
 *
 * with mu = B_rho + |u|^2 / 2, T and u taken from the frozen gradient and
 * p = p(mu, T) from the equation of state (FluidHamiltonian::intensive_state()).
 * rho_f and s_f are the line integrals of rho = dp/dmu and s = dp/dT along
 * the straight path from (mu_B, T_B) to (mu_A, T_A) (5-point Gauss; the
 * average-vector-field discrete gradient of p), projected along
 * ([mu], [T]) so that the identity holds to round-off. On the straight path
 * mu / T, and so the specific entropy, stays between its end values, so the
 * equation of state is never evaluated outside the range of the two cells.
 * Then the diamond and fiber terms telescope into the pressure
 * flux mean(p) and the momentum update is a difference of face fluxes:
 * total momentum is conserved exactly, as are mass, entropy and energy.
 * The bracket stays skew: the difference from the centered face values
 * enters as an extra block d (delta_a G w) with its pairing adjoint, where
 * G w is DecLib++'s centered normal face velocity. Boundary faces carry no
 * correction.
 *
 * In shallow water rho = h, s = S, T = h / 2 and p = hS / 2, and the arithmetic means of h and S satisfy the identity:
 * only the face value of the momentum changes, to mean(h) mean(u). On a uniform periodic grid without rotation and
 * topography the total momentum is then conserved to round-off by J dH, and by explicit steps. It needs
 * `momentum_advection: adjoint-fiber` and h, S and m centered.
 *
 * Expanding faces (`expanding_faces`, with `face_means: gibbs-duhem` and the
 * adjoint fiber term). The Gibbs-Duhem values have no upwinding, so all
 * oscillation control is left to the metric brackets, which heat. This block
 * moves the upwinding of the faces that the frozen velocity expands into the
 * bracket itself, where it is entropy-neutral: on a face f between the cells
 * A and B, with nu the unit normal from A to B, c the mean sound speed and
 *
 *     chi_f = 1 - clamp(-(u_A - u_B) . nu / (width c), 0, 1)
 *
 * (1 on compressed faces; `width: 0` gives the sharp switch), raised where
 * needed so that the momentum defect of the face stays within a budget,
 *
 *     (1 - chi_f) |rho_w [mu] + s_w [T] - [p]|  <=  defect_bound mean(rho) c (-(u_A - u_B) . nu),
 *
 * the acoustic momentum flux of the expansion (at `defect_bound: 0.5`, the
 * momentum flux of the wave-speed viscosity the face would otherwise carry).
 * At a contact, where [p] = 0 while mu and T jump, any upwind value leaves a
 * pressure force: the budget returns such faces to the Gibbs-Duhem values.
 * The face values are
 *
 *     rho_f = chi_f rho_GD + (1 - chi_f) rho_w,   s_f = chi_f s_GD + (1 - chi_f) s_w,
 *     m_f   = rho_f mean(u),
 *
 * where (rho_w, s_w) = theta (rho, s)^L + (1 - theta) (rho, s)^R blends the
 * reconstructions from the two sides of the face (DecLib++'s interior
 * products of the unit fields +e and -e with the scheme `transport`, default
 * WENO5 with `bound: positive`; s as a mixing ratio of rho) with the upwind
 * switch theta = (1 + tanh(u_n / (switch_width c))) / 2 of the centered
 * normal velocity (`switch_width: 0`: the sign switch). For every chi the
 * bracket stays skew, the mass and the energy tendencies stay differences of
 * the face fluxes of conservative_fluxes() (with rho_f [mu] + s_f [T] in
 * place of [p] in the energy flux), and cells of equal specific entropy keep
 * s_f = sigma rho_f. Where chi_f < 1 the Gibbs-Duhem relation does not hold
 * and the momentum tendency is not a difference of face fluxes: total
 * momentum is conserved only up to the defect of the expanding faces. A
 * `viscous-regularization` bracket with `target: guermond-popov` multiplies
 * its high-order factor c_H by chi_f (compression_indicator()), so that
 * fully expanding faces carry no dissipation unless the convex limiter
 * asks for it. Keys: `transport` (an upwind-biased scheme block with the sign
 * switch and `velocity_order: 2`), `switch_width` (0.05), `width` (0.1),
 * `defect_bound` (0.5; 0 turns the option off).
 *
 * Statistics: `mass_<a>` (the total of every advected density) and, with
 * `expanding_faces`, `expanding_faces` (the mean of 1 - chi_f over the
 * interior faces). Of shallow water also `buoyancy_variance` (the sum of S^2 / h) and in 2D, with the vorticity of the
 * output fields below, `total_vorticity` (its sum with f over the dual cells), `potential_enstrophy`,
 * `min_potential_vorticity`, `max_potential_vorticity` and `noise_vorticity` (GridNoise). `curl-form` has the same columns.
 *
 * Output fields, for 2D models with a depth h: `relative_vorticity`, the curl of u = m / h at the primal vertices
 * (DecLib++'s VelocityGradient: with `twisted-on-primal` the differences over one cell, which are the circulation
 * of u around the dual cell over its area; one-sided at walls), and `potential_vorticity`, (curl u + f) / h with
 * TRiSK's mean of the depth at the vertices. Both are twisted 0-forms, as those of `curl-form`.
 */
class LiePoissonBracket final : public PoissonBracket {
public:
    LiePoissonBracket(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~LiePoissonBracket() override;

    [[nodiscard]] std::string name() const override { return "lie-poisson"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    void bind_energy(const Hamiltonian& H) override;
    void bind_entropy(const Entropy& S) override;
    void prepare(const State& x, const Gradient& frozen) const override;
    [[nodiscard]] bool limits_steps() const override { return limiter_ != nullptr; }
    [[nodiscard]] bool keeps_positive(std::size_t var) const override { return limiter_ && limiter_->keeps_positive(var); }
    [[nodiscard]] bool caps_sources() const override { return limiter_ && limiter_->caps_sources(); }
    [[nodiscard]] std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x,
                                                             const GradientExprs& g) const override;
    [[nodiscard]] int stage_substeps() const override { return limiter_ ? limiter_->substeps_needed() : 1; }
    /**
     * @brief The bracket as expressions: every frozen operator (the transport
     *        of each quantity, its pairing adjoint, the momentum advection)
     *        as a declib::frozen_apply() node on the copies of the state and
     *        the frozen gradient it holds, and the Coriolis term as value-wise
     *        products with a per-cell rotation (declib::fiber_map), and the
     *        Gibbs-Duhem correction with its face values as point nodes (frozen with `expanding_faces`).
     */
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& frozen,
                                                       const GradientExprs& a) const override;
    /**
     * @brief The open-boundary term as expressions: the upwind side of each open face is a frozen node of
     *        the mean normal velocity, everything else (face values, inflow data as parameters, the
     *        density, momentum and diamond fluxes) is the graph's.
     */
    [[nodiscard]] std::vector<declib::Expr> boundary_expression(const StateExprs& x,
                                                                const GradientExprs& frozen) const override;
    bool open_boundary(const State& x, const Gradient& dH, State& xdot) const override;
    void set_inflow_state(std::size_t segment, const State& g, const Gradient& dg) const override;
    [[nodiscard]] bool reads_state_inside() const override { return !open_.empty() && (*characteristic_ || *open_values_); }
    void set_inflow_states(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                           const Gradient& d_outer) const override;
    void initialized(const State& x) override;
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] std::vector<DiagnosticField> diagnostic_fields(const State& x) const override;

    /// @brief The transport T_a w of variable @p var in direction @p w, with the prepared weights (for tests).
    void transport(std::size_t var, const declib::Form& w, declib::Form& out) const;
    /// @brief The diamond term T_a^+ B of variable @p var (for tests).
    void diamond(std::size_t var, const declib::Form& B, declib::Form& out) const;

    /**
     * @brief The face fluxes of mass, momentum and energy of the bracket with
     *        `face_means: gibbs-duhem`, at the state @p x and the gradient @p frozen.
     *
     * With the Gibbs-Duhem face values (rho_f, s_f, m_f = rho_f mean(u)) the
     * tendency J(x) frozen is a difference of face fluxes for the mass
     * density, every momentum component and the energy density
     * E_t = B rho_t + u . m_t + T s_t (B, u, T the frozen gradient). On a face
     * with oriented area |f| nu, normal velocity u_n = u . nu and U_f the
     * centered normal face velocity |f| mean(u_n), the fluxes are
     *
     *     F_rho = rho_f U_f,
     *     F_m,k = rho_f mean(u_k) U_f + mean(p) |f| nu_k,
     *     F_E   = (rho_f (mean(B) + |mean(u)|^2) + s_f mean(T)) U_f - |f| [u_n] [p] / 4,
     *
     * the entropy-conservative two-point flux of Tadmor in the variables
     * (rho, m, E) that belongs to these face values. @p flux receives n + 2
     * forms on the flux space of the densities, in this order (mass, the n
     * momentum components, energy), such that the tendencies are -d flux.
     * Faces on the boundary of the domain carry zero.
     *
     * With `expanding_faces` the mass and energy fluxes are those of the
     * blended face values, with rho_f [mu] + s_f [T] in place of [p]; the
     * momentum flux is exact only on faces with chi_f = 1.
     *
     * @return false (and @p flux untouched) without `face_means: gibbs-duhem`, and in shallow water.
     * @throws Error with `momentum_advection: velocity-gradient`, whose
     *         momentum tendency is not in this flux form.
     */
    bool conservative_fluxes(const State& x, const Gradient& frozen, std::vector<declib::Form>& flux) const;
    /**
     * @brief The compression indicator chi of every face of the flux space at the last evaluation of the face values
     *        (1 on compressed and boundary faces), or null without `expanding_faces`.
     */
    [[nodiscard]] const declib::Form* compression_indicator() const noexcept;
    /// @brief True when conservative_fluxes() is available (after bind_energy()).
    [[nodiscard]] bool has_conservative_fluxes() const noexcept { return conservative_; }

private:
    struct Quantity;
    struct OpenFace;
    struct GibbsDuhem;
    struct FaceRatios;
    /// Build the mass flux of h that carries densities by face ratios (FaceRatios). @p path for errors.
    void build_face_ratios(const std::string& path);
    /// The transports and diamond terms of the densities carried by face ratios (entropy-conserving, or limited
    /// inside a step), added to @p out.
    void face_ratio_expression(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                               const LimitedRatios* limited, std::vector<declib::Expr>& out) const;
    /// The entropy-conserving face ratio of @p q.
    [[nodiscard]] declib::Expr two_point_ratio(const Quantity& q, const StateExprs& x) const;
    /// expression(), or in a bounded stage that with the ratios @p limited.
    [[nodiscard]] std::vector<declib::Expr> tendency(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                                     const LimitedRatios* limited) const;
    struct FaceFields;
    /// The cell values of the Gibbs-Duhem face values brought to the faces.
    [[nodiscard]] FaceFields face_fields(const StateExprs& x, const GradientExprs& frozen) const;
    /// rho_f, s_f, the mean pressure, the pressure jump of the energy flux and chi on every face, with the blend of
    /// `expanding_faces`: values without derivatives.
    [[nodiscard]] std::vector<declib::Expr> face_fluxes(const FaceFields& q, const StateExprs& x,
                                                        const GradientExprs& frozen) const;
    /// |f| [u_n] of the cell velocities.
    [[nodiscard]] declib::Expr normal_jump(const FaceFields& q) const;
    /// The Gibbs-Duhem correction block as expressions, added to @p out: the face values as nodes of
    /// (x, frozen), the block linear in @p a.
    void gibbs_duhem_expression(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                std::vector<declib::Expr>& out) const;
    void build_open_boundaries(const VariableSet& vars);
    struct OpenGraph;
    /// boundary_expression(). For a step_limiter, with @p fluxes alone: sets what passes the faces, without a tendency; with @p rates too:
    /// the tendency with these rates of the limited densities, by index, and the force of the values in the faces that they stand for.
    [[nodiscard]] std::vector<declib::Expr> open_terms(const StateExprs& x, const GradientExprs& frozen, OpenFaceFluxes* fluxes,
                                                       const std::map<std::size_t, declib::Expr>* rates) const;
    /// The flux w -> i_w a of the closed transport of the form @p frozen in @p space, zero on the boundary and with the mean of two cells
    /// in entry_faces_, and DecLib++'s own. @p ratio: of a density carried by another one.
    [[nodiscard]] std::pair<declib::OpPtr, declib::OpPtr> closed_flux(const declib::SpacePtr& space,
                                                                      const std::shared_ptr<const declib::ExtrusionScheme>& scheme,
                                                                      const declib::Form& frozen, bool measured,
                                                                      const declib::MixingRatio& ratio) const;
    std::unique_ptr<OpenGraph> open_graph_; // the constants of boundary_expression()
    [[nodiscard]] const Quantity& quantity(std::size_t var) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    TransportOptions transport_;
    bool velocity_gradient_ = false;
    int coriolis_kind_ = 0; // 0 none, 2 = f in 2D, 3 = 2 Omega in 3D
    std::string coriolis_force_; // pointwise or balanced
    bool balanced_coriolis_ = false;
    std::unique_ptr<detail::BalancedCoriolis> coriolis_faces_;
    std::unique_ptr<ScalarField> f_profile_;
    Real f_value_ = 0;
    std::array<Real, 3> two_omega_{0, 0, 0};
    std::string density_name_;

    std::size_t im_ = 0, irho_ = 0;
    declib::SpacePtr U_, M_;
    std::vector<Quantity> quantities_;
    // Frozen copies the Lie derivatives and their linearizations hold by reference.
    std::unique_ptr<declib::Form> u_frozen_, m_frozen_;
    // Shallow water: the velocity over the measured width of the upwind switch, and 1 / width in every value.
    std::unique_ptr<declib::Form> u_sides_, inverse_width_;
    bool measured_m_ = false, smooth_m_ = false; // the momentum: with that width, with a smooth switch
    /// The form that an operator with (@p measured) or without a measured width reads as its velocity.
    [[nodiscard]] const declib::Form& velocity_of_sides(bool measured) const;
    /// That form and the expression that frozen_apply() copies into it, for the velocity @p u.
    [[nodiscard]] std::pair<declib::Form*, declib::Expr> sides(bool measured, const declib::Expr& u) const;
    std::shared_ptr<const declib::LieDerivative> Lm_; // L_u on m, with the chosen fiber term
    declib::OpPtr A_, AT_;                            // w -> L_w m (frozen) and its pairing adjoint
    /// With `velocity-gradient` and open sides, (w, m) -> -1/2 (C - C^+) w with C w = (G' w - G w)^T m: G is DecLib++'s gradient,
    /// one-sided beside a side, and G' has there half the difference to the cell inside. boundary_expression() adds the half to
    /// the exterior state, and the transpose of G' takes the flux at the side out of the last cell only, as the closed transport.
    std::shared_ptr<const declib::StencilOperator> open_gradient_;
    void build_open_gradient();
    /// Face velocities of order 4 beside open sides: the closure and why it is so stand in the definition. In the bracket, the change of the velocity through the first face inside a side, as a velocity of the
    /// first cell, and its adjoint on momenta; the closed centered transport of m, which takes it, and its pairing adjoint.
    std::shared_ptr<const declib::StencilOperator> first_faces_, first_faces_m_;
    declib::OpPtr first_face_m_, first_face_mT_;
    void build_first_faces();
    void first_face_expression(const StateExprs& x, const declib::Expr& flow, const GradientExprs& a, std::vector<declib::Expr>& out) const;
    std::unique_ptr<declib::Form> f_;                 // Coriolis parameter at the cell centers (2D)
    std::unique_ptr<declib::Form> f_rho_;             // f (2D) or 1 (3D) in the layout of the density, for expression()
    declib::OpPtr coriolis_rotation_, fiber_copy_;    // per cell: u -> (u_1, -u_0) or -2 Omega x u (dual of m to m); rho -> (rho, ..., rho)
    // Open boundaries: one entry per transmissive or inflow face of the domain.
    std::vector<OpenFace> open_;
    // With `open_values: faces`, 1 on the first faces behind `inflow` sides and 0 on the others. There the reconstructions would read
    // downstream cells alone, and a fast flow (Froude number above about 0.5) lets waves of the grid's size grow: they take the mean of two cells.
    std::unique_ptr<declib::Form> entry_faces_;
    std::optional<bool> open_values_;    // `open_values`: upwind values in the faces of open sides, not those of the cells
    std::optional<bool> characteristic_; // `open_condition`: only the waves that travel inward come from outside
    const Hamiltonian* H_ = nullptr;  // with it, for the speed of the waves
    /// The outward unit normals in the cells beside @p face, 0 elsewhere.
    [[nodiscard]] std::shared_ptr<const declib::Form> normals_beside(const OpenFace& face) const;
    void build_open_waves();
    // Slip walls (`wall_cells`): in the cells beside a wall the velocity across it counts twice in the fluxes.
    Config config_;
    std::string wall_cells_; // corrected or compatible
    // w -> w + n (n . w), n the normal of the wall, on velocities and on momenta (its adjoint), one map or, for face velocities of
    // order 4, one for each axis with walls, applied in turn; empty without the correction.
    std::vector<std::shared_ptr<const declib::StencilOperator>> across_walls_, across_walls_m_;
    declib::OpPtr Kc_, KcT_; // with it: the closed transport of m and its pairing adjoint, which A_ then lacks
    int velocity_order_ = 2; // of the face velocities, with walls
    /// Sets velocity_order_. @throws ConfigError for orders that the walls do not take.
    void check_velocity_orders();
    void build_wall_cells(const VariableSet& vars);
    /// The wall cells for face velocities of order 4, and those beside open faces; @p normal_of gives the unit normals in the cells
    /// beside the walls or the open faces of an axis (0 elsewhere).
    void build_fourth_order_wall_cells(
        const std::function<std::shared_ptr<const declib::Form>(int axis, const std::vector<int>& sides, bool open)>& normal_of);
    /// That map of a velocity or of a momentum; @p w itself without the correction.
    [[nodiscard]] declib::Expr across_walls(const declib::Expr& w) const;
    /// @p maps, across_walls_ or across_walls_m_, applied to @p w.
    static void across_walls(const std::vector<std::shared_ptr<const declib::StencilOperator>>& maps, const declib::Form& w, declib::Form& out);
    declib::SpacePtr F_;   // twisted scalar (n-1)-forms: fluxes of the densities
    declib::OpPtr dF_;     // d : F -> densities
    bool gibbs_duhem_ = false;
    PointJacobians point_jacobians_ = PointJacobians::Cached; // `point_jacobians`: of the Gibbs-Duhem face node
    bool expanding_ = false;          // `expanding_faces`: upwind-biased face values on expanding faces
    Config expanding_transport_;
    Real switch_width_ = 0.05, expanding_width_ = 0.1;
    Real defect_bound_ = 0.5;
    const VariableSet* vars_ = nullptr;
    [[nodiscard]] bool two_point(const Quantity& q) const; ///< transported with an entropy-conserving ratio
    bool entropy_ratios_ = false;
    std::unique_ptr<FaceRatios> ratios_;
    std::unique_ptr<StepLimiter> limiter_; // step_limiter
    std::unique_ptr<GibbsDuhem> gd_;
    bool conservative_ = false; // conservative_fluxes() is available
    /// The vorticity of shallow water at the vertices, with the area and the mass of the dual cells.
    struct VorticityExprs {
        declib::Expr relative, absolute, potential, area, mass;
    };
    [[nodiscard]] bool has_vorticity() const;
    [[nodiscard]] VorticityExprs vorticity(const StateExprs& y) const;
    ScalarNodes stats_;
    mutable std::optional<GridNoise> noise_;     // of the vorticity, built on first use
    mutable declib::ComposedPtr vorticity_graph_; // diagnostic_fields(), built on first use
};

} // namespace gemina
