/**
 * @file curl_form.hpp
 * @brief The curl-form (vector-invariant) bracket for a velocity 1-form and densities, on TRiSK operators.
 */
#pragma once

#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "gemina/brackets/step_limiter.hpp"
#include "gemina/brackets/transport_options.hpp"
#include "gemina/discrete/grid_noise.hpp"
#include "gemina/ic/scalar_field.hpp"
#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

class CurlFormOpenBoundary;

/// The vorticity of the curl form and its parts: d v + f, d v and f.
enum class CurlFormVorticity { Absolute, Relative, Coriolis };

/// The potential vorticity (d v + f) / h on the boundary and its part f / h; both empty: none.
struct CurlFormVorticityData {
    declib::Expr whole, coriolis;
};

class MoistShallowWaterEntropy;

/**
 * @brief `curl-form`: the Poisson bracket of a velocity 1-form v, a mass
 *        density h and every other density of the model, with optional
 *        Coriolis force, in 2D.
 *
 * v is a straight 1-form (the circulation of the velocity along the edges
 * of the straight complex), h and the other densities twisted 2-forms (cell
 * integrals). For a gradient (F, B_h, B_a), F = dH/dv the mass flux, the action is
 *
 *     h_t = -d F,
 *     a_t = -d (sigma_a F),
 *     v_t = -Q(q) F - d B_h - sum_a sigma_a d B_a,
 *
 * with
 *
 * - the potential vorticity q = (d v + f) / (R h), f the Coriolis 2-form and
 *   R DecLib++'s declib::TriskR;
 * - Q(q) the energy-conserving potential vorticity flux of declib::TriskQ,
 *   which is skew for every q and every edge value of q, and with q = 1
 *   satisfies d Q(1) = R d;
 * - sigma_a the edge value of a / h, the same diagonal matrix in the flux
 *   and in the gradient term.
 *
 * So <a, J b> = -<b, J a> exactly, and mass and the total of every density
 * are conserved. For densities a = c h with one constant c, a_t = c h_t and
 * q = 1 stays 1.
 *
 * The vorticity term is linear in the edge values of q, and its two parts d v / (R h) and f / (R h) have edge values
 * of their own: Q(q) F = Q(d v / (R h)) F + Q(f / (R h)) F, each part skew. Upwinding dissipates the enstrophy of the flow; the
 * Coriolis force is not transported and has centred values.
 *
 * - `vorticity.edge`, of the relative vorticity: `centered` (default), `centered4` or `centered6` (centred of
 *   order 4 and 6), `apvm`, `weno3` or `weno5`.
 * - `vorticity.coriolis_edge`, of f: `centered` (default), `centered4`, `centered6`, or `combined`: the edge values
 *   of `vorticity.edge` for the whole q.
 *
 * With the same edge values for both (equal orders, or `combined`) q = 1 stays 1. Otherwise their edge values
 * add up to 1 only up to the errors of the two reconstructions.
 *
 * `apvm` is the anticipated potential vorticity method, with the constant `apvm_c`. The
 * two one-sided values of WENO are weighed by the direction of the flow across the edge: continuously
 * (`weno_upwind: smooth`, the default) or by its sign (`sign`).
 *
 * Upwinded depth (`transport.depth`: `upwind`, `weno3`, `weno5`): with r = h^ / h_e the ratio of
 * the upwind-biased depth on the edge to the centred one (declib::MassFluxRatio), upwind by the
 * sign of the flux dH/dv, the bracket is
 *
 *     h_t = -d (r F),   a_t = -d (r sigma_a F),   v_t = -Q(q) F - r d B_h - sum_a r sigma_a d B_a.
 *
 * Upwinded buoyancy (`transport.buoyancy`: the same values) replaces r sigma_S by the upwind-biased
 * S over h_e, reconstructed like the depth, so that S = s0 h stays so. The smoothness weights
 * see h, S and d v / h (q with `combined`) relative to their means over the initial state, which makes `weno_epsilon` a relative number.
 *
 * Centred edge values (`transport.buoyancy`), used for S and, unless they say otherwise, for the passive densities:
 * - `ratio-of-means` (default): sigma = mean(a / |c|) / mean(h / |c|) over
 *   the two cells of the edge. With the thermal shallow water energy the
 *   gradient terms are then the discrete pressure force d(S h / 2) / h_e, and
 *   a state at rest with uniform S h over a flat bottom is steady to round-off.
 * - `mean-of-ratios`: sigma = mean(a / h), which conserves sum a^2 / h
 *   exactly in the semi-discrete system.
 * - `entropy-conserving`: mean(a / h) for every density but S and Qv, for Qv
 *   MoistShallowWaterEntropy::vapour_edge_value(), and for S
 *   MoistShallowWaterEntropy::entropy_conserving_buoyancy(),
 *   which together conserve the total entropy of moist shallow water exactly
 *   in the semi-discrete system. Needs the entropy `moist-shallow-water`.
 *
 * Upwinded ratios of the other densities (`transport.tracers`: `upwind`, `weno3`, `weno5`; default
 * `centered`, the centred edge values above): sigma_a is the ratio a / h of the cells reconstructed on the
 * edge by declib::FaceValue, on the side the flux comes from. `transport.buoyancy: ratio-upwind | ratio-weno3 |
 * ratio-weno5` does the same for S, with either `transport.scheme` and any edge value of h: rho_S = sigma_S rho_h. S = s0 h stays so.
 *
 * `step_limiter` bounds the ratios a / h inside the steps of `energy-conserving` with `solver:
 * sweeps`, see StepLimiter. The energy balance is not affected.
 *
 * `transport.scheme: lie` transports every density by the interior product i_X a of a
 * transport scheme, linearized in a, with the frozen velocity X = F / h_e:
 *
 *     a_t = -d K_a F,   v_t = -Q(q) F - sum_a K_a^+ d B_a,   K_a = i_( . / h_e) a,
 *
 * a among h, S and the rest, and K_a^+ the adjoint. `per_variable` and `mixing_ratios` are those of the `lie-poisson` bracket.
 * With walls or open faces it needs `twisted-on-primal`.
 *
 * `vorticity.scheme: interior-product` builds the vorticity term from the interior product of
 * d v + f: Q F = (K F + K^+ F) / 2, K = i_( . / h_e) (d v + f). It is skew too, since the pairing of
 * 1-forms changes sign when its arguments swap. An edge that crosses the boundary takes the velocity along it from the cell inside
 * alone, so K has twice its row there. The term keeps h, S and the energy,
 * but q = 1 does not stay 1, and next to `straight-on-primal` walls the circulation of
 * the walls drifts.
 *
 * Open faces (`transmissive`, `inflow`): the bracket stays closed, and boundary_expression() adds the outward
 * flux F_b of h and sigma_a F_b of the others with its head B* = K + s (h + b), so that the energy changes by
 * -sum F_b B* exactly. sigma_a is the value inside where the flow leaves and that of the exterior state T where it enters. The
 * condition B* - B*_T = (c + u_T) (u - u_T), c = sqrt(s h_T), u outward, lets waves normal to the face leave. For `transmissive` faces T is
 * the state beside the face. An exterior state faster than its waves fixes the flux as well, or nothing. That, sides in several segments and
 * `interior-product` need `twisted-on-primal`, and `wall_circulation: hold` and `wall_rule: boundary-data`
 * are not for open faces. With `step_limiter` what leaves takes no more than the bounds of its cell allow.
 *
 * Walls (`slip-wall` boundaries) with `mesh.grid_mapping: straight-on-primal`. The
 * walls run through the points where h lives: the mass cells beside them are
 * halves, or quarters in corners, and the velocity along a wall is part of v. No flux
 * crosses the walls because the wall faces of those cells carry none; v is
 * not constrained. Everything above holds with walls too. The sum of
 * d v + f changes along the walls: by the vorticity flux between wall
 * edges, which `vorticity.wall_rule` closes, and by the baroclinic source
 * -sum_a sum_walls sigma_a d B_a, which is physical.
 *
 * The half cells hold |c| times the values of h, S and the other densities on the wall, as B_h does.
 * `vorticity.half_cells: corrected` (default) replaces Q by P^+ Q P, where P^+ extrapolates the value on
 * the first edges normal to a wall from the next two (declib::TriskHalfCellFlux). Q alone gives these edges half of the
 * Coriolis term of a flow along the wall. P^+ Q P is skew as well and keeps the circulation of the walls and
 * every steady flow, but q = 1 changes in the four cells beside a wall where the flow converges.
 * `compatible` keeps Q, and q = 1, and is first order at the wall. Open faces use the same.
 *
 * `vorticity.wall_rule`:
 * - `boundary-data` (default): pairs of wall edges use a potential vorticity
 *   that is held, on each wall loop the mean of the initial q over the cells
 *   beside it;
 * - `loop-mean`: they use that mean at the current state;
 * - `plain`: no rule; the total circulation then drifts.
 *
 * Walls with `mesh.grid_mapping: twisted-on-primal`. The walls run through the edges of the
 * flux: the mass cells are whole, and v is zero on the edges that cross a
 * wall. The velocity along the wall is not among the values of v; it is the
 * variable `v_wall`, a 1-form on the boundary, which enters d v in the half and quarter
 * cells of the vorticity beside the wall and obeys
 *
 *     v_wall,t = -d B_h,w - sum_a sigma_a,w d B_a,w        along the wall.
 *
 * B_h,w is the wall value of B_h that makes v_t zero on the crossing edges, B_a,w is B_a
 * in the cell beside the wall, and sigma_a,w the edge value of a / h of the
 * two wall cells at the ends of a wall edge. Then the circulation of every loop of wall changes by the
 * baroclinic source alone. `vorticity.wall_circulation: hold` drops the
 * variable and keeps the velocity along the walls at zero (the free-slip mask of
 * ocean models): energy and mass are still exact, the
 * circulation and a uniform potential vorticity are not.
 *
 * YAML: `coriolis` (f, a number or a scalar profile; default 0);
 * `vorticity`: `scheme` (`trisk`, default, or `interior-product`), `wall_circulation`, with `trisk`
 * `weights` (`metric`, default, or `combinatorial`), `edge`, `coriolis_edge`, `apvm_c` (0.5), `weno_epsilon`
 * (1e-6), `weno_upwind`, `wall_rule`, `half_cells`, and with `interior-product` `coriolis_edge` and the keys of a transport scheme;
 * `transport`: `scheme` (`trisk`, default, or `lie`), with `trisk` `depth`, `buoyancy`, `tracers`,
 * `weno_epsilon` (1e-6), and with `lie` the keys of a transport scheme and `buoyancy: ratio-*` for S;
 * `per_variable` and `mixing_ratios` (`lie` only); `step_limiter`.
 *
 * Every mesh whose star of the velocity the energy has (ThermalShallowWaterHamiltonian): the diagonal one on orthogonal meshes. The whole bracket is one expression graph. With centred edge values its first and second
 * derivatives are exact; upwinded ones have the derivative of the active branch, and
 * interior products that of their frozen weights.
 *
 * Statistics: `mass_<a>` for every density, `total_vorticity` (sum of
 * d v + f), `potential_enstrophy` (sum of q^2 R h / 2), `min_potential_vorticity`, `max_potential_vorticity`,
 * `noise_vorticity` (GridNoise of the relative vorticity) and, with a variable
 * S, `buoyancy_variance` (sum of S^2 / h); those of `step_limiter`. With walls, for every loop of
 * wall `wall_circulation` (the circulation of v around it, with the
 * orientation in which the loops add up to the sum of d v) and
 * `baroclinic_wall_source` (its rate of change by the source above); in a
 * channel the two walls are two loops, and the names end in `_x_low`,
 * `_x_high`, `_y_low` or `_y_high`. Diagnostic fields:
 * `potential_vorticity` and `relative_vorticity`, twisted 0-forms.
 */
class CurlFormBracket final : public PoissonBracket {
public:
    /// @brief Build from the bracket's block. @throws ConfigError on bad keys or a mesh it does not support.
    CurlFormBracket(std::shared_ptr<const DecContext> ctx, const Config& block);
    ~CurlFormBracket() override;

    [[nodiscard]] std::string name() const override { return "curl-form"; }
    [[nodiscard]] bool supports_scales() const override { return true; }
    [[nodiscard]] std::vector<StateVariable> variables() const override;
    void bind(const VariableSet& vars) override;
    void bind_energy(const Hamiltonian& H) override { H_ = &H; }
    void bind_entropy(const Entropy& S) override;
    /// @brief Records the potential vorticity of the walls (`wall_rule: boundary-data`).
    void initialized(const State& x) override;
    /// @brief The bracket as expressions. It is linear in @p a and does not read @p frozen: its
    ///        coefficients q and sigma_a depend on the state only.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& frozen,
                                                       const GradientExprs& a) const override;
    [[nodiscard]] bool limits_steps() const override { return limiter_ != nullptr; }
    [[nodiscard]] bool keeps_positive(std::size_t var) const override { return limiter_ && limiter_->keeps_positive(var); }
    [[nodiscard]] bool caps_sources() const override { return limiter_ && limiter_->caps_sources(); }
    [[nodiscard]] std::vector<declib::Expr> stage_expression(StageGraph& stage, const StateExprs& x,
                                                             const GradientExprs& g) const override;
    [[nodiscard]] int stage_substeps() const override { return limiter_ ? limiter_->substeps_needed() : 1; }
    /// @brief The fluxes through the open faces of the mesh and the heads there.
    [[nodiscard]] std::vector<declib::Expr> boundary_expression(const StateExprs& x, const GradientExprs& frozen) const override;
    [[nodiscard]] bool reads_state_inside() const override { return open_ != nullptr; }
    [[nodiscard]] bool velocity_along_mesh() const override { return true; }
    void set_inflow_states(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                           const Gradient& d_outer) const override;
    void statistics(const State& x, StatsRow& row) const override;
    [[nodiscard]] std::vector<DiagnosticField> diagnostic_fields(const State& x) const override;

private:
    /// A density of the model other than h.
    struct Density : AdvectedQuantity { // the members of the base beyond index and name: lie_
        declib::OpPtr flux, gradient;   // X -> i_X a (frozen) and its pairing adjoint
        declib::NaryPtr edge_value;     // (a / h, F) -> the ratio on the edges, upwinded (buoyancy_ratio_, tracers_), or null
        std::shared_ptr<declib::Form> scale, unit; // with edge_value: 1 / c0 on the cells and c0 on the edges, c0 the size of a / h
    };
    /// The two uses of the edge weights rho_a of a density: F -> rho_a F and G -> rho_a G.
    struct EdgeWeights {
        std::function<declib::Expr(const declib::Expr&)> flux, gradient;
    };
    /// The ratio of an upwinded to the centred edge value of a density, applied to fluxes and to gradients.
    struct Upwinding {
        declib::NaryPtr flux, gradient;       // null: centred
        std::shared_ptr<declib::Form> scale;  // 1 / the mean density, a parameter of the graph
    };
    /// expression(), or in a bounded stage that with the ratios @p limited.
    [[nodiscard]] std::vector<declib::Expr> tendency(const StateExprs& x, const GradientExprs& frozen, const GradientExprs& a,
                                                     const LimitedRatios* limited) const;
    void read_vorticity(const Config& block);
    void read_transport(const Config& bracket);
    void read_weno_epsilon(const Config& transport);
    void bind_reconstructions(const VariableSet& vars);
    /// Q F, the skew vorticity term of the flux @p F; @p X is the transport velocity of the energy's flux,
    /// @p data the potential vorticity on the boundary, if it is not that of the walls, and @p through puts the
    /// flux through the open faces on a flux (as natural data, which @p F has already).
    [[nodiscard]] declib::Expr vorticity_term(const StateExprs& x, const declib::Expr& X, const declib::Expr& F,
                                              const CurlFormVorticityData& data = {},
                                              const std::function<declib::Expr(const declib::Expr&)>& through = {}) const;
    /// Q F without the correction in the half cells.
    [[nodiscard]] declib::Expr uncorrected_vorticity_term(const StateExprs& x, const declib::Expr& X, const declib::Expr& F,
                                                          const CurlFormVorticityData& data) const;
    /// 1 / h on the edges, the factor from a flux to its velocity.
    [[nodiscard]] declib::Expr inverse_depth(const StateExprs& x) const;
    /// rho of @p q, upwinded by the flux @p Fg of the energy (@p X, its velocity, with lie_).
    [[nodiscard]] EdgeWeights edge_weights(const Density& q, const StateExprs& x, const declib::Expr& Fg,
                                           const declib::Expr& X) const;
    /// A closed curve of wall: around the box, or one wall of a channel.
    struct WallLoop {
        std::string suffix;                                  ///< of the names of its statistics
        std::unique_ptr<declib::Form> cells;                 ///< the number of its edges on each straight 2-cell
        std::unique_ptr<declib::Form> indicator;             ///< 1 on the loop, a boundary 0-form paired with v's trace
    };
    void bind_walls(const VariableSet& vars);
    /// sum_a sigma_a d B_a along the walls, a boundary 1-form.
    [[nodiscard]] declib::Expr wall_gradient(const StateExprs& x, const GradientExprs& a) const;
    /// The edge value of @p q over h on the boundary 1-cells, from the wall cells at their ends.
    [[nodiscard]] declib::Expr wall_ratio(const Density& q, const StateExprs& x) const;
    /// v with `v_wall` as its boundary data.
    [[nodiscard]] declib::Expr with_wall_velocity(const StateExprs& x) const;
    /// The 0-form @p B with the wall values that make @p residual + d B zero on the edges that cross a wall
    /// (without @p residual the values of the cells beside it); @p B itself where no edge does.
    [[nodiscard]] declib::Expr with_wall_values(const declib::Expr& B, const declib::Expr& residual = {}) const;
    using Vorticity = CurlFormVorticity;
    /// A part of q = (d v + f) / h with edge values of its own: its operator Q and what the operator reads.
    struct VorticityPart {
        CurlFormVorticity kind;
        declib::NaryPtr Q = {};                         // (q, F, v) -> Q(q) F; null: no such part
        std::shared_ptr<declib::Form> scale = {}, unit = {}; // 1 / q0 on the vertices and q0 on the edges (weno3 | weno5)
        std::shared_ptr<declib::Form> wall_scale = {};  // 1 / q0 on the boundary, with open faces
        std::shared_ptr<declib::Form> wall = {};        // wall_rule boundary-data: q0^-1 q on the wall, a parameter of the graph
    };
    /// Q F for one part of q, with @p data on the boundary (or none).
    [[nodiscard]] declib::Expr vorticity_part_term(const VorticityPart& part, const StateExprs& x, const declib::Expr& F,
                                                   const declib::Expr& data) const;
    /// Sets the values @p part holds at the walls: on each loop the mean over the cells beside it at the state @p x.
    void hold_wall_vorticity(const State& x, const VorticityPart& part) const;
    /// Whether a point of the walls across @p axis lies on the one on its high side.
    std::function<bool(std::span<const Real>)> on_high_wall(int axis) const;
    [[nodiscard]] declib::Expr vorticity_form(const StateExprs& x, Vorticity kind = Vorticity::Absolute) const; ///< a straight 2-form
    /// vorticity_form() / h, a twisted 0-form.
    [[nodiscard]] declib::Expr potential_vorticity(const StateExprs& x, Vorticity kind = Vorticity::Absolute) const;
    [[nodiscard]] Real potential_enstrophy(const State& x, Vorticity kind = Vorticity::Absolute) const;
    /// Edge values of the density @p q over h, as twisted (first) and straight (second) 1-forms.
    [[nodiscard]] std::pair<declib::Expr, declib::Expr> edge_ratio(const Density& q, const StateExprs& x) const;
    /// The ratio a / h of a density with an edge_value on the twisted edges, on the side the flux @p Fg comes from.
    [[nodiscard]] declib::Expr upwinded_ratio(const Density& q, const StateExprs& x, const declib::Expr& Fg) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    enum class EdgeValues { RatioOfMeans, MeanOfRatios, EntropyConserving } edge_values_ = EdgeValues::RatioOfMeans;
    const MoistShallowWaterEntropy* entropy_ = nullptr; // edge_values_ EntropyConserving
    const Hamiltonian* H_ = nullptr;                    // the wall sources
    declib::TriskQOptions vorticity_;                   // vorticity.scheme trisk
    int coriolis_order_ = 2;                            // vorticity.coriolis_edge
    bool combined_ = false;                             // vorticity.coriolis_edge combined
    std::shared_ptr<const declib::ExtrusionScheme> vorticity_scheme_; // of interior-product (null: trisk)
    declib::MassFluxRatioOptions depth_, buoyancy_;     // transport.scheme trisk
    std::optional<declib::FaceValueOptions> buoyancy_ratio_, tracers_; // transport.buoyancy ratio-*; transport.tracers, unless centered
    std::unique_ptr<StepLimiter> limiter_;              // step_limiter
    bool lie_ = false;                                  // transport.scheme lie
    TransportOptions lie_options_;
    std::unique_ptr<ScalarField> f_profile_;
    Real f_value_ = 0;

    std::size_t iv_ = 0, ih_ = 0;
    std::vector<Density> densities_;
    declib::OpPtr dv_, dF_, dB_;          // d on straight 1-forms, twisted 1-forms and straight 0-forms
    declib::OpPtr R_, to_vertices_, star_vorticity_; // R; straight 2-forms -> twisted 0-forms, values and star
    VorticityPart advected_{Vorticity::Absolute}; // the part with the edge values of vorticity.edge: d v, or all of it
    VorticityPart coriolis_{Vorticity::Coriolis}; // f, where its edge values differ
    bool correct_half_cells_ = true;      // vorticity.half_cells
    declib::OpPtr half_cells_, half_cells_adjoint_; // P and its adjoint, where a boundary cuts cells in half (else null)
    declib::OpPtr to_centers_, to_twisted_; // densities -> straight 0-forms and straight -> twisted 1-forms, value by value
    declib::BilinearPtr mean_twisted_, mean_straight_; // (1, w) -> the signed mean of w over the cells of an edge
    std::unique_ptr<declib::Form> f_, inv_vol_, one_straight_, one_twisted_, sign_twisted_, sign_straight_;
    ScalarNodes stats_;
    mutable std::optional<GridNoise> noise_;     // of the vorticity, built on first use
    Upwinding depth_upwinding_, buoyancy_upwinding_;
    // Interior products: the frozen copies their operators hold, F -> F / h, and the operator of the vorticity.
    std::unique_ptr<declib::Form> X_frozen_, eta_frozen_;
    std::shared_ptr<const declib::DensityWeightedVelocity> velocity_;
    declib::OpPtr vorticity_flux_, vorticity_flux_adjoint_, to_straight_;
    std::unique_ptr<declib::Form> face_weight_; // with them and walls across edges of v: 2 on the edges in the boundary, else 1
    mutable declib::ComposedPtr vorticity_graph_; // the diagnostic fields

    std::vector<WallLoop> loops_;                 // empty on a periodic mesh
    std::shared_ptr<const declib::BoundaryTopologicalPairing> wall_pairing_;
    bool hold_wall_velocity_ = false;             // `wall_circulation: hold`
    std::optional<std::size_t> iw_;               // v_wall
    // Walls that cross edges of v (null otherwise): the closure's wall values, the projection of F, and
    // d and the mean of boundary 0-forms.
    declib::NaryPtr wall_values_;
    declib::OpPtr no_flux_, wall_d_, wall_mean_;
    std::unique_ptr<declib::Form> zero_;
    mutable declib::ComposedPtr wall_graph_;      // (x, dH) -> v and wall_gradient() on the wall
    std::unique_ptr<CurlFormOpenBoundary> open_;  // with `transmissive` or `inflow` faces
};

} // namespace gemina
