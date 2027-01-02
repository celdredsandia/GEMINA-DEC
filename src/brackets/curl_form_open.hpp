/**
 * @file curl_form_open.hpp
 * @brief The open boundaries (`transmissive`, `inflow`) of the curl-form shallow water bracket. Internal to it.
 */
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <optional>
#include <string>
#include <utility>
#include <vector>

#include "gemina/brackets/curl_form.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/system/bracket.hpp"

namespace gemina {

/**
 * The flux and the head at the open faces of a domain.
 *
 * With the outward flux F_b through a piece b of an open face the curl form gains, outside of its bracket,
 *
 *     h_t -= F_b,   a_t -= sigma_a F_b,   v_t: the force of the head and the vorticity term of F_b,
 *
 * and the energy changes by -sum_b F_b (B_h + sum_a sigma_a B_a)_b. sigma_a is a / h inside where the flow leaves and
 * outside where it enters. Of F_b and the head B* = K + s (h + b) one is computed from the state, and
 * the other from the condition that lets a wave that travels outward with the speed c + u, u the outward velocity, pass:
 *
 *     B* - B*_T = (c + u_T) (u - u_T),   c = sqrt(s h_T).
 *
 * - `inflow`: T is the exterior state at the face. Where the flow leaves, buoyancy and tangential velocity are those inside, and T
 *   is the state with these values and the pressure s h^2 / 2 of the exterior state.
 * - `transmissive`: T is the state half a cell inside, which makes the condition u_t + (c + u) d_n u = 0.
 *
 * With an exterior state faster than its waves, |u_T| > c, both waves go one way (`twisted-on-primal` alone). Where it enters,
 * F_b is the flux h_T u_T, the head is the one above with |c + u_T| for c + u_T, and all ratios are those outside. Where it
 * leaves, the face is a `transmissive` one, apart from the potential vorticity in it.
 *
 * `twisted-on-primal`: the velocity through the face is a value of v, and B* a wall value of B_h. The gradient of the energy
 * gives F_b with the depth of the cell beside the face; it takes the depth in the face instead. Where the flow leaves, depth and
 * ratios are extrapolated from the cell and its inner edge, and where it enters the depth is that of the entering
 * buoyancy at the pressure in the face. Without this a buoyancy gradient would change the pressure of the cell.
 *
 * `straight-on-primal`: F_b is the flux through the outer side of the half cell on the face, whose values act in the face.
 * F_b is the flux of the exterior state and the part of a wave, h (B* - B*_T) / (c + u_T).
 *
 * The potential vorticity of what enters is that of the exterior state, or f / h through a transmissive face. The part f / h
 * passes through every face like the whole, so that each part has its own edge values there too.
 */
class CurlFormOpenBoundary {
public:
    /// A density of the model: its index and its edge ratio a / h (a twisted 1-form) at a state.
    struct Density {
        std::size_t index;
        std::function<declib::Expr(const StateExprs&)> ratio;
    };
    /// The parts of the bracket that the boundary term reads.
    struct Bracket {
        std::size_t v = 0, h = 0, S = 0;
        std::optional<std::size_t> v_wall;
        std::vector<Density> densities; ///< without h
        declib::NaryPtr wall_values;    ///< (residual, B) -> B with the values of closed walls; null: straight-on-primal
        declib::OpPtr no_flux;          ///< zero flux through every face, with wall_values
        std::function<declib::Expr(const StateExprs&)> potential_vorticity, coriolis_part; ///< (d v + f) / h and f / h
        /// Q(q) F for a flux that chooses the upwind sides, a potential vorticity with the boundary data (or none) and a flux; the
        /// last puts the flux through the open faces on a flux without it (or nothing).
        std::function<declib::Expr(const StateExprs&, const declib::Expr& sides, const CurlFormVorticityData& data, const declib::Expr& F,
                                   const std::function<declib::Expr(const declib::Expr&)>& through)>
            vorticity_term;
    };

    /// @throws ConfigError at @p path, or with straight-on-primal at a segment that is not a whole face; declib::Error.
    CurlFormOpenBoundary(std::shared_ptr<const DecContext> ctx, const VariableSet& vars, Bracket bracket, std::string path);

    /// The sides with open faces.
    [[nodiscard]] static std::vector<declib::BoundaryRegion> regions(const DecContext& ctx);

    /// The boundary term at the state @p x with energy gradient @p g; @p closed is the tendency of v without it.
    /// With @p fluxes, those take what moves through the faces, and only the entries of v and v_wall are filled.
    [[nodiscard]] std::vector<declib::Expr> expression(const StateExprs& x, const GradientExprs& g, const declib::Expr& closed,
                                                       OpenFaceFluxes* fluxes = nullptr) const;

    /// straight-on-primal: the potential vorticity @p q of the cells beside the open faces as data in them. Else empty.
    [[nodiscard]] declib::Expr inside(const declib::Expr& q) const;

    /// The exterior state of an `inflow` segment: discretized in the domain and one cell beyond the face, with gradients.
    void set_exterior(std::size_t segment, const State& inner, const Gradient& d_inner, const State& outer,
                      const Gradient& d_outer) const;

private:
    using Param = std::shared_ptr<declib::Form>;
    /// The exterior state on one face: values at the face, on the edges or cells that expression() reads.
    struct Exterior {
        Param h, s, normal_energy, tangential_energy, tangential_step, b, u, flux, q, q_coriolis, column, pressure, pressure_step,
            enters_fast, leaves_fast; // twisted-on-primal: 1 where the state enters or leaves faster than its waves
        std::vector<Param> ratios;
        mutable declib::ComposedPtr graph; // of a state and its gradient
        std::vector<Param> outputs;        // of the graph
        std::vector<bool> averaged;        // over the inner and the outer state, else inner alone
    };
    struct Face {
        std::size_t segment;
        int axis, side;
        bool inflow;
        std::unique_ptr<declib::Form> normal;     // +-1 on the edges of the flux in the face, + if outward
        std::unique_ptr<declib::Form> mask;       // 1 on them
        std::unique_ptr<declib::Form> last_edges; // twisted-on-primal: the inward flux of a unit velocity on the other flux_mask edges
        std::unique_ptr<declib::Form> inverse_last; // on the edges in the face: 1 over the length of last_edges at the cell beside them
        std::unique_ptr<declib::Form> flux_mask;  // 1 on the flux edges normal to the axis
        std::unique_ptr<declib::Form> tangential; // 1 on the edges of v along the face's directions
        // straight-on-primal
        std::unique_ptr<declib::Form> inverse_length; // of the piece of the face at a cell, 0 on other cells
        declib::NaryPtr slot;                         // (cell values X, q, F) -> outward |b| (X + the work of Q's column) - offset
        std::unique_ptr<declib::Form> offset, inverse_slot;
        std::shared_ptr<const declib::TriskOpenBoundary> closure;
        std::unique_ptr<Exterior> exterior;
        Param vertices; // twisted-on-primal, inflow: the part of the vorticity of a vertex that is the exterior one
    };
    /// The value in the face from that in the cell beside it and on_last_edge(), with the sign of the former and at most twice as
    /// large. It is that in the cell where @p leaves, if given, is 0: extrapolation against the flow is not stable.
    [[nodiscard]] declib::Expr extrapolated(const declib::Expr& in_cell, const declib::Expr& on_edge, const declib::Expr& leaves) const;
    /// The values @p r of the edges parallel to the face next to it, at the face.
    [[nodiscard]] declib::Expr on_last_edge(const Face& f, const declib::Expr& r) const;
    /// @p e times the factor 1 / Fr^2 of the potential energy in scaled variables (s h, b and c^2 have it).
    [[nodiscard]] declib::Expr potential(const declib::Expr& e) const;
    [[nodiscard]] declib::Expr cell(const declib::Expr& B) const;           ///< a gradient as values in the layout of h
    [[nodiscard]] declib::Expr at_edges(const declib::Expr& c) const;       ///< mean of cell values, on a face the cell's own
    [[nodiscard]] declib::Expr tangential_energy(const Face& f, const StateExprs& x) const;
    [[nodiscard]] declib::Expr outward(const Face& f, const declib::Expr& flux) const; ///< per length, from the edge inside (straight-on-primal)
    [[nodiscard]] declib::Expr slots(const Face& f, const declib::Expr& c) const;
    /// The natural data that the node Face::slot writes.
    [[nodiscard]] declib::Form slot_data(const Face& f, const declib::Form& X, const declib::Form& q, const declib::Form& F) const;
    [[nodiscard]] declib::Expr trace(const declib::Expr& e) const;          ///< twisted-on-primal: edges -> natural data
    [[nodiscard]] declib::Expr multiplier(const declib::Expr& r) const;     ///< twisted-on-primal: -r / the coefficient of B_w in d B
    [[nodiscard]] std::vector<declib::Expr> through_edges(const StateExprs& x, const GradientExprs& g, OpenFaceFluxes* fluxes) const;
    [[nodiscard]] std::vector<declib::Expr> through_slots(const StateExprs& x, const GradientExprs& g, const declib::Expr& closed,
                                                          OpenFaceFluxes* fluxes) const;
    void build_exterior(const Face& f) const;
    [[nodiscard]] Param boundary_mask(const declib::SpacePtr& V, const Face& f) const;

    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    Bracket b_;
    std::vector<Face> faces_;
    declib::SpacePtr S0_, S1_, T0_, T1_, T2_;
    std::vector<declib::SpacePtr> state_spaces_, gradient_spaces_;
    declib::OpPtr star_, dF_, dB_, to_cells_, to_centers_, to_straight_, to_twisted_, wall_d_;
    declib::BilinearPtr phi_, mean_;
    std::unique_ptr<declib::Form> inv_vol_, one_, inverse_mean_, length_, edge_length_, unit_jump_, zero0_, zero1_, zeroq_;
    std::array<std::unique_ptr<declib::Form>, 2> unit_outward_; // the flux of the unit velocity out of a low and a high face
    declib::NaryPtr open_values_, circulation_, open_pv_, slot_flux_; // the last: (F, a flux per face) -> F with these through the faces
    std::unique_ptr<declib::Form> walls_;   // twisted-on-primal: 1 on the closed edges of sides that are open in other parts
    std::unique_ptr<declib::Form> outflow_; // straight-on-primal: a flux out of every open face
};

} // namespace gemina
