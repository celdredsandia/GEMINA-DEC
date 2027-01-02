/**
 * @file shallow_water_metric.hpp
 * @brief What the metric brackets of thermal shallow water share: cell values, edges between two cells, the
 *        temperature and the entropy production. Internal to the brackets.
 */
#pragma once

#include <array>
#include <functional>
#include <memory>
#include <optional>
#include <string>

#include "gemina/discrete/dec_context.hpp"
#include "gemina/discrete/face_strain.hpp"
#include "gemina/functionals/shallow_water.hpp"
#include "gemina/system/bracket.hpp"
#include "gemina/system/graph.hpp"

namespace gemina {

/// The cells of the densities h, S, ...: gradients as point values, and the thermodynamics at a state.
class ShallowWaterCells {
public:
    /// Look up h and S. @throws ConfigError at @p path unless @p H is a shallow water energy.
    void bind(const VariableSet& vars, const Hamiltonian& H, const std::string& path, const std::string& name);

    /// @p e of the dual of a density as point values in the layout of h (without the signs of the pairing).
    [[nodiscard]] declib::Expr point_values(const declib::Expr& e) const;
    /// 1 / |c|, in the space of h.
    [[nodiscard]] declib::Expr inverse_volumes() const;
    /// The gradient of the energy at the state @p x (argument leaves).
    [[nodiscard]] GradientExprs energy_gradient(const StateExprs& x) const;
    /// The gradient of the entropy @p S at the state @p x (argument leaves).
    [[nodiscard]] GradientExprs entropy_gradient(const Entropy& S, const StateExprs& x) const;
    /// @throws ConfigError at @p path unless pi = h / 2 + b, and with it the temperature, is positive at @p x.
    void check_temperature(const DecContext& ctx, const State& x, const std::string& path, const std::string& name) const;
    /// @throws ConfigError at @p path unless s = S / h, and with it the temperature of `ideal-gas-like`, is positive.
    void check_buoyancy(const DecContext& ctx, const State& x, const std::string& path, const std::string& name) const;
    /// (S, S), the entropy that the bracket @p M produces per time at @p x.
    [[nodiscard]] Real entropy_production(const MetricBracket& M, const Entropy& S, const State& x) const;

    const ThermalShallowWaterHamiltonian* H = nullptr;
    std::size_t h = 0, S = 0; ///< indices of the variables

private:
    declib::OpPtr to_h_;                 // the dual of h -> h, value by value
    std::unique_ptr<declib::Form> sign_; // pairing signs of h (null when they are all 1)
    ScalarNodes stats_;
};

/// The edges between two cells of the densities, with two-point operators. Boundary edges have no weight.
struct CellPairs {
    /// Build for the cells of the density space @p C. @throws declib::Error from DecLib++.
    CellPairs(const DecContext& ctx, const declib::SpacePtr& C);

    std::function<declib::Expr(const declib::Expr&)> mean; ///< cells -> edges, the mean of two point values
    std::function<declib::Expr(const declib::Expr&)> mean_transpose; ///< edges -> cells, half the sum over the edges of a cell
    declib::OpPtr jump;                                    ///< cells -> edges, the difference of two values
    declib::OpPtr divergence;                              ///< edges -> cells, the transpose of jump
    /// The divergence of the fluxes @p J through the edges across an open side, in the cells beside it: what would not be there if the
    /// flux through the side were that through the next edge. Null without open sides.
    [[nodiscard]] declib::Expr at_sides(const declib::Expr& J) const;
    [[nodiscard]] declib::Expr at_sides_transpose(const declib::Expr& c) const;
    std::vector<declib::Expr> axis, beside; ///< per axis: 1 on the edges normal to it; 1 in the cells beside open sides normal to it. Empty without.
    declib::Expr weight;                                   ///< |f| / l, the length of an edge over the distance of its cells

    [[nodiscard]] const declib::SpacePtr& edges() const { return divergence->domain(); }
    /// Whether the cells are primal ones, whole beside the sides.
    [[nodiscard]] bool primal() const { return faces_.open != nullptr; }
    /// The edges whose normal force comes from a cell beside an open side and the side itself, and those whose tangential force does:
    /// 1 there, 0 on the others. With open sides only.
    [[nodiscard]] std::array<declib::Form, 2> edges_at_sides() const;

private:
    FaceGeometry faces_; // on primal cells
};

/// A form of ones in @p V.
[[nodiscard]] declib::Form ones(const declib::SpacePtr& V);
/// @p f as a constant of a graph.
[[nodiscard]] declib::Expr constant(const declib::Form& f, const char* name);
/// 0 on the half cells of @p C beside open sides (normal to @p axis, if it is not negative), 1 on the others; null if there are none
/// of them. Such a half cell does not know what flows through its side, so the stress in it is taken as zero.
[[nodiscard]] std::unique_ptr<declib::Form> whole_cells(const DecContext& ctx, const declib::SpacePtr& C, int axis = -1);
/// The signs of the pairing of @p V with its dual, as a form of @p layout.
[[nodiscard]] declib::Form pairing_signs(const declib::SpacePtr& V, const declib::SpacePtr& layout);
/// The orientation (+1 or -1) of the edges of the flux space @p F that are normal to @p axis against it, 0 on the
/// other edges (dim 2).
[[nodiscard]] declib::Form axis_orientation(const declib::SpacePtr& F, int axis);
/// +1 on the edges that carry the x component of a flux in @p F, -1 on those of the y component (dim 2).
[[nodiscard]] declib::Form axis_signs(const declib::SpacePtr& F);

/**
 * The tendency of the velocity of the curl form that belongs to a force on the volume fluxes: v on the edges and,
 * where there is one, v_wall, the velocity along the walls. The energy does not depend on v_wall; its tendency
 * leaves the vorticity on the wall as it is, which is that of a wall without stress. Open sides have no stress either.
 */
class CurlFormForce {
public:
    CurlFormForce(const DecContext& ctx, const VariableSet& vars);
    /// Sets the tendencies of v and v_wall for the derivative @p force of a sum with respect to dA/dv.
    void apply(const declib::Expr& force, std::vector<declib::Expr>& out) const;

    std::size_t v;                               ///< index of v
    declib::OpPtr dv;                            ///< the vorticity
    std::unique_ptr<declib::Form> vertex_weight; ///< 0 on the vorticity points on walls, else 1

private:
    [[nodiscard]] declib::Expr at_walls(const declib::Expr& v) const;
    std::optional<std::size_t> iw_;
    declib::SpacePtr S1_, T1_;
    declib::Form signs_;
    declib::OpPtr to_straight_, to_vertices_, to_wall_, no_flux_;
    std::unique_ptr<declib::Form> wall_sign_;
};

/**
 * The divergence of the velocity u[A] that a gradient dA stands for, at the cells, and its transpose: for the curl
 * form that of (dA/dv) / h_e, for the Lie-Poisson form the centered one of dA/dm (FaceStrain::divergence()).
 */
class CellDivergence {
public:
    /// @throws declib::Error or Error for meshes without these operators.
    CellDivergence(const DecContext& ctx, const VariableSet& vars);
    /// div u[A] as point values, null if dA has no velocity slot.
    [[nodiscard]] declib::Expr operator()(const ShallowWaterCells& cells, const StateExprs& x, const GradientExprs& a) const;
    /// Sets the tendency of the velocity or momentum for which its pairing with dA is sum_c p_c div u[A]_c.
    void transpose(const ShallowWaterCells& cells, const StateExprs& x, const declib::Expr& p, std::vector<declib::Expr>& out) const;
    /// How much the divergence of a cell changes at most with a pressure p per mass, u -> u - grad p with |p| <= 1 in all cells.
    [[nodiscard]] declib::Expr reach(const ShallowWaterCells& cells) const;

private:
    std::unique_ptr<CellPairs> edges_;
    // Curl form.
    std::unique_ptr<CurlFormForce> force_;
    // Lie-Poisson form.
    std::size_t im_ = 0;
    FaceGeometry g_;
    std::unique_ptr<FaceStrain> strain_;
    std::unique_ptr<declib::Form> signs_;
    declib::OpPtr to_m_;
};

} // namespace gemina
