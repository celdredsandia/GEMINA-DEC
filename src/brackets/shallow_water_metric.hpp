/**
 * @file shallow_water_metric.hpp
 * @brief What the metric brackets of thermal shallow water share: cell values, edges between two cells, the
 *        temperature and the entropy production. Internal to the brackets.
 */
#pragma once

#include <functional>
#include <memory>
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
    /// The gradient of the entropy @p S at the state @p x (argument leaves).
    [[nodiscard]] GradientExprs entropy_gradient(const Entropy& S, const StateExprs& x) const;
    /// @throws ConfigError at @p path unless pi = h / 2 + b, and with it the temperature, is positive at @p x.
    void check_temperature(const DecContext& ctx, const State& x, const std::string& path, const std::string& name) const;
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
    declib::OpPtr jump;                                    ///< cells -> edges, the difference of two values
    declib::OpPtr divergence;                              ///< edges -> cells, the transpose of jump
    declib::Expr weight;                                   ///< |f| / l, the length of an edge over the distance of its cells

private:
    FaceGeometry faces_; // on primal cells
};

} // namespace gemina
