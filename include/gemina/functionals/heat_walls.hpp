/**
 * @file heat_walls.hpp
 * @brief Walls of a conducting medium that exchange heat: with a given temperature, heat flux or transfer coefficient.
 */
#pragma once

#include <memory>
#include <string>
#include <vector>

#include <declib/declib.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief The heat through the faces of the domain, for temperatures at the vertices.
 *
 * YAML, for each face by its name (`x-low`, ...), one of
 *
 * - `{temperature: T_w}`: the vertices of the face keep the temperature T_w (the wall is a reservoir in contact with them);
 * - `{heat_flux: q}`: the face takes up q per area and time, positive into the domain;
 * - `{temperature: T_w, transfer: h}`: the flux h (T_w - T) of a surface that exchanges heat.
 *
 * Each value is a number or a profile of position. The faces without an entry are adiabatic.
 *
 * With W_i the basis function of the vertex i, it takes up the energy q_i - b_i T_i in a unit of time, q_i the integral of W_i (q + h T_w) over
 * those faces and b_i that of W_i h. The vertices with a given temperature take up nothing: all that flows to them goes into the
 * wall. These win over the other faces at a common edge.
 */
class HeatWalls {
public:
    /// @brief The faces of the block @p block (the bracket's `heat_walls`), scaled for @p ctx. @throws ConfigError on wrong faces and values.
    HeatWalls(std::shared_ptr<const DecContext> ctx, const Config& block);
    /// @brief Build the integrals on @p vertices, the space of the temperatures.
    void bind(const declib::SpacePtr& vertices);

    /// @brief True with a face of a given temperature.
    [[nodiscard]] bool fixed() const noexcept { return fixed_; }
    /// @brief q_i, zero at the vertices with a given temperature.
    [[nodiscard]] const declib::Form& load() const { return *load_; }
    /// @brief b_i, zero at the vertices with a given temperature.
    [[nodiscard]] const declib::Form& exchange() const { return *exchange_; }
    /// @brief 0 at the vertices with a given temperature, 1 elsewhere.
    [[nodiscard]] const declib::Form& free() const { return *free_; }
    /// @brief The given temperatures where free() is 0, and 1 elsewhere.
    [[nodiscard]] const declib::Form& temperature() const { return *temperature_; }

private:
    struct Face {
        int axis = 0, side = 0;
        std::shared_ptr<const ScalarField> temperature, flux, transfer;
    };
    std::shared_ptr<const DecContext> ctx_;
    std::string path_;
    std::vector<Face> faces_;
    bool fixed_ = false;
    std::unique_ptr<declib::Form> load_, exchange_, free_, temperature_;
};

} // namespace gemina
