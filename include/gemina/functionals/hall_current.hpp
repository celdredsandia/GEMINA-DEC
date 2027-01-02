/**
 * @file hall_current.hpp
 * @brief The Hall conductivity of a medium and its skew matrix on the edges.
 */
#pragma once

#include <array>
#include <memory>
#include <string>

#include <declib/declib.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/scales.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief The Hall current J = h x E of a medium in a strong magnetic field along h.
 *
 * YAML: `value` (of either sign: that of the charge carriers) and `direction`, so that h = value b with b the unit vector along
 * `direction`, and optionally a `profile` that multiplies it. The current is normal to E: it does no work and makes no heat.
 */
class HallConductivity {
public:
    /// @brief Zero.
    HallConductivity() = default;
    /// @brief The block @p key of @p block (default zero) in the variables of @p ctx, where the coefficient has the unit @p unit.
    static HallConductivity read(const Config& block, const std::string& key, const DecContext& ctx, const Unit& unit);

    /// @brief True without a Hall current.
    [[nodiscard]] bool zero() const noexcept { return h_ == std::array<Real, 3>{}; }

    /**
     * @brief The matrix K of the form a^T K E = int a . (h x E) on the edge values of two straight 1-forms: skew to round-off.
     *
     * With a star that takes full tensors (`metric-averaged`, `galerkin`, `collocation`) on a grid of boxes, K is made of the blocks between the
     * axes of the mass matrix M[S] of that star. S is symmetric with the entries of h x above its diagonal, and the blocks below
     * the diagonal change their sign. So K has the order of the star. Elsewhere it is the integral of h ^ E ^ a with DecLib++'s
     * symmetrized cup product, antisymmetrized in E and a: no metric enters, so it holds on every mesh, and it is of second order.
     *
     * The operator keeps what it needs of this object, and refers to @p ctx.
     */
    [[nodiscard]] declib::OpPtr matrix(const DecContext& ctx, const declib::SpacePtr& edges, const declib::HodgeOptions& star) const;

private:
    std::array<Real, 3> h_{};
    std::shared_ptr<const ScalarField> profile_;
};

} // namespace gemina
