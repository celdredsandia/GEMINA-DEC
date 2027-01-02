/**
 * @file transport_coefficient.hpp
 * @brief A coefficient of a dissipative process: a number, a function of position or a tensor.
 */
#pragma once

#include <array>
#include <memory>
#include <optional>
#include <span>
#include <string>

#include <declib/declib.hpp>

#include "gemina/core/config.hpp"
#include "gemina/core/scales.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief A nonnegative coefficient c between a force and its flux.
 *
 * YAML: a number; a profile block (see make_scalar_field()); or a tensor, with one of
 *
 * - `tensor: [xx, yy, zz]`, or `[xx, xy, xz, yy, yz, zz]` for a symmetric one, in Cartesian components (along the grid lines on
 *   orthogonal mapped meshes, for three entries);
 * - `parallel`, `perpendicular` and `direction`: c = perpendicular I + (parallel - perpendicular) b b^T with b the unit vector
 *   along `direction`, as for a medium in a strong magnetic field;
 *
 * and optionally a `profile` that multiplies it. A coefficient other than a number is a weight inside the Hodge stars: value() is 1
 * then, and weight() the material.
 */
class TransportCoefficient {
public:
    /// @brief Zero.
    TransportCoefficient() = default;
    /// @brief The coefficient @p key of @p block (default 0) in the variables of @p ctx, where it has the unit @p unit.
    /// @throws ConfigError for a negative number and a tensor that is not positive semidefinite.
    static TransportCoefficient read(const Config& block, const std::string& key, const DecContext& ctx, const Unit& unit);

    /// @brief True for the number 0.
    [[nodiscard]] bool zero() const noexcept { return uniform() && value_ == 0; }
    /// @brief True for a number.
    [[nodiscard]] bool uniform() const noexcept { return !profile_ && !tensor_; }
    /// @brief True for a tensor.
    [[nodiscard]] bool tensor() const noexcept { return tensor_.has_value(); }
    /// @brief The number, or 1.
    [[nodiscard]] Real value() const noexcept { return uniform() ? value_ : 1; }
    /// @brief The scalar coefficient at @p x, at least 1e-100 where it is a profile, because stars take positive weights only.
    /// @throws Error for a negative value.
    [[nodiscard]] Real at(std::span<const Real> x) const;

    /**
     * @brief The coefficient as a weight for the stars, or null for a number. It refers to this object.
     * @param reading A tensor's reading: OneForm for a force along the edges, NMinusOneForm for one through the faces.
     * @param inverse The inverse instead, which a coefficient that vanishes somewhere doesn't have (an Error).
     */
    [[nodiscard]] declib::MaterialPtr weight(const DecContext& ctx, declib::FieldKind reading = declib::FieldKind::OneForm, bool inverse = false) const;
    /// @brief weight() without a tensor's entries off the diagonal, which every star takes: equivalent, for preconditioners.
    [[nodiscard]] declib::MaterialPtr diagonal_weight(const DecContext& ctx, declib::FieldKind reading = declib::FieldKind::OneForm, bool inverse = false) const;

private:
    [[nodiscard]] declib::MaterialPtr make_weight(const DecContext& ctx, declib::FieldKind reading, bool inverse, bool full) const;

    using Tensor = std::array<Real, 6>; // xx, xy, xz, yy, yz, zz

    std::string path_;
    Real value_ = 0;
    std::shared_ptr<const ScalarField> profile_;
    std::optional<Tensor> tensor_;
    bool diagonal_ = false; // the tensor has zeros off the diagonal
};

} // namespace gemina
