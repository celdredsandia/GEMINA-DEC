/**
 * @file scalar_field.hpp
 * @brief Smooth and non-smooth scalar profiles used by initial conditions.
 */
#pragma once

#include <array>
#include <memory>
#include <optional>
#include <span>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

/// @brief A value with its gradient and Hessian at a point (unused axes zero).
struct ScalarJet {
    Real v = 0;                             ///< Value.
    std::array<Real, 3> g{};                ///< Gradient.
    std::array<std::array<Real, 3>, 3> H{}; ///< Hessian.

    /// @brief The constant @p c.
    [[nodiscard]] static ScalarJet constant(Real c) noexcept
    {
        ScalarJet j;
        j.v = c;
        return j;
    }
};

/// @brief \f$a + b\f$.
[[nodiscard]] ScalarJet operator+(const ScalarJet& a, const ScalarJet& b) noexcept;
/// @brief \f$ab\f$ with the product rule.
[[nodiscard]] ScalarJet operator*(const ScalarJet& a, const ScalarJet& b) noexcept;
/// @brief \f$1/a\f$ with the chain rule.
[[nodiscard]] ScalarJet reciprocal(const ScalarJet& a) noexcept;

/**
 * @brief A scalar function of position.
 *
 * Profiles are periodic on periodic axes: distances are measured to the
 * nearest periodic image, so a translated profile is again a profile of the
 * same kind (which gives exact solutions for uniform advection).
 */
class ScalarField {
public:
    virtual ~ScalarField() = default;
    /// @brief The value at @p x.
    [[nodiscard]] virtual Real operator()(std::span<const Real> x) const = 0;
    /// @brief Value, gradient and Hessian at @p x for the smooth profiles that know them
    ///        (`constant`, `sine`); empty for the others.
    [[nodiscard]] virtual std::optional<ScalarJet> jet(std::span<const Real> x) const
    {
        (void)x;
        return std::nullopt;
    }
    /// @brief True if the profile is exactly a constant.
    [[nodiscard]] virtual bool constant() const { return false; }
    /// @brief True for profiles that are constant on the pieces of a partition (`step`, `layers`, `checkerboard`): a
    ///        material reads them once per cell.
    [[nodiscard]] virtual bool piecewise_constant() const { return false; }
    /// @brief The planes where a piecewise-constant profile jumps, per axis (empty for the others).
    [[nodiscard]] virtual std::vector<std::vector<Real>> interfaces() const { return {}; }
};

/**
 * @brief Build a profile from its YAML block.
 *
 * `shape` selects the profile:
 * - `constant`: `value`;
 * - `gaussian`: `background + amplitude * exp(-|x - center|^2 / width^2)`; with
 *   `widths` (one per axis) instead of `width`, the exponent is
 *   `-sum_a (x_a - center_a)^2 / widths_a^2` over the axes with a nonzero width,
 *   so `widths: [0.05, 0, 0]` is a Gaussian in x alone;
 * - `cone`: `background + amplitude (1 - r / radius)` for `r < radius`, else `background`;
 * - `cosine-bell`: `background + amplitude/2 (1 + cos(pi r / radius))` for
 *   `r < radius`, else `background`;
 * - `linear`: `background + sum_a gradient_a (x_a - center_a)`, constant along
 *   periodic axes (a nonzero gradient along one is an error);
 * - `sine`: `background + amplitude * prod_a sin(2 pi k_a (x_a - origin_a) / L_a + phase_a)`
 *   with `wavenumbers` k_a (0 means constant along that axis, where the
 *   factor is 1) and `phase` one number for every axis or one per axis;
 *   periodic axes need whole k_a, bounded axes take any, so
 *   k_a = 1/2 gives the half wave sin(pi x / L) of a cavity mode;
 * - `step`: `inside` within the box `[low, high]`, `outside` elsewhere;
 * - `checkerboard`: two `values` that alternate between the quarters (3D: eighths) around `center`, the first one above
 *   it along every axis;
 * - `critical-sine`: `background + amplitude sin(theta - sin(theta) / pi)`, `theta` the sum of 2 pi `wavenumbers`
 *   times the coordinates over the box (Henrick, Aslam and Powers, 2005): unlike a sine's, its third derivative
 *   does not vanish at its critical points;
 * - `disc`: `inside` for `r <= radius`, `outside` elsewhere (a ball in 3D);
 * - `slotted-cylinder`: Zalesak's disc in the first two axes, with a slot of `slot_width` along axis 1 that is
 *   `slot_length` deep from the rim at the low side (defaults: a third and five thirds of `radius`);
 * - `jiang-shu`: `background + amplitude` times the Gaussian, square, triangle and half ellipse of Jiang and
 *   Shu (1996) along `axis`, whose interval [-1, 1] is the side of the domain;
 * - `layers`: piecewise constant along `axis` (0, 1, 2 or x, y, z): `values[i]` between
 *   `interfaces[i-1]` and `interfaces[i]` (increasing coordinates; one more value than interfaces).
 *
 * Positions default to the domain centre and radii and widths to a tenth of
 * the shortest side. @p extra_keys are keys of @p spec that the caller reads
 * (such as the `components` of a FormProfile).
 * @throws ConfigError on an unknown shape or bad parameters.
 */
[[nodiscard]] std::unique_ptr<ScalarField> make_scalar_field(const Config& spec, const DecContext& ctx,
                                                             const std::vector<std::string>& extra_keys = {});

/// @brief Names of the available shapes, for `--list-components`.
[[nodiscard]] std::vector<std::string> scalar_field_shapes();

} // namespace gemina
