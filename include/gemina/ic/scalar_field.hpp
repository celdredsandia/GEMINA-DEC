/**
 * @file scalar_field.hpp
 * @brief Smooth and non-smooth scalar profiles used by initial conditions.
 */
#pragma once

#include <memory>
#include <span>
#include <vector>

#include "gemina/core/config.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"

namespace gemina {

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
 * - `sine`: `background + amplitude * prod_a sin(2 pi k_a (x_a - origin_a) / L_a + phase)`
 *   with `wavenumbers` k_a (0 means constant along that axis, where the
 *   factor is 1); periodic axes need whole k_a, bounded axes take any, so
 *   k_a = 1/2 gives the half wave sin(pi x / L) of a cavity mode;
 * - `step`: `inside` within the box `[low, high]`, `outside` elsewhere.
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
