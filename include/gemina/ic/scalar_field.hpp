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
 * - `gaussian`: `background + amplitude * exp(-|x - center|^2 / width^2)`;
 * - `cosine-bell`: `background + amplitude/2 (1 + cos(pi r / radius))` for
 *   `r < radius`, else `background`;
 * - `sine`: `background + amplitude * prod_a sin(2 pi k_a (x_a - origin_a) / L_a + phase)`
 *   with integer `wavenumbers` k_a (0 means constant along that axis, where the
 *   factor is 1);
 * - `step`: `inside` within the box `[low, high]`, `outside` elsewhere.
 *
 * Positions default to the domain centre and radii and widths to a tenth of
 * the shortest side.
 * @throws ConfigError on an unknown shape or bad parameters.
 */
[[nodiscard]] std::unique_ptr<ScalarField> make_scalar_field(const Config& spec, const DecContext& ctx);

/// @brief Names of the available shapes, for `--list-components`.
[[nodiscard]] std::vector<std::string> scalar_field_shapes();

} // namespace gemina
