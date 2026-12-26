/**
 * @file current_source.hpp
 * @brief The prescribed current density J(x, t) = amplitude g(t) profile(x) direction, shared by the
 *        `current` forcing and the initial conditions whose exact solutions it drives.
 */
#pragma once

#include <array>
#include <memory>
#include <string>

#include "gemina/core/config.hpp"
#include "gemina/core/types.hpp"
#include "gemina/discrete/dec_context.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief A separable current density J(x, t) = amplitude g(t) profile(x) direction.
 *
 * Parsed from a `current` forcing block (the key `type` is accepted and
 * ignored, so an initial condition can take the forcing's block through a
 * YAML alias). Keys: `amplitude` (default 1), `direction` (three components,
 * default [0, 0, 1]), `profile` (a scalar profile block, see
 * make_scalar_field(); default 1 everywhere) and `time`:
 *
 * - `constant` (default): g = 1;
 * - `sine`: g = sin(2 pi `frequency` t + `phase`), times the smooth turn-on
 *   r(t) = 1 - exp(-(t / `ramp`)^2) when `ramp` > 0 is given;
 * - `gaussian-pulse`: g = exp(-((t - `center`) / `width`)^2);
 * - `ricker`: g = -2 z exp(-z^2), z = (t - `center`) / `width`, the time
 *   derivative of the Gaussian pulse times `width`, whose integral over all
 *   times vanishes (a dipole that leaves no charge behind).
 */
struct CurrentSource {
    enum class Shape { Constant, Sine, GaussianPulse, Ricker };

    Real amplitude = 1, frequency = 0, phase = 0, ramp = 0, center = 0, width = 1;
    Shape shape = Shape::Constant;
    std::array<Real, 3> direction{0, 0, 1};
    std::shared_ptr<const ScalarField> profile; ///< null means 1 everywhere

    /// @brief Parse a current block, in the variables of @p ctx (scaled with DecContext::scales()). @throws ConfigError on bad keys or values.
    static CurrentSource parse(const Config& block, const DecContext& ctx);

    /// @brief amplitude g(t).
    [[nodiscard]] Real time_factor(Real t) const { return time_derivative(t, 0); }
    /// @brief The @p k-th time derivative of amplitude g(t) (k = 0, 1, 2; any k for constant and plain sine).
    [[nodiscard]] Real time_derivative(Real t, int k) const;
    /// @brief The profile at @p x (1 without one).
    [[nodiscard]] Real profile_at(std::span<const Real> x) const { return profile ? (*profile)(x) : 1.0; }
    /// @brief The name of the time shape.
    [[nodiscard]] std::string shape_name() const;
};

} // namespace gemina
