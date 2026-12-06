/**
 * @file maxwell_fields.hpp
 * @brief Exact electromagnetic fields: a plane wave and a cavity mode.
 */
#pragma once

#include <array>

#include "gemina/ic/initial_condition.hpp"

namespace gemina {

/**
 * @brief `plane-wave`: E = A p cos(k.(x - x0) - w t + phase), H = k x E / (mu w), in a periodic 3D box.
 *
 * `params`: `wavenumbers` (integers n_a, k_a = 2 pi n_a / L_a; default
 * [1, 0, 0]), `polarization` (projected onto the plane normal to k; default
 * the axis least aligned with k), `amplitude` (1), `phase` (0), `epsilon`
 * and `mu` (1; they set w = |k| / sqrt(eps mu) and must match the medium).
 */
class PlaneWave final : public InitialCondition {
public:
    PlaneWave(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }
    /// @brief Angular frequency w.
    [[nodiscard]] Real frequency() const noexcept { return omega_; }

private:
    std::array<Real, 3> k_{}, p_{}, origin_{};
    Real amplitude_ = 1, phase_ = 0, mu_ = 1, omega_ = 0;
};

/**
 * @brief `cavity-mode`: a standing wave in a box with perfectly conducting walls.
 *
 * E_x = A_x cos(k_x x) sin(k_y y) sin(k_z z) cos(w t), and cyclically, with
 * k_a = pi m_a / L_a and A normal to k, so tangential E vanishes on every
 * wall; H = -(curl E) sin(w t) / (mu w).
 *
 * `params`: `modes` (integers m_a >= 0, at least two nonzero; default
 * [1, 1, 0]), `polarization` (projected onto the plane normal to k),
 * `amplitude` (1), `epsilon` and `mu` (1). Needs every axis bounded.
 */
class CavityMode final : public InitialCondition {
public:
    CavityMode(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }
    /// @brief Angular frequency w.
    [[nodiscard]] Real frequency() const noexcept { return omega_; }

private:
    std::array<Real, 3> k_{}, A_{}, origin_{};
    Real mu_ = 1, omega_ = 0;
};

} // namespace gemina
