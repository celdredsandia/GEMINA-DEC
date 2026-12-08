/**
 * @file maxwell_fields.hpp
 * @brief Exact electromagnetic fields: a plane wave and a cavity mode.
 */
#pragma once

#include <array>
#include <complex>
#include <memory>

#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief `plane-wave`: E = A p cos(k.(x - x0) - w t + phase), H = k x E / (mu w), in a periodic 3D box.
 *
 * `params`: `wavenumbers` (integers n_a, k_a = 2 pi n_a / L_a; default
 * [1, 0, 0]), `polarization` (projected onto the plane normal to k; default
 * the axis least aligned with k), `amplitude` (1), `phase` (0), `epsilon`
 * and `mu` (1; they set w = |k| / sqrt(eps mu) and must match the medium).
 *
 * **Damped waves.** For the `dissipative-em` bracket with constant
 * `coefficients: hat`, the keys `conductivity` (C_jj), `magnetization_relaxation`
 * (C_HH) and `polarization_relaxation` (C_EE), default 0, must match the
 * bracket's. The fields are then the decaying mode
 *
 *     E = Re(A p exp(i (k.x + phase) + lambda t)),
 *     H = Re(-i (k x A p) / (mu lambda + b) exp(i (k.x + phase) + lambda t)),
 *
 * with lambda the root of (eps lambda + a)(mu lambda + b) + |k|^2 = 0 with
 * negative imaginary part (a = C_jj + C_HH |k|^2, b = C_EE |k|^2), which is
 * -i w without damping. `temperature` (a number or a scalar profile block)
 * sets the scalar `T` for a Hamiltonian with an internal energy.
 */
class PlaneWave final : public InitialCondition {
public:
    PlaneWave(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~PlaneWave() override;
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }
    /// @brief Angular frequency w of the undamped wave.
    [[nodiscard]] Real frequency() const noexcept { return omega_; }
    /// @brief The complex rate lambda (-i w without damping).
    [[nodiscard]] std::complex<Real> rate() const noexcept { return lambda_; }

private:
    std::array<Real, 3> k_{}, p_{}, origin_{};
    Real amplitude_ = 1, phase_ = 0, mu_ = 1, omega_ = 0;
    std::complex<Real> lambda_{0, 0}, h_factor_{0, 0};
    std::unique_ptr<ScalarField> temperature_;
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
