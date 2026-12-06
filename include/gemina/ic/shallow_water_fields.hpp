/**
 * @file shallow_water_fields.hpp
 * @brief Initial conditions for the (moist) thermal shallow water equations.
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <string>

#include "gemina/ic/initial_condition.hpp"

namespace gemina {

/**
 * @brief Base of the shallow water initial conditions: named scalar fields
 *        (`h`, `S`, the water densities and any tracers) and the velocity `u`.
 *
 * Scalars are densities (S = h s, Q = h q). Every IC also accepts
 * `tracers`, a map from extra field names to profile blocks (see
 * make_scalar_field()), for passive tracers declared in `model.variables`.
 */
class ShallowWaterFields : public InitialCondition {
public:
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;

protected:
    using Function = std::function<Real(std::span<const Real>)>;
    ShallowWaterFields(std::shared_ptr<const DecContext> ctx, const Config& params);
    /// @brief Define scalar field @p name.
    void set(const std::string& name, Function f);
    std::shared_ptr<const DecContext> ctx_;
    VectorFunction velocity_;

private:
    std::map<std::string, std::unique_ptr<ScalarField>> fields_;
};

/**
 * @brief `double-vortex`: two balanced vortices in a doubly periodic box
 *        (DIMSWE's DoubleVortex), on any box size.
 *
 * h = H0 - dh (e1 + e2 - 4 pi sx sy / (Lx Ly)) with periodic Gaussians e_i
 * centred at (1/2 -+ ox) Lx, (1/2 -+ oy) Ly, the velocity in geostrophic
 * balance with the Coriolis parameter f, and the buoyancy
 * s = g (1 + c exp(-r^2 / (a D)^2)) with r measured from the box centre and
 * D = Lx/2; S = h s. With the moist model, Qv = h (1 - zeta) q_sat(h, s),
 * Qc = Qr = 0, q_sat as in three-way-physics with zero topography.
 *
 * `params` (defaults are DIMSWE's, for a 5000 km box): `f` (6.147e-5; must
 * match the bracket's `coriolis`), `g` (9.80616), `H0` (750), `dh` (75),
 * `ox`, `oy` (0.1), `sigma` (3/40 of Lx), `c` (0.05), `a` (1/3),
 * `zeta` (0), `q0` (0.002), `tracers`. Needs dim 2.
 */
class DoubleVortex final : public ShallowWaterFields {
public:
    DoubleVortex(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `density-wave`: h = 1 + f / (4 pi g) sin(4 pi y / Ly), u = (0, sin(2 pi x / Lx)), S = g h
 *        (DIMSWE's DensityWave), in a doubly periodic box.
 *
 * `params`: `f` (5; must match the bracket's `coriolis`), `g` (5), `tracers`. Needs dim 2.
 */
class DensityWave final : public ShallowWaterFields {
public:
    DensityWave(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `shallow-water-gaussian`: a fluid at rest with a periodic Gaussian
 *        bump in the depth and a Gaussian buoyancy anomaly (DIMSWE's Gaussian, in 1D or 2D).
 *
 * h = H0 + dh exp(-|x'|^2 / 2), x'_a = L_a / (pi sigma_a) sin(pi (x_a - c_a) / L_a)
 * about the box centre c, s = g (1 + c exp(-r^2 / (a L_0 / 2)^2)), S = h s, u = 0.
 *
 * `params`: `g` (9.80616), `H0` (750), `dh` (75), `sigma` (3/40 of each
 * side), `c` (0.05), `a` (1/3), `tracers`.
 */
class ShallowWaterGaussian final : public ShallowWaterFields {
public:
    ShallowWaterGaussian(std::shared_ptr<const DecContext> ctx, const Config& params);
};

} // namespace gemina
