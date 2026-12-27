/**
 * @file shallow_water_fields.hpp
 * @brief Initial conditions for the (moist) thermal shallow water equations.
 */
#pragma once

#include <functional>
#include <map>
#include <memory>
#include <array>
#include <string>
#include <vector>

#include "gemina/ic/initial_condition.hpp"

namespace gemina {

/**
 * @brief Base of the shallow water initial conditions: named scalar fields
 *        (`h`, `S`, the water densities and any tracers) and the velocity `u`.
 *
 * Scalars are densities (S = h s, Q = h q). Every IC also accepts
 * `tracers`, a map from field names to profile blocks (see
 * make_scalar_field()), for passive tracers declared in `model.variables` and
 * for the water densities in place of its own.
 * A steady IC (steady_) gives its initial fields at every time, so runs
 * report `error_*` against it.
 */
class ShallowWaterFields : public InitialCondition {
public:
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    /// @brief True for a steady state (the initial fields at every time).
    [[nodiscard]] bool has_exact_solution() const override { return steady_; }

protected:
    using Function = std::function<Real(std::span<const Real>)>;
    ShallowWaterFields(std::shared_ptr<const DecContext> ctx, const Config& params);
    /// @brief Define scalar field @p name.
    void set(const std::string& name, Function f);
    /**
     * @brief Define the water densities from the `moisture` block of @p params:
     *        Qv = h (1 - xi) q_sat(h / 2 + b, s), Qc = Qr = 0.
     *
     * q_sat is the SaturationCurve of the entropy `moist-shallow-water`. The
     * block takes `xi` (0), and the curve's `family`, `q0`, `H0`, `g` and `alpha`
     * either directly or from `physics`, the entropy's own block (a YAML
     * alias), so the IC and the model cannot disagree. Without the block
     * Qv = Qc = Qr = 0.
     */
    void set_moisture(const Config& params, Function depth, Function buoyancy, Function topography);
    std::shared_ptr<const DecContext> ctx_;
    VectorFunction velocity_;
    bool steady_ = false; ///< the initial state is an exact steady state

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
 * Qc = Qr = 0, q_sat the SaturationCurve with zero topography, H0 and g of
 * the initial condition and alpha = 20.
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

/**
 * @brief `zonal-flow`: a zonal (or diagonal) jet in thermal geostrophic balance on an f- or beta-plane,
 *        the planar analogue of Williamson case 2, case 5 and the Galewsky jet.
 *
 * The flow u(zeta) runs along t, with zeta the cross-stream coordinate:
 * zeta = y - y_0 and t = (1, 0), or with `diagonal: true` (a square, doubly
 * periodic box of side L) zeta = (x - x_0 + y - y_0)/sqrt(2) taken modulo
 * the period P = L/sqrt(2) and t = (1, -1)/sqrt(2). With
 * f = f0 + beta (y - y_ref) and Phi(zeta) = int_0^zeta f u, the free surface
 * eta = H0 - (Phi - mean Phi)/g and the buoyancy s = g (1 + delta H0^2/eta^2)
 * make (eta^2 s)' = -2 eta Phi', a steady state without topography for any
 * delta (exactly balanced, not only geostrophically). The depth is
 * h = eta - b, S = h s. Phi comes from a 4096-interval table (5-point Gauss
 * per interval, cubic Hermite interpolation with the exact Phi' = f u).
 *
 * `profile`: `uniform` (u = U0), `sine` (u = U0 sin(2 pi zeta / P), P the
 * box's cross-stream period), `galewsky` (u = U0 exp[(4 + 1/(e(e-1)))/D^2]
 * for 0 < e = (zeta - lower)/(upper - lower) < 1, D = (upper - lower)/radius)
 * or `double-galewsky` (that jet minus its mirror image u(P - zeta), so that
 * int u = 0 and Phi is periodic on an f-plane).
 *
 * `params`: `profile` (uniform), `U0` (20, or 80 for the jets), `shift` (0, of the sine across the flow), `f0`
 * (1.0313e-4, 2 Omega sin 45 deg), `beta` (0; with `diagonal` it must be 0),
 * `y_ref` (the box's middle in y), `g` (9.80616), `H0` (the mean free
 * surface, 3e4/g), `delta` (0), `diagonal` (false), `radius` (6.37122e6),
 * `lower` (pi radius / 7) and `upper` (5 pi radius / 14) for the jets,
 * `topography` (a number or profile, the Hamiltonian's again: a YAML
 * alias), `perturbation` ({amplitude (120), center (the box's middle along
 * the flow, the jet's middle across), widths ([radius cos(45 deg)/3,
 * radius/15], along and across)}: h' = amplitude exp(-(d.t/w0)^2 - (d.n/w1)^2)
 * with d the periodic offset from the center; s and the relative humidity
 * are kept, so S and Qv follow h), `moisture` (see set_moisture()) and
 * `tracers`. The state is steady (an exact solution) without perturbation, where there is no topography or, with delta = 0,
 * one that is constant along the flow. With topography and delta != 0 eta is only balanced where
 * b = 0 (as in Williamson case 5, the flow is not steady anyway). With b = -(Phi - mean Phi)/g the topography alone holds
 * the jet and the depth is H0 everywhere, for any ratio of the wave speed sqrt(g H0) to U0.
 * Needs dim 2. The bracket's `coriolis` must be f (a number, or a `linear`
 * profile with gradient [0, beta] and center y_ref).
 */
class ZonalFlow final : public ShallowWaterFields {
public:
    ZonalFlow(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `lake-at-rest`: three thermal-moist states at rest, exact steady solutions for well-balancing.
 *
 * With h0, s0 and the topography b (`topography`, the Hamiltonian's again):
 * `variant: a` has s = s0 and h + b = h0 (the constant-buoyancy lake at rest);
 * `b` needs no topography and has h = h0 (1 + amplitude sin(k.x)) with
 * h^2 s = h0^2 s0; `c` has h = h0 and s = s0 exp(-2 b / h0). Each satisfies
 * s grad(h + b) + (h/2) grad s = 0, so u = 0 for all time.
 *
 * `params`: `variant` (a), `h0` (750), `s0` (9.80616), `topography`,
 * `amplitude` (0.1) and `wavenumbers` (whole numbers per periodic axis,
 * default 1 along x) for variant b, `moisture` (see set_moisture()) and
 * `tracers`. Dim 1 or 2.
 */
class LakeAtRest final : public ShallowWaterFields {
public:
    LakeAtRest(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `geostrophic-adjustment`: a Gaussian height anomaly released from rest on a doubly periodic f-plane.
 *
 * h = H0 (1 + epsilon sum_images exp(-|x - c|^2/R^2)), u = 0 and
 * s = s0 (1 + `buoyancy_amplitude` exp(-|x - c|^2/R^2)), S = h s. With
 * uniform s and no moisture the IC carries the exact solution of the
 * equations linearized about rest (valid to O(epsilon^2)): per Fourier mode,
 * with w^2 = f^2 + s0 H0 K^2,
 * h_k(t) = h_k(0) [1 - s0 H0 K^2 (1 - cos w t)/w^2], the divergence
 * s0 K^2 h_k(0) sin(w t)/w and the vorticity -f s0 K^2 h_k(0)(1 - cos w t)/w^2,
 * summed over every mode with exp(-K^2 R^2/4) above 1e-16.
 *
 * `params`: `f` (1e-4; the bracket's `coriolis`), `s0` (9.80616), `H0`
 * (750), `epsilon` (0.01), `radius` R (the deformation radius
 * sqrt(s0 H0)/f, at most an eighth of the box), `center` (the box's middle), `buoyancy_amplitude` (0),
 * `moisture` (see set_moisture()) and `tracers`. Needs dim 2, doubly periodic.
 */
class GeostrophicAdjustment final : public ShallowWaterFields {
public:
    GeostrophicAdjustment(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return exact_; }

private:
    struct Mode {
        Real kx, ky, h0, k2;
    };
    [[nodiscard]] std::vector<Mode> active_modes() const;
    bool exact_ = false;
    Real f_ = 1e-4, s0_ = 9.80616, H0_ = 750, amp_ = 0, radius_ = 1;
    std::array<Real, 2> centre_{}, lengths_{};
    int nx_ = 0, ny_ = 0;
};

/**
 * @brief `kelvin-wave`: a coastal Kelvin wave on an f-plane, trapped at one wall of a channel.
 *
 * With c = sqrt(s0 H0), the distance d from the wall and D = +1 or -1 the direction that has the
 * wall on its right for f > 0 (on its left for f < 0),
 *
 *     h = H0 (1 + epsilon exp(-|f| d / c) sin(k (x - D c t))),   u = D c (h / H0 - 1),   v = 0,
 *
 * and S = s0 h: an exact solution of the equations linearized about rest
 * (valid to O(epsilon)), with no flow through either wall. The velocity
 * along the wall is largest on the wall, so the case tests how a scheme treats it.
 *
 * `params`: `f` (1e-4; the bracket's `coriolis`), `s0` (9.80616), `H0`
 * (750), `epsilon` (1e-4), `wavenumber` (whole number of waves along x, 1)
 * and `wall` (`y-low` or `y-high`). Needs dim 2, periodic in x with walls in y.
 */
class KelvinWave final : public ShallowWaterFields {
public:
    KelvinWave(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }

private:
    [[nodiscard]] ScalarFunction elevation(Real t) const; ///< h / H0 - 1
    Real s0_ = 9.80616, H0_ = 750, epsilon_ = 1e-4;
    Real k_ = 0, decay_ = 0, speed_ = 0, x0_ = 0, wall_ = 0, inward_ = 1; // speed_ = D c
};

/**
 * @brief `buoyancy-patch`: a disc of other buoyancy that a uniform flow carries along.
 *
 *     s = s0 (1 + jump P(r)),   h = H0 sqrt(s0 / s),   u = velocity,   S = s h,
 *
 * with r the distance from the centre, periodic along periodic axes, which moves with the flow,
 * and P = (1 - tanh((r - radius) / width)) / 2, or the step from 1 to 0 at the radius with
 * width 0. The pressure s h^2 / 2 is uniform, so without rotation the patch keeps its shape: an
 * exact solution for every size of the jump. It tests how a scheme transports a buoyancy front.
 * The `tracers` move with the flow too, so the exact solution has them as well.
 *
 * `params`: `velocity` (one number per axis, default 10 along each), `s0` (9.80616), `H0` (750),
 * `jump` (0.2), `center` (the middle of the box), `radius` (a quarter of
 * the shortest side) and `width` (a tenth of it). Needs dim 1 or 2 and a mesh without walls; the
 * bracket's `coriolis` must be 0.
 */
class BuoyancyPatch final : public ShallowWaterFields {
public:
    BuoyancyPatch(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }

private:
    [[nodiscard]] ScalarFunction buoyancy(Real t) const;
    Real s0_ = 9.80616, H0_ = 750, jump_ = 0.2, radius_ = 1, width_ = 0;
    std::vector<Real> velocity_field_, centre_, lengths_;
};

/**
 * @brief `thermal-vortex`: a round vortex at uniform depth, held by its buoyancy.
 *
 * About a centre, with rho = r / radius, the swirl u(r) (counterclockwise for U0 > 0) and
 *
 *     h = H0,   ds/dr = (2 / H0) (u^2 / r + f u),   S = s h
 *
 * balance exactly: at uniform depth the pressure force is that of the buoyancy, (H0 / 2) grad s. `profile`:
 *
 * - `compact` (default): u = U0 c rho (1 - rho^2)^p inside the radius and 0 outside, c so that the largest speed is U0. A steady
 *   solution of the nonlinear equations on every mesh that contains it, with p - 1 continuous derivatives. With f = 0 it
 *   can move with a uniform `velocity`, also an exact solution.
 * - `gaussian`: u = U0 rho exp((1 - rho^2) / 2), largest at the radius: the thermal instability of Tambyah, Lee and
 *   Bauer (arXiv:2411.08064, section 5.2) with the `perturbation` {amplitude (0.01), waves (4)}: with
 *   e = amplitude exp(-60 (rho - 1/2)^2) sin(6 pi (rho - 1/2)) cos(waves phi), h = H0 (1 - e), s has s0 e
 *   more and each component of u has sqrt(s0 H0) e more. Its tails do not end, so it is no exact solution in a periodic box.
 *
 * s0 is the buoyancy far from the vortex. On an annulus the vortex sits by default around the hole, whose walls it flows along.
 *
 * `params`: `profile`, `U0` (10), `f` (0; the bracket's `coriolis`), `s0` (9.80616), `H0` (750), `radius` (a quarter of the shortest side; on an
 * annulus the outer radius), `center` (the middle), `power` p (6), `velocity` ([0, 0]; compact, f = 0, no walls), `perturbation` and `tracers`
 * (their exact solution is not known). Needs dim 2.
 */
class ThermalVortex final : public ShallowWaterFields {
public:
    ThermalVortex(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;

private:
    struct Place {
        Real d0, d1, rho; ///< the offset from the centre, over the radius
    };
    [[nodiscard]] Place place(std::span<const Real> x, Real t) const;
    [[nodiscard]] Real speed_over_rho(Real rho) const; ///< u / rho, regular at the centre
    [[nodiscard]] Real buoyancy(Real rho) const;
    [[nodiscard]] Real perturbation(const Place& p) const;
    bool compact_ = true;
    Real U0_ = 10, f_ = 0, s0_ = 9.80616, H0_ = 750, radius_ = 1, power_ = 6, factor_ = 1, amplitude_ = 0;
    int waves_ = 4;
    std::array<Real, 2> centre_{}, velocity_field_{}, lengths_{};
    std::array<bool, 2> periodic_{};
};

/**
 * @brief `geostrophic-gyre`: a flow in geostrophic balance on an f-plane that runs along the walls of a basin.
 *
 *     h = H0 (1 + epsilon X(x) Y(y)),   u = (s0 / f) (-h_y, h_x),   S = s0 h,
 *
 * with X and Y sines that vanish on walls, sin(m pi (x - x0) / L), or sin(2 m pi (x - x0) / L)
 * along a periodic axis. The depth is constant along the walls, so no fluid crosses
 * them. A steady solution of the equations linearized about rest (valid to
 * O(epsilon)).
 *
 * `params`: `f` (1e-4; the bracket's `coriolis`), `s0` (9.80616), `H0`
 * (750), `epsilon` (1e-4) and `wavenumbers` ([1, 1]). Needs dim 2.
 */
class GeostrophicGyre final : public ShallowWaterFields {
public:
    GeostrophicGyre(std::shared_ptr<const DecContext> ctx, const Config& params);
};

} // namespace gemina
