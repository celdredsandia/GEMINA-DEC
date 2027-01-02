/**
 * @file maxwell_fields.hpp
 * @brief Exact electromagnetic fields: plane waves, cavity modes, electrostatic states, fields driven by a
 *        prescribed current, pulses in layered or impedance-matched media, and modes of an annulus.
 *
 * All but the last are solutions on the box of `mesh.lengths`. They hold on every map of that box to itself
 * (DecContext::keeps_box()); on other meshes they start a run and has_exact_solution() is false.
 */
#pragma once

#include <array>
#include <complex>
#include <map>
#include <memory>
#include <mutex>
#include <vector>

#include "gemina/forcings/current_source.hpp"
#include "gemina/ic/initial_condition.hpp"
#include "gemina/ic/scalar_field.hpp"

namespace gemina {

/**
 * @brief Damping keys shared by the exact Maxwell fields: the constant hatted coefficients of the
 *        `dissipative-em` bracket that act on the fields.
 *
 * `conductivity` (C_jj), `magnetization_relaxation` (C_HH) and
 * `polarization_relaxation` (C_EE), default 0, must match the bracket's.
 * For a divergence-free mode with curl curl = |k|^2 they enter the modal
 * equations as a = C_jj + C_HH |k|^2 and b = C_EE |k|^2:
 *
 *     eps e' = |k|^2 eta - a e - c g(t),   mu eta' = -e - b eta,
 *
 * with E = e(t) E_hat(x), H = eta(t) curl E_hat(x) and a current
 * J = c g(t) E_hat(x). Thermoelectric coupling is not included (it couples
 * the fields to a nonuniform temperature).
 */
struct FieldDamping {
    Real conductivity = 0, magnetization = 0, polarization = 0;
    /// @brief Read the three keys from @p params. @throws ConfigError on a negative value.
    static FieldDamping read(const Config& params);
};

/**
 * @brief `plane-wave`: E = A p cos(k.(x - x0) - w t + phase), H = k x E / (mu w), in a 3D box.
 *
 * `params`: `wavenumbers` (integers n_a, k_a = 2 pi n_a / L_a; default
 * [1, 0, 0]), `polarization` (projected onto the plane normal to k; default
 * the axis least aligned with k), `amplitude` (1), `phase` (0), `epsilon`
 * and `mu` (1; they set w = |k| / sqrt(eps mu) and must match the medium).
 *
 * **Damped waves.** For the `dissipative-em` bracket with constant
 * `coefficients: hat`, the keys of FieldDamping must match the bracket's.
 * The fields are then the decaying mode
 *
 *     E = Re(A p exp(i (k.x + phase) + lambda t)),
 *     H = Re(-i (k x A p) / (mu lambda + b) exp(i (k.x + phase) + lambda t)),
 *
 * with lambda the root of (eps lambda + a)(mu lambda + b) + |k|^2 = 0 with
 * negative imaginary part (a = C_jj + C_HH |k|^2, b = C_EE |k|^2), which is
 * -i w without damping; of two real roots (an overdamped wave) the slower.
 * `temperature` (a number or a scalar profile block) sets the scalar `T` for
 * a Hamiltonian with an internal energy.
 *
 * **Discrete wavenumber.** With `discrete_wavenumber: true`, |k|^2 becomes
 * the Yee grid's K_h^2 = sum_a (2 / dx_a)^2 sin^2(k_a dx_a / 2) and H is
 * scaled by prod_{a != c} sinc(k_a dx_a / 2) (c the axis of the
 * polarization, which must be a coordinate axis). The fields are then the
 * exact solution of the semi-discrete Yee equations, so the remaining error
 * is the time integrator's.
 *
 * **Boundaries.** Each axis is periodic, or open at both faces (the n_a need not be integers there), or has conducting walls
 * that the wave runs along with E normal to them. `reflected_at`, the name of an open face that the wave meets at the angle
 * theta to its normal, adds the wave that the first-order absorbing condition (AbsorbingBoundary) reflects there: R times
 * the tangential E in the plane of incidence and -R times the E normal to that plane, R = (1 - cos theta) / (1 + cos theta).
 * The fields are then exact with that face `transmissive`. The other open faces must be `inflow` with `moving: true` and the
 * same wave, but for a face that the wave leaves along the normal.
 */
class PlaneWave final : public InitialCondition {
public:
    PlaneWave(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~PlaneWave() override;
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return on_box_; }
    [[nodiscard]] int quadrature_order() const override { return discrete_ ? kExactIntegrals : InitialCondition::quadrature_order(); }
    /// @brief Angular frequency w of the undamped wave.
    [[nodiscard]] Real frequency() const noexcept { return omega_; }
    /// @brief The complex rate lambda (-i w without damping).
    [[nodiscard]] std::complex<Real> rate() const noexcept { return lambda_; }

private:
    /// Add the wave reflected at the @p side (-1 or 1) face of @p axis, @p at from the origin.
    void reflect(int axis, Real side, Real at, const std::string& path);
    bool reflected_ = false;
    Real reflected_phase_ = 0;
    std::array<Real, 3> kr_{}, pr_{};
    std::array<Real, 3> k_{}, p_{}, origin_{};
    Real amplitude_ = 1, phase_ = 0, mu_ = 1, omega_ = 0;
    std::complex<Real> lambda_{0, 0}, h_factor_{0, 0};
    std::unique_ptr<ScalarField> temperature_;
    bool discrete_ = false; // `discrete_wavenumber`
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
};

/**
 * @brief `cavity-mode`: a standing wave in a box with perfectly conducting walls, optionally damped
 *        and driven by a current with the mode's shape.
 *
 * The mode is E_hat_x = p_x cos(k_x x) sin(k_y y) sin(k_z z), and cyclically,
 * with k_a = pi m_a / L_a and p normal to k, so tangential E vanishes on
 * every wall. The fields are E = e(t) E_hat and H = eta(t) curl E_hat, with
 * (e, eta) from the modal equations of FieldDamping, starting from
 * e(0) = `amplitude`, eta(0) = 0. Without damping or current this is
 * E = A E_hat cos(w t), H = -(curl E_hat) A sin(w t) / (mu w).
 *
 * `params`: `modes` (integers m_a >= 0, at least two nonzero; default
 * [1, 1, 0]), `polarization` (projected onto the plane normal to k),
 * `amplitude` (1), `epsilon` and `mu` (1), the damping keys of FieldDamping,
 * `temperature` (as for `plane-wave`), `discrete_wavenumber` (as for
 * `plane-wave`) and `current`: the block of the `current` forcing that drives
 * the cavity (give the same block, for example through a YAML alias). Its
 * profile times its direction must be a multiple c of E_hat (checked at 24^3
 * points); the mode then obeys the modal equations with that c and the
 * forcing's g(t), solved exactly by Duhamel's formula (Gauss quadrature).
 * Needs every axis bounded.
 */
class CavityMode final : public InitialCondition {
public:
    CavityMode(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~CavityMode() override;
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return on_box_; }
    [[nodiscard]] int quadrature_order() const override { return discrete_ ? kExactIntegrals : InitialCondition::quadrature_order(); }
    /// @brief Angular frequency w of the undamped mode (with K_h under `discrete_wavenumber`).
    [[nodiscard]] Real frequency() const noexcept { return omega_; }
    /// @brief The projection c of the driving current on the mode (0 without a current).
    [[nodiscard]] Real projection() const noexcept { return proj_; }
    /// @brief The modal amplitudes (e, eta) at time @p t.
    [[nodiscard]] std::array<Real, 2> amplitudes(Real t) const;

private:
    std::array<Real, 3> k_{}, p_{}, origin_{};
    Real eps_ = 1, mu_ = 1, omega_ = 0, kk_ = 0, amp_ = 1, proj_ = 0, h_scale_ = 1;
    FieldDamping damping_;
    std::unique_ptr<CurrentSource> current_;
    std::unique_ptr<ScalarField> temperature_;
    bool discrete_ = false; // `discrete_wavenumber`
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
};

/**
 * @brief `electrostatic`: the static field of a sinusoidal charge, E = -grad phi, H = 0, relaxing in a conductor.
 *
 * phi = rho0 / (eps |k|^2) prod_a sin(k_a (x_a - x0_a)) over the axes with
 * n_a != 0, with k_a = 2 pi n_a / L_a on periodic axes and k_a = pi n_a / L_a
 * on bounded ones (phi = 0 on the walls, so tangential E vanishes there),
 * so that div(eps E) = rho0 prod_a sin(...). With a conductivity sigma
 * (C_jj of `dissipative-em`, `hat` coefficients) the charge and the field
 * decay as exp(-sigma t / eps) and B stays zero.
 *
 * `params`: `wavenumbers` (integers n_a; default [1, 1, 1]; every bounded
 * axis needs n_a >= 1), `amplitude` rho0 (1; 0 gives a medium at rest with
 * no exact solution, the start of runs that a source or a temperature drives),
 * `epsilon` (1), `conductivity` (0), `temperature` (as for `plane-wave`) and
 * `discretization`:
 * - `potential` (default): the initial condition gives the potential `phi`,
 *   and the `maxwell` Hamiltonian sets E = -d phi on the primal edges and
 *   D = star_eps E, so dE = 0 exactly and the state is exactly static (or,
 *   with Ohmic conduction, every edge decays exactly as exp(-sigma t / eps));
 * - `flux`: D is the face flux of eps E, as for the other initial
 *   conditions, which is not exactly curl-free on the grid: B of the size of
 *   the truncation error appears and oscillates.
 */
class Electrostatic final : public InitialCondition {
public:
    Electrostatic(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~Electrostatic() override;
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return coef_ != 0 && on_box_; }

private:
    std::array<Real, 3> k_{}, origin_{};
    std::array<bool, 3> active_{};
    Real coef_ = 0, rate_ = 0;
    bool potential_ = true;
    std::unique_ptr<ScalarField> temperature_;
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
};

/**
 * @brief `current-driven`: the fields that a current varying along one axis drives in a periodic box,
 *        from rest, in vacuum or a conducting medium.
 *
 * The current is the `current` forcing's J = g(t) P(x_axis) d with d normal
 * to the axis `axis`. P is expanded in a Fourier series along the axis
 * (`modes` terms, default 512, from 8 samples per term); every term is a
 * divergence-free mode with |k|^2 = k_n^2 and obeys the modal equations of
 * FieldDamping, solved exactly from rest by Duhamel's formula. The constant
 * term (k = 0) is the uniform current of a conductor: eps e' = -sigma e - g.
 *
 * `params`: `current` (the forcing's block, for example through a YAML
 * alias), `axis` (0), `epsilon` and `mu` (1), the damping keys of
 * FieldDamping, `modes`, `temperature` and `discrete_wavenumber` (as for
 * `plane-wave`; k_n^2 becomes K_h^2 and H is scaled by sinc(k_n dx / 2), so
 * the fields are the exact solution of the semi-discrete Yee equations).
 * Covers a current sheet radiating in vacuum, the skin effect of an
 * oscillating sheet in a conductor and a uniform current in a conductor.
 */
class CurrentDriven final : public InitialCondition {
public:
    CurrentDriven(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~CurrentDriven() override;
    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return on_box_; }
    [[nodiscard]] int quadrature_order() const override { return discrete_ ? kExactIntegrals : InitialCondition::quadrature_order(); }

private:
    struct Term {
        Real k, cos_coef, sin_coef, kk, h_scale;
    };
    /// Modal amplitudes (e, eta) of every term at time t (cached for the last time asked).
    const std::vector<std::array<Real, 2>>& responses(Real t) const;

    int axis_ = 0;
    Real eps_ = 1, mu_ = 1, origin_ = 0;
    std::array<Real, 3> dir_{}, hdir_{};
    FieldDamping damping_;
    CurrentSource current_;
    std::vector<Term> terms_;
    std::unique_ptr<ScalarField> temperature_;
    mutable std::mutex mutex_;
    mutable Real cached_t_ = -1;
    mutable std::vector<std::array<Real, 2>> cached_;
    bool discrete_ = false; // `discrete_wavenumber`
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
};

/**
 * @brief `matched-pulse`: a pulse crossing an impedance-matched medium eps = mu = n(x) without reflection.
 *
 * Along the axis `axis` of a periodic box, with eps = mu = n(x_axis) (the
 * impedance sqrt(mu / eps) is 1 everywhere), the travel time
 * tau(x) = int n dx turns Maxwell's equations into the vacuum ones, so
 *
 *     E = A f(tau(x) - tau(x0) - s t) p,   H = s A f(...) (e_axis x p),
 *
 * with f(z) = exp(-(z / w)^2), periodic in tau with period int_0^L n dx unless both faces of the axis are open, and
 * s = `direction` (+1 or -1). The pulse keeps its shape in tau while it
 * squeezes in x by 1/n, for any n, smooth or discontinuous.
 *
 * `params`: `index` (n, a number or a scalar profile that varies only along
 * the axis; give the same profile as `epsilon` and `mu` of the Hamiltonian,
 * for example through a YAML alias), `axis` (0), `polarization` (a
 * coordinate axis normal to `axis`; default the next axis), `center` x0,
 * `width` w (in travel time, default a tenth of the period), `amplitude` A
 * (1) and `direction` (1). The exact solution holds in the varying medium
 * (exact_in_medium()).
 */
class MatchedPulse final : public InitialCondition {
public:
    MatchedPulse(std::shared_ptr<const DecContext> ctx, const Config& params);
    ~MatchedPulse() override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return on_box_; }
    [[nodiscard]] bool exact_in_medium() const override { return true; }
    /// @brief The travel time tau(x_axis) from the origin of the axis.
    [[nodiscard]] Real travel_time(Real x) const;

private:
    int axis_ = 0, pol_ = 1, dir_ = 1;
    Real amplitude_ = 1, width_ = 1, tau0_ = 0, period_ = 1, origin_ = 0, length_ = 1, h_ = 1;
    std::vector<Real> table_; // tau at the sample points origin + i h
    std::unique_ptr<ScalarField> index_;
    Real constant_ = 1;
    std::array<Real, 3> centre_{};
    bool open_ = false;   // both ends of the axis are open: the pulse is not periodic
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
};

/**
 * @brief `layered-pulse`: a pulse in a periodic medium of two dielectric layers, with every reflection
 *        and transmission (Fresnel's coefficients) summed exactly.
 *
 * Along the axis `axis` the medium is eps = `inside` for low < x < high and
 * `outside` elsewhere (the `step` profile of the Hamiltonian's `epsilon`,
 * given again as `epsilon`, for example through a YAML alias; mu is the
 * constant `mu`). A Gaussian pulse E = A exp(-((x - x0) / w)^2) p starts in
 * one layer, moving in `direction`. In travel-time coordinates every layer
 * is vacuum, and each interface splits a wave packet into a reflected
 * (coefficient (Z2 - Z1) / (Z2 + Z1) for E) and a transmitted one
 * (2 Z2 / (Z2 + Z1)), Z = sqrt(mu / eps). The exact solution is the sum of
 * all packets, each restricted to its layer (the method of images, exact at
 * every time); packets below 1e-14 of the amplitude are dropped.
 *
 * `params`: `epsilon` (a `step` profile block), `mu` (1), `axis` (0),
 * `polarization` (as for `matched-pulse`), `center` x0, `width` w,
 * `amplitude` A and `direction`. The pulse must start at least 7 widths away
 * from both interfaces.
 */
class LayeredPulse final : public InitialCondition {
public:
    LayeredPulse(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return on_box_; }
    [[nodiscard]] bool exact_in_medium() const override { return true; }

    /// @brief A wave packet in travel-time coordinates: A f(theta - p0 - dir t) on [lo, hi].
    struct Packet {
        Real amp, p0, lo, hi;
        int dir, layer;
    };
    /// @brief The packets alive up to time @p t.
    [[nodiscard]] std::vector<Packet> packets(Real t) const;

private:
    int axis_ = 0, pol_ = 1, dir0_ = 1, layer0_ = 0;
    Real amplitude_ = 1, tw_ = 1, theta0_ = 0, origin_ = 0, length_ = 1, mu_ = 1;
    std::array<Real, 2> eps_{}, speed_{}, imp_{}; // layer 0 inside, layer 1 outside
    Real low_ = 0, high_ = 0;                     // inside interval in x (relative to the origin)
    Real theta_low_ = 0, theta_high_ = 0, period_ = 0;
    [[nodiscard]] Real theta(Real x) const; // travel time from the axis origin, x relative to the origin
    [[nodiscard]] int layer_of(Real x) const;
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
};

/**
 * @brief `layered-cavity`: a standing wave in a box with conducting walls, half filled with a dielectric.
 *
 * eps = `left` for x < d and `right` for x > d along x (the `step` profile of
 * the Hamiltonian's `epsilon`, given again as `epsilon`; it must reach one x
 * wall and span y and z), mu = 1. The mode is E = E_z(x, y) z with
 * E_z = X(x) sin(k_y y) cos(w t), k_y = pi m / L_y, X'' + q^2 X = 0 with
 * q^2 = eps w^2 - k_y^2 in each layer (negative, so X evanescent, in a
 * layer below its cutoff), X(0) = X(L_x) = 0 and X, dX/dx continuous at d:
 * sn_l(d) cs_r(L_x - d) + cs_l(d) sn_r(L_x - d) = 0 with sn = sin(qx)/q,
 * cs = cos(qx) (sinh, cosh when q^2 < 0). `root` (1) picks the root w of
 * that equation in increasing order (root 1 is the fundamental, which is
 * evanescent in the low-eps layer when the contrast is large), `mode_y` m (1) and
 * `amplitude` the scale. H = -(curl E) sin(w t) / w. Needs every axis
 * bounded and holds in the layered medium (exact_in_medium()).
 *
 * That is `polarization: tm` (the default). With `te`, for a periodic z axis, the magnetic field is along z and E crosses the
 * interface:
 * H_z = Y(x) cos(k_y y) cos(w t) and E = curl(H_z z) tan(w t) / (eps w), zero at the start, with dY/dx = 0 on the walls and
 * Y, (dY/dx) / eps continuous at d: q_l^2 sn_l(d) cs_r(L_x - d) / eps_l + q_r^2 sn_r(L_x - d) cs_l(d) / eps_r = 0. Where the
 * interface is off the vertex planes, compare B alone: the edges across it have their integrals of E from a quadrature
 * that does not see the jump.
 */
class LayeredCavity final : public InitialCondition {
public:
    LayeredCavity(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return on_box_; }
    [[nodiscard]] bool exact_in_medium() const override { return true; }
    /// @brief The angular frequency w.
    [[nodiscard]] Real frequency() const noexcept { return omega_; }

private:
    [[nodiscard]] std::array<Real, 2> profile(Real x) const; // X and X', or Y and Y'
    static Real sn(Real q2, Real x);
    static Real cs(Real q2, Real x);
    Real d_ = 0.5, lx_ = 1, ky_ = 0, omega_ = 0, alpha_ = 0, beta_ = 0, c_ = 1, amp_ = 1, el_ = 1, er_ = 1;
    std::array<Real, 3> origin_{};
    bool on_box_ = true; // DecContext::keeps_box(): elsewhere the fields only start a run
    bool te_ = false;    // H along z
};

/**
 * @brief `annulus-mode`: a standing wave between two conducting cylinders, on a mesh with `geometry: annulus`.
 *
 * With r, theta the polar coordinates about the centre, k the `root`-th (1) positive root of the condition at the
 * outer circle and nu the angular wavenumber, the function u = R(r) g(nu (theta - angles[0])) solves
 * -Laplace u = k^2 u and w = k / sqrt(eps mu):
 *
 * - `polarization: tm` (the default): R = J_nu(k r) Y_nu(k r0) - Y_nu(k r) J_nu(k r0), zero on both circles, g = sin;
 *   E = A u cos(w t) z and H = -A curl(u z) sin(w t) / (mu w);
 * - `polarization: te`: R = J_nu(k r) Y_nu'(k r0) - Y_nu(k r) J_nu'(k r0), with R' = 0 on both circles, g = cos;
 *   H = A u cos(w t) z and E = A curl(u z) sin(w t) / (eps w). E has components along r and theta, and is
 *   zero at the start. The z axis must be periodic;
 * - `polarization: tem`, the wave of a coaxial cable, in a full ring with a periodic z axis of length L:
 *   E = A cos(k z) cos(w t) e_r / r and H = A sqrt(eps / mu) sin(k z) sin(w t) e_theta / r with k = 2 pi m / L. `mode`
 *   0 is the static field of a charged cable, which is harmonic: d E = 0 and d D = 0, but E is no gradient of a
 *   potential that vanishes on both walls. Where both faces of the z axis are open, the wave travels up the cable:
 *   E = A cos(k z - w t) e_r / r and H = A sqrt(eps / mu) cos(k z - w t) e_theta / r.
 *
 * `mode` m (1) gives nu = pi m / (angles[1] - angles[0]) between radial walls and nu = 2 pi m / (angles[1] - angles[0])
 * (the integer m on a full circle) where the angle is periodic; `te` and `tem` also take m = 0. R is scaled to max |R| = 1,
 * `amplitude` is A (1), and `epsilon` and `mu` (1) must match the medium. The fields do not depend on z.
 */
class AnnulusMode final : public InitialCondition {
public:
    AnnulusMode(std::shared_ptr<const DecContext> ctx, const Config& params);
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return true; }
    /// @brief The angular frequency w.
    [[nodiscard]] Real frequency() const noexcept { return omega_; }
    /// @brief The radial wavenumber k.
    [[nodiscard]] Real wavenumber() const noexcept { return k_; }

private:
    [[nodiscard]] std::array<Real, 2> radial(Real r) const; // R and R'
    bool te_ = false, tem_ = false, travelling_ = false;
    Real r0_ = 1, r1_ = 2, angle_ = 0, nu_ = 1, k_ = 0, omega_ = 0, amp_ = 1, eps_ = 1, mu_ = 1, scale_ = 1;
    std::array<Real, 2> center_{}, at_r0_{}; // the coefficients of J and Y in R
};

} // namespace gemina
