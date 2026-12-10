/**
 * @file euler_fields.hpp
 * @brief Initial conditions for the compressible Euler equations.
 */
#pragma once

#include <array>
#include <functional>
#include <map>
#include <memory>
#include <string>

#include "gemina/ic/initial_condition.hpp"

namespace gemina {

/**
 * @brief Base of the compressible Euler initial conditions: the density
 *        `rho`, the pressure `p` and the velocity `u` as functions of
 *        position and time.
 *
 * Without an exact solution the fields are given at t = 0 only, unless the
 * initial condition defines them at later times without solving the
 * equations everywhere (`oblique-shock`: the translating shock, used as the
 * exterior state of a `moving` inflow segment).
 */
class EulerFields : public InitialCondition {
public:
    /// @brief A scalar field of position and time.
    using TimeScalar = std::function<Real(std::span<const Real> x, Real t)>;
    /// @brief A vector field of position and time.
    using TimeVector = std::function<void(std::span<const Real> x, Real t, std::span<Scalar> v)>;

    [[nodiscard]] const ScalarField* scalar(const std::string& name) const override;
    bool scalar_at(const std::string& name, Real t, InitialCondition::ScalarFunction& f) const override;
    bool vector_field(const std::string& name, Real t, VectorFunction& f) const override;
    [[nodiscard]] bool has_exact_solution() const override { return exact_; }

protected:
    explicit EulerFields(std::shared_ptr<const DecContext> ctx) : ctx_(std::move(ctx)) {}
    /**
     * @brief Set the fields; @p exact says whether they solve the equations at
     *        every time, @p timed whether they are defined at t > 0 anyway.
     */
    void set(TimeScalar rho, TimeScalar p, TimeVector u, bool exact, bool timed = false);

    std::shared_ptr<const DecContext> ctx_;

private:
    TimeScalar rho_, p_;
    TimeVector u_;
    bool exact_ = false, timed_ = false;
    std::map<std::string, std::unique_ptr<ScalarField>> at0_;
};

/// @brief A point state of the Euler equations, read from a YAML block `{rho, u, p}` (and `v`, `w` in 2D and 3D).
struct EulerState {
    Real rho = 1, p = 1;
    std::array<Real, 3> u{0, 0, 0};
};

/**
 * @brief `riemann`: a planar Riemann problem, left and right states
 *        separated at `x0` along `axis`.
 *
 * Params: `axis` (default 0), `x0` (default the middle of the domain along
 * the axis), `left` and `right` (`{rho, u, p}`, u the velocity along the
 * axis). The one-dimensional problems of `tools/riemann/problems.toml` are
 * written as configurations with these states.
 */
class RiemannProblem final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    RiemannProblem(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `riemann-2d`: a two-dimensional Riemann problem with four
 *        constant quadrants (the Lax-Liu configurations).
 *
 * Params: `center` (default the middle of the domain), and the quadrant
 * states `ne` (x > x0, y > y0, Lax-Liu's region 1), `nw` (2), `sw` (3) and
 * `se` (4), each `{rho, u, v, p}`.
 */
class RiemannProblem2D final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    RiemannProblem2D(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `entropy-wave`: a density wave advected by a uniform flow at
 *        constant pressure (exact solution).
 *
 * rho = rho0 (1 + amplitude sin(2 pi sum_a k_a (x_a - o_a - u_a t) / L_a)),
 * with o and L the domain origin and lengths. Params: `rho0` (1), `p0` (1),
 * `amplitude` (0.2), `velocity` (one entry per axis, default 1 along x),
 * `wavenumber` (integers per axis, default 1 along x). Needs a periodic
 * domain along the axes with a nonzero wavenumber.
 */
class EntropyWave final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    EntropyWave(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `acoustic-wave`: a small right-going sound wave along `axis`
 *        (the linear solution, exact up to the square of the amplitude).
 *
 * rho = rho0 (1 + a S), u = a c0 S, p = p0 + a rho0 c0^2 S, with
 * S = sin(2 pi k (x - o - c0 t) / L) and c0 = sqrt(gamma p0 / rho0). Params:
 * `axis` (0), `rho0` (1), `p0` (1), `gamma` (1.4, match the Hamiltonian),
 * `amplitude` a (1e-4), `wavenumber` k (1).
 */
class AcousticWave final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    AcousticWave(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `isentropic-vortex`: the isentropic vortex of Yee et al.,
 *        translating with a uniform flow in a doubly periodic box (exact
 *        solution, 2D).
 *
 * With r the distance to the vortex center, rho = (1 - (gamma - 1) beta^2 /
 * (8 gamma pi^2) e^(1 - r^2))^(1 / (gamma - 1)), p = rho^gamma, and the
 * velocity perturbation beta / (2 pi) e^((1 - r^2) / 2) (-(y - yc), x - xc).
 * Params: `gamma` (1.4, match the Hamiltonian), `beta` (5), `center`
 * (default the middle of the domain), `velocity` (default [1, 1]).
 */
class IsentropicVortex final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    IsentropicVortex(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `piecewise`: a planar initial condition with several constant
 *        states along `axis` (blast waves, shock/density-wave interaction).
 *
 * Params: `axis` (default 0), `interfaces` (increasing positions x_1 < ...
 * < x_k) and `states` (k + 1 blocks `{rho, u, p}`, state i on
 * x_i <= x < x_(i+1)); a state may add `density_wave: {amplitude,
 * wavenumber}` for rho + amplitude sin(wavenumber x), with x the absolute
 * coordinate along the axis (the Shu-Osher and Titarev-Toro problems).
 */
class PiecewiseProblem final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    PiecewiseProblem(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `simple-wave`: a right-moving isentropic simple wave of an ideal gas
 *        along a periodic `axis` (exact solution up to the time the wave
 *        steepens into a shock).
 *
 * With S(xi) = sin(2 pi k (xi - o) / L): u = u0 + A S, c = c0 + (gamma - 1) /
 * 2 A S, rho = rho0 (c / c0)^(2 / (gamma - 1)), p = p0 (rho / rho0)^gamma,
 * constant on the characteristics x = xi + (u + c) t, which cross at t_b = L
 * / (pi k (gamma + 1) |A|). Params: `axis` (0), `rho0` (1), `p0` (1), `u0`
 * (0), `gamma` (1.4, match the Hamiltonian), `amplitude` A (0.1),
 * `wavenumber` k (1).
 */
class SimpleWave final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    SimpleWave(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `uniform`: one constant state everywhere (exact solution).
 *
 * Params: `rho`, `p` and the velocity components `u`, `v`, `w` (default 0,
 * one per axis). Useful as the ambient state of a jet, or as the `state` of
 * an inflow segment.
 */
class UniformState final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    UniformState(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `oblique-shock`: a planar shock of an ideal gas running into gas at
 *        rest, at an angle to the x axis (the double Mach reflection).
 *
 * The shock line makes the angle `angle` (degrees, default 60) with the x
 * axis and passes through `point` (default the domain origin) at t = 0. The
 * shock moves along its normal n = (sin angle, -cos angle, 0) at the speed
 * D = M c_1, with M = `mach` (default 10) and c_1 the sound speed of the
 * pre-shock state `pre` (`{rho, p}`, default rho = 1.4, p = 1) ahead of it
 * (n . (x - point) > D t). Behind it the state follows from the
 * Rankine-Hugoniot conditions: rho_2 = rho_1 (gamma + 1) M^2 / ((gamma - 1) M^2 + 2),
 * p_2 = p_1 (2 gamma M^2 - (gamma - 1)) / (gamma + 1), u_2 = D (1 - rho_1 / rho_2) n.
 * `gamma` (default 1.4) must match the Hamiltonian. The fields are defined at
 * every time (the translating shock), so a `moving` inflow segment can read
 * them, but has_exact_solution() is false: walls make the solution
 * something else (Woodward and Colella's double Mach reflection has the
 * defaults, with `point: [1/6, 0]`).
 */
class ObliqueShock final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    ObliqueShock(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `noh`: Noh's implosion of an ideal gas, planar (1D), cylindrical
 *        (2D) or spherical (3D), with its exact solution.
 *
 * Gas of density `rho0` (1) and pressure `p0` (1e-6; the entropy is singular
 * at p = 0) moves towards `center` (default the zero vector) at the speed
 * `speed` (1). A shock leaves the centre at D = (gamma - 1) speed / 2; behind
 * it the gas is at rest with rho = rho0 ((gamma + 1) / (gamma - 1))^d and
 * p = (gamma - 1) rho speed^2 / 2; ahead of it rho = rho0 (1 + speed t /
 * r)^(d - 1) (the convergence of the flow), p = p0 (rho / rho0)^gamma, and the
 * velocity is still -speed towards the centre. The solution is exact as p0
 * goes to zero. `gamma` (default 5/3) must match the Hamiltonian. With the
 * centre in a corner of the domain, slip walls on the faces through the
 * centre and `moving` inflow faces elsewhere give the usual quadrant
 * (octant) set-up.
 */
class NohProblem final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    NohProblem(std::shared_ptr<const DecContext> ctx, const Config& params);
};

/**
 * @brief `sedov`: Sedov's point blast, as a hot ball in gas at rest (not exact).
 *
 * Gas of density `rho0` (1) and pressure `p0` (1e-5) at rest, with the
 * pressure p0 + (gamma - 1) energy / |B_R| inside the ball (disc) of radius
 * `radius` (0.05) around `center` (default the zero vector), |B_R| the volume
 * of the whole ball: `energy` (1) is the energy of the whole blast, so a
 * domain that holds part of the ball (a quadrant with slip walls through the
 * centre, an annulus around a small hole) holds that part of it. The shock
 * then follows R(t) = xi0 (energy t^2 / rho0)^(1/(d + 2)), xi0 = 1.004
 * (cylindrical) or 1.033 (spherical) for gamma = 1.4. `gamma` (default 1.4)
 * is the ratio of specific heats the energy is converted with.
 */
class SedovBlast final : public EulerFields {
public:
    /// @brief Build from the `params` block.
    SedovBlast(std::shared_ptr<const DecContext> ctx, const Config& params);
};

} // namespace gemina
