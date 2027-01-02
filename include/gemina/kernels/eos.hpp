/**
 * @file eos.hpp
 * @brief The closed-form equations of state as plain types, for the kernels that DecLib++ generates.
 *
 * The headers of this folder are compiled into the library and, as text, into generated kernels (hosts and GPUs):
 * they use the functions of `declib/kernel` only, allocate nothing and report errors by a number.
 */
#pragma once

#include "declib/kernel/dual.hpp"

namespace gemina::kernels {

using declib::Real;

inline constexpr Real infinity = __builtin_huge_val();

/**
 * @brief The point values of an equation of state at (rho, eta) in any number type of the forward-mode dual numbers:
 *        S = Real for values, Dual and HyperDual for their first and second derivatives.
 */
template <class S>
struct PointValues {
    S e{}, T{}, p{};  ///< specific internal energy, temperature, pressure
    S c2{}, pT{};     ///< adiabatic sound speed squared (dp/drho)_eta, (dp/dT)_rho
    Real cv = 0;      ///< the specific heat at constant volume (a constant)
};

/**
 * @brief The cold curve e_c, the log characteristic temperature L and their first four derivatives in rho (the third
 *        for the derivatives of the Helmholtz energy, the fourth for the second derivatives of c^2).
 */
struct Curves {
    Real ec = 0, ec1 = 0, ec2 = 0, ec3 = 0, ec4 = 0, L = 0, L1 = 0, L2 = 0, L3 = 0, L4 = 0;
};

/**
 * @brief The second and third derivatives of the Helmholtz energy per unit volume F(rho, T):
 *        F_rho = mu, F_T = -s, so that the Hessian of the pressure p(mu, T) = rho mu - F is the
 *        inverse of F's Hessian in rho at fixed T (the Legendre transform in rho).
 */
struct HelmholtzDerivatives {
    Real rr = 0, rT = 0, TT = 0;             ///< F_rho rho, F_rho T, F_TT
    Real rrr = 0, rrT = 0, rTT = 0, TTT = 0; ///< the third derivatives
};

/// @brief L' to L'''' of L = k log(rho / (1 - b rho)) + L0: with q = rho (1 - b rho), L' = k / q; the fourth
///        as k (-6 / rho^4 + 6 b^4 / (1 - b rho)^4), the fourth derivatives of the two logarithms.
DECLIB_KERNEL_FUNCTION void covolume_derivatives(Real rho, Real k, Real b, Curves& c)
{
    const Real q = rho * (1.0 - b * rho), q1 = 1.0 - 2.0 * b * rho;
    c.L1 = k / q;
    c.L2 = -k * q1 / (q * q);
    c.L3 = 2.0 * k * (b * q + q1 * q1) / (q * q * q);
    const Real r2 = rho * rho, w = 1.0 - b * rho, bw = b / w, bw2 = bw * bw;
    c.L4 = 6.0 * k * (bw2 * bw2 - 1.0 / (r2 * r2));
}

/**
 * @brief The state (rho, eta) of @p eos with chemical potential @p mu and temperature @p T: solves mu(rho, T) = mu by a
 *        safeguarded Newton iteration in ln rho, which needs (dp/drho)_T > 0. False if there is none.
 *
 * A positive, finite @p rho on entry inside the domain is the starting guess; where the isotherm is not monotone (van der
 * Waals below its critical temperature) the iteration then stays on the branch of the guess.
 */
template <class Eos>
DECLIB_KERNEL_FUNCTION bool find_density(const Eos& eos, Real mu, Real T, Real& rho, Real& eta)
{
    using declib::kernel::abs, declib::kernel::exp, declib::kernel::isfinite, declib::kernel::log, declib::kernel::max,
        declib::kernel::min;
    if (!(T > 0) || !isfinite(mu)) return false;
    const Real xmax = isfinite(eos.max_density()) ? log(eos.max_density()) : infinity;
    const Real xmin = eos.min_density() > 0 ? log(eos.min_density()) : -infinity;
    Real lo = xmin, hi = xmax;
    Real x = isfinite(xmax) ? (isfinite(xmin) ? 0.5 * (xmin + xmax) : xmax - 1) : (isfinite(xmin) ? xmin + 1 : 0);
    // A guess inside the domain: start there, with unbounded steps of at most a quarter in ln rho, so
    // that the iteration stays on the guess's branch of a non-monotone isotherm.
    const bool guess = isfinite(rho) && rho > 0 && log(rho) < xmax && log(rho) > xmin;
    const Real step = guess ? 0.25 : 2;
    if (guess) x = log(rho);
    for (int it = 0; it < 200; ++it) {
        const Real r = exp(x);
        Real p = 0, m = 0;
        eos.pressure_and_potential(r, eos.entropy_at_temperature(r, T), p, m);
        const Real f = m - mu;
        if (!isfinite(f)) {
            // Outside the domain of the equation of state: move towards lower densities.
            hi = x;
            x = isfinite(lo) ? 0.5 * (lo + hi) : x - 2;
            continue;
        }
        bool done = f == 0;
        if (!done) {
            if (f > 0) hi = x;
            else lo = x;
            const Real d = eos.isothermal_stiffness(r, T);
            Real xn = d > 0 ? x - f / d : infinity;
            if (!isfinite(xn) || xn <= lo || xn >= hi || abs(xn - x) > step) {
                if (isfinite(lo) && isfinite(hi) && (!guess || hi - lo <= 2 * step)) xn = 0.5 * (lo + hi);
                else xn = f > 0 ? max(x - step, isfinite(lo) ? 0.5 * (x + lo) : x - step)
                                : min(x + step, isfinite(hi) ? 0.5 * (x + hi) : x + step);
            }
            done = abs(xn - x) <= 1e-15 * (1 + abs(x)) ||
                   (isfinite(lo) && isfinite(hi) && hi - lo <= 4e-16 * (1 + abs(x)));
            x = xn;
        }
        if (done) {
            rho = exp(x);
            eta = eos.entropy_at_temperature(rho, T);
            return isfinite(rho) && rho > eos.min_density() && rho < eos.max_density() && isfinite(eta);
        }
    }
    return false;
}

/**
 * @brief The members that an equation of state of the Gruneisen family,
 *
 *     e(rho, eta) = e_c(rho) + c_v T,   T = exp(L(rho) + eta / c_v),   p = rho^2 (e_c' + c_v T L'),
 *
 * gets from its `cv`, `curves(rho, c)` and the bounds `min_density()` and `max_density()` of its densities.
 */
template <class Eos>
struct Gruneisen {
    /// @brief The values with their derivatives: the curves and their derivatives composed with rho.
    template <class S>
    DECLIB_KERNEL_FUNCTION void point_values(const S& rho, const S& eta, PointValues<S>& v) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        using declib::kernel::compose, declib::kernel::exp, declib::kernel::value;
        Curves c;
        eos.curves(value(rho), c);
        const S ec = compose(rho, c.ec, c.ec1, c.ec2), ec1 = compose(rho, c.ec1, c.ec2, c.ec3),
                ec2 = compose(rho, c.ec2, c.ec3, c.ec4);
        const S L = compose(rho, c.L, c.L1, c.L2), L1 = compose(rho, c.L1, c.L2, c.L3), L2 = compose(rho, c.L2, c.L3, c.L4);
        const Real cv = eos.cv;
        const S T = exp(L + eta / cv), r2 = rho * rho;
        v.T = T;
        v.e = ec + cv * T;
        v.p = rho * rho * (ec1 + cv * T * L1);
        v.c2 = 2.0 * rho * ec1 + r2 * ec2 + cv * T * (2.0 * rho * L1 + r2 * L2 + r2 * L1 * L1);
        v.pT = r2 * cv * L1;
        v.cv = cv;
    }
    /// @brief The specific internal energy, the temperature and the specific heat.
    DECLIB_KERNEL_FUNCTION void energy(Real rho, Real eta, Real& e, Real& T, Real& c_v) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        Curves c;
        eos.curves(rho, c);
        c_v = eos.cv;
        T = declib::kernel::exp(c.L + eta / c_v);
        e = c.ec + c_v * T;
    }
    /// @brief The specific entropy of the state (rho, p). False if none with a positive temperature has them.
    DECLIB_KERNEL_FUNCTION bool entropy(Real rho, Real p, Real& eta) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        if (!(rho > eos.min_density() && rho < eos.max_density())) return false;
        Curves c;
        eos.curves(rho, c);
        const Real T = (p - rho * rho * c.ec1) / (rho * rho * eos.cv * c.L1);
        if (!(T > 0) || !declib::kernel::isfinite(T)) return false;
        eta = eos.cv * (declib::kernel::log(T) - c.L);
        return declib::kernel::isfinite(eta);
    }
    /// @brief The temperature of the state (rho, eta).
    DECLIB_KERNEL_FUNCTION Real temperature(Real rho, Real eta) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        Curves c;
        eos.curves(rho, c);
        return declib::kernel::exp(c.L + eta / eos.cv);
    }
    /// @brief The specific entropy of the state (rho, T).
    DECLIB_KERNEL_FUNCTION Real entropy_at_temperature(Real rho, Real T) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        Curves c;
        eos.curves(rho, c);
        return eos.cv * (declib::kernel::log(T) - c.L);
    }
    /// @brief (dp/drho)_T at (rho, T).
    DECLIB_KERNEL_FUNCTION Real isothermal_stiffness(Real rho, Real T) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        Curves c;
        eos.curves(rho, c);
        const Real r2 = rho * rho;
        return 2 * rho * c.ec1 + r2 * c.ec2 + eos.cv * T * (2 * rho * c.L1 + r2 * c.L2);
    }
    /// @brief The part of the pressure that does not depend on the temperature.
    DECLIB_KERNEL_FUNCTION Real cold_pressure(Real rho) const
    {
        Curves c;
        static_cast<const Eos&>(*this).curves(rho, c);
        return rho * rho * c.ec1;
    }
    /// @brief The pressure and the chemical potential at (rho, eta).
    DECLIB_KERNEL_FUNCTION void pressure_and_potential(Real rho, Real eta, Real& p, Real& mu) const
    {
        const Eos& eos = static_cast<const Eos&>(*this);
        Curves c;
        eos.curves(rho, c);
        const Real T = declib::kernel::exp(c.L + eta / eos.cv);
        p = rho * rho * (c.ec1 + eos.cv * T * c.L1);
        mu = c.ec + eos.cv * T + p / rho - T * eta;
    }
    /// @brief The pressure of the state (rho, eta), whose temperature is @p T.
    DECLIB_KERNEL_FUNCTION Real pressure(Real rho, Real eta, Real T) const
    {
        (void)T;
        Real p = 0, mu = 0;
        pressure_and_potential(rho, eta, p, mu);
        return p;
    }
    /// @brief find_density().
    DECLIB_KERNEL_FUNCTION bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const
    {
        return find_density(static_cast<const Eos&>(*this), mu, T, rho, eta);
    }
    /// @brief The derivatives of the Helmholtz energy at (rho, T). False where they do not exist.
    DECLIB_KERNEL_FUNCTION bool helmholtz(Real rho, Real T, HelmholtzDerivatives& h) const
    {
        // F = h(rho) + c_v rho T (1 - log T) + c_v T k(rho), with h = rho e_c and k = rho L.
        if (!(rho > 0 && T > 0)) return false;
        const Eos& eos = static_cast<const Eos&>(*this);
        Curves c;
        eos.curves(rho, c);
        const Real cv = eos.cv;
        const Real h2 = 2.0 * c.ec1 + rho * c.ec2, h3 = 3.0 * c.ec2 + rho * c.ec3;
        const Real k1 = c.L + rho * c.L1, k2 = 2.0 * c.L1 + rho * c.L2, k3 = 3.0 * c.L2 + rho * c.L3;
        h.rr = h2 + cv * T * k2;
        h.rT = cv * (k1 - declib::kernel::log(T));
        h.TT = -cv * rho / T;
        h.rrr = h3 + cv * T * k3;
        h.rrT = cv * k2;
        h.rTT = -cv / T;
        h.TTT = cv * rho / (T * T);
        return declib::kernel::isfinite(h.rr) && declib::kernel::isfinite(h.rT) && declib::kernel::isfinite(h.rrr);
    }
    /// @brief False at a density outside the table of an equation of state whose curves are one: its values are then
    ///        not numbers.
    DECLIB_KERNEL_FUNCTION bool in_table(Real rho) const
    {
        (void)rho;
        return true;
    }
};

/**
 * @brief Noble-Abel stiffened gas (Le Metayer and Saurel, Phys. Fluids 28, 2016):
 *        p = (gamma - 1) rho c_v T / (1 - b rho) - p_inf, e = c_v T + p_inf (1 / rho - b) + q.
 *
 * b = 0 is the stiffened gas, p_inf = 0 the Noble-Abel gas. L0 is -ln((gamma - 1) c_v), and in scaled variables a
 * constant more, here and in the other types.
 */
struct Nasg : Gruneisen<Nasg> {
    Real cv = 1, gamma = 1.4, pinf = 0, b = 0, q = 0, L0 = 0;

    /// @brief The bounds of the densities that the equation of state admits.
    DECLIB_KERNEL_FUNCTION Real min_density() const { return 0; }
    /// @copydoc min_density
    DECLIB_KERNEL_FUNCTION Real max_density() const { return b > 0 ? 1 / b : infinity; }
    DECLIB_KERNEL_FUNCTION void curves(Real rho, Curves& c) const
    {
        const Real w = 1.0 - b * rho;
        c.ec = pinf * (1.0 / rho - b) + q;
        c.ec1 = -pinf / (rho * rho);
        c.ec2 = 2.0 * pinf / (rho * rho * rho);
        c.ec3 = -6.0 * pinf / (rho * rho * rho * rho);
        c.ec4 = 24.0 * pinf / (rho * rho * rho * rho * rho);
        c.L = (gamma - 1) * declib::kernel::log(rho / w) + L0;
        covolume_derivatives(rho, gamma - 1, b, c);
    }
    /// @copydoc Gruneisen::intensive_state
    DECLIB_KERNEL_FUNCTION bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const
    {
        if (b > 0) return find_density(*this, mu, T, rho, eta);
        // b = 0: mu = q + gamma c_v T - T eta, T = rho^(gamma - 1) exp(L0 + eta / c_v).
        if (!(T > 0)) return false;
        eta = gamma * cv + (q - mu) / T;
        rho = declib::kernel::exp((declib::kernel::log(T) - L0 - eta / cv) / (gamma - 1));
        return declib::kernel::isfinite(rho) && rho > 0;
    }
};

/**
 * @brief The ideal gas p = rho^gamma exp(eta / c_v), T = p / (rho R), e = c_v T; with a factor exp(k) in p in scaled
 *        variables.
 */
struct IdealGas {
    Real gamma = 1.4, R = 1, cv = 2.5, k = 0;

    template <class S>
    DECLIB_KERNEL_FUNCTION void point_values(const S& rho, const S& eta, PointValues<S>& v) const
    {
        using declib::kernel::exp, declib::kernel::pow;
        const S p = pow(rho, gamma) * exp(eta / cv + k);
        v.p = p;
        v.T = p / (rho * R);
        v.e = cv * v.T;
        v.c2 = gamma * p / rho;
        v.pT = rho * R;
        v.cv = cv;
    }
    /// @copydoc Gruneisen::energy
    DECLIB_KERNEL_FUNCTION void energy(Real rho, Real eta, Real& e, Real& T, Real& c_v) const
    {
        T = declib::kernel::pow(rho, gamma) * declib::kernel::exp(eta / cv + k) / (rho * R);
        e = cv * T;
        c_v = cv;
    }
    /// @copydoc Gruneisen::entropy
    DECLIB_KERNEL_FUNCTION bool entropy(Real rho, Real p, Real& eta) const
    {
        if (!(rho > 0 && p > 0)) return false;
        eta = cv * (declib::kernel::log(p / declib::kernel::pow(rho, gamma)) - k);
        return declib::kernel::isfinite(eta);
    }
    /// @copydoc Gruneisen::cold_pressure
    DECLIB_KERNEL_FUNCTION Real cold_pressure(Real) const { return 0; }
    /// @copydoc Gruneisen::pressure
    DECLIB_KERNEL_FUNCTION Real pressure(Real rho, Real, Real T) const { return rho * R * T; }
    /// @copydoc Gruneisen::in_table
    DECLIB_KERNEL_FUNCTION bool in_table(Real) const { return true; }
    /// @copydoc Gruneisen::intensive_state
    DECLIB_KERNEL_FUNCTION bool intensive_state(Real mu, Real T, Real& rho, Real& eta) const
    {
        if (!(T > 0)) return false;
        eta = gamma * cv - mu / T;
        rho = declib::kernel::pow(R * T * declib::kernel::exp(-eta / cv - k), 1 / (gamma - 1));
        return declib::kernel::isfinite(rho) && rho > 0;
    }
    /// @copydoc Gruneisen::helmholtz
    DECLIB_KERNEL_FUNCTION bool helmholtz(Real rho, Real T, HelmholtzDerivatives& h) const
    {
        // The Gruneisen family with e_c = 0 and L = (gamma - 1) log(rho) - log(R) + k.
        using declib::kernel::log;
        if (!(rho > 0 && T > 0)) return false;
        const Real d = gamma - 1;
        h.rr = cv * T * d / rho;
        h.rT = cv * (d * (log(rho) + 1) - log(R) + k - log(T));
        h.TT = -cv * rho / T;
        h.rrr = -cv * T * d / (rho * rho);
        h.rrT = cv * d / rho;
        h.rTT = -cv / T;
        h.TTT = cv * rho / (T * T);
        return declib::kernel::isfinite(h.rr) && declib::kernel::isfinite(h.rT) && declib::kernel::isfinite(h.rrr);
    }
    /// @brief The density of the state with chemical potential @p mu and temperature @p T.
    template <class S>
    DECLIB_KERNEL_FUNCTION S density(const S& mu, const S& T) const
    {
        using declib::kernel::exp, declib::kernel::log;
        const S eta = gamma * cv - mu / T;
        return exp((log(R * T) - eta / cv - k) / (gamma - 1));
    }
};

/// @brief Van der Waals: p = rho R T / (1 - b rho) - a rho^2, e = c_v T - a rho, c_v = R / d, d = gamma - 1.
struct VanDerWaals : Gruneisen<VanDerWaals> {
    Real cv = 1, a = 0, b = 0, d = 0.4, L0 = 0;

    /// @brief The bounds of the densities that the equation of state admits.
    DECLIB_KERNEL_FUNCTION Real min_density() const { return 0; }
    /// @copydoc min_density
    DECLIB_KERNEL_FUNCTION Real max_density() const { return b > 0 ? 1 / b : infinity; }
    DECLIB_KERNEL_FUNCTION void curves(Real rho, Curves& c) const
    {
        const Real w = 1.0 - b * rho;
        c.ec = -a * rho;
        c.ec1 = -a;
        c.ec2 = 0;
        c.ec3 = 0;
        c.ec4 = 0;
        c.L = d * declib::kernel::log(rho / w) + L0;
        covolume_derivatives(rho, d, b, c);
    }
};

/**
 * @brief Jones-Wilkins-Lee detonation products: with V = rho0 / rho,
 *        p = A (1 - omega / (R1 V)) exp(-R1 V) + B (1 - omega / (R2 V)) exp(-R2 V) + omega rho e, completed with a
 *        constant c_v: e = e_c(rho) + c_v T, e_c = A / (R1 rho0) exp(-R1 V) + B / (R2 rho0) exp(-R2 V) + q.
 */
struct Jwl : Gruneisen<Jwl> {
    Real cv = 1, A = 0, B = 0, R1 = 1, R2 = 1, omega = 1, rho0 = 1, q = 0, L0 = 0;

    /// @brief The bounds of the densities that the equation of state admits.
    DECLIB_KERNEL_FUNCTION Real min_density() const { return 0; }
    /// @copydoc min_density
    DECLIB_KERNEL_FUNCTION Real max_density() const { return infinity; }
    DECLIB_KERNEL_FUNCTION void curves(Real rho, Curves& c) const
    {
        using declib::kernel::exp;
        const Real V = rho0 / rho, x1 = exp(-R1 * V), x2 = exp(-R2 * V);
        c.ec = A / (R1 * rho0) * x1 + B / (R2 * rho0) * x2 + q;
        c.ec1 = (A * x1 + B * x2) / (rho * rho);
        c.ec2 = (A * x1 * (R1 * V - 2.0) + B * x2 * (R2 * V - 2.0)) / (rho * rho * rho);
        c.ec3 = (A * x1 * (R1 * V * (R1 * V - 6.0) + 6.0) + B * x2 * (R2 * V * (R2 * V - 6.0) + 6.0)) / (rho * rho * rho * rho);
        // e_c^(n) = (A x1 P_n(R1 V) + B x2 P_n(R2 V)) / rho^(n + 1), P_(n+1)(y) = y P_n - y P_n' - (n + 1) P_n.
        const Real y1 = R1 * V, y2 = R2 * V;
        c.ec4 = (A * x1 * (((y1 - 12.0) * y1 + 36.0) * y1 - 24.0) + B * x2 * (((y2 - 12.0) * y2 + 36.0) * y2 - 24.0)) /
                (rho * rho * rho * rho * rho);
        c.L = omega * declib::kernel::log(rho) + L0;
        c.L1 = omega / rho;
        c.L2 = -omega / (rho * rho);
        c.L3 = 2.0 * omega / (rho * rho * rho);
        c.L4 = -6.0 * omega / (rho * rho * rho * rho);
    }
};

/// @brief The quintic Hermite interpolant on a cell of width @p h at t in [0, 1] from the node values e0 and
///        e1 = e0 + de, the scaled slopes m = h e' and curvatures k = h^2 e'', and its first four derivatives in chi.
///
/// It is C2 across cells, so the third and fourth derivatives (the second derivatives of the energy's gradient and of the
/// sound speed) are piecewise continuous. The derivatives use the difference de of the node values, stored to full
/// precision: (e1 - e0) / h^3 would lose the third derivative to round-off on fine tables.
DECLIB_KERNEL_FUNCTION void hermite_cell(Real t, Real e0, Real e1, Real de, Real m0, Real m1, Real k0, Real k1, Real h,
                                         Real* out)
{
    const Real t2 = t * t, t3 = t2 * t, t4 = t3 * t, t5 = t4 * t;
    // The basis of e1 (H5; e0's is 1 - H5), m0 (H1), k0 (H2), k1 (H3) and m1 (H4), and its derivatives in t.
    const Real H5 = 10.0 * t3 - 15.0 * t4 + 6.0 * t5, H1 = t - 6.0 * t3 + 8.0 * t4 - 3.0 * t5,
                 H2 = 0.5 * t2 - 1.5 * t3 + 1.5 * t4 - 0.5 * t5, H3 = 0.5 * t3 - t4 + 0.5 * t5,
                 H4 = -4.0 * t3 + 7.0 * t4 - 3.0 * t5;
    out[0] = (1.0 - H5) * e0 + H5 * e1 + H1 * m0 + H2 * k0 + H3 * k1 + H4 * m1;
    out[1] = ((30.0 * t2 - 60.0 * t3 + 30.0 * t4) * de + (1.0 - 18.0 * t2 + 32.0 * t3 - 15.0 * t4) * m0 +
              (t - 4.5 * t2 + 6.0 * t3 - 2.5 * t4) * k0 + (1.5 * t2 - 4.0 * t3 + 2.5 * t4) * k1 +
              (-12.0 * t2 + 28.0 * t3 - 15.0 * t4) * m1) / h;
    out[2] = ((60.0 * t - 180.0 * t2 + 120.0 * t3) * de + (-36.0 * t + 96.0 * t2 - 60.0 * t3) * m0 +
              (1.0 - 9.0 * t + 18.0 * t2 - 10.0 * t3) * k0 + (3.0 * t - 12.0 * t2 + 10.0 * t3) * k1 +
              (-24.0 * t + 84.0 * t2 - 60.0 * t3) * m1) / (h * h);
    out[3] = ((60.0 - 360.0 * t + 360.0 * t2) * de + (-36.0 + 192.0 * t - 180.0 * t2) * m0 +
              (-9.0 + 36.0 * t - 30.0 * t2) * k0 + (3.0 - 24.0 * t + 30.0 * t2) * k1 +
              (-24.0 + 168.0 * t - 180.0 * t2) * m1) / (h * h * h);
    out[4] = ((-360.0 + 720.0 * t) * de + (192.0 - 360.0 * t) * m0 + (36.0 - 60.0 * t) * k0 +
              (-24.0 + 60.0 * t) * k1 + (168.0 - 360.0 * t) * m1) / (h * h * h * h);
}

/**
 * @brief Mie-Gruneisen with the linear U_s-u_p Hugoniot as reference (EquationOfState, `mie-gruneisen`): the cold curve
 *        is a table in chi = 1 - rho0 / rho on n cells of width h from lo to hi, L = Gamma0 chi + L0.
 *
 * The table holds the n + 1 node values e, their first and second derivatives in chi, and the n differences of e.
 */
struct MieGruneisen : Gruneisen<MieGruneisen> {
    Real cv = 1, rho0 = 1, Gamma0 = 1, lo = -1, hi = 0.9, h = 1, L0 = 0;
    int n = 1;
    const Real* table = nullptr;

    /// @copydoc Nasg::min_density
    DECLIB_KERNEL_FUNCTION Real min_density() const { return rho0 / (1 - lo); }
    /// @copydoc Nasg::min_density
    DECLIB_KERNEL_FUNCTION Real max_density() const { return rho0 / (1 - hi); }
    /// @copydoc Gruneisen::in_table
    DECLIB_KERNEL_FUNCTION bool in_table(Real rho) const
    {
        const Real chi = 1.0 - rho0 / rho;
        return chi >= lo && chi <= hi;
    }
    DECLIB_KERNEL_FUNCTION void curves(Real rho, Curves& c) const
    {
        const Real chi = 1.0 - rho0 / rho;
        if (!in_table(rho)) {
            c.ec = c.ec1 = c.ec2 = c.ec3 = c.ec4 = c.L = c.L1 = c.L2 = c.L3 = c.L4 = infinity - infinity;
            return;
        }
        int i = static_cast<int>((chi - lo) / h);
        if (i > n - 1) i = n - 1;
        const Real *e = table + i, *d = e + n + 1, *k = d + n + 1, *de = k + n + 1;
        Real v[5];
        hermite_cell((chi - (lo + i * h)) / h, e[0], e[1], de[0], d[0] * h, d[1] * h, k[0] * h * h, k[1] * h * h, h, v);
        const Real r2 = rho * rho;
        // chi' = rho0 / rho^2, chi'' = -2 rho0 / rho^3, chi''' = 6 rho0 / rho^4, chi'''' = -24 rho0 / rho^5.
        const Real x1 = rho0 / r2, x2 = -2.0 * rho0 / (r2 * rho), x3 = 6.0 * rho0 / (r2 * r2),
                   x4 = -24.0 * rho0 / (r2 * r2 * rho);
        c.ec = v[0];
        c.ec1 = v[1] * x1;
        c.ec2 = v[2] * x1 * x1 + v[1] * x2;
        c.ec3 = v[3] * x1 * x1 * x1 + 3.0 * v[2] * x1 * x2 + v[1] * x3;
        c.ec4 = v[4] * x1 * x1 * x1 * x1 + 6.0 * v[3] * x1 * x1 * x2 + v[2] * (3.0 * x2 * x2 + 4.0 * x1 * x3) + v[1] * x4;
        c.L = Gamma0 * chi + L0;
        c.L1 = Gamma0 * x1;
        c.L2 = Gamma0 * x2;
        c.L3 = Gamma0 * x3;
        c.L4 = Gamma0 * x4;
    }
};

} // namespace gemina::kernels
