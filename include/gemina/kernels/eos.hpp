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
 * @brief The members that an equation of state of the Gruneisen family,
 *
 *     e(rho, eta) = e_c(rho) + c_v T,   T = exp(L(rho) + eta / c_v),   p = rho^2 (e_c' + c_v T L'),
 *
 * gets from its `cv`, `curves(rho, c)` and `in_domain(rho)`.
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
        if (!eos.in_domain(rho)) return false;
        Curves c;
        eos.curves(rho, c);
        const Real T = (p - rho * rho * c.ec1) / (rho * rho * eos.cv * c.L1);
        if (!(T > 0) || !declib::kernel::isfinite(T)) return false;
        eta = eos.cv * (declib::kernel::log(T) - c.L);
        return declib::kernel::isfinite(eta);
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

    /// @brief True for the densities that the equation of state admits.
    DECLIB_KERNEL_FUNCTION bool in_domain(Real rho) const { return rho > 0 && b * rho < 1; }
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

    /// @brief True for the densities that the equation of state admits.
    DECLIB_KERNEL_FUNCTION bool in_domain(Real rho) const { return rho > 0 && b * rho < 1; }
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

    /// @brief True for the densities that the equation of state admits.
    DECLIB_KERNEL_FUNCTION bool in_domain(Real rho) const { return rho > 0; }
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

} // namespace gemina::kernels
