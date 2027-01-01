/**
 * @file euler.hpp
 * @brief The cells of the compressible Euler energy, for generated kernels: an equation of state of eos.hpp at a point.
 */
#pragma once

#include "gemina/kernels/eos.hpp"

namespace gemina::kernels {

/// @brief The round-off of a number.
inline constexpr Real round_off = 2.220446049250313e-16;

/**
 * @brief Solves e(rho, eta) = @p target for eta from the guess in @p eta (from @p fallback if that guess is not a
 *        state); @p T is the temperature of the solution. False if there is none.
 *
 * With e = e_0(rho) + c_v T and T proportional to exp(eta / c_v) the step d = c_v ln((target - e_0) / (e - e_0)) is
 * exact; for a variable c_v it is Newton's method in ln(e - e_0) with e_0 estimated as e - c_v T.
 */
template <class Eos>
DECLIB_KERNEL_FUNCTION bool solve_entropy(const Eos& eos, Real rho, Real target, Real fallback, Real& eta, Real& T)
{
    using declib::kernel::isfinite, declib::kernel::log, declib::kernel::abs;
    if (!isfinite(eta)) eta = fallback;
    T = 0;
    for (int it = 0; it < 60; ++it) {
        Real e = 0, Te = 0, cv = 0;
        eos.energy(rho, eta, e, Te, cv);
        if (!(isfinite(e) && Te > 0 && cv > 0)) {
            if (it > 0 || eta == fallback) return false;
            eta = fallback; // the first guess is outside the equation of state: start from the fallback
            continue;
        }
        // q = (target - e_0) / (e - e_0), formed with e_0 = e - c_v T so that an iterate far too hot (the entropy
        // the lagged gradient predicts for a strongly heated cell) still gives a positive ratio.
        const Real q = (target - (e - cv * Te)) / (cv * Te);
        // q <= 0: no state of this model has so little energy; halve the thermal energy and try again.
        const Real d = cv * (q > 0 ? log(q) : -0.6931471805599453);
        eta += d;
        T = Te * (q > 0 ? q : 0.5);
        if (q > 0 && abs(d) <= 8 * round_off * (cv + abs(eta))) return true;
    }
    return false;
}

/// @brief The entropy density of the state with density @p rho and internal energy per volume @p U, from a guess that
///        may be NaN; not finite if there is none.
template <class Eos>
DECLIB_KERNEL_FUNCTION bool entropy_at_energy(const Eos& eos, Real rho, Real U, Real guess, Real& s)
{
    if (!(rho > 0)) return false;
    Real eta = guess / rho, T = 0;
    // Without a usable guess: the entropy of the state with this density and unit pressure, if there is one.
    Real fallback = eta;
    if (!declib::kernel::isfinite(fallback) && !eos.entropy(rho, 1.0, fallback)) return false;
    if (!solve_entropy(eos, rho, U / rho, fallback, eta, T)) return false;
    s = rho * eta;
    return declib::kernel::isfinite(s);
}

/**
 * @brief The point values of CellThermodynamics from (rho, s) of a cell (integrals), the inverse of its volume and m
 *        (integrals, n values): density, temperature, c^2, rho c_v, p, energy per volume, p_T.
 *
 * Error 1, here and in StateWeights: the density is outside the table of the equation of state.
 */
template <class Eos, int n>
struct CellThermodynamics {
    static constexpr int inputs = 3 + n, outputs = 7;
    Eos eos;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        const S &r = in[0], &w = in[2];
        const S* m = in + 3;
        const S rh = r * w, eta = in[1] / r;
        if (!eos.in_table(declib::kernel::value(rh))) return 1;
        PointValues<S> v;
        eos.point_values(rh, eta, v);
        S m2 = 0;
        for (int a = 0; a < n; ++a) m2 += m[a] * m[a];
        out[0] = rh;
        out[1] = v.T;
        out[2] = v.c2;
        out[3] = rh * v.cv;
        out[4] = v.p;
        out[5] = 0.5 * m2 / r * w + rh * v.e;
        out[6] = v.pT;
        return 0;
    }
};

/// @brief The weights of (rho, s, m) in the error norm from (rho, s, 1 / |c|, m) of a cell.
template <class Eos, int n>
struct StateWeights {
    static constexpr int inputs = 3 + n, outputs = 2 + n;
    Eos eos;

    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        for (int k = 0; k < 2 + n; ++k) out[k] = 1;
        const Real r = in[0];
        const Real* m = in + 3;
        if (!(r > 0)) return 0;
        if (!eos.in_table(r * in[2])) return 1;
        Real e = 0, T = 0, cv = 0;
        eos.energy(r * in[2], in[1] / r, e, T, cv);
        const Real U = r * e;
        Real k = 0;
        for (int a = 0; a < n; ++a) k += m[a] * m[a];
        const Real qm2 = 2 * r * declib::kernel::abs(U) + k; // = 2 rho E
        if (!(qm2 > 0) || !(T > 0) || !declib::kernel::isfinite(U)) return 0;
        out[0] = 1 / (r * r);
        out[1] = (T / U) * (T / U);
        for (int a = 0; a < n; ++a) out[2 + a] = 1 / qm2;
        return 0;
    }
};

/**
 * @brief The energy balance of a cell: from 1 / |c|, (rho, s, m) before, the gradient (g_rho, g_s, g_m) in cell values
 *        and (rho, s, m) after to the entropy after and the square of its scale.
 *
 * Error 1: the density after is not positive. Error 2: no state has it and the internal energy target(). Errors 3 and 4:
 * the density before or after is outside the table of the equation of state.
 */
template <class Eos, int n>
struct EnergyBalance {
    static constexpr int inputs = 1 + 3 * (2 + n), outputs = 2;
    Eos eos;

    /// @brief The specific internal energy after; @p size the sum of the sizes of its terms, times rho.
    DECLIB_KERNEL_FUNCTION Real target(const Real* in, Real& size) const
    {
        const Real w = in[0];
        const Real *a = in + 1, *h = a + 2 + n, *b = h + 2 + n;
        const Real ra = a[0], rb = b[0], sa = a[1], sb = b[1];
        // The cell's energy before, and the energy the tendency x - x0 paired with g gives it.
        Real e = 0, T = 0, cv = 0;
        eos.energy(ra * w, sa / ra, e, T, cv);
        Real ka = 0, kb = 0, work = h[0] * (rb - ra) + h[1] * (sb - sa);
        for (int k = 0; k < n; ++k) {
            const Real ma = a[2 + k], mb = b[2 + k];
            ka += ma * ma;
            kb += mb * mb;
            work += h[2 + k] * (mb - ma);
        }
        const Real E0 = 0.5 * ka / ra + ra * e;
        size = declib::kernel::abs(E0) + declib::kernel::abs(work) + 0.5 * kb / rb;
        return (E0 + work - 0.5 * kb / rb) / rb;
    }
    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        const Real *a = in + 1, *b = a + 2 * (2 + n);
        const Real ra = a[0], rb = b[0];
        if (!(rb > 0)) return 1;
        if (!eos.in_table(ra * in[0])) return 3;
        if (!eos.in_table(rb * in[0])) return 4;
        Real size = 0, eta = b[1] / rb, T = 0;
        const Real e = target(in, size);
        if (!solve_entropy(eos, rb * in[0], e, a[1] / ra, eta, T)) return 2;
        out[0] = rb * eta;
        // The internal energy is a difference of the cell's energy and its kinetic energy: an error of these
        // terms, as an entropy, is divided by the temperature.
        const Real scale = size / T;
        out[1] = scale * scale;
        return 0;
    }
};

} // namespace gemina::kernels
