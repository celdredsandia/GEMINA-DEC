/**
 * @file metric.hpp
 * @brief The cells and faces of the metric brackets of a fluid, for generated kernels.
 *
 * n is the dimension, k = n + 2 the number of the conservative variables (rho, m, E), and the seven thermodynamic fields
 * are those of CellThermodynamics: density, temperature, c^2, rho c_v, p, energy per volume, p_T.
 */
#pragma once

#include "gemina/kernels/euler.hpp"

namespace gemina::kernels {

/// @brief The wave speed |u| + c of a cell from u (n values), c^2 and the temperature; error 1 where that is not positive.
template <int n>
struct WaveSpeed {
    static constexpr int inputs = n + 2, outputs = 1;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        using declib::kernel::sqrt, declib::kernel::value;
        if (!(value(in[n + 1]) > 0)) return 1;
        S u2 = 0;
        for (int a = 0; a < n; ++a) u2 += in[a] * in[a];
        // (At rest |u| has no derivative: 0 is the mean of its one-sided ones.)
        out[0] = (value(u2) > 0 ? sqrt(u2) : S(0)) + (value(in[n]) > 0 ? sqrt(in[n]) : S(0));
        return 0;
    }
};

// ------------------------------------------------------------------------------------ inverse entropy Hessians

/**
 * @brief The (rho, E) block (D11, D12, D22) of the inverse entropy Hessian at rest, from the temperature @p T and
 *        r = dH/drho, q = |u|^2 and the thermodynamic fields @p th, with @p T_c2 the temperature that goes with their
 *        c^2; also rho e and rho c_p.
 *
 * @return False where the entropy is not strictly concave.
 */
template <class S>
DECLIB_KERNEL_FUNCTION bool rest_mobility(const S& T, const S& T_c2, const S& r, const S& q, const S* th, S* D, S& rhoe,
                                          S& capacity)
{
    using declib::kernel::value;
    const S &rho = th[0], &C = th[3], &pT = th[6];
    rhoe = th[5] - 0.5 * rho * q;
    const S g = r + 0.5 * q, sig = (th[4] + rhoe - rho * g) / T;
    const S prho = th[2] - T_c2 * pT * pT / (rho * C);
    if (!(value(prho) > 0 && value(C) > 0)) return false;
    const S Pgg = rho / prho, PgT = (sig - pT) / prho, PTT = C / T + (sig - pT) * (sig - pT) / (rho * prho);
    D[0] = T * Pgg;
    D[1] = T * (g * Pgg + T * PgT);
    D[2] = g * T * (g * Pgg + T * PgT) + T * T * (g * PgT + T * PTT);
    capacity = C + T * pT * pT / (rho * prho);
    return true;
}

/// @brief The cell values of the entropy dissipation: rest_mobility() and rho T, from T, B = dH/drho, u (n) and the
///        seven thermodynamic fields. Error 1 where the entropy is not strictly concave.
template <int n>
struct DissipationCell {
    static constexpr int inputs = 9 + n, outputs = 4;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        const S* u = in + 2;
        S q = 0, rhoe, capacity;
        for (int a = 0; a < n; ++a) q += u[a] * u[a];
        if (!rest_mobility(in[0], in[0], in[1], q, in + 2 + n, out, rhoe, capacity)) return 1;
        out[3] = in[2 + n] * in[0];
        return 0;
    }
};

/**
 * @brief The cell values of the viscous channels from the gradient temperature T, r = dH/drho, u (n) and the seven
 *        thermodynamic fields: |u|^2, rho e, rest_mobility() (3), 1 / T, r / T, ln T, rho c_p, then u_a / T.
 *
 * Error 1: a temperature that is not positive. Error 2: the entropy is not strictly concave.
 */
template <int n>
struct ViscousCell {
    static constexpr int inputs = 9 + n, outputs = 9 + n;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        const S &T = in[0], &r = in[1];
        const S *u = in + 2, *th = in + 2 + n;
        if (!(declib::kernel::value(T) > 0)) return 1;
        S q = 0;
        for (int a = 0; a < n; ++a) q += u[a] * u[a];
        out[0] = q;
        if (!rest_mobility(T, th[1], r, q, th, out + 2, out[1], out[8])) return 2;
        out[5] = 1.0 / T;
        out[6] = r / T;
        out[7] = declib::kernel::log(T);
        for (int a = 0; a < n; ++a) out[9 + a] = u[a] / T;
        return 0;
    }
};

// ------------------------------------------------------------------------------------ the entropy dissipation's faces

/// @brief dU/dv of an ideal gas (k x k) with density r, pressure p, ratio of specific heats g and velocity u.
template <int n, class S>
DECLIB_KERNEL_FUNCTION void ideal_weight(const S& r, const S& p, const S& g, const S* u, S* w)
{
    constexpr int k = n + 2;
    S u2 = 0;
    for (int a = 0; a < n; ++a) u2 += u[a] * u[a];
    const S E = p / (g - 1) + 0.5 * r * u2, H = (E + p) / r, c2 = g * p / r;
    w[0] = r;
    w[k - 1] = E;
    for (int a = 0; a < n; ++a) {
        w[1 + a] = r * u[a];
        w[(1 + a) * k + k - 1] = r * H * u[a];
        for (int b = 0; b < n; ++b) w[(1 + a) * k + 1 + b] = r * u[a] * u[b] + (a == b ? p : S(0));
    }
    w[k * k - 1] = r * H * H - c2 * p / (g - 1);
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < i; ++j) w[i * k + j] = w[j * k + i];
}

/// @brief The face weight of an ideal gas at the mean state: from the means of rho, p, gamma, R and u (n) and the scale
///        (0 off the interior faces).
template <int n>
struct IdealFaceWeight {
    static constexpr int inputs = 5 + n, outputs = (n + 2) * (n + 2);

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        const S& scale = in[4 + n];
        if (declib::kernel::value(scale) == 0) {
            for (int i = 0; i < outputs; ++i) out[i] = 0;
            return 0;
        }
        ideal_weight<n>(in[0], in[1], in[2], in + 4, out);
        const S s = scale / in[3];
        for (int i = 0; i < outputs; ++i) out[i] *= s;
        return 0;
    }
};

/// @brief The face weight scale M(u) A0 M(u)^T of a general equation of state, from the means of DissipationCell (4) and
///        of u (n) and the scale (0 off the interior faces).
template <int n>
struct GeneralFaceWeight {
    static constexpr int inputs = 5 + n, outputs = (n + 2) * (n + 2);

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* m, S* w) const
    {
        constexpr int k = n + 2;
        const S *mu = m + 4, &scale = m[4 + n];
        if (declib::kernel::value(scale) == 0) {
            for (int i = 0; i < outputs; ++i) w[i] = 0;
            return 0;
        }
        S A0[k * k], M[k * k], t[k * k];
        for (int i = 0; i < k * k; ++i) A0[i] = M[i] = 0;
        A0[0] = m[0];
        A0[k - 1] = A0[(k - 1) * k] = m[1];
        A0[k * k - 1] = m[2];
        S u2 = 0;
        for (int i = 0; i < k; ++i) M[i * k + i] = 1;
        for (int a = 0; a < n; ++a) {
            A0[(1 + a) * k + 1 + a] = m[3];
            u2 += mu[a] * mu[a];
            M[(1 + a) * k] = mu[a];
            M[(k - 1) * k + 1 + a] = mu[a];
        }
        M[(k - 1) * k] = 0.5 * u2;
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) {
                S v = 0;
                for (int l = 0; l < k; ++l) v += M[i * k + l] * A0[l * k + j];
                t[i * k + j] = v;
            }
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) {
                S v = 0;
                for (int l = 0; l < k; ++l) v += t[i * k + l] * M[j * k + l];
                w[i * k + j] = scale * v;
            }
        return 0;
    }
};

/**
 * @brief The face weight of an ideal gas averaged over the straight path between the entropy variables of the face's
 *        cells (three-point Gauss-Legendre): from their mean (k), their jump (k) and the scale (0 off the interior
 *        faces). Error 1 where the path leaves the states of the gas.
 */
template <int n>
struct PathFaceWeight {
    static constexpr int inputs = 2 * (n + 2) + 1, outputs = (n + 2) * (n + 2);
    IdealGas gas;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        using declib::kernel::value;
        constexpr int k = n + 2;
        const S& scale = in[2 * k];
        for (int i = 0; i < k * k; ++i) out[i] = 0;
        if (value(scale) == 0) return 0;
        for (int g = 0; g < 3; ++g) {
            const Real xi = (g - 1) * 0.7745966692414834, weight = (g == 1 ? 8.0 : 5.0) / 18; // sqrt(3 / 5)
            S v[k], u[n], w[k * k], u2 = 0;
            for (int i = 0; i < k; ++i) v[i] = in[i] + 0.5 * xi * in[k + i];
            const S T = 1 / v[k - 1];
            for (int a = 0; a < n; ++a) {
                u[a] = -v[1 + a] * T;
                u2 += u[a] * u[a];
            }
            if (!(value(T) > 0)) return 1;
            const S r = gas.density(-v[0] * T + 0.5 * u2, T);
            if (!(value(r) > 0 && declib::kernel::isfinite(value(r)))) return 1;
            ideal_weight<n>(r, r * gas.R * T, S(gas.gamma), static_cast<const S*>(u), w);
            for (int i = 0; i < k * k; ++i) out[i] += weight * w[i];
        }
        const S s = scale / gas.R;
        for (int i = 0; i < k * k; ++i) out[i] *= s;
        return 0;
    }
};

// ------------------------------------------------------------------------------------ secant mobilities

/// @brief The secant (BFGS) update of the symmetric positive definite k x k matrix @p L (row major, in place) such that
///        L z = d, kept symmetric positive definite because z . d > 0; L is left unchanged where z . d is too small to
///        resolve.
template <int k, class S>
DECLIB_KERNEL_FUNCTION void secant_update(S* L, const S* z, const S* d)
{
    using declib::kernel::value;
    S zd = 0, zz = 0, dd = 0;
    for (int i = 0; i < k; ++i) {
        zd += z[i] * d[i];
        zz += z[i] * z[i];
        dd += d[i] * d[i];
    }
    if (!(value(zd) > 1e-12 * declib::kernel::sqrt(value(zz) * value(dd))) || value(zd) <= 0) return;
    S Lz[k], zLz = 0;
    for (int i = 0; i < k; ++i) {
        Lz[i] = 0;
        for (int j = 0; j < k; ++j) Lz[i] += L[i * k + j] * z[j];
        zLz += z[i] * Lz[i];
    }
    if (!(value(zLz) > 0)) return;
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) L[i * k + j] += d[i] * d[j] / zd - Lz[i] * Lz[j] / zLz;
}

/// @brief The k x k symmetric matrix @p L from its upper triangle @p t, row by row.
template <int k, class S>
DECLIB_KERNEL_FUNCTION void from_triangle(const S* t, S* L)
{
    for (int i = 0; i < k; ++i)
        for (int j = i; j < k; ++j) L[i * k + j] = L[j * k + i] = *t++;
}

/// @brief The secant mobility of a face from the means of rest_mobility() (3), the forces (X_rho, X_E) of the unit
///        entropy gradient, the jumps of rho and rho e, and the face weight: the 4 entries of weight x L.
struct ViscousFace {
    static constexpr int inputs = 8, outputs = 4;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        S L[4] = {in[0], in[1], in[1], in[2]};
        const S z[2] = {-in[3], -in[4]}, d[2] = {in[5], in[6]};
        secant_update<2>(L, z, d);
        for (int i = 0; i < 4; ++i) out[i] = in[7] * L[i];
        return 0;
    }
};

/// @brief Solves A X = B (A k x k, B k x k, row major, both overwritten) by Gauss-Jordan elimination with partial
///        pivoting; X is in B. False where A is singular.
template <int k, class S>
DECLIB_KERNEL_FUNCTION bool solve_dense(S* A, S* B)
{
    using declib::kernel::value, declib::kernel::abs;
    for (int c = 0; c < k; ++c) {
        int p = c;
        for (int i = c + 1; i < k; ++i)
            if (abs(value(A[i * k + c])) > abs(value(A[p * k + c]))) p = i;
        if (value(A[p * k + c]) == 0) return false;
        for (int j = 0; j < k && p != c; ++j) {
            const S a = A[c * k + j], b = B[c * k + j];
            A[c * k + j] = A[p * k + j];
            A[p * k + j] = a;
            B[c * k + j] = B[p * k + j];
            B[p * k + j] = b;
        }
        for (int i = 0; i < k; ++i) {
            if (i == c) continue;
            const S f = A[i * k + c] / A[c * k + c];
            for (int j = c; j < k; ++j) A[i * k + j] -= f * A[c * k + j];
            for (int j = 0; j < k; ++j) B[i * k + j] -= f * B[c * k + j];
        }
    }
    for (int i = 0; i < k; ++i)
        for (int j = 0; j < k; ++j) B[i * k + j] = B[i * k + j] / A[i * k + i];
    return true;
}

/**
 * @brief The cell's inverse entropy Hessian K^-1 = -dU/dv of the conservative variables, from rho, 1 / T, |u|^2, u (n)
 *        and rest_mobility() (3) by a Galilean boost: the k (k + 1) / 2 entries of the upper triangle, row by row.
 *        Error 1: a singular Hessian.
 */
template <int n>
struct ConservativeMobility {
    static constexpr int inputs = 6 + n, outputs = (n + 2) * (n + 3) / 2;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        constexpr int k = n + 2;
        const S &rho = in[0], &y2 = in[1], h2 = 0.5 * in[2];
        const S *u = in + 3, &D11 = in[3 + n], &D12 = in[4 + n], &D22 = in[5 + n];
        S R[k * k], Q[k * k], Qi[k * k], K[k * k];
        for (int i = 0; i < k * k; ++i) R[i] = Q[i] = Qi[i] = 0;
        // Columns: (a_1, a_2) = d(-g/T, 1/T), then du. Rows of R: rho, m, E; of Q: v_rho, v_m, v_E.
        R[0] = -D11;
        R[1] = -D12;
        R[(k - 1) * k + 0] = -D12 - h2 * D11;
        R[(k - 1) * k + 1] = -D22 - h2 * D12;
        Q[0] = 1;
        Q[1] = h2;
        Q[(k - 1) * k + 1] = 1;
        for (int i = 0; i < n; ++i) {
            const S& ui = u[i];
            R[(1 + i) * k + 0] = -ui * D11;
            R[(1 + i) * k + 1] = -ui * D12;
            R[(1 + i) * k + 2 + i] = rho;
            R[(k - 1) * k + 2 + i] = rho * ui;
            Q[2 + i] = y2 * ui;
            Q[(1 + i) * k + 1] = -ui;
            Q[(1 + i) * k + 2 + i] = -y2;
        }
        for (int i = 0; i < k; ++i) Qi[i * k + i] = 1;
        if (!solve_dense<k>(Q, Qi)) return 1;
        for (int i = 0; i < k; ++i)
            for (int j = 0; j < k; ++j) {
                S v = 0;
                for (int l = 0; l < k; ++l) v -= R[i * k + l] * Qi[l * k + j];
                K[i * k + j] = v;
            }
        for (int i = 0; i < k; ++i)
            for (int j = i; j < k; ++j) *out++ = i == j ? K[i * k + i] : 0.5 * (K[i * k + j] + K[j * k + i]);
        return 0;
    }
};

/// @brief The face's secant mobility of the conservative variables from the means of ConservativeMobility, the jumps z of
///        the entropy variables (k) and d of the conservative ones (k) and the face weight: the k^2 entries of weight x L.
template <int n>
struct ConservativeFace {
    static constexpr int inputs = (n + 2) * (n + 3) / 2 + 2 * (n + 2) + 1, outputs = (n + 2) * (n + 2);

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        constexpr int k = n + 2, t = k * (k + 1) / 2;
        S L[k * k];
        from_triangle<k>(in, L);
        secant_update<k>(L, in + t, in + t + k);
        for (int i = 0; i < k * k; ++i) out[i] = in[t + 2 * k] * L[i];
        return 0;
    }
};

// ------------------------------------------------------------------------------------ target: guermond-popov

/**
 * @brief The face's secant mobility for the target: from the means of the cells' K^-1 (k (k + 1) / 2), the jumps z of the
 *        entropy variables (k) and d of the conservative variables (k), the difference dF of the central and the
 *        Lie-Poisson flux (k) and the weight w = |f| W; the k^2 entries of w L and the flux -w L z of the bracket on
 *        dS (k).
 *
 * The target adds dF to the diffusive flux w [U]. The secant mobility reproduces the sum where it produces entropy
 * (z . d > 0) and is the mean mobility elsewhere.
 */
template <int n>
struct TargetFace {
    static constexpr int inputs = (n + 2) * (n + 3) / 2 + 3 * (n + 2) + 1, outputs = (n + 2) * (n + 3);

    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        constexpr int k = n + 2, t = k * (k + 1) / 2;
        const Real *z = in + t, *jump = z + k, *dF = jump + k, w = dF[k];
        Real L[k * k], d[k];
        from_triangle<k>(in, L);
        for (int i = 0; i < k; ++i) d[i] = jump[i] + (w > 0 ? dF[i] / w : 0);
        secant_update<k>(L, z, static_cast<const Real*>(d));
        for (int i = 0; i < k; ++i) {
            Real v = 0;
            for (int j = 0; j < k; ++j) {
                v += L[i * k + j] * z[j];
                out[i * k + j] = w * L[i * k + j];
            }
            out[k * k + i] = -w * v;
        }
        return 0;
    }
};

/// @brief Whether a cell with the integrals U = (rho, m, E) keeps the entropy bound E - |m|^2 / (2 rho) >= U(rho, smin rho),
///        a concave condition on U.
template <int n, class Eos>
DECLIB_KERNEL_FUNCTION bool keeps_entropy(const Eos& eos, const Real* U, Real volume, Real smin)
{
    using declib::kernel::abs;
    if (!(U[0] > 0)) return false;
    Real m2 = 0;
    for (int a = 0; a < n; ++a) m2 += U[1 + a] * U[1 + a];
    const Real kinetic = 0.5 * m2 / U[0], internal = U[n + 1] - kinetic, rho = U[0] * (1 / volume);
    Real e = 0, T = 0, cv = 0;
    eos.energy(rho, smin * U[0] * (1 / volume) / rho, e, T, cv);
    const Real bound = volume * (rho * e);
    return internal - bound + 1e-13 * abs(internal) + 8 * round_off * (abs(U[n + 1]) + kinetic) >= 0;
}

/// @brief 1 where keeps_entropy(), 0 elsewhere: from U (k), the volume and smin.
template <class Eos, int n>
struct EntropyBound {
    static constexpr int inputs = n + 4, outputs = 1;
    Eos eos;

    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        out[0] = keeps_entropy<n>(eos, in, in[n + 2], in[n + 3]) ? 1 : 0;
        return 0;
    }
};

/**
 * @brief The largest factors in [0, 1] of the antidiffusive fluxes through a cell's two faces along an axis (incidence
 *        +1, then -1) for which the low-order state plus 2 n dt times each flux keeps_entropy(): found by bisection.
 *
 * Inputs: the low-order state (k), the mean S (k) and the difference D (k) of the two fluxes (one of them is zero at a
 * wall), the volume, smin, dt, whether the low-order state keeps the bound, half the number of interior faces and the
 * sum of their incidences.
 */
template <class Eos, int n>
struct StepLimiter {
    static constexpr int inputs = 3 * (n + 2) + 6, outputs = 2;
    Eos eos;

    DECLIB_KERNEL_FUNCTION Real side(const Real* in, Real incidence, Real mean, Real difference) const
    {
        constexpr int k = n + 2;
        const Real *UL = in, *S = in + k, *D = S + k, *rest = D + k;
        const Real volume = rest[0], smin = rest[1], dt = rest[2];
        Real P[k], U[k];
        bool any = false;
        for (int i = 0; i < k; ++i) {
            P[i] = 2.0 * n * dt * incidence * (mean * S[i] + difference * D[i]);
            any = any || P[i] != 0;
        }
        if (!any) return 1;
        if (rest[3] == 0) return 0;
        using declib::kernel::min, declib::kernel::max, declib::kernel::abs;
        Real t = 1;
        if (P[0] < 0) t = min(t, (UL[0] - 1e-12 * abs(UL[0])) / (-P[0]));
        t = max(0, min(t, 1));
        // The factor t itself if it keeps the bound, and 40 bisections of [0, t] otherwise.
        Real lo = 0, hi = t, s = t;
        for (int it = 0; it <= 40; ++it) {
            for (int i = 0; i < k; ++i) U[i] = UL[i] + s * P[i];
            const bool good = keeps_entropy<n>(eos, static_cast<const Real*>(U), volume, smin);
            if (it == 0 && good) return t;
            if (it > 0) (good ? lo : hi) = s;
            s = 0.5 * (lo + hi);
        }
        return lo;
    }
    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        const Real share = in[3 * (n + 2) + 4], balance = in[3 * (n + 2) + 5];
        out[0] = out[1] = 1;
        if (share > 0.75) {
            out[0] = side(in, 1, 1, 0.5);
            out[1] = side(in, -1, 1, -0.5);
        } else if (share > 0.25) {
            if (balance > 0) out[0] = side(in, 1, 2, 0);
            else out[1] = side(in, -1, 2, 0);
        }
        return 0;
    }
};

/// @brief The entropy of a cell from U (k), its volume and a guess: the cell integral, and 1 where the equation of state
///        has no such state (the guess is then returned), 0 elsewhere.
template <class Eos, int n>
struct EntropyOfState {
    static constexpr int inputs = n + 4, outputs = 2;
    Eos eos;

    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        const Real rho = in[0], volume = in[n + 2], guess = in[n + 3], w = 1 / volume;
        Real m2 = 0, s = 0;
        for (int a = 0; a < n; ++a) m2 += in[1 + a] * in[1 + a];
        const bool found = rho > 0 && entropy_at_energy(eos, rho * w, (in[n + 1] - 0.5 * m2 / rho) * w, guess * w, s);
        out[1] = found ? 0 : 1;
        out[0] = found ? s * volume : guess;
        return 0;
    }
};

} // namespace gemina::kernels
