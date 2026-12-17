/**
 * @file gibbs_duhem_face.hpp
 * @brief The Gibbs-Duhem face values of the lie-poisson bracket (internal): the line integrals of
 *        rho = dp/dmu and s = dp/dT between the intensive states of a face's two cells, in plain
 *        numbers or in second-order jets of the face means and jumps of mu and T.
 */
#pragma once

#include <algorithm>
#include <array>
#include <cmath>
#include <string>
#include <type_traits>
#include <vector>

#include "gemina/core/errors.hpp"
#include "gemina/functionals/thermodynamics.hpp"

namespace gemina::detail {

/**
 * A value with its gradient and Hessian in four variables (the face mean and jump of mu, then of
 * T), truncated at the second order: the arithmetic of second-order forward differentiation.
 */
struct Jet {
    static constexpr int N = 4;
    Real v = 0;
    std::array<Real, N> g{};
    std::array<Real, N * N> h{}; // symmetric, row-major

    Jet() = default;
    Jet(Real value) : v(value) {} // NOLINT(google-explicit-constructor): constants mix with jets
    /// The variable @p i with value @p value.
    static Jet variable(Real value, int i)
    {
        Jet j(value);
        j.g[static_cast<std::size_t>(i)] = 1;
        return j;
    }
    /// f(x) for a function with value @p f0 and derivatives @p f1, @p f2 at x.v.
    [[nodiscard]] Jet compose(Real f0, Real f1, Real f2) const
    {
        Jet r(f0);
        for (int i = 0; i < N; ++i) r.g[i] = f1 * g[i];
        for (int i = 0; i < N; ++i)
            for (int j = 0; j < N; ++j) r.h[i * N + j] = f1 * h[i * N + j] + f2 * g[i] * g[j];
        return r;
    }
};

inline Jet operator+(Jet a, const Jet& b)
{
    a.v += b.v;
    for (int i = 0; i < Jet::N; ++i) a.g[i] += b.g[i];
    for (int i = 0; i < Jet::N * Jet::N; ++i) a.h[i] += b.h[i];
    return a;
}
inline Jet operator-(const Jet& a) { return a.compose(-a.v, -1, 0); }
inline Jet operator-(const Jet& a, const Jet& b) { return a + (-b); }
inline Jet operator*(const Jet& a, const Jet& b)
{
    Jet r(a.v * b.v);
    for (int i = 0; i < Jet::N; ++i) r.g[i] = a.v * b.g[i] + b.v * a.g[i];
    for (int i = 0; i < Jet::N; ++i)
        for (int j = 0; j < Jet::N; ++j) {
            const int k = i * Jet::N + j;
            r.h[k] = a.v * b.h[k] + b.v * a.h[k] + a.g[i] * b.g[j] + a.g[j] * b.g[i];
        }
    return r;
}
inline Jet operator*(Real a, const Jet& b) { return b.compose(a * b.v, a, 0); }
inline Jet operator*(const Jet& a, Real b) { return b * a; }
inline Jet operator/(const Jet& a, const Jet& b)
{
    // q = a / b with a = q b differentiated twice; the value rounds as a plain division.
    Jet q(a.v / b.v);
    for (int i = 0; i < Jet::N; ++i) q.g[i] = (a.g[i] - q.v * b.g[i]) / b.v;
    for (int i = 0; i < Jet::N; ++i)
        for (int j = 0; j < Jet::N; ++j) {
            const int k = i * Jet::N + j;
            q.h[k] = (a.h[k] - q.v * b.h[k] - q.g[i] * b.g[j] - b.g[i] * q.g[j]) / b.v;
        }
    return q;
}
inline Jet& operator+=(Jet& a, const Jet& b) { return a = a + b; }
inline Jet& operator-=(Jet& a, const Jet& b) { return a = a - b; }

inline Real value(Real x) { return x; }
inline Real value(const Jet& x) { return x.v; }

/// f(x, y) for a function with value @p f and first and second derivatives at (x.v, y.v).
inline Jet compose(const Jet& x, const Jet& y, Real f, Real fx, Real fy, Real fxx, Real fxy, Real fyy)
{
    Jet r(f);
    for (int i = 0; i < Jet::N; ++i) r.g[i] = fx * x.g[i] + fy * y.g[i];
    for (int i = 0; i < Jet::N; ++i)
        for (int j = 0; j < Jet::N; ++j) {
            const int k = i * Jet::N + j;
            r.h[k] = fx * x.h[k] + fy * y.h[k] + fxx * x.g[i] * x.g[j] + fxy * (x.g[i] * y.g[j] + y.g[i] * x.g[j]) +
                     fyy * y.g[i] * y.g[j];
        }
    return r;
}

/// The constants of the adaptive quadrature.
struct GibbsDuhemQuadrature {
    Real adaptive_jump = 0.2; // relative jumps above it bisect
    Real tolerance = 1e-8;
    int max_depth = 20;
};

/// The state of a fluid with chemical potential mu and temperature T: rho, s and p, and plain copies.
template <class S>
struct IntensivePoint {
    S r, s, p;
    Real q = 0; // the thermal pressure
};

/// The state with (@p mu, @p T), found from the density guess @p guess; jets by the implicit function theorem.
template <class S>
IntensivePoint<S> intensive_point(const FluidHamiltonian& fluid, const S& mu, const S& T, Real guess)
{
    Real r = guess, s = 0, p = 0, q = 0;
    const Real m = value(mu), t = value(T);
    if (!fluid.intensive_state(m, t, r, s, p, &q))
        throw Error("lie-poisson: gibbs-duhem face means: no state with mu = " + std::to_string(m) +
                    ", T = " + std::to_string(t));
    IntensivePoint<S> out;
    out.q = q;
    if constexpr (std::is_same_v<S, Real>) {
        out.r = r;
        out.s = s;
        out.p = p;
    } else {
        IntensiveDerivatives d;
        if (!fluid.intensive_derivatives(r, t, d))
            throw Error("lie-poisson: gibbs-duhem face means: the equation of state gives no derivatives of the "
                        "state with mu = " + std::to_string(m) + ", T = " + std::to_string(t));
        out.r = compose(mu, T, r, d.rho_mu, d.rho_T, d.rho_mumu, d.rho_muT, d.rho_TT);
        out.s = compose(mu, T, s, d.s_mu, d.s_T, d.s_mumu, d.s_muT, d.s_TT);
        // dp = rho dmu + s dT.
        out.p = compose(mu, T, p, r, s, d.rho_mu, d.rho_T, d.s_T);
    }
    return out;
}

/// The values of one face: its end states (A on the side of the jump's sign), and the face values.
template <class S>
struct GibbsDuhemFace {
    S muA, muB, TA, TB, dmu, dT;
    IntensivePoint<S> A, B;
    S cr;         // the mean of the end densities
    Real rel = 0; // the relative jump, which picks the quadrature
    Real gA = 0, gB = 0;
    S rf = 0, sf = 0;
};

/// The end states of a face from the face means and jumps of mu, T and (as guesses) rho.
template <class S>
void gibbs_duhem_ends(const FluidHamiltonian& fluid, const S& mmu, const S& jmu, const S& mT, const S& jT, Real mr,
                      Real jr, GibbsDuhemFace<S>& f)
{
    f.muA = mmu + 0.5 * jmu;
    f.muB = mmu - 0.5 * jmu;
    f.TA = mT + 0.5 * jT;
    f.TB = mT - 0.5 * jT;
    f.dmu = f.muA - f.muB;
    f.dT = f.TA - f.TB;
    // The cell densities are the starting guesses of the inversions (the end states are the cells').
    f.gA = mr + 0.5 * jr;
    f.gB = mr - 0.5 * jr;
    f.A = intensive_point(fluid, f.muA, f.TA, f.gA);
    f.B = intensive_point(fluid, f.muB, f.TB, f.gB);
    f.cr = 0.5 * (f.A.r + f.B.r);
    // Relative jump, with the thermal pressure (p for an ideal gas) as the pressure scale.
    f.rel = std::max(std::abs(value(f.dmu)) * value(f.cr) / (0.5 * (f.A.q + f.B.q)), std::abs(value(f.dT)) / value(mT));
}

/// The line integrals of rho = dp/dmu and s = dp/dT along the straight path from (mu_B, T_B) to (mu_A, T_A).
template <class S>
void gibbs_duhem_integrals(const FluidHamiltonian& fluid, const GibbsDuhemQuadrature& Q, GibbsDuhemFace<S>& f)
{
    // Gauss-Legendre nodes and weights on [0, 1].
    static const Real xq[5] = {0.04691007703066800, 0.23076534494715845, 0.5, 0.76923465505284155, 0.95308992296933200};
    static const Real wq[5] = {0.11846344252809454, 0.23931433524968324, 0.28444444444444444, 0.23931433524968324,
                               0.11846344252809454};
    // On the path mu / T, and so the specific entropy, stays between its end values.
    auto gauss = [&](Real a, Real b, S& r, S& sv) {
        r = 0;
        sv = 0;
        for (int q = 0; q < 5; ++q) {
            const Real tau = a + (b - a) * xq[q];
            const auto P = intensive_point(fluid, f.muB + tau * f.dmu, f.TB + tau * f.dT, f.gB + tau * (f.gA - f.gB));
            r += (b - a) * wq[q] * P.r;
            sv += (b - a) * wq[q] * P.s;
        }
    };
    f.rf = 0;
    f.sf = 0;
    if (f.rel < Q.adaptive_jump) {
        gauss(0, 1, f.rf, f.sf);
        return;
    }
    // Across strong jumps the integrands vary by orders of magnitude: bisect a panel until its five-point
    // value agrees with the sum of its halves.
    struct Panel {
        Real a, b;
        S r, s;
        int depth;
    };
    std::vector<Panel> stack;
    stack.push_back({0, 1, 0, 0, 0});
    gauss(0, 1, stack.back().r, stack.back().s);
    const Real ratio = std::abs(value(f.A.s) / value(f.A.r));
    while (!stack.empty()) {
        const Panel P = stack.back();
        stack.pop_back();
        const Real mid = 0.5 * (P.a + P.b);
        Panel L{P.a, mid, 0, 0, P.depth + 1}, R{mid, P.b, 0, 0, P.depth + 1};
        gauss(L.a, L.b, L.r, L.s);
        gauss(R.a, R.b, R.r, R.s);
        const S r2 = L.r + R.r, s2 = L.s + R.s;
        const Real r2v = value(r2), s2v = value(s2);
        if (P.depth >= Q.max_depth ||
            (std::abs(r2v - value(P.r)) <= Q.tolerance * std::abs(r2v) &&
             std::abs(s2v - value(P.s)) <= Q.tolerance * (std::abs(s2v) + std::abs(r2v) * ratio))) {
            f.rf += r2;
            f.sf += s2;
        } else {
            stack.push_back(L);
            stack.push_back(R);
        }
    }
}

/**
 * Remove the quadrature error so that rho_f [mu] + s_f [T] = [p] exactly. The correction acts on
 * (rho_f, sigma_f) with s_f = sigma_f rho_f, the change of rho_f measured relative to rho and that of
 * sigma_f relative to [sigma]: between cells of equal specific entropy sigma_f is left alone, so the
 * transport of s stays sigma times the transport of rho. Below relative jumps of 1e-6 the quadrature
 * error is at round-off and is left alone.
 */
template <class S>
void gibbs_duhem_correct(GibbsDuhemFace<S>& f)
{
    if (!(f.rel > 1e-6)) return;
    S rf = f.rf, sg = f.sf / f.rf;
    const S dsg = f.A.s / f.A.r - f.B.s / f.B.r;
    const S wr = f.cr * f.cr, ws = dsg * dsg;
    for (int it = 0; it < 2; ++it) {
        const S th = f.dmu + sg * f.dT;
        const S res = rf * th - (f.A.p - f.B.p);
        const S den = th * th * wr + rf * rf * f.dT * f.dT * ws;
        if (!(value(den) > 0)) break;
        rf -= res * th * wr / den;
        sg -= res * rf * f.dT * ws / den;
    }
    f.rf = rf;
    f.sf = sg * rf;
}

} // namespace gemina::detail
