/**
 * @file gibbs_duhem.hpp
 * @brief The Gibbs-Duhem face values of the lie-poisson bracket, for generated kernels: the line integrals of
 *        rho = dp/dmu and s = dp/dT between the intensive states of a face's two cells.
 *
 * The functions return an error number: 0, 1 where no state has the chemical potential and the temperature, 2 where
 * the state has no derivatives. They are templates on the number type of the face means and jumps of mu and T.
 */
#pragma once

#include "gemina/kernels/eos.hpp"

namespace gemina::kernels {

/**
 * @brief The first and second derivatives of the density rho(mu, T) and the entropy density s(mu, T) of the states
 *        of intensive_state() (rho = dp/dmu and s = dp/dT, so the first derivatives are the Hessian of p(mu, T)).
 */
struct IntensiveDerivatives {
    Real rho_mu = 0, rho_T = 0, s_mu = 0, s_T = 0;
    Real rho_mumu = 0, rho_muT = 0, rho_TT = 0; ///< second derivatives of rho
    Real s_mumu = 0, s_muT = 0, s_TT = 0;       ///< second derivatives of s
};

/// @brief The density, entropy density and pressure at (@p mu, @p T) from the density guess @p rho, and the thermal
///        pressure @p q (p minus its part that does not depend on the temperature). False if there is none.
template <class Eos>
DECLIB_KERNEL_FUNCTION bool intensive_state(const Eos& eos, Real mu, Real T, Real& rho, Real& s, Real& p, Real& q)
{
    Real eta = 0;
    if (!eos.intensive_state(mu, T, rho, eta)) return false;
    s = rho * eta;
    p = eos.pressure(rho, eta, T);
    q = p - eos.cold_pressure(rho);
    return declib::kernel::isfinite(p);
}

/// @brief The derivatives of the state with density @p rho and temperature @p T in (mu, T), by the implicit function
///        theorem. False where the equation of state gives none or the state is not a strict minimum of the Helmholtz
///        energy in rho.
template <class Eos>
DECLIB_KERNEL_FUNCTION bool intensive_derivatives(const Eos& eos, Real rho, Real T, IntensiveDerivatives& d)
{
    // rho(mu, T) solves F_rho(rho, T) = mu and s = -F_T(rho(mu, T), T): differentiate both twice.
    HelmholtzDerivatives h;
    if (!eos.helmholtz(rho, T, h) || !(h.rr > 0)) return false;
    const Real rm = 1 / h.rr, rt = -h.rT / h.rr;
    d.rho_mu = rm;
    d.rho_T = rt;
    d.s_mu = -h.rT * rm;
    d.s_T = -h.rT * rt - h.TT;
    d.rho_mumu = -h.rrr * rm * rm / h.rr;
    d.rho_muT = -(h.rrr * rm * rt + h.rrT * rm) / h.rr;
    d.rho_TT = -(h.rrr * rt * rt + 2 * h.rrT * rt + h.rTT) / h.rr;
    d.s_mumu = -(h.rrT * rm * rm + h.rT * d.rho_mumu);
    d.s_muT = -(h.rrT * rm * rt + h.rTT * rm + h.rT * d.rho_muT);
    d.s_TT = -(h.rrT * rt * rt + 2 * h.rTT * rt + h.TTT + h.rT * d.rho_TT);
    return true;
}

/// @brief The constants of the adaptive quadrature: one five-point Gauss panel below the relative jump adaptive_jump of
///        (mu, T), bisection above it until the relative change of a panel is below the tolerance.
struct GibbsDuhemQuadrature {
    static constexpr int max_depth = 20;
    Real adaptive_jump = 0.2;
    Real tolerance = 1e-8;
};

/// @brief A state with given mu and T: rho, s and p, and the thermal pressure q as a plain number.
template <class S>
struct IntensivePoint {
    S r{}, s{}, p{};
    Real q = 0;
};

/// @brief The values of one face: its end states (A on the side of the jump's sign), and the face values.
template <class S>
struct GibbsDuhemFace {
    S muA{}, muB{}, TA{}, TB{}, dmu{}, dT{};
    IntensivePoint<S> A, B;
    S cr{};       ///< the mean of the end densities
    Real rel = 0; ///< the relative jump, which picks the quadrature
    Real gA = 0, gB = 0;
    S rf{}, sf{};
    Real bad_mu = 0, bad_T = 0; ///< after an error: where
};

/// @brief One face of the bracket with the equation of state @p Eos.
template <class Eos>
struct GibbsDuhemRule {
    Eos eos;
    GibbsDuhemQuadrature quadrature;

    /// @brief The state with (@p mu, @p T), found from the density guess @p guess; dual parts by the implicit function
    ///        theorem.
    template <class S>
    DECLIB_KERNEL_FUNCTION int point(const S& mu, const S& T, Real guess, IntensivePoint<S>& out, GibbsDuhemFace<S>& f) const
    {
        using declib::kernel::compose, declib::kernel::value;
        Real r = guess, s = 0, p = 0;
        const Real m = value(mu), t = value(T);
        f.bad_mu = m;
        f.bad_T = t;
        if (!intensive_state(eos, m, t, r, s, p, out.q)) return 1;
        if constexpr (sizeof(S) == sizeof(Real)) {
            out.r = r;
            out.s = s;
            out.p = p;
        } else {
            IntensiveDerivatives d;
            if (!intensive_derivatives(eos, r, t, d)) return 2;
            out.r = compose(mu, T, r, d.rho_mu, d.rho_T, d.rho_mumu, d.rho_muT, d.rho_TT);
            out.s = compose(mu, T, s, d.s_mu, d.s_T, d.s_mumu, d.s_muT, d.s_TT);
            // dp = rho dmu + s dT.
            out.p = compose(mu, T, p, r, s, d.rho_mu, d.rho_T, d.s_T);
        }
        return 0;
    }

    /// @brief The end states of a face from the face means and jumps of mu, T and (as guesses) rho.
    template <class S>
    DECLIB_KERNEL_FUNCTION int ends(const S& mmu, const S& jmu, const S& mT, const S& jT, Real mr, Real jr,
                                    GibbsDuhemFace<S>& f) const
    {
        using declib::kernel::abs, declib::kernel::max, declib::kernel::value;
        f.muA = mmu + 0.5 * jmu;
        f.muB = mmu - 0.5 * jmu;
        f.TA = mT + 0.5 * jT;
        f.TB = mT - 0.5 * jT;
        f.dmu = f.muA - f.muB;
        f.dT = f.TA - f.TB;
        // The cell densities are the starting guesses of the inversions (the end states are the cells').
        f.gA = mr + 0.5 * jr;
        f.gB = mr - 0.5 * jr;
        if (const int error = point(f.muA, f.TA, f.gA, f.A, f)) return error;
        if (const int error = point(f.muB, f.TB, f.gB, f.B, f)) return error;
        f.cr = 0.5 * (f.A.r + f.B.r);
        // Relative jump, with the thermal pressure (p for an ideal gas) as the pressure scale.
        f.rel = max(abs(value(f.dmu)) * value(f.cr) / (0.5 * (f.A.q + f.B.q)), abs(value(f.dT)) / value(mT));
        return 0;
    }

    /// @brief Five-point Gauss values of the integrals over [@p a, @p b] of the straight path from B to A.
    template <class S>
    DECLIB_KERNEL_FUNCTION int gauss(Real a, Real b, S& r, S& s, GibbsDuhemFace<S>& f) const
    {
        // Gauss-Legendre nodes and weights on [0, 1].
        constexpr Real xq[5] = {0.04691007703066800, 0.23076534494715845, 0.5, 0.76923465505284155, 0.95308992296933200};
        constexpr Real wq[5] = {0.11846344252809454, 0.23931433524968324, 0.28444444444444444, 0.23931433524968324,
                                0.11846344252809454};
        r = 0;
        s = 0;
        // On the path mu / T, and so the specific entropy, stays between its end values.
        for (int q = 0; q < 5; ++q) {
            const Real tau = a + (b - a) * xq[q];
            const S mu = f.muB + tau * f.dmu, T = f.TB + tau * f.dT;
            IntensivePoint<S> P;
            if (const int error = point(mu, T, f.gB + tau * (f.gA - f.gB), P, f)) return error;
            r += (b - a) * wq[q] * P.r;
            s += (b - a) * wq[q] * P.s;
        }
        return 0;
    }

    /// @brief A panel of the bisection with its five-point values.
    template <class S>
    struct Panel {
        Real a = 0, b = 1;
        S r{}, s{};
        int depth = 0;
    };

    /// @brief The line integrals of rho = dp/dmu and s = dp/dT along the straight path from (mu_B, T_B) to (mu_A, T_A).
    template <class S>
    DECLIB_KERNEL_FUNCTION int integrals(GibbsDuhemFace<S>& f) const
    {
        using declib::kernel::abs, declib::kernel::max, declib::kernel::value;
        f.rf = 0;
        f.sf = 0;
        if (f.rel < quadrature.adaptive_jump) return gauss(0, 1, f.rf, f.sf, f);
        // Across strong jumps the integrands vary by orders of magnitude: bisect a panel until its five-point
        // value agrees with the sum of its halves. Depth first, so that at most one panel per depth and the two
        // halves of the last wait.
        Panel<S> stack[GibbsDuhemQuadrature::max_depth + 1];
        int waiting = 1;
        if (const int error = gauss(0, 1, stack[0].r, stack[0].s, f)) return error;
        // The scale of s / rho; where s vanishes, a small part of the gas constant (q / (rho T) for an ideal gas), or
        // the bisection would chase the round-off of s down to the largest depth.
        const Real ratio =
            max(abs(value(f.A.s) / value(f.A.r)), 1e-5 * abs(f.A.q / (value(f.A.r) * value(f.TA))));
        while (waiting > 0) {
            const Panel<S> P = stack[--waiting];
            const Real mid = 0.5 * (P.a + P.b);
            Panel<S> L, R;
            L.a = P.a;
            L.b = R.a = mid;
            R.b = P.b;
            L.depth = R.depth = P.depth + 1;
            if (const int error = gauss(L.a, L.b, L.r, L.s, f)) return error;
            if (const int error = gauss(R.a, R.b, R.r, R.s, f)) return error;
            const S r2 = L.r + R.r, s2 = L.s + R.s;
            const Real r2v = value(r2), s2v = value(s2), tol = quadrature.tolerance;
            if (P.depth >= GibbsDuhemQuadrature::max_depth ||
                (abs(r2v - value(P.r)) <= tol * abs(r2v) &&
                 abs(s2v - value(P.s)) <= tol * (abs(s2v) + abs(r2v) * ratio))) {
                f.rf += r2;
                f.sf += s2;
            } else {
                stack[waiting++] = L;
                stack[waiting++] = R;
            }
        }
        return 0;
    }

    /**
     * @brief Remove the quadrature error so that rho_f [mu] + s_f [T] = [p] exactly.
     *
     * The correction acts on (rho_f, sigma_f) with s_f = sigma_f rho_f, the change of rho_f measured relative to rho
     * and that of sigma_f relative to [sigma]: between cells of equal specific entropy sigma_f is left alone, so the
     * transport of s stays sigma times the transport of rho. Below relative jumps of 1e-6 the quadrature
     * error is at round-off and is left alone.
     */
    template <class S>
    DECLIB_KERNEL_FUNCTION void correct(GibbsDuhemFace<S>& f) const
    {
        if (!(f.rel > 1e-6)) return;
        S rf = f.rf, sg = f.sf / f.rf;
        const S dsg = f.A.s / f.A.r - f.B.s / f.B.r;
        const S wr = f.cr * f.cr, ws = dsg * dsg;
        for (int it = 0; it < 2; ++it) {
            const S th = f.dmu + sg * f.dT;
            const S res = rf * th - (f.A.p - f.B.p);
            const S den = th * th * wr + rf * rf * f.dT * f.dT * ws;
            if (!(declib::kernel::value(den) > 0)) break;
            rf -= res * th * wr / den;
            sg -= res * rf * f.dT * ws / den;
        }
        f.rf = rf;
        f.sf = sg * rf;
    }

    /// @brief ends(), integrals() and correct() from the first six inputs of GibbsDuhemValues.
    template <class S>
    DECLIB_KERNEL_FUNCTION int face(const S* in, GibbsDuhemFace<S>& f) const
    {
        using declib::kernel::value;
        if (const int error = ends(in[0], in[1], in[2], in[3], value(in[4]), value(in[5]), f)) return error;
        if (const int error = integrals(f)) return error;
        correct(f);
        return 0;
    }
};

/**
 * @brief The Gibbs-Duhem face values rho_f and s_f of a face (outputs 0 and 1) from the face means and jumps of mu
 *        and T (inputs 0 to 3), of rho (inputs 4 and 5: the starting guesses of the inversions, which pick the
 *        branch of a non-monotone isotherm and have no derivative) and the interior-face mask (input 6).
 */
template <class Eos>
struct GibbsDuhemValues {
    static constexpr int inputs = 7, outputs = 2;
    GibbsDuhemRule<Eos> rule;

    template <class S>
    DECLIB_KERNEL_FUNCTION int operator()(const S* in, S* out) const
    {
        out[0] = out[1] = 0;
        if (declib::kernel::value(in[6]) == 0) return 0;
        GibbsDuhemFace<S> f;
        if (const int error = rule.face(in, f)) return error;
        out[0] = f.rf;
        out[1] = f.sf;
        return 0;
    }
};

/// @brief The upwind-biased blend of `expanding_faces` (LiePoissonBracket's class description).
struct ExpandingFaces {
    Real width = 0, switch_width = 0, defect_bound = 0;
};

/**
 * @brief The face values of the bracket's fluxes, without derivatives: rho_f, s_f, the mean of p, the pressure jump of
 *        the energy flux ([p], or rho_f [mu] + s_f [T] on a blended face) and the compression indicator chi.
 *
 * The first seven inputs are those of GibbsDuhemValues. With expanding faces (@p blended) follow |f| [u_n], the flux of
 * the unit field +e through the face, the mean sound speed, the centered |f| u_n, and the fluxes of rho under +e and -e
 * and of s under +e and -e (upwind-biased, from the two sides of the face).
 */
template <class Eos, bool blended>
struct FaceFlux {
    static constexpr int inputs = blended ? 15 : 7, outputs = 5;
    GibbsDuhemRule<Eos> rule;
    ExpandingFaces expanding;

    /// @brief A flux over that of the unit field. A mapped face along (1, ..., 1) has none of +e: its one-sided values
    ///        count as zero.
    DECLIB_KERNEL_FUNCTION static Real per_unit(Real flux, Real unit) { return unit != 0 ? flux / unit : 0; }

    DECLIB_KERNEL_FUNCTION int operator()(const Real* in, Real* out) const
    {
        using declib::kernel::abs, declib::kernel::max;
        for (int k = 0; k < 4; ++k) out[k] = 0;
        out[4] = 1;
        if (in[6] == 0) return 0;
        GibbsDuhemFace<Real> F;
        if (const int error = rule.ends(in[0], in[1], in[2], in[3], in[4], in[5], F)) return error;
        const Real dmu = F.dmu, dT = F.dT, pA = F.A.p, pB = F.B.p;
        Real chi = 1, rw = 0, sw = 0;
        if constexpr (blended) {
            const Real jun = in[7], unit = in[8], cbar = in[9], un = per_unit(in[10], unit);
            // The compression indicator chi: 1 where the face is compressed ((u_A - u_B) . nu >= 0, nu pointing
            // from A to B), falling to 0 as the expansion rate reaches width x the mean sound speed.
            const Real expansion = -jun / abs(unit);
            if (expansion > 0) {
                const Real scale = expanding.width * cbar;
                chi = scale > 0 ? max(0, 1 - expansion / scale) : 0;
            }
            if (chi < 1) {
                // The upwind-biased values: from the left of the face (the upwind side of +e) with weight
                // theta(u_n), from the right with 1 - theta. s is reconstructed as a mixing ratio of rho, so
                // cells of equal specific entropy give s_w = sigma rho_w.
                const Real delta = expanding.switch_width * cbar;
                const Real theta = delta > 0 ? 0.5 * (1 + declib::kernel::tanh(un / delta)) : (un >= 0 ? 1.0 : 0.0);
                rw = theta * per_unit(in[11], unit) - (1 - theta) * per_unit(in[12], unit);
                sw = theta * per_unit(in[13], unit) - (1 - theta) * per_unit(in[14], unit);
                // The momentum defect of the blend is (1 - chi) (rho_w [mu] + s_w [T] - [p]): keep it below
                // defect_bound x the acoustic momentum flux rho c [u_n] of the expansion. At a contact
                // ([p] = 0 with jumps of mu and T) this returns the face to the Gibbs-Duhem values.
                const Real defect = abs(rw * dmu + sw * dT - (pA - pB));
                const Real budget = expanding.defect_bound * F.cr * cbar * expansion;
                if (!(budget > 0)) chi = 1;
                else if ((1 - chi) * defect > budget) chi = 1 - budget / defect;
            }
        }
        if (chi > 0) { // a fully expanding face needs no line integral
            if (const int error = rule.integrals(F)) return error;
            rule.correct(F);
        }
        Real rf = F.rf, sf = F.sf, jp = pA - pB;
        if (chi < 1) {
            rf = chi * rf + (1 - chi) * rw;
            sf = chi * sf + (1 - chi) * sw;
            // The energy flux of the bracket holds rho_f [mu] + s_f [T] in place of [p].
            jp = rf * dmu + sf * dT;
        }
        out[0] = rf;
        out[1] = sf;
        out[2] = 0.5 * (pA + pB);
        out[3] = jp;
        out[4] = chi;
        return 0;
    }
};

} // namespace gemina::kernels
