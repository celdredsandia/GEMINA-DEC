#!/usr/bin/env python3
"""Check, or recompute, the Kinnmark-Gray coefficients in src/time/tableaux.cpp.

The low-storage form Y_k = y^n + beta_{k-1} dt f(Y_{k-1}), y^{n+1} = y^n + dt f(Y_s)
has the stability polynomial R(z) = sum_k r_k z^k with r_0 = r_1 = 1 and
r_k = beta_{s-1} beta_{s-2} ... beta_{s-k+1}. Linear order p fixes r_k = 1/k! for
k <= p; the remaining s - p coefficients are chosen to maximise the interval
[0, y_max] of the imaginary axis on which |R(iy)| <= 1.

    kinnmark_gray.py            # check the tabulated bounds (NumPy)
    kinnmark_gray.py --optimize # search again (needs SciPy; slow for s = 5)
"""
import argparse
import sys
from math import factorial

import numpy as np

# beta_1 .. beta_{s-1} as in tableaux.cpp (beta_s = 1 is implied), and the stored bound.
TABLE = {
    (3, 2): ([0.5, 0.5], 2.0),
    (3, 3): ([1 / 3, 0.5], 3 ** 0.5),
    (4, 2): ([0.25, 1 / 3, 0.5], 2 * 2 ** 0.5),
    (4, 3): ([0.25, 1 / 3, 0.5], 2 * 2 ** 0.5),
    (5, 2): ([0.25, 1 / 6, 3 / 8, 0.5], 4.0),
    (5, 3): ([0.19110828655212483, 0.1935818228898793, 1 / 3, 0.5], 3.913),
}


def poly_from_beta(beta):
    """r_0..r_s from beta_1..beta_{s-1}."""
    s = len(beta) + 1
    r = [1.0, 1.0]
    for k in range(2, s + 1):
        r.append(r[-1] * beta[s - k])
    return r


def beta_from_poly(r):
    s = len(r) - 1
    beta = [0.0] * (s - 1)
    for k in range(2, s + 1):
        beta[s - k] = r[k] / r[k - 1]
    return beta


def y_max(r, top=8.0, n=80001, tol=1e-13):
    """Largest y with |R(iy')| <= 1 + tol on [0, y]."""
    f = lambda y: np.abs(np.polyval(r[::-1], 1j * y)) ** 2 - 1
    ys = np.linspace(1e-9, top, n)
    bad = np.nonzero(f(ys) > tol)[0]
    if len(bad) == 0:
        return top
    lo, hi = ys[bad[0] - 1], ys[bad[0]]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        lo, hi = (lo, mid) if f(mid) > tol else (mid, hi)
    return lo


def check():
    ok = True
    for (s, p), (beta, stored) in sorted(TABLE.items()):
        r = poly_from_beta(beta)
        order_ok = all(abs(r[k] - 1 / factorial(k)) < 1e-14 for k in range(p + 1))
        y = y_max(r)
        good = order_ok and stored <= y + 1e-9 and y - stored < 1e-3
        ok &= good
        print(f"s={s} p={p}: y_max = {y:.10f} (stored {stored:.6f}) order {'ok' if order_ok else 'WRONG'}"
              f" {'ok' if good else 'MISMATCH'}")
    return ok


def optimize(s, p, restarts=30):
    from scipy.optimize import minimize

    base = [1 / factorial(k) for k in range(p + 1)]
    x0 = np.array(poly_from_beta(TABLE[(s, p)][0])[p + 1:]) if (s, p) in TABLE else np.full(s - p, 1e-2)
    if len(x0) == 0:
        return base, y_max(base)
    best = (y_max(base + list(x0)), x0)
    for it in range(restarts):
        x = best[1] * (1 + 0.05 * np.random.default_rng(it).standard_normal(len(x0)))
        res = minimize(lambda x: -y_max(base + list(x)), x, method="Nelder-Mead",
                       options={"xatol": 1e-13, "fatol": 1e-12, "maxiter": 3000})
        if -res.fun > best[0]:
            best = (-res.fun, res.x)
    return base + list(best[1]), best[0]


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--optimize", action="store_true", help="re-run the optimisation (SciPy)")
    ap.add_argument("--stages", type=int, nargs="*", default=[3, 4, 5])
    ap.add_argument("--orders", type=int, nargs="*", default=[2, 3])
    args = ap.parse_args(argv)
    if not args.optimize:
        return 0 if check() else 1
    for s in args.stages:
        for p in args.orders:
            r, y = optimize(s, p)
            print(f"s={s} p={p}: y_max = {y:.10f}")
            print("  beta =", ", ".join(f"{b:.17g}" for b in beta_from_poly(r)), ", 1")
    return 0


if __name__ == "__main__":
    sys.exit(main())
