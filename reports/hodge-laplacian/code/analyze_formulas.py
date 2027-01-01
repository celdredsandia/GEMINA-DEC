#!/usr/bin/env python3
"""The periodic runs of the stages b2, b3 and b4 of model_runs.py against the formulas of symbols.py, in 2D and 3D.

Usage: python analyze_formulas.py   (writes ../tables/formulas.tex)
"""
import numpy as np

from analyze_model import STARS, tabular
from model_data import read
from symbols import discrete_geometric, eigenvalue


def waves(cells):
    x = 2 * np.pi * np.arange(cells) / cells
    return np.where(x > np.pi, 2 * np.pi - x, x)


def spectrum(star, dim, degree, cells):
    """All eigenvalues of the formula, with their multiplicities, or None without a formula."""
    x = waves(cells)
    if star == "discrete-geometric":
        if dim != 2:
            return None
        xi, eta = np.meshgrid(x, x)
        families = {0: [0], 1: [0, 1], 2: [1]}[degree]
        return np.sort(np.concatenate([discrete_geometric(f, xi, eta).ravel() for f in families])) * cells**2
    one = np.zeros(cells)
    one[1:] = eigenvalue(star, x[1:])
    # The families of k - 1 and of k share the values. In 3D a wave has one gradient and two coexact modes, and so on.
    copies = {1: {0: 1, 1: 1}, 2: {0: 1, 1: 2, 2: 1}, 3: {0: 1, 1: 3, 2: 3, 3: 1}}[dim][degree]
    return np.sort(np.repeat(sum(np.meshgrid(*[one] * dim)).ravel(), copies)) * cells**2


def exact(dim, copies, count, n=60):
    m = np.arange(-n, n + 1) ** 2 * 4 * np.pi**2
    return np.sort(np.repeat(sum(np.meshgrid(*[m] * dim)).ravel(), copies))[:count]


def lowest(stage, dim, star):
    """The largest relative difference of the lowest eigenvalues over all degrees and grids that were run."""
    worst, runs = 0, 0
    for key, levels in read(stage).items():
        if key[:4] != ("eigen", dim, "uniform", "periodic") or key[-1] != star:
            continue
        for cells, v in levels.items():
            want = spectrum(star, dim, key[5], cells)
            if want is None:
                return None
            got = [v[f"eigenvalue_{i}"] for i in range(12) if f"eigenvalue_{i}" in v]
            worst = max(worst, max(abs(a - b) / max(b, 1) for a, b in zip(got, want)))
            runs += 1
    return worst if runs else None


def main():
    whole = read("b3")
    rows = []
    difference = 0
    for star in STARS:
        run = whole["whole", 2, "uniform", "periodic", "homogeneous", 1, star][24]
        h = spectrum(star, 2, 1, 24)
        error = np.abs(h[2:] / exact(2, 2, len(h))[2:] - 1)
        # the three numbers of the whole spectrum that the runs keep
        for a, b in ((run["lambda_max_h2"], h[-1] / 24**2), (run["median_error"], np.sort(error)[len(error) // 2]), (run["share_0.01"], np.argmax(error > 1e-2) / len(error))):
            difference = max(difference, abs(a / b - 1))
        shown = [lowest("b2", 2, star), lowest("b4", 3, star)]
        rows.append((star, [f"{h[-1] / 24**2:.2f}", *("--" if x is None else rf"${x:.0e}".replace("e-", r"\cdot10^{-").replace("{-0", "{-") + "}$" for x in shown)]))
    print(f"whole spectra in 2D: largest eigenvalue, median error and share below 1 %, largest relative difference {difference:.1e}")
    tabular("formulas", [("whole spectrum, 2D", [r"$\lambda_{\max}h^2$"]), ("largest difference", ["2D", "3D"])], rows)


if __name__ == "__main__":
    main()
