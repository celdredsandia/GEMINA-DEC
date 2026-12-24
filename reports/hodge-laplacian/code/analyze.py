"""Figures and tables of the report from data/results.csv and data/timing.csv.

Usage: python analyze.py   (needs numpy, scipy and matplotlib; writes ../figures/*.pdf and ../tables/*.tex)
"""

import csv
import math
from collections import defaultdict
from itertools import product
from pathlib import Path

import matplotlib
import numpy as np
from scipy.optimize import brentq
from scipy.special import jv, jvp, yv, yvp

from symbols import eigenvalue

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402

ROOT = Path(__file__).resolve().parent.parent
PI2 = math.pi**2
ROUND_OFF = 3e-10  # eigenvalue errors below this are at the tolerance of the eigensolver

COLOR = {"diagonal": "#257de0", "metric-averaged": "#257de0", "whitney": "#f47230", "discrete-geometric": "#00b894",
         "pam": "#f2a600", "full": "#ee7fac", "collocation": "#008a17", "split": "#ec4647", "mgd": "#6a4ce2"}
LABEL = {"diagonal": "diagonal", "metric-averaged": "metric-averaged", "whitney": "Whitney",
         "discrete-geometric": "discrete geometric", "pam": "Pam", "full": "Full", "sbp": "Sbp",
         "collocation": "collocation", "split": "split colloc.", "mgd": "MGD"}
STARS = ["diagonal", "metric-averaged", "discrete-geometric", "whitney", "pam-4", "pam-6", "full-4", "full-6",
         "collocation-4", "collocation-6", "split-4", "split-6", "mgd-4", "mgd-6"]
PLOTTED = [s for s in STARS if not s.startswith(("pam-6", "split"))]


def family(star):
    return star[:-2] if star[-2:] in ("-4", "-6") else star


def label(star):
    return LABEL[family(star)] + (" " + star[-1] if family(star) != star else "")


def style(star):
    dashed = star.endswith("-6")
    marker = {"diagonal": "o", "metric-averaged": "o", "whitney": "s", "discrete-geometric": "D", "pam": "v", "full": "^",
              "collocation": "P", "split": "X", "mgd": "*"}[family(star)]
    return dict(color=COLOR[family(star)], ls="--" if dashed else "-", marker=marker, lw=1.6,
                ms=8 if marker == "*" else 5.5, mfc="white" if dashed else None)


# --- exact spectra ------------------------------------------------------------------------------------------------


def box_one_forms(dim, boundary, count=8):
    """Eigenvalues of 1-forms on the unit box: gradients (exact family) and coexact ones."""
    v = []
    if boundary == "periodic":
        for j in product(range(-3, 4), repeat=dim):
            s = 4 * PI2 * sum(a * a for a in j)
            v += [s] * dim  # one gradient and dim - 1 coexact forms; dim constants for j = 0
    else:
        for j in product(range(8), repeat=dim):
            zeros = j.count(0)
            free = dim - zeros
            if free == 0:
                continue
            degree = 1 - zeros if boundary == "essential" else 1  # degree left on the free axes
            if 0 <= degree <= free:
                v += [PI2 * sum(a * a for a in j)] * math.comb(free, degree)
    return np.sort(v)[:count]


def annulus_one_forms(count=8):
    """Quarter annulus 1 < r < 2: Dirichlet and nonzero Neumann eigenvalues, whichever condition the 1-form has."""
    v = []
    for m in range(0, 12, 2):
        dirichlet = lambda k: jv(m, k) * yv(m, 2 * k) - jv(m, 2 * k) * yv(m, k)  # noqa: E731,B023
        neumann = lambda k: jvp(m, k) * yvp(m, 2 * k) - jvp(m, 2 * k) * yvp(m, k)  # noqa: E731,B023
        for f, orders in ((dirichlet, m >= 2), (neumann, True)):
            if orders:  # sin(m theta) needs m >= 2, cos(m theta) starts at m = 0
                k = np.linspace(0.3, 12, 2400)
                y = f(k)
                v += [brentq(f, k[i], k[i + 1], xtol=1e-14) ** 2 for i in np.nonzero(y[:-1] * y[1:] < 0)[0]]
    return np.sort(v)[:count]


# Dauge's benchmark on [-1, 1]^2; the unit square has four times these eigenvalues.
CHECKERBOARD = 4 * np.array([4.533851871670, 6.250332186603, 7.037074196012, 22.34193733540, 22.67919225111])


# --- data ---------------------------------------------------------------------------------------------------------


def read(path):
    d = defaultdict(dict)
    for r in csv.DictReader(open(path)):
        key = (r["problem"], int(r["dim"]), r["grid"], r["boundary"], int(r["degree"]), r["star"])
        d[key].setdefault(int(r["cells"]), {})[r["quantity"]] = float(r["value"])
    return d


DATA = read(ROOT / "data" / "results.csv")
SMOOTH_REFERENCE = None


def spectrum(level):
    return np.array([level[f"lambda{i}"] for i in range(1, 9) if f"lambda{i}" in level])


def errors(problem, dim, grid, boundary, degree, star, quantity=None):
    """Cells and errors of one series: relative error of the worst of the eigenvalues, or a source error."""
    levels = DATA.get((problem, dim, grid, boundary, degree, star), {})
    n, e = [], []
    for cells in sorted(levels):
        if problem == "source":
            value = levels[cells].get(quantity)
        else:
            l = spectrum(levels[cells])
            if problem == "checkerboard":
                exact = CHECKERBOARD
                l = l[1:6]
            elif problem == "smooth":
                ref = DATA[(problem, dim, grid, boundary, degree, "mgd-6")]
                exact = spectrum(ref[max(ref)])
                if star == "mgd-6" and cells > 24:
                    continue
            else:
                exact = annulus_one_forms() if grid == "annulus" else box_one_forms(dim, boundary)
            if len(l) < len(exact):
                continue
            value = np.max(np.abs(l - exact) / np.maximum(1, exact))
        if value is not None and np.isfinite(value):
            n.append(cells)
            e.append(value)
    return np.array(n), np.array(e)


def rate(n, e):
    """Order between the last two levels above round-off, None if the pair before gives one that differs by more than 0.5."""
    floor = e > ROUND_OFF
    n, e = n[floor], e[floor]
    if len(n) < 2:
        return None
    r = np.log(e[:-1] / e[1:]) / np.log(n[1:] / n[:-1])
    return r[-1] if len(r) == 1 or abs(r[-1] - r[-2]) <= 0.5 else math.nan


def at(n, e, cells):
    return e[list(n).index(cells)] if cells in n else None


# --- tables -------------------------------------------------------------------------------------------------------


def number(x):
    if x is None:
        return "--"
    if x < 1e-13:
        return "round-off"
    m, p = f"{x:.1e}".split("e")
    return rf"${m}\cdot10^{{{int(p)}}}$"


def table(name, columns, series, cells):
    """Rows: stars; per column the error on `cells` cells and the order between the last two levels."""
    lines = [r"\begin{tabular}{l" + "rr" * len(columns) + "}", r"\toprule",
             "Star" + "".join(rf" & \multicolumn{{2}}{{c}}{{{c}}}" for c in columns) + r" \\",
             " ".join(rf"\cmidrule(lr){{{2 * i + 2}-{2 * i + 3}}}" for i in range(len(columns))),
             "".join(" & error & order" for _ in columns) + r" \\", r"\midrule"]
    for star in STARS:
        row = []
        for s in series:
            n, e = errors(*s[:5], star, *s[5:])
            r = rate(n, e) if len(n) else None
            row += [number(at(n, e, cells)), "--" if r is None else r"\emph{irr.}" if math.isnan(r) else f"{r:.1f}"]
        if any(c != "--" for c in row):
            lines.append(" & ".join([label(star), *row]) + r" \\")
    lines += [r"\bottomrule", r"\end{tabular}"]
    (ROOT / "tables" / f"{name}.tex").write_text("\n".join(lines) + "\n")


# --- figures ------------------------------------------------------------------------------------------------------

plt.rcParams.update({
    "font.family": "serif", "mathtext.fontset": "cm", "font.size": 9, "axes.titlesize": 9.5, "axes.spines.top": False,
    "axes.spines.right": False, "axes.grid": True, "grid.color": "#e4e4e4", "grid.linewidth": 0.6, "axes.edgecolor": "#8a8a8a",
    "xtick.color": "#444444", "ytick.color": "#444444", "legend.frameon": False, "axes.axisbelow": True,
    "savefig.bbox": "tight", "pdf.fonttype": 42})


def convergence(name, panels, stars=PLOTTED, ylabel="largest relative error of 8 eigenvalues", slopes=(2, 4, 6)):
    fig, axes = plt.subplots(1, len(panels), figsize=(2.45 * len(panels) + 0.4, 3.0), sharey=True, squeeze=False)
    seen = {}
    for ax, (title, args) in zip(axes[0], panels):
        for star in stars:
            n, e = errors(*args[:5], star, *args[5:])
            if len(n) and not (star == "metric-averaged" and "diagonal" in stars and args[2] in ("uniform", "stretched", "annulus")):
                seen[star], = ax.loglog(n, e, label=label(star), **style(star))
        lo, hi = ax.get_ylim()
        for s in slopes:
            x = np.array([34, 60.0])
            top = hi * 0.6 * (x / x[0]) ** -s
            if len(slopes) == 1 or s == slopes[0]:
                ax.loglog(x, top, color="#8a8a8a", lw=1)
                ax.annotate(f"$h^{s}$", (x[-1], top[-1]), color="#444444", fontsize=8, ha="right", va="bottom",
                            xytext=(0, 5), textcoords="offset points")
        ax.set_title(title)
        ax.set_xticks([16, 24, 32, 48, 64], ["16", "24", "32", "48", "64"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("cells per axis")
    axes[0][0].set_ylabel(ylabel)
    if "diagonal" in seen and "metric-averaged" in seen:
        seen["diagonal"].set_label("diagonal, metric-averaged")
        del seen["metric-averaged"]
    handles = [seen[s] for s in stars if s in seen]
    fig.tight_layout(w_pad=0.8)
    fig.legend(handles, [h.get_label() for h in handles], loc="upper center", ncol=6 if len(panels) > 2 else 3,
               bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / f"{name}.pdf")
    plt.close(fig)


def dispersion():
    xi = np.linspace(0.02, math.pi, 400)
    stars = ["diagonal", "whitney", "pam-4", "full-4", "full-6", "collocation-4", "collocation-6", "mgd-4", "mgd-6"]
    fig, (a, b) = plt.subplots(1, 2, figsize=(6.6, 3.1))
    for s in stars:
        st = {k: v for k, v in style(s).items() if k in ("color", "ls", "lw")}
        l = eigenvalue(s, xi)
        e = np.abs(l / xi**2 - 1)
        keep = e > 1e-13
        a.loglog(xi[keep], e[keep], **st)
        b.plot(xi / math.pi, l, label=label(s), **st)
    b.plot(xi / math.pi, xi**2, color="#1f1f1f", lw=1, ls=":", label="exact")
    a.set_ylim(1e-13, 2)
    a.set_xlim(0.05, math.pi)
    a.set_xlabel(r"$\xi = k h$")
    a.set_ylabel(r"$|\lambda_h/\lambda - 1|$")
    b.set_xlabel(r"$\xi/\pi$")
    b.set_ylabel(r"$\lambda_h h^2$")
    fig.tight_layout()
    fig.legend(*b.get_legend_handles_labels(), loc="upper center", ncol=5, bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / "dispersion.pdf")
    plt.close(fig)


def cost():
    timing = read(ROOT / "data" / "timing.csv")
    fig, axes = plt.subplots(1, 2, figsize=(6.6, 3.0), sharey=True)
    exact = box_one_forms(2, "essential")
    for key, levels in timing.items():  # one boundary set and grid
        star = key[-1]
        n = sorted(levels)
        e = [np.max(np.abs(spectrum(levels[i]) - exact) / exact) for i in n]
        axes[0].loglog(n, e, label=label(star), **style(star))
        axes[1].loglog([levels[i]["seconds"] for i in n], e, **style(star))
    axes[0].set_xlabel("cells per axis")
    axes[0].set_xticks([16, 24, 32, 48, 64], ["16", "24", "32", "48", "64"])
    axes[0].xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axes[1].set_xlabel("seconds for 8 eigenvalues, one core")
    axes[0].set_ylabel("largest relative error of 8 eigenvalues")
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=4, bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / "cost.pdf")
    plt.close(fig)


def orders():
    """Measured order per star, grid, boundary and problem."""
    stars = [s for s in STARS if s != "metric-averaged"]
    bounds = ("periodic", "essential", "natural")
    fig, axes = plt.subplots(1, 4, figsize=(7.2, 3.6), sharey=True)
    cmap = matplotlib.colors.LinearSegmentedColormap.from_list("blue", ["#eef5fe", "#9dc8f7", "#338ced", "#0e3d7e"])
    panels = [("eigenvalues, uniform", "eigen", "uniform", None), ("eigenvalues, wavy", "eigen", "wavy", None),
              ("source $du$, uniform", "source", "uniform", "error_du"), ("source $du$, wavy", "source", "wavy", "error_du")]
    for ax, (title, problem, grid, q) in zip(axes, panels):
        for i, star in enumerate(stars):
            name = "metric-averaged" if star == "diagonal" else star  # the same star on orthogonal grids
            for j, b in enumerate(bounds):
                n, e = errors(problem, 2, grid, b, 1, name, q)
                r = rate(n, e) if len(n) else None
                face = "#f1f1f1" if r is None or math.isnan(r) else cmap(min(r, 10) / 10)
                ax.add_patch(plt.Rectangle((j - 0.47, i - 0.46), 0.94, 0.92, fc=face, lw=0))
                text = "" if r is None else "irr." if math.isnan(r) else f"{r:.1f}"
                dark = r is not None and not math.isnan(r) and r > 4.6
                ax.text(j, i, text, ha="center", va="center", fontsize=7.5, color="white" if dark else "#1f1f1f")
        ax.set_xlim(-0.5, 2.5)
        ax.set_ylim(len(stars) - 0.5, -0.5)
        ax.set_xticks(range(3), ["none", "ess.", "nat."])
        ax.set_yticks(range(len(stars)), ["diagonal/metric-av." if s == "diagonal" else label(s) for s in stars])
        ax.set_title(title, fontsize=8.5)
        ax.tick_params(length=0)
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_visible(False)
    axes[0].set_xlabel("walls")
    fig.tight_layout(w_pad=0.6)
    fig.savefig(ROOT / "figures" / "orders.pdf")
    plt.close(fig)


def values():
    """Numbers quoted in the text, as \\defval lines."""
    lines = []
    for star in STARS:
        grid = "uniform" if family(star) in ("diagonal", "pam", "full") else "wavy"
        level = DATA[("eigen", 2, grid, "essential", 1, star)].get(32)
        if level:
            lines.append(rf"\defval{{{star}}}{{{level['nonzeros_per_row']:.0f}}}")
    for name, star, power in (("cfull4", "full-4", 4), ("cfull6", "full-6", 6), ("ccol4", "collocation-4", 4),
                              ("ccol6", "collocation-6", 6), ("cmgd4", "mgd-4", 6), ("cmgd6", "mgd-6", 10)):
        # Richardson extrapolation of the leading coefficient
        c = [(eigenvalue(star, x) / x**2 - 1) / x**power for x in ((0.4, 0.2) if power < 10 else (0.8, 0.4))]
        m, e = f"{(4 * c[1] - c[0]) / 3:.1e}".split("e")
        lines.append(rf"\defval{{{name}}}{{${m}\cdot10^{{{int(e)}}}$}}")
    for name, star in (("maxcol4", "collocation-4"), ("maxcol6", "collocation-6"), ("maxmgd4", "mgd-4"), ("maxmgd6", "mgd-6")):
        lines.append(rf"\defval{{{name}}}{{{eigenvalue(star, np.linspace(0.01, math.pi, 2000)).max():.1f}}}")
    (ROOT / "tables" / "values.tex").write_text("\n".join(lines) + "\n")


def main():
    for d in ("figures", "tables"):
        (ROOT / d).mkdir(exist_ok=True)
    dispersion()
    values()
    orders()
    ess = lambda grid: ("eigen", 2, grid, "essential", 1)  # noqa: E731
    convergence("eigen-essential", [("uniform", ess("uniform")), ("stretched", ess("stretched")),
                                    ("wavy (non-orthogonal)", ess("wavy")), ("quarter annulus", ess("annulus"))])
    src = lambda q, grid="wavy", b="essential": ("source", 2, grid, b, 1, q)  # noqa: E731
    convergence("source-wavy", [(r"$u$", src("error_u")), (r"$du$", src("error_du")), (r"$\sigma = \delta u$", src("error_sigma"))],
                ylabel="relative error, common $L^2$ norm")
    convergence("coefficients", [("smooth weights, wavy grid", ("smooth", 2, "wavy", "essential", 1)),
                                 (r"checkerboard, $\varepsilon_1 = 0.1$", ("checkerboard", 2, "uniform", "essential", 2))],
                ylabel="largest relative error")
    for b in ("periodic", "essential", "natural"):
        table(f"eigen-{b}", ["uniform", "stretched", "wavy"], [("eigen", 2, g, b, 1) for g in ("uniform", "stretched", "wavy")], 32)
    table("eigen-other", ["uniform-dual, essential", "uniform-dual, natural", "annulus, essential"],
          [("eigen", 2, "uniform-dual", "essential", 1), ("eigen", 2, "uniform-dual", "natural", 1),
           ("eigen", 2, "annulus", "essential", 1)], 32)
    for grid in ("uniform", "stretched", "wavy"):
        for b in ("periodic", "essential", "natural"):
            table(f"source-{grid}-{b}", ["$u$", "$du$", r"$\sigma$", "$u$, largest"],
                  [src(q, grid, b) for q in ("error_u", "error_du", "error_sigma", "max_u")], 32)
    table("source-scalar", ["0-forms, uniform", "0-forms, wavy", "2-forms, uniform", "2-forms, wavy"],
          [("source", 2, g, b, k, "error_u") for k, b in ((0, "essential"), (2, "natural")) for g in ("uniform", "wavy")], 32)
    table("coefficients", ["smooth", "checkerboard"],
          [("smooth", 2, "wavy", "essential", 1), ("checkerboard", 2, "uniform", "essential", 2)], 32)
    table("three-d", ["periodic, $10^3$", "essential, $10^3$"], [("eigen", 3, "wavy", b, 1) for b in ("periodic", "essential")], 10)
    if (ROOT / "data" / "timing.csv").exists():
        cost()


if __name__ == "__main__":
    main()
