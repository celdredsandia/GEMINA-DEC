#!/usr/bin/env python3
"""Figures and tables of the report from data/model-*.csv, the runs of GEMINA-DEC's model (model_runs.py).

Usage: python analyze_model.py   (writes ../figures/model-*.pdf and ../tables/model-*.tex)
"""
import math

import matplotlib
import numpy as np

import analyze
from analyze import label, number, plt, style
from model_data import ROOT, order, read, series

STARS = ["diagonal", "discrete-geometric", "whitney", "pam-4", "pam-6", "full-4", "full-6", "collocation-4", "collocation-6",
         "mgd-4", "mgd-6"]
SHORT = {"periodic": "none", "essential": "ess.", "natural": "nat.", "mixed": "mixed"}
CMAP = matplotlib.colors.LinearSegmentedColormap.from_list("blue", ["#eef5fe", "#9dc8f7", "#338ced", "#0e3d7e"])


def on_grid(star, grid):
    """The metric-averaged star is the diagonal one on orthogonal grids and was run on the others only."""
    return "metric-averaged" if star == "diagonal" and grid.split("-")[0] in ("wavy", "bent", "sheared", "rough") else star


def order_map(name, data, panels, columns, width, stars=STARS, labels=None):
    """Measured orders: a panel per (title, key prefix, quantity), a row per star, a column per (label, boundary, data)."""
    fig, axes = plt.subplots(1, len(panels), figsize=(width, 0.32 * len(stars)), sharey=True)
    for ax, (title, prefix, quantity) in zip(np.atleast_1d(axes), panels):
        for i, star in enumerate(stars):
            for j, (_, boundary, wall_data) in enumerate(columns):
                levels = data.get((*prefix[:3], boundary, wall_data, prefix[3], on_grid(star, prefix[2])))
                o = order(levels, quantity) if levels else None
                good = o is not None and o[1] is not False
                ax.add_patch(plt.Rectangle((j - 0.47, i - 0.46), 0.94, 0.92, fc=CMAP(min(o[0], 10) / 10) if good else "#f1f1f1", lw=0))
                ax.text(j, i, f"{o[0]:.1f}" + ("*" if o[1] is None else "") if good else "irr." if o else "", ha="center", va="center", fontsize=7,
                        color="white" if good and o[0] > 4.6 else "#1f1f1f")
        ax.set_xlim(-0.5, len(columns) - 0.5)
        ax.set_ylim(len(stars) - 0.5, -0.5)
        ax.set_xticks(range(len(columns)), [c[0] for c in columns], fontsize=7)
        ax.set_yticks(range(len(stars)), labels or [label(s) for s in stars])
        ax.set_title(title, fontsize=8.5)
        ax.tick_params(length=0)
        ax.grid(False)
        for spine in ax.spines.values():
            spine.set_visible(False)
    fig.tight_layout(w_pad=0.6)
    fig.savefig(ROOT / "figures" / f"{name}.pdf")
    plt.close(fig)


def error_curves(name, data, panels, stars, ylabel, ticks):
    fig, axes = plt.subplots(1, len(panels), figsize=(2.45 * len(panels) + 0.4, 3.0), sharey=True, squeeze=False)
    seen = {}
    for ax, (title, prefix, quantity) in zip(axes[0], panels):
        for star in stars:
            s = series(data.get((*prefix, star), {}), quantity)
            if s:
                seen[star], = ax.loglog(*zip(*s), label=label(star), **style(star))
        ax.set_title(title)
        ax.set_xticks(ticks, [str(t) for t in ticks])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
        ax.set_xlabel("cells per axis")
    axes[0][0].set_ylabel(ylabel)
    fig.tight_layout(w_pad=0.8)
    fig.legend([seen[s] for s in stars if s in seen], [label(s) for s in stars if s in seen], loc="upper center", ncol=6,
               bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / f"{name}.pdf")
    plt.close(fig)


def tabular(name, header, rows, first="Star"):
    """header: list of (title, columns); rows: list of (star or another label of the first column, cells)."""
    n = sum(len(c) for _, c in header)
    lines = [r"\begin{tabular}{l" + "r" * n + "}", r"\toprule", first + "".join(rf" & \multicolumn{{{len(c)}}}{{c}}{{{t}}}" for t, c in header) + r" \\"]
    at = 2
    rules = []
    for _, c in header:
        rules.append(rf"\cmidrule(lr){{{at}-{at + len(c) - 1}}}")
        at += len(c)
    lines += [" ".join(rules), "".join(f" & {x}" for _, c in header for x in c) + r" \\", r"\midrule"]
    lines += [" & ".join([label(s) if first == "Star" else s, *cells]) + r" \\" for s, cells in rows]
    lines += [r"\bottomrule", r"\end{tabular}"]
    (ROOT / "tables" / f"{name}.tex").write_text("\n".join(lines) + "\n")


def shown(o):
    return "--" if o is None else f"{o[0]:.1f}" if o[1] is not False else r"\emph{irr.}"


def error_table(name, data, columns, cells, stars=STARS):
    rows = []
    for star in stars:
        row = []
        for _, prefix, quantity in columns:
            levels = data.get((*prefix, on_grid(star, prefix[2])), {})
            row += [number(levels.get(cells, {}).get(quantity)), shown(order(levels, quantity) if levels else None)]
        if any(c != "--" for c in row):
            rows.append((star, row))
    tabular(name, [(t, ["error", "order"]) for t, _, _ in columns], rows)


def whole_spectrum(data):
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 3.0), sharey=True)
    for ax, (title, grid, b) in zip(axes, [("uniform, periodic", "uniform", "periodic"), ("uniform, essential walls", "uniform", "essential"),
                                           ("stretched, essential walls", "stretched", "essential")]):
        for star in STARS:
            level = data.get(("whole", 1, grid, b, "homogeneous", 1, star), {}).get(24)
            if not level or star in ("discrete-geometric", "pam-6"):
                continue
            n = int(level["modes"])
            ratio = [level[f"eigenvalue_{i}"] / level[f"exact_{i}"] for i in range(n)]
            st = {k: v for k, v in style(star).items() if k in ("color", "ls", "lw")}
            ax.plot([(i + 1) / n for i in range(n)], ratio, label=label(star), **st)
        ax.axhline(1, color="#1f1f1f", lw=1, ls=":")
        ax.set_title(title)
        ax.set_xlabel("position in the spectrum")
        ax.set_ylim(0, 2.6)
    axes[0].set_ylabel(r"$\lambda_h / \lambda$")
    fig.tight_layout()
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=5, bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / "model-spectrum.pdf")
    plt.close(fig)
    rows = []
    for star in STARS:
        cells = []
        for b in ("periodic", "essential", "natural"):
            level = data.get(("whole", 2, "uniform", b, "homogeneous", 1, star), {}).get(24)
            cells += [f"{level['lambda_max_h2']:.1f}", f"{100 * level['share_0.01']:.0f}"] if level else ["--", "--"]
        rows.append((star, cells))
    tabular("model-spectrum", [(t, [r"$\lambda_{\max}h^2$", r"\%"]) for t in ("periodic", "essential", "natural")], rows)


def wall_layer(data):
    rows = []
    for star in STARS:
        cells = []
        for b in ("essential", "natural"):
            levels = data.get(("source", 2, "uniform", b, "inhomogeneous", 1, star), {})
            for part in ("wall", "interior"):
                cells += [number(levels.get(64, {}).get(f"error_{part}_u")), shown(order(levels, f"error_{part}_u") if levels else None)]
        if any(c != "--" for c in cells):
            rows.append((star, cells))
    tabular("model-wall", [(f"{b}, {p}", ["error", "order"]) for b in ("essential", "natural") for p in ("near walls", "interior")], rows)


def symmetry(model):
    """Orders with essential walls: a solution that is odd or even across the walls, one that is not, and nonzero data."""
    cases = [("0-forms, $u$", 0, "u"), ("1-forms, $u$", 1, "u"), (r"1-forms, $\dd u$", 1, "du")]
    rows = []
    for star in STARS:
        cells = []
        for _, k, q in cases:
            for problem in ("source", "asymmetric"):
                levels = {n: {"e": v[f"error_{q}"]} for n, v in analyze.DATA.get((problem, 2, "uniform", "essential", k, star), {}).items()}
                cells.append(shown(order(levels, "e")))
            cells.append(shown(order(model.get(("source", 2, "uniform", "essential", "inhomogeneous", k, star), {}), f"error_common_{q}")))
        rows.append((star, cells))
    tabular("model-symmetry", [(t, ["odd/even", "general", "data"]) for t, _, _ in cases], rows)


SMOOTH = [s for s in STARS if not s.startswith(("pam", "full"))]  # stars that take mapped grids
SPLIT = [*SMOOTH, "split-4", "split-6"]


def map_label(star):
    return "diagonal, metric-av." if star == "diagonal" else label(star)


def skewness(data):
    """Errors on 48^2 cells against the amplitude of the wavy map."""
    amplitudes = ["0.02", "0.04", "0.06", "0.08", "0.10", "0.12", "0.14", "0.15"]
    panels = [("eigenvalues, periodic", "eigen", "periodic", "homogeneous", "eigen", "largest relative error"),
              ("eigenvalues, essential walls", "eigen", "essential", "homogeneous", "eigen", None),
              ("$u$, essential walls, data", "source", "essential", "inhomogeneous", "error_common_u", None)]
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.0))
    for ax, (title, problem, b, d, q, ylabel) in zip(axes, panels):
        for star in SPLIT:
            s = [(float(a), v[48][q]) for a in amplitudes
                 if 48 in (v := data.get((problem, 2, f"wavy-{a}", b, d, 1, on_grid(star, "wavy")), {}))]
            if s:
                ax.semilogy(*zip(*s), label=map_label(star), **style(star))
        ax.set_title(title)
        ax.set_xlabel("amplitude of the map")
        if ylabel:
            ax.set_ylabel(ylabel)
    fig.tight_layout(w_pad=0.8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=5, bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / "model-skewness.pdf")
    plt.close(fig)


def rough(data):
    fig, axes = plt.subplots(1, 4, figsize=(8.6, 2.9), sharey=True)
    panels = [(f"$u$, {k}-forms", "source", "inhomogeneous", k, "error_common_u") for k in (0, 1, 2)] + \
             [("eigenvalues, 1-forms", "eigen", "homogeneous", 1, "eigen")]
    for ax, (title, problem, d, k, q) in zip(axes, panels):
        for star in SPLIT:
            s = series(data.get((problem, 2, "rough-0.2", "essential", d, k, on_grid(star, "rough")), {}), q)
            if s:
                ax.loglog(*zip(*s), label=map_label(star), **style(star))
        ax.set_title(title)
        ax.set_xlabel("cells per axis")
        ax.set_xticks([16, 32, 64], ["16", "32", "64"])
        ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())
    axes[0].set_ylabel("relative error")
    fig.tight_layout(w_pad=0.6)
    fig.legend(*axes[1].get_legend_handles_labels(), loc="upper center", ncol=4, bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / "model-rough.pdf")
    plt.close(fig)


def harmonic(ring):
    """The ring: error of dr / r, from the separate program, and of the lowest eigenvalues."""
    rows = []
    for star in SMOOTH:
        levels = {n: {"e": v["error_harmonic"]} for n, v in analyze.DATA.get(("harmonic", 2, "ring", "essential", 1, star), {}).items()}
        cells = [number(levels.get(32, {}).get("e")), shown(order(levels, "e"))]
        for b in ("essential", "natural"):
            v = ring.get(("eigen", 2, "ring", b, "homogeneous", 1, star), {})
            cells += [number(v.get(16, {}).get("eigen")), shown(order(v, "eigen"))]
        rows.append((star, cells))
    tabular("model-ring", [(t, ["error", "order"]) for t in (r"$\dd r / r$", "eigen, essential", "eigen, natural")], rows)


def mapped():
    """The runs on mapped grids, stages c1 to c6."""
    source, eigen, ring, skew, irregular, cube = (read(f"c{i}") for i in range(1, 7))
    h, i = "homogeneous", "inhomogeneous"
    walls = [("none", "periodic", h), ("ess.", "essential", i), ("nat.", "natural", i), ("mix.", "mixed", i)]
    grids = [("wavy", "wavy-0.06"), ("bent", "bent"), ("quarter annulus", "annulus")]
    names = [map_label(s) for s in SMOOTH]
    for q in ("common_u", "common_du", "max_u"):
        order_map(f"model-mapped-{q.replace('_', '-')}", source, [(t, ("source", 2, g, 1), f"error_{q}") for t, g in grids], walls, 7.2, SMOOTH, names)
    order_map("model-mapped-degrees", source, [(f"{k}-forms", ("source", 2, "bent", k), "error_common_u") for k in (0, 1, 2)], walls[1:], 6.6, SMOOTH, names)
    error_table("model-mapped-source", source, [(t, ("source", 2, g, b, i, 1), "error_common_u") for t, g, b in
                                                (("wavy, ess.", "wavy-0.06", "essential"), ("wavy, nat.", "wavy-0.06", "natural"),
                                                 ("bent, ess.", "bent", "essential"), ("bent, nat.", "bent", "natural"))], 64, SMOOTH)
    error_table("model-mapped-eigen", eigen, [(t, ("eigen", 2, g, b, h, 1), "eigen") for t, g, b in
                                              (("sheared", "sheared", "periodic"), ("wavy, mixed", "wavy-0.06", "mixed"),
                                               ("annulus, ess.", "annulus", "essential"), ("annulus, mixed", "annulus", "mixed"))], 32, SMOOTH)
    error_table("model-mapped-cube", cube, [(t, (p, 3, "wavy-0.06", b, d, 1), q) for t, p, b, d, q in
                                            (("source, none", "source", "periodic", h, "error_common_u"), ("source, ess.", "source", "essential", i, "error_common_u"),
                                             ("source, nat.", "source", "natural", i, "error_common_u"), ("eigen, ess.", "eigen", "essential", h, "eigen"))], 12, SMOOTH)
    skewness(skew)
    rough(irregular)
    harmonic(ring)


def main():
    source, eigen, whole, cube = (read(s) for s in ("b1", "b2", "b3", "b4"))
    h, i = "homogeneous", "inhomogeneous"
    both = [("none", "periodic", h), ("ess.", "essential", h), ("ess.\ndata", "essential", i), ("nat.", "natural", h), ("nat.\ndata", "natural", i),
            ("mix.", "mixed", h), ("mix.\ndata", "mixed", i)]
    grids = ("uniform", "uniform-dual", "stretched")
    for q in ("u", "du"):
        order_map(f"model-orders-{q}", source, [(g, ("source", 2, g, 1), f"error_common_{q}") for g in grids], both, 9.0)
    order_map("model-orders-degrees", source, [(f"{k}-forms", ("source", 2, "uniform", k), "error_common_u") for k in (0, 1, 2)], both, 9.0)
    order_map("model-orders-eigen", eigen, [(g, ("eigen", 2, g, 1), "eigen") for g in grids], [(SHORT[b], b, h) for b in SHORT], 7.2)
    plotted = [s for s in STARS if s not in ("pam-6", "discrete-geometric")]
    error_curves("model-source", source,
                 [(t, ("source", 2, "uniform", b, d, 1), "error_common_u") for t, b, d in
                  (("no walls", "periodic", h), ("essential, data", "essential", i), ("natural, data", "natural", i))],
                 plotted, "relative error of $u$, common norm", [16, 24, 32, 48, 64])
    for b in ("essential", "natural"):
        error_table(f"model-source-{b}", source,
                    [(t, ("source", 2, "uniform", b, i, 1), q) for t, q in
                     (("$u$", "error_common_u"), (r"$\dd u$", "error_common_du"), (r"$\sigma$", "error_common_delta_u"), ("$u$, largest", "error_max_u"))], 32)
    error_table("model-eigen-mixed", eigen, [(g, ("eigen", 2, g, "mixed", h, 1), "eigen") for g in grids], 32)
    error_table("model-cube", cube, [(f"source, {b}", ("source", 3, "uniform", b, h if b == "periodic" else i, 1), "error_common_u")
                                     for b in ("periodic", "essential", "natural")] +
                [("eigen, essential", ("eigen", 3, "uniform", "essential", h, 1), "eigen")], 12,
                ["diagonal", "discrete-geometric", "whitney", "collocation-4", "collocation-6", "mgd-4"])
    wall_layer(source)
    symmetry(source)
    whole_spectrum(whole)
    mapped()


if __name__ == "__main__":
    main()
