#!/usr/bin/env python3
"""Figures and tables of the report for coefficients that jump, from the stages e1 to e4 of model_runs.py.

Usage: python analyze_jumps.py   (writes ../figures/jumps-*.pdf and ../tables/jumps-*.tex)
"""
import numpy as np

from analyze import number, plt, style
from analyze_model import SMOOTH, error_curves, map_label, on_grid, shown, tabular
from model_data import ROOT, order, read

H = "homogeneous"
CELLS = 64
# Dauge's Maxwell eigenvalues on the square of side 2, for the weight EPS in two opposite quarters and 1 in the others.
DAUGE = {"0.5": [3.317548763415, 3.366324157260, 6.186389562488], "0.1": [4.533851871670, 6.250332186603, 7.037074196012]}


def one_name(data):
    """The metric-averaged star under the name of the diagonal one, which it is on other grids."""
    for key in [k for k in data if k[-1] == "metric-averaged"]:
        data[*key[:-1], "diagonal"] = data[key]
    return data


def layers():
    runs = {c: one_name(read("e1", c)) for c in ("layers-2", "layers-10", "layers-100", "mu-10", "half-10")}
    # One dictionary for the four panels: the coefficient takes the place of the data.
    data = {(*k[:4], c, *k[5:]): v for c, d in runs.items() for k, v in d.items()}

    def panel(title, grid, wall, c, dim=2):
        return title, ("eigen", dim, grid, wall, c, 1), "eigen"

    error_curves("jumps-layers", data, [panel(r"$w_1$ jumps, essential", "uniform", "essential", "layers-10"), panel(r"$w_1$ jumps, natural", "uniform", "natural", "layers-10"),
                                        panel(r"$w_2$ jumps, essential", "uniform", "essential", "mu-10"), panel(r"$w_1$ jumps, wavy grid", "wavy-0.06", "essential", "half-10")],
                 SMOOTH, "largest relative error", [16, 24, 32, 48, 64])

    def table(name, columns, cells=CELLS):
        rows = [(s, [x for _, p in columns for levels in [data.get((*p, s), {})] for x in (number(levels.get(cells, {}).get("eigen")), shown(order(levels, "eigen")))]) for s in SMOOTH]
        tabular(name, [(t, ["error", "order"]) for t, _ in columns], rows)

    table("jumps-layers", [(t, panel("", "uniform", w, c)[1]) for t, w, c in (("$w_1$, 2, ess.", "essential", "layers-2"), ("$w_1$, 10, ess.", "essential", "layers-10"),
                                                                               ("$w_1$, 100, ess.", "essential", "layers-100"), ("$w_2$, 10, ess.", "essential", "mu-10"),
                                                                               ("$w_2$, 10, none", "periodic", "mu-10"))])
    table("jumps-grids", [(t, panel("", g, w, "half-10")[1]) for t, g, w in (("uniform, ess.", "uniform", "essential"), ("stretched, ess.", "stretched", "essential"),
                                                                              ("wavy, ess.", "wavy-0.06", "essential"), ("uniform, nat.", "uniform", "natural"), ("wavy, nat.", "wavy-0.06", "natural"))])
    for a in ("point", "arithmetic", "harmonic"):
        levels = read("e1", f"layers-10-{a}")["eigen", 2, "uniform", "essential", H, 1, "diagonal"]
        print(f"e1: diagonal star, {a} average: {levels[CELLS]['eigen']:.1e}, order {order(levels, 'eigen')[0]:.2f}")


def between():
    """Interfaces that are never on a grid plane."""
    key = ("eigen", 2, "uniform", "essential", H, 1)
    stars = ["diagonal", "whitney", "collocation-4", "mgd-4"]
    averages = [("layered", "", "o", "-"), ("arithmetic", "-arithmetic", "s", "--"), ("point", "-point", "^", ":"), ("harmonic", "-harmonic", "v", "-.")]
    fig, axes = plt.subplots(1, 3, figsize=(7.9, 3.0), sharey=True)
    unseen = plt.figure().gca()  # for the stars that the figure leaves out

    def draw(ax, coefficient, star, **look):
        levels = read("e2", coefficient)[*key, star]
        n = sorted(levels)
        e = [levels[c]["eigen"] for c in n]
        fit = np.polyfit(np.log(n), np.log(e), 1)
        rms = np.exp(np.mean(np.log(e)))
        print(f"e2: {coefficient:28} {star:19} order of the fit {-fit[0]:.1f}, geometric mean {rms:.1e}, last four: largest {max(e[-4:]):.1e}")
        return ax.loglog(n, e, **look)[0]

    for ax, sampling, title in ((axes[0], "cells", "one value per cell"), (axes[1], "points", "the profile at every point")):
        for star in SMOOTH:
            line = draw(ax if star in stars else unseen, f"off-10-{sampling}", star, **style(star))
            if star in stars:
                line.set_label(map_label(star))
        ax.set_title(title)
    for (name, suffix, marker, dash), shade in zip(averages, ("#1a1a1a", "#4d4d4d", "#808080", "#a6a6a6")):
        draw(axes[2], f"off-10-points{suffix}", "diagonal", marker=marker, linestyle=dash, color=shade, label=name, linewidth=1.4, markersize=4)
    axes[2].set_title("diagonal star, averages")
    for ax in axes:
        ax.set_xticks([16, 24, 32, 48, 64], ["16", "24", "32", "48", "64"])
        ax.minorticks_off()
        ax.set_xlabel("cells per axis")
    axes[0].set_ylabel("largest relative error")
    fig.tight_layout(w_pad=0.8)
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2, bbox_to_anchor=(0.36, 0.02), fontsize=8.5)
    fig.legend(*axes[2].get_legend_handles_labels(), loc="upper center", ncol=2, bbox_to_anchor=(0.84, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / "jumps-between.pdf")
    plt.close("all")


def checkerboard():
    data = {}
    for eps, exact in DAUGE.items():
        for key, levels in one_name(read("e3", f"checker-{eps}")).items():
            for v in levels.values():
                if any(v[f"kind_{i}"] != 2 for i in range(3)):
                    raise SystemExit(f"{key}: an exact eigenform among the three lowest")
                for i, e in enumerate(exact):
                    v[f"dauge_{i}"] = abs(v[f"eigenvalue_{i}"] / 4 - e) / e  # the unit square has half the side
            data[*key[:4], eps, *key[5:]] = levels
    names = ["first eigenvalue", "second (singular)", "third eigenvalue"]
    error_curves("jumps-checkerboard", data, [(names[i], ("eigen", 2, "uniform", "essential", "0.1", 1), f"dauge_{i}") for i in range(3)], SMOOTH,
                 "relative error", [16, 24, 32, 48, 64])
    for name, grid in (("jumps-checkerboard", "uniform"), ("jumps-checkerboard-wavy", "wavy-0.06")):
        rows = [(s, [x for eps in DAUGE for i in range(3) for levels in [data["eigen", 2, grid, "essential", eps, 1, s]]
                     for x in (number(levels[CELLS][f"dauge_{i}"]), shown(order(levels, f"dauge_{i}")))]) for s in SMOOTH]
        tabular(name, [(rf"$\varepsilon = {eps}$, {t}", ["error", "order"]) for eps in DAUGE for t in ("1st", "2nd", "3rd")], rows)


def exact_layers(x, top=10):
    """u of -(w u')' = 1 on (0, 1) with u = 0 at both ends and w = 1, top, 1 between 0.25 and 0.625."""
    w, cuts = [1, top, 1], [0, 0.25, 0.625, 1]
    flux = sum((b * b - a * a) / 2 / k for k, a, b in zip(w, cuts, cuts[1:])) / sum((b - a) / k for k, a, b in zip(w, cuts, cuts[1:]))
    return sum((flux * (y - a) - (y * y - a * a) / 2) / k for k, a, b in zip(w, cuts, cuts[1:]) for y in [min(max(x, a), b)])


def constant_source():
    """0-forms with the source 1 at the vertices of the 16-cell grid."""
    line = read("e4", "layers-10")
    square = read("e4", "checker-0.1")
    exact = np.array([exact_layers(i / 16) for i in range(1, 16)])
    rows = []
    for s in SMOOTH:
        one, two = (d["constant-source", dim, "uniform", "essential", H, 0, s] for d, dim in ((line, 1), (square, 2)))
        u = {n: np.array([v[f"u_{i}"] for i in range(1, 16)]) for n, v in one.items()}
        e = {n: {"e": np.linalg.norm(v - exact) / np.linalg.norm(exact)} for n, v in u.items()}
        q = {n: np.array([v[f"u_{i}_{j}"] for i in range(1, 16) for j in range(1, 16)]) for n, v in two.items()}
        d = {n: {"e": np.linalg.norm(q[n] - q[2 * n]) / np.linalg.norm(q[128])} for n in (16, 32, 64)}
        exact_here = e[64]["e"] < 1e-9
        rows.append((s, [r"$<10^{-9}$" if exact_here else number(e[64]["e"]), "--" if exact_here else shown(order(e, "e")), number(d[64]["e"]), shown(order(d, "e"))]))
    tabular("jumps-source", [("layers, 1D", ["error", "order"]), ("checkerboard", ["change", "order"])], rows)


def main():
    layers()
    between()
    checkerboard()
    constant_source()


if __name__ == "__main__":
    main()
