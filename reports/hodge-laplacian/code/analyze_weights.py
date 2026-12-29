#!/usr/bin/env python3
"""Figures and tables of the report for variable coefficients, from the stages d1 to d6 of model_runs.py.

Usage: python analyze_weights.py   (writes ../figures/weights-*.pdf and ../tables/weights-*.tex)
"""
import math

import analyze
from analyze import number, plt, style
from analyze_model import SMOOTH, error_curves, map_label, on_grid, order_map, shown, tabular
from model_data import ROOT, compare_with_finest, order, read

H, I = "homogeneous", "inhomogeneous"
WALLS = [("none", "periodic", H), ("ess.", "essential", I), ("nat.", "natural", I)]
CELLS = 64


def at(data, key, quantity, cells=CELLS):
    return data.get(key, {}).get(cells, {}).get(quantity)


def smooth_source():
    """Orders with a smooth weight in every slot, and errors against those with unit weights."""
    data = read("d2", "smooth")
    grids = [("uniform", "uniform"), ("stretched", "stretched"), ("wavy", "wavy-0.06"), ("quarter annulus", "annulus")]
    names = [map_label(s) for s in SMOOTH]
    for q in ("u", "du"):
        order_map(f"weights-orders-{q}", data, [(t, ("source", 2, g, 1), f"error_common_{q}") for t, g in grids], WALLS, 7.6, SMOOTH, names)
    order_map("weights-orders-degrees", data, [(f"{k}-forms", ("source", 2, "uniform", k), "error_common_u") for k in (0, 1, 2)], WALLS, 6.6, SMOOTH, names)
    unit = {"uniform": read("b1"), "wavy-0.06": read("c1")}
    rows = []
    for star in SMOOTH:
        cells = []
        for g, b in (("uniform", "essential"), ("uniform", "natural"), ("wavy-0.06", "essential"), ("wavy-0.06", "natural")):
            key = ("source", 2, g, b, I, 1, on_grid(star, g))
            one, w = at(unit[g], key, "error_common_u"), at(data, key, "error_common_u")
            cells += [number(one), number(w), shown(order(data.get(key, {}), "error_common_u"))]
        rows.append((star, cells))
    tabular("weights-source", [(t, ["unit", "smooth", "order"]) for t in ("uniform, ess.", "uniform, nat.", "wavy, ess.", "wavy, nat.")], rows)


def eigen_table(name, data, columns, cells=48):
    rows = [(star, [x for _, g, b in columns for levels in [data.get(("eigen", 2, g, b, H, 1, on_grid(star, g)), {})]
                    for x in (number(levels.get(cells, {}).get("eigen_finest")), shown(order(levels, "eigen_finest") if levels else None))]) for star in SMOOTH]
    tabular(name, [(t, ["error", "order"]) for t, _, _ in columns], rows)


def smooth_eigen():
    data = read("d3", "smooth")
    agree = compare_with_finest(data)
    for key, e in sorted(agree.items()):
        print("d3: collocation 6 against MGD 6 on the finest grid,", key[2], key[3], f"{e:.1e}")
    for key in [k for k in data if k[-1] == "metric-averaged"]:  # error_curves asks for one name on both grids
        data[*key[:-1], "diagonal"] = data[key]
    error_curves("weights-eigen", data, [(t, ("eigen", 2, g, b, H, 1), "eigen_finest") for t, g, b in
                                         (("uniform, no walls", "uniform", "periodic"), ("uniform, essential", "uniform", "essential"),
                                          ("wavy, essential", "wavy-0.06", "essential"), ("wavy, natural", "wavy-0.06", "natural"))],
                 SMOOTH, "largest relative error", [16, 24, 32, 48, 64])
    eigen_table("weights-eigen", read_with_reference("d3", "smooth"), [("uniform, none", "uniform", "periodic"), ("uniform, ess.", "uniform", "essential"),
                                                                     ("wavy, ess.", "wavy-0.06", "essential"), ("wavy, nat.", "wavy-0.06", "natural")])


def read_with_reference(stage, name):
    data = read(stage, name)
    compare_with_finest(data)
    return data


def lines(name, panels, xlabel, xticks, stars=SMOOTH):
    """panels: (title, {star: [(x, error)]})."""
    fig, axes = plt.subplots(1, len(panels), figsize=(2.45 * len(panels) + 0.4, 3.0), sharey=True)
    seen = {}
    for ax, (title, curves) in zip(axes, panels):
        for star in stars:
            if curves.get(star):
                seen[star], = ax.loglog(*zip(*curves[star]), **style(star))
        ax.set_title(title)
        ax.set_xlabel(xlabel)
        ax.set_xticks([x for x, _ in xticks], [t for _, t in xticks])
        ax.minorticks_off()
    axes[0].set_ylabel(f"relative error, ${CELLS}^2$ cells")
    fig.tight_layout(w_pad=0.8)
    fig.legend([seen[s] for s in stars if s in seen], [map_label(s) for s in stars if s in seen], loc="upper center", ncol=4,
               bbox_to_anchor=(0.52, 0.02), fontsize=8.5)
    fig.savefig(ROOT / "figures" / f"{name}.pdf")
    plt.close(fig)


def contrast():
    ratios = [(1, "unit"), (1e1, "contrast-1e1"), (1e3, "contrast-1e3"), (1e5, "contrast-1e5")]
    data = {r: {**read("b1"), **read("b2")} if n == "unit" else read("d4", n) for r, n in ratios}
    for r, d in data.items():
        if r == 1:
            for levels in d.values():
                for v in levels.values():
                    v["eigen_finest"] = v.get("eigen", 0)
        else:
            for key, e in compare_with_finest(d).items():
                print(f"d4: contrast {r:g}: collocation 6 against MGD 6 on the finest grid {e:.1e}")
                if e > 1e-5:  # the reference is not resolved: only errors well above its own are meaningful
                    for levels in [v for k, v in d.items() if k[:-1] == key]:
                        for v in levels.values():
                            if v["eigen_finest"] < 10 * e:
                                del v["eigen_finest"]
    cases = [("0-forms, $u$", ("source", 2, "uniform", "essential", I, 0), "error_common_u"), ("1-forms, $u$", ("source", 2, "uniform", "essential", I, 1), "error_common_u"),
             ("1-forms, eigenvalues", ("eigen", 2, "uniform", "essential", H, 1), "eigen_finest")]
    lines("weights-contrast", [(t, {s: [(r, e) for r, _ in ratios if (e := at(data[r], (*k, s), q))] for s in SMOOTH}) for t, k, q in cases],
          "largest / smallest weight", [(1, "1"), (10, "10"), (1e3, "$10^3$"), (1e5, "$10^5$")])
    rows = [(s, [x for _, k, q in cases for r in (1e1, 1e3, 1e5) for x in [shown(order(data[r].get((*k, s), {}), q))]]) for s in SMOOTH]
    tabular("weights-contrast", [(t, ["$10$", "$10^3$", "$10^5$"]) for t, _, _ in cases], rows)


def tensors():
    ratios = (1, 10, 100, 1000)
    data = {(r, a): {**read("b1"), **read("b2")} if r == 1 else read("d5", f"tensor-{r}-{a}") for r in ratios for a in (0, 15, 45)}
    cases = [("eigenvalues", ("eigen", 2, "uniform", "periodic", H, 1), "eigen"), ("$u$", ("source", 2, "uniform", "essential", I, 1), "error_common_u")]

    def star_in(star, a, r):
        return "metric-averaged" if star == "diagonal" and a and r > 1 else star

    for name, (t, k, q) in zip(("eigen", "source"), cases):
        lines(f"weights-tensor-{name}", [(rf"{t}, axes at ${a}^\circ$", {s: [(r, e) for r in ratios if (e := at(data[r, a], (*k, star_in(s, a, r)), q))] for s in SMOOTH})
                                         for a in (0, 15, 45)], "ratio of the tensor", [(r, str(r)) for r in ratios])
    rows = []
    for s in SMOOTH:
        cells = []
        for _, k, q in cases:
            for a in (15, 45):
                levels = data[100, a].get((*k, star_in(s, a, 100)), {})
                cells += [number(levels.get(CELLS, {}).get(q)), shown(order(levels, q))]
        rows.append((s, cells))
    tabular("weights-tensor", [(t, ["error", "order"]) for t in (r"eigen, $15^\circ$", r"eigen, $45^\circ$", r"$u$, $15^\circ$", r"$u$, $45^\circ$")], rows)


def equivalence():
    """The wavy and the sheared grid against the uniform one with the tensors of their maps."""
    exact = 4 * math.pi**2
    sheared, box = read("c2"), read("d6", "shear-0.25")
    rows = []
    for star in SMOOTH[1:] + ["metric-averaged"]:
        n = 32
        grid, tensor = (analyze.DATA[(p, 2, g, "periodic", 1, star)][n] for p, g in (("eigen", "wavy"), ("map-tensor", "uniform")))
        e = [max(abs(v[f"lambda{i}"] - exact) / exact for i in range(3, 9)) for v in (grid, tensor)]
        d = max(abs(grid[f"lambda{i}"] - tensor[f"lambda{i}"]) / exact for i in range(3, 9))
        a, b = sheared[("eigen", 2, "sheared", "periodic", H, 1, star)][n], box[("eigen", 2, "uniform", "periodic", H, 1, star)][n]
        s = max(abs(a[f"eigenvalue_{i}"] - b[f"eigenvalue_{i}"]) / abs(a[f"eigenvalue_{i}"]) for i in range(12) if a.get(f"eigenvalue_{i}", 0) > 1e-6 and f"eigenvalue_{i}" in b)
        rows.append((star, [number(e[0]), number(e[1]), number(d) if d > 1e-10 else r"$<10^{-10}$", number(s) if s > 1e-10 else r"$<10^{-10}$"]))
    rows.sort(key=lambda r: ["metric-averaged", *SMOOTH].index(r[0]))
    tabular("weights-map", [("wavy", ["grid", "tensor", "difference"]), ("sheared", ["difference"])], rows)


def main():
    smooth_source()
    smooth_eigen()
    contrast()
    tensors()
    equivalence()


if __name__ == "__main__":
    main()
