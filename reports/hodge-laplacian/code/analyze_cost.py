#!/usr/bin/env python3
"""Figures and tables of the report for cost and iterative solvers, from the stages f1 to f6 of model_runs.py and data/apply.csv.

Usage: python analyze_cost.py   (writes ../figures/solvers-*.pdf and ../tables/solvers-*.tex)
"""
import csv
from collections import defaultdict

from analyze import number, plt, style
from analyze_model import map_label, tabular
from model_data import ROOT

STARS = ["diagonal", "metric-averaged", "discrete-geometric", "whitney", "collocation-4", "collocation-6", "mgd-4", "mgd-6"]
SOLVERS = {"lu": "own matrix, factored", "gamg": "own, GAMG", "hypre": "own matrix, BoomerAMG", "low-lu": "low-order matrix, factored",
           "low-hypre": "low-order matrix, BoomerAMG"}


def read(stage):
    """{(grid, coefficient, degree, star, solver): {cells: {quantity: value}}}; a refused run has only `refused`."""
    d = defaultdict(dict)
    with (ROOT / "data" / f"model-{stage}.csv").open() as f:
        for r in csv.DictReader(f):
            q = d[r["grid"], r["coefficient"], int(r["degree"]), r["star"], r["solver"]].setdefault(int(r["cells"]), {})
            q[r["quantity"]] = r["value"] if r["quantity"] == "refused" else float(r["value"])
    return d


def seconds(v):
    return v["setup_seconds"] + v["solve_seconds"]


def inner(v):
    """Iterations of the solves with the Schur complement in one run, or of the whole solve for 0-forms."""
    return v.get("block_1_iterations", v["linear_iterations"])


def solved(levels):
    return {n: v for n, v in sorted(levels.items()) if "refused" not in v}


def finish(fig, name, handles, columns):
    fig.legend(handles.values(), handles.keys(), loc="lower center", ncol=columns, frameon=False, fontsize=8)
    fig.savefig(ROOT / "figures" / f"{name}.pdf", bbox_inches="tight")
    plt.close(fig)


def work(source, eigen, grid="wavy-0.06"):
    fig, axes = plt.subplots(1, 4, figsize=(10.4, 3.1))
    handles = {}
    panels = [("source, own matrix factored", lambda s: source[grid, "unit", 1, s, "lu"], "error_common_u", seconds),
              ("source, low-order matrix factored", lambda s: source[grid, "unit", 1, s, "low-lu"], "error_common_u", seconds),
              ("eigenvalues, factored", lambda s: eigen[grid, "unit", 1, s, "lu"], "max_eigenvalue_error", seconds),
              ("eigenvalues, factored", lambda s: eigen[grid, "unit", 1, s, "lu"], "max_eigenvalue_error", lambda v: v["peak_mb"])]
    for i, (ax, (title, get, error, cost)) in enumerate(zip(axes, panels)):
        for star in STARS[1:]:
            levels = solved(get(star))
            if levels:
                handles[map_label(star)] = ax.loglog([cost(v) for v in levels.values()], [v[error] for v in levels.values()], **style(star))[0]
        ax.set_title(title, fontsize=9)
        ax.set_xlabel("largest memory [MB]" if i == 3 else "seconds")
        if i == 3:
            ax.minorticks_off()
            ax.set_xticks([60, 100, 200, 400, 700], ["60", "100", "200", "400", "700"])
    axes[0].set_ylabel("relative error")
    axes[1].sharex(axes[0]), axes[1].sharey(axes[0])
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    finish(fig, "solvers-work", handles, 7)


def iterations(source, grid="wavy-0.06"):
    fig, axes = plt.subplots(1, 4, figsize=(10.4, 3.0), sharey=True)
    handles = {}
    for ax, solver in zip(axes, ("lu", "hypre", "low-lu", "low-hypre")):
        for star in STARS[1:]:
            levels = solved(source[grid, "unit", 1, star, solver])
            handles[map_label(star)] = ax.loglog(list(levels), [inner(v) for v in levels.values()], **style(star))[0]
        ax.set_title(SOLVERS[solver], fontsize=9)
        ax.set_xlabel("cells per axis")
        ax.set_xticks([16, 32, 64, 128], ["16", "32", "64", "128"])
        ax.minorticks_off()
    axes[0].set_ylabel("iterations")
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    finish(fig, "solvers-iterations", handles, 7)


def robustness(hard):
    fig, axes = plt.subplots(1, 4, figsize=(10.4, 3.1), sharey=True)
    handles = {}
    amplitude = ["0.02", "0.06", "0.10", "0.12", "0.14", "0.15"]
    contrast = ["1e1", "1e2", "1e3", "1e5"]
    ratio = [10, 100, 1000]
    panels = [("skewness", [float(a) for a in amplitude], [(f"wavy-{a}", "unit") for a in amplitude], "amplitude of the map"),
              ("contrast", [1] + [float(c) for c in contrast], [("uniform", "unit")] + [("uniform", f"contrast-{c}") for c in contrast], "contrast"),
              (r"tensor, $0^\circ$", [1, *ratio], [("uniform", "unit")] + [("uniform", f"tensor-{r}-0") for r in ratio], "ratio"),
              (r"tensor, $45^\circ$", [1, *ratio], [("uniform", "unit")] + [("uniform", f"tensor-{r}-45") for r in ratio], "ratio")]
    for ax, (title, x, cases, xlabel) in zip(axes, panels):
        for star in ("whitney", "collocation-4", "mgd-4", "mgd-6"):
            look = style(star)
            for solver in ("lu", "low-lu"):
                points = [(a, hard[*c, 1, star, solver].get(48, {"refused": ""})) for a, c in zip(x, cases)]
                good = [(a, inner(v)) for a, v in points if "refused" not in v]
                if good:
                    line = ax.loglog(*zip(*good), **{**look, "ls": "-" if solver == "lu" else ":"})[0]
                    if solver == "lu":
                        handles[map_label(star)] = line
        ax.set_title(title, fontsize=9)
        ax.set_xlabel(xlabel)
    axes[0].set_xscale("linear")
    axes[0].set_ylabel("iterations")
    grey = dict(color="0.4", lw=1.6)
    handles["own matrix"] = axes[0].plot([], [], ls="-", **grey)[0]
    handles["low-order matrix"] = axes[0].plot([], [], ls=":", **grey)[0]
    fig.tight_layout(rect=(0, 0.1, 1, 1))
    finish(fig, "solvers-robust", handles, 6)


def cell(v, what):
    if not v:
        return "--"
    if "refused" in v:
        return r"$>60$" if what is seconds and v["refused"].startswith("longer") else r"\emph{no}"
    return f"{what(v):.0f}" if what is inner else f"{x:.2g}" if (x := what(v)) < 99.5 else f"{x:.0f}"


def times(source, cube):
    for name, grid, stars in (("solvers-times", "uniform", STARS), ("solvers-times-wavy", "wavy-0.06", STARS[1:])):
        rows = [(s, [cell(source[grid, "unit", 1, s, k].get(128), q) for k in SOLVERS for q in (inner, seconds)])
                for s in stars if source.get((grid, "unit", 1, s, "lu"))]
        tabular(name, [(t, ["its.", "s"]) for t in ("own, factored", "own, GAMG", "own, BoomerAMG", "low, factored", "low, BoomerAMG")], rows)
    rows = [(s, [cell(cube["uniform", "unit", 1, s, k].get(n), q) for k in ("gamg", "hypre", "low-hypre") for n in (12, 24) for q in (inner, seconds)])
            for s in STARS if cube.get(("uniform", "unit", 1, s, "gamg"))]
    tabular("solvers-cube", [(f"{t}, ${n}^3$", ["its.", "s"]) for t in ("GAMG", "BoomerAMG", "low, BoomerAMG") for n in (12, 24)], rows)


def spaces(hard):
    """The auxiliary-space preconditioner in 3D: outer iterations, CG steps for u, and seconds."""
    header = [(f"{k}-forms, ${n}^3$", ["outer", "inner", "s"]) for k, n in ((1, 12), (1, 24), (2, 12), (2, 16))]
    for star in ("collocation-4", "mgd-4"):
        rows = []
        for name, text in (("unit", "constant"), ("contrast-1e2", "contrast $10^2$"), ("contrast-1e4", "contrast $10^4$"), ("tensor-100-45", r"tensor, $100$, $45^\circ$")):
            cells = []
            for k, n in ((1, 12), (1, 24), (2, 12), (2, 16)):
                v = hard["uniform", name, k, star, "spaces"].get(n)
                good = v and "refused" not in v
                cells += [f"{v['linear_iterations']:.0f}" if good else "--", cell(v, inner), cell(v, seconds)]
            rows.append((text, cells))
        tabular(f"solvers-spaces-{star}", header, rows, "Coefficient")


def scalar(source):
    rows = [(s, [cell(source[g, "unit", 0, s, k].get(n), q) for g in ("uniform", "wavy-0.06") for k, ns, qs in
                 (("gamg", (32, 128), (inner,)), ("hypre", (128,), (inner, seconds)), ("low-hypre", (128,), (inner, seconds))) for n in ns for q in qs])
            for s in STARS]
    tabular("solvers-scalar", [(f"{t}, {k}", c) for t in ("uniform", "wavy") for k, c in
                               (("GAMG", ["$32^2$", "$128^2$"]), ("BoomerAMG", ["its.", "s"]), ("low", ["its.", "s"]))], rows)


def matrix_free():
    d = defaultdict(dict)
    with (ROOT / "data" / "apply.csv").open() as f:
        for r in csv.DictReader(f):
            d[int(r["dim"]), int(r["cells"]), r["star"]][r["quantity"]] = float(r["value"])
    print("matrix free: largest relative difference of the products", max(v["free_difference"] for v in d.values()))
    names = {"whitney": "Whitney", "mgd-4": "MGD 4", "mgd-6": "MGD 6"}
    lines = [r"\begin{tabular}{lrrrrrrr}", r"\toprule",
             r" & & \multicolumn{2}{c}{build [ms]} & \multicolumn{2}{c}{product [ms]} & & \\ \cmidrule(lr){3-4}\cmidrule(lr){5-6}",
             r"Grid & Star & matrix & free & matrix & free & products & matrix [MB] \\", r"\midrule"]
    for (dim, n, star), v in sorted(d.items(), key=lambda i: (*i[0][:2], STARS.index(i[0][2]))):
        if (dim, n) not in ((2, 64), (2, 256), (3, 12), (3, 24)):
            continue
        even = (v["assembled_build"] - v["free_build"]) / (v["free_apply"] - v["assembled_apply"])
        ms = [f"{1e3 * v[q]:.2g}" if v[q] < 0.0995 else f"{1e3 * v[q]:.0f}" for q in ("assembled_build", "free_build", "assembled_apply", "free_apply")]
        lines.append(" & ".join([f"${n}^{dim}$", names[star], *ms, f"{even:.0f}", f"{12 * v['nonzeros'] / 1e6:.2g}" if v["nonzeros"] < 8e6 else f"{12 * v['nonzeros'] / 1e6:.0f}"]) + r" \\")
    (ROOT / "tables" / "solvers-free.tex").write_text("\n".join([*lines, r"\bottomrule", r"\end{tabular}"]) + "\n")


def cheapest(source, eigen):
    """Prints the cheapest run on the wavy grid that reaches an error, and the cheapest one of a second-order star."""
    for name, data, error, cost in (("source, seconds", source, "error_common_u", seconds), ("eigen, seconds", eigen, "max_eigenvalue_error", seconds),
                                    ("eigen, MB", eigen, "max_eigenvalue_error", lambda v: v["peak_mb"])):
        for target in (1e-2, 1e-3, 1e-4, 1e-5, 1e-6):
            runs = [(cost(v), k[3], n, k[4]) for k, levels in data.items() if k[0] == "wavy-0.06" and k[2] == 1
                    for n, v in solved(levels).items() if v[error] <= target]
            low = [r for r in runs if r[1] in STARS[:4]]
            print(f"{name}, error {target:.0e}:", min(runs, default=None), "second order:", min(low, default=None))


def main():
    source, scalars, hard, cube, eigen = (read(s) for s in ("f1", "f2", "f3", "f4", "f5"))
    spaces(read("f6"))
    work(source, eigen)
    iterations(source)
    robustness(hard)
    times(source, cube)
    scalar(scalars)
    matrix_free()
    cheapest(source, eigen)


if __name__ == "__main__":
    main()
