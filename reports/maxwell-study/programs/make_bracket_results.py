"""The tables and figures of stage 6 and of the temperature at the vertices from data/bracket.csv: python3 programs/make_bracket_results.py"""
import csv
import math

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

from make_figures import DATA, TAB, save
from make_stage_results import LABELS, STYLE, order, tex
from run_bracket import FINALISTS

GRIDS = [("box periodic", "uniform, periodic"), ("box walls", "uniform, walls"), ("wavy periodic", "wavy, periodic"), ("wavy walls", "wavy, walls")]


def total(r):
    return math.hypot(float(r["error_E"]), float(r["error_B"])) if r["error_E"] else float(r["error_T"])


def points(rows, part, problem, star, grid="box periodic", own=""):
    return sorted((int(r["cells"]), total(r)) for r in rows
                  if (r["part"], r["problem"], r["star"], r["grid"], r["bracket_star"]) == (part, problem, star, grid, own) and not r["message"])


def cell(p):
    if not p:
        return "--"
    o = order(p)
    small = f"$N={p[-1][0]}$" + (f", {o:.1f}" if o is not None else "")
    return f"\\shortstack{{{tex(p[-1][1])}\\\\{{\\scriptsize {small}}}}}"


def tables(rows):
    lines = []
    for title, part, problem in (("all processes, $T$ held uniform", "damped", "all, T held"), ("all processes, $T$ free", "damped", "all, T uniform"),
                                 ("Fourier's law, $T$ from 0.8 to 1.2", "heat", "1 to 1.5"), ("Fourier's law, $T$ from 0.1 to 1.9", "heat", "1 to 19")):
        lines.append(f"\\multicolumn{{{len(FINALISTS) + 1}}}{{@{{}}l}}{{\\emph{{{title}}}}}\\\\[2pt]")
        for grid, label in GRIDS:
            lines.append(label + " & " + " & ".join(cell(points(rows, part, problem, s, grid)) for s in FINALISTS) + "\\\\[3pt]")
    (TAB / "bracket.tex").write_text(
        "\\begin{table}[ht]\\centering\\scriptsize\n\\caption{(G) Stage 6. Damped waves with Ohmic conduction and both relaxation processes: total error of the fields at $t=0.2$. Heat conduction without fields: relative "
        "error of $T$ at $t=0.2$. Finest grid run, its number $N$ of cells per axis, and the order from the next coarser grid.}\\label{tab:bracket}\n"
        "\\setlength{\\tabcolsep}{5pt}\\begin{tabular}{@{}l" + "c" * len(FINALISTS) + "@{}}\\toprule\n & " + " & ".join(LABELS.get(s, s) for s in FINALISTS)
        + "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


def figure(rows):
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.6))
    for star in ("averaged", "collocation4", "collocation6"):
        colour, marker, _ = STYLE[star]
        for problem, line in (("all, T held", "-"), ("all, T uniform", ":")):
            axes[0].loglog(*zip(*points(rows, "damped", problem, star)), color=colour, marker=marker, ls=line, mfc="none")
    axes[0].set_title("damped wave: $T$ held (solid), free (dotted)", fontsize=7.5)
    contrasts = [("uniform", 1), ("1 to 1.5", 1.5), ("1 to 6", 6), ("1 to 100", 100)]
    for star in ("averaged", "collocation4", "mgd4"):
        colour, marker, _ = STYLE[star]
        for own, line in (("", "-"), ("diagonal", "--")):
            p = []
            for name, contrast in contrasts:
                q = dict(points(rows, "damped" if name == "uniform" and not own else "temperature", f"all, T {name}", star, own=own))
                if 20 in q:
                    p.append((contrast, q[20]))
            axes[1].loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
    axes[1].set_title("$N=20$: own star (solid), diagonal (dashed)", fontsize=7.5)
    for star in ("averaged", "collocation4", "collocation6"):
        colour, marker, _ = STYLE[star]
        for problem, line in (("1 to 1.5", "-"), ("1 to 19", ":")):
            axes[2].loglog(*zip(*points(rows, "heat", problem, star)), color=colour, marker=marker, ls=line, mfc="none")
    axes[2].set_title("Fourier's law: contrast 1.5 (solid), 19 (dotted)", fontsize=7.5)
    for ax in (axes[0], axes[2]):
        ax.set_xlabel("$N$", fontsize=8), ax.set_xticks([10, 20, 40], ["10", "20", "40"]), ax.set_xticks([], minor=True)
    axes[1].set_xlabel("largest over smallest initial $T$", fontsize=8), axes[1].set_xticks([1, 6, 100], ["1", "6", "100"]), axes[1].set_xticks([], minor=True)
    for ax in axes:
        ax.tick_params(labelsize=7)
    axes[0].set_ylabel("error of the fields", fontsize=8), axes[1].set_ylabel("error of the fields", fontsize=8), axes[2].set_ylabel("relative error of $T$", fontsize=8)
    show = ("averaged", "collocation4", "collocation6", "mgd4")
    fig.legend([plt.Line2D([], [], color=STYLE[s][0], marker=STYLE[s][1], ls="", mfc="none") for s in show], [LABELS[s] for s in show], loc="lower center",
               ncol=len(show), fontsize=8, bbox_to_anchor=(.5, -.09))
    fig.tight_layout()
    save(fig, "bracket")



CONTRASTS = [("uniform", 1), ("1 to 1.5", 1.5), ("1 to 6", 6), ("1 to 100", 100)]
HIGH = ("collocation4", "collocation6", "mgd4")


def vertices(rows):
    """`temperature: vertices` against `edges`: Ohmic conduction and magnetization relaxation in a hot spot."""
    at = lambda contrast, star, own, grid="box periodic": points(rows, "vertices", f"temperature: both, T {contrast}", star, grid, own)
    fig, axes = plt.subplots(1, 2, figsize=(7.0, 2.7))
    for star in ("diagonal",) + HIGH:
        colour, marker, _ = STYLE[star]
        for own, line in (("vertices", "-"), ("", ":")):
            if star == "diagonal" and not own:
                continue  # the same
            axes[0].loglog(*zip(*at("1 to 6", star, own)), color=colour, marker=marker, ls=line, mfc="none")
            p = [(contrast, dict(at(name, star, own))[20]) for name, contrast in CONTRASTS if 20 in dict(at(name, star, own))]
            axes[1].loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
    axes[0].set_title("$T$ from 1 to 6", fontsize=7.5), axes[1].set_title("$N=20$", fontsize=7.5)
    axes[0].set_xlabel("$N$", fontsize=8), axes[0].set_xticks([10, 20, 40], ["10", "20", "40"]), axes[0].set_xticks([], minor=True)
    axes[1].set_xlabel("largest over smallest initial $T$", fontsize=8), axes[1].set_xticks([1, 6, 100], ["1", "6", "100"]), axes[1].set_xticks([], minor=True)
    for ax in axes:
        ax.tick_params(labelsize=7), ax.set_ylabel("error of the fields", fontsize=8)
    show = ("diagonal",) + HIGH
    handles = [plt.Line2D([], [], color=STYLE[s][0], marker=STYLE[s][1], ls="", mfc="none") for s in show]
    handles += [plt.Line2D([], [], color="0.3", ls=line) for line in ("-", ":")]
    fig.legend(handles, [LABELS.get(s, s) for s in show] + ["$T$ at vertices", "$T$ on edges"], loc="lower center", ncol=6, fontsize=7.5, bbox_to_anchor=(.5, -.09))
    fig.tight_layout()
    save(fig, "bracket_vertices")
    lines = []
    for grid, label in GRIDS:
        for own, name in (("", "edges"), ("vertices", "vertices")):
            lines.append(f"{label if not own else ''} & {name} & " + " & ".join(cell(at("1 to 6", s, own, grid)) for s in FINALISTS) + "\\\\[3pt]")
    (TAB / "bracket_vertices.tex").write_text(
        "\\begin{table}[ht]\\centering\\scriptsize\n\\caption{(G) The temperature on the edges (W1) and at the vertices, for Ohmic conduction with magnetization relaxation in a hot spot, $T$ from 1 to 6: "
        "total error of the fields at $t=0.2$ on the finest grid run, its $N$, and the order from the next coarser grid.}\\label{tab:vertices}\n"
        "\\setlength{\\tabcolsep}{2.4pt}\\begin{tabular}{@{}ll" + "c" * len(FINALISTS) + "@{}}\\toprule\n & $T$ on & " + " & ".join(LABELS.get(s, s) for s in FINALISTS)
        + "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


if __name__ == "__main__":
    with (DATA / "bracket.csv").open() as f:
        ROWS = list(csv.DictReader(f))
    tables(ROWS)
    figure(ROWS)
    vertices(ROWS)
