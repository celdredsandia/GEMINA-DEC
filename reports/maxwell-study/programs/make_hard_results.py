"""The table and figure of stage 4 from data/hard_cases.csv: python3 programs/make_hard_results.py"""
import csv

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

from make_figures import DATA, TAB, save
from make_stage_results import LABELS, STYLE, order, tex
from run_hard_cases import PAIRS, PROBLEMS

METHOD = {"stormer-verlet": "SV", "leapfrog-me4": "ME4", "blanes-moan-prk4": "BM4"}


def points(rows, problem, star):
    return sorted((int(r["cells"]), float(r["error_fields"])) for r in rows if r["problem"] == problem and r["star"] == star and r["error_fields"])


def table(rows):
    lines = []
    for problem in PROBLEMS:
        cells = []
        for star in PAIRS:
            p = points(rows, problem, star)
            o = order(p)
            small = f"$N={p[-1][0]}$" + (f", {o:.1f}" if o is not None else "") if p else ""
            cells.append(f"\\shortstack{{{tex(p[-1][1])}\\\\{{\\scriptsize {small}}}}}" if p else "--")
        lines.append(problem + " & " + " & ".join(cells) + "\\\\[3pt]")
    (TAB / "hard.tex").write_text(
        "\\begin{table}[ht]\\centering\\scriptsize\n\\caption{(G) Total error at the final time on the finest grid run, with its number $N$ of cells along $x$ and the order from the next coarser "
        "grid. SV: St\\\"ormer--Verlet, ME4: modified-equation leapfrog, BM4: Blanes--Moan 4, each at 80\\,\\% of its stability limit.}\\label{tab:hard}\n"
        "\\setlength{\\tabcolsep}{4pt}\\makebox[\\linewidth]{\\begin{tabular}{@{}l" + "c" * len(PAIRS) + "@{}}\\toprule\n & "
        + " & ".join("\\shortstack{" + LABELS.get(s, s) + "\\\\" + METHOD[PAIRS[s][0]] + "}" for s in PAIRS) + "\\\\\\midrule\n" + "\n".join(lines)
        + "\n\\bottomrule\\end{tabular}}\\end{table}\n")


def figure(rows):
    show = ["pulse, 50 lengths", "graded index 1 to 4", "layered cavity, jump on vertices", "slab, contrast 4"]
    fig, axes = plt.subplots(1, len(show), figsize=(7.4, 2.4))
    for ax, problem in zip(axes, show):
        for star in PAIRS:
            p = points(rows, problem, star)
            if p:
                colour, marker, line = STYLE[star]
                ax.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
        ticks = PROBLEMS[problem][3]
        ax.set_title(problem, fontsize=7.5), ax.set_xlabel("$N$", fontsize=8), ax.tick_params(labelsize=7)
        ax.set_xticks(ticks, [str(t) for t in ticks]), ax.set_xticks([], minor=True)
    axes[0].set_ylabel("total error", fontsize=8)
    handles = [plt.Line2D([], [], color=STYLE[s][0], marker=STYLE[s][1], ls=STYLE[s][2], mfc="none") for s in PAIRS]
    fig.legend(handles, [LABELS.get(s, s) for s in PAIRS], loc="lower center", ncol=len(PAIRS), fontsize=8, bbox_to_anchor=(.5, -.1), columnspacing=1)
    fig.tight_layout()
    save(fig, "hard_cases")


if __name__ == "__main__":
    with (DATA / "hard_cases.csv").open() as f:
        ROWS = list(csv.DictReader(f))
    table(ROWS)
    figure(ROWS)
