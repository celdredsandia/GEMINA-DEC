"""The figure and table of stage 5 from data/work.csv: python3 programs/make_work_results.py"""
import csv
import math

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
import matplotlib.ticker

from make_figures import DATA, TAB, save
from make_stage_results import LABELS, STYLE
from run_work import PAIRS, PROBLEMS


# The errors of the table.
ERRORS = {"plane wave, box": (2e-2, 4e-3), "cavity, box": (1e-3, 2e-4), "plane wave, wavy": (3e-2, 4e-3), "cavity, wavy": (2e-3, 6e-4), "coaxial wave, ring": (7e-3, 3e-4)}


def points(rows, problem, star):
    """(time, error, cells) for each grid; the time is the shortest of the repeats, which other programs disturb least."""
    best = {}
    for r in rows:
        if r["problem"] == problem and r["star"] == star and r["seconds"]:
            n = int(r["cells"])
            best[n] = min(best.get(n, (math.inf,)), (float(r["seconds"]), float(r["error_fields"]), n))
    return [best[n] for n in sorted(best)]


def time_for(p, error):
    """The time for an error as text, on straight lines between the grids in the logarithms; "< t" if the coarsest grid is better."""
    if p and p[0][1] < error:
        return f"$<${p[0][0]:.2g}"
    for (t0, e0, _), (t1, e1, _) in zip(p, p[1:]):
        if e1 <= error <= e0:
            return f"{t0 * (t1 / t0) ** (math.log(e0 / error) / math.log(e0 / e1)):.2g}"
    return "--"


def figure(rows):
    fig, axes = plt.subplots(1, len(PROBLEMS), figsize=(7.6, 2.4))
    for ax, problem in zip(axes, PROBLEMS):
        for star in PAIRS:
            p = points(rows, problem, star)
            if p:
                colour, marker, line = STYLE[star]
                ax.loglog([x[0] for x in p], [x[1] for x in p], color=colour, marker=marker, ls=line, mfc="none")
        ax.xaxis.set_major_locator(matplotlib.ticker.LogLocator(numticks=4))
        ax.set_title(problem, fontsize=7.5), ax.set_xlabel("time (s)", fontsize=8), ax.tick_params(labelsize=7)
    axes[0].set_ylabel("total error", fontsize=8)
    fig.legend([plt.Line2D([], [], color=STYLE[s][0], marker=STYLE[s][1], ls=STYLE[s][2], mfc="none") for s in PAIRS], [LABELS.get(s, s) for s in PAIRS],
               loc="lower center", ncol=len(PAIRS), fontsize=8, bbox_to_anchor=(.5, -.1), columnspacing=1)
    fig.tight_layout()
    save(fig, "work_gemina")


def table(rows):
    lines = []
    for problem in PROBLEMS:
        for error in ERRORS[problem]:
            power = math.floor(math.log10(error) + 1e-9)
            lines.append(f"{problem} & ${error / 10**power:.0f}\\cdot10^{{{power}}}$ & " + " & ".join(time_for(points(rows, problem, star), error) for star in PAIRS) + "\\\\")
    (TAB / "work_gemina.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(G) Stage 5. Seconds of time stepping on one core for a given total error at $t=1$, interpolated between the grids of Figure~\\ref{fig:work-gemina}; "
        "$<$ where the coarsest grid is already more accurate, -- where no grid was fine enough.}\\label{tab:work}\n\\begin{tabular}{@{}ll" + "r" * len(PAIRS) + "@{}}\\toprule\nproblem & error & "
        + " & ".join(LABELS.get(s, s) for s in PAIRS) + "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


if __name__ == "__main__":
    with (DATA / "work.csv").open() as f:
        ROWS = list(csv.DictReader(f))
    figure(ROWS)
    table(ROWS)
    spread = [max(t) / min(t) for t in (sorted(float(r["seconds"]) for r in ROWS if (r["problem"], r["star"], r["cells"]) == k and r["seconds"])
              for k in {(r["problem"], r["star"], r["cells"]) for r in ROWS}) if len(t) > 1 and min(t) > 0.5]
    if spread:
        print(f"slowest over fastest repeat, runs of more than 0.5 s: median {sorted(spread)[len(spread) // 2]:.2f}, largest {max(spread):.2f}")
