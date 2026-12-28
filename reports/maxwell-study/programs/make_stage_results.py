"""The tables and figures of stages 1 and 2 from data/operators.csv and data/orders.csv: python3 programs/make_stage_results.py"""
import csv
import math

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

from cases import STARS
from make_figures import DATA, TAB, save
from run_orders import FINALISTS, PROBLEMS

LABELS = {"whitney": "Whitney", "whitney dual": "Whitney, dual", "geometric": "discrete geometric", "geometric dual": "discrete geometric, dual",
          "averaged primal": "metric-averaged, primal", "averaged": "metric-averaged", "averaged + whitney": "averaged + Whitney",
          "pam4": "Pam 4", "full4": "Full 4", "full4 primal": "Full 4, primal", "full6": "Full 6", "sbp4": "Sbp 4", "sbp6": "Sbp 6",
          "collocation4": "collocation 4", "collocation4 dual": "collocation 4, dual", "collocation4 split": "collocation 4, split",
          "collocation4 collocated": "collocation 4, collocated", "collocation6": "collocation 6", "mgd4": "MGD 4", "mgd4 dual": "MGD 4, dual",
          "mgd6": "MGD 6", "averaged + collocation4": "averaged + collocation 4", "collocation4 + mgd4": "collocation 4 + MGD 4",
          "diagonal + collocation4": "diagonal + collocation 4"}
STYLE = {"diagonal": ("#444444", "o", "-"), "whitney": ("#a6761d", "v", "-"), "averaged": ("#66a61e", "<", "--"), "full4": ("#1f78b4", "s", "-"),
         "collocation4": ("#d95f02", "D", "-"), "collocation6": ("#7570b3", "d", "--"), "mgd4": ("#e7298a", "P", "-")}


def tex(x):
    """2.3e-4: shorter than a power of ten, for the wide tables."""
    return f"{x:.1e}".replace("e-0", "e-").replace("-", "$-$")


def read(name):
    with (DATA / name).open() as f:
        return list(csv.DictReader(f))


def order(points):
    """The order between the last two of the points (cells, error), or None at round-off."""
    if len(points) < 2 or points[-1][1] < 1e-11:
        return None
    (n0, e0), (n1, e1) = points[-2:]
    return math.log(e0 / e1) / math.log(n1 / n0)


def spectrum():
    rows = [r for r in read("operators.csv") if r["error"]]
    shown = [("box walls", "uniform\\\\walls"), ("stretched walls", "stretched\\\\walls"), ("wavy periodic", "wavy\\\\periodic"),
             ("wavy walls", "wavy\\\\walls"), ("sector", "annulus\\\\sector")]
    limits = [("box periodic", "uniform"), ("wavy periodic", "wavy"), ("strongly wavy periodic", "strongly\\\\wavy")]
    lines = []
    for star in STARS:
        cells = []
        for grid, _ in shown:
            p = sorted((int(r["cells"]), float(r["error"])) for r in rows if r["star"] == star and r["grid"] == grid)
            o = order(p)
            cells.append("--" if not p else tex(p[-1][1]) + (f" ({o:.1f})" if o is not None else ""))
        for grid, _ in limits:
            p = sorted((int(r["cells"]), float(r["limit"])) for r in rows if r["star"] == star and r["grid"] == grid)
            cells.append(f"{p[-1][1]:.2f}" if p else "--")
        t = [float(r["apply_seconds"]) * 1e3 for r in rows if r["star"] == star and r["grid"] == "wavy walls" and r["cells"] == "14"]
        cells.append(f"{t[0]:.0f}" if t else "--")
        lines.append(LABELS.get(star, star) + " & " + " & ".join(cells) + "\\\\")
    head = " & ".join("\\shortstack{" + t + "}" for _, t in shown + limits) + " & \\shortstack{ms, wavy\\\\walls}"
    (TAB / "spectrum.tex").write_text(
        "\\begin{table}[p]\\centering\\scriptsize\n\\caption{(G) Largest relative error of the two lowest distinct eigenvalues of the curl-curl operator on "
        "$14^3$ cells ($18^3$ for the stars of order 6, $12^3$ for MGD 6 on uniform and $10^3$ on mapped grids), with the order from the next coarser grid; the largest stable $c\\,\\Delta t N$ of "
        "St\\\"ormer--Verlet on periodic grids; and the time of one application of the operator on $14^3$ cells. Here 4.2e$-$3 is $4.2\\cdot10^{-3}$. ``Dual'': the electric star is "
        "sparse from the dual side. ``$a$ + $b$'': star $a$ for $\\sE$ and $b$ for $\\sH$.}\\label{tab:spectrum}\n"
        "\\setlength{\\tabcolsep}{2.2pt}\\makebox[\\linewidth]{\\begin{tabular}{@{}l" + "c" * (len(shown) + len(limits) + 1) + "@{}}\\toprule\n & "
        + "\\multicolumn{5}{c}{eigenvalue error (order)} & \\multicolumn{3}{c}{largest step} & time\\\\\n & " + head
        + "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}}\\end{table}\n")


def orders():
    rows = [r for r in read("orders.csv") if r["error_fields"]]
    moving = [p for p in PROBLEMS if not p.startswith("static")]

    def points(star, problem, key="error_fields"):
        return sorted((int(r["cells"]), float(r[key])) for r in rows if r["star"] == star and r["problem"] == problem and float(r["cfl"]) == 0.4)

    fig, axes = plt.subplots(3, 4, figsize=(7.4, 7.0))
    for ax, problem in zip(axes.flat, moving):
        for star in FINALISTS:
            p = points(star, problem)
            if p:
                colour, marker, line = STYLE[star]
                ax.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
        low, high = ax.get_ylim()
        for slope in (2, 4):
            top = high / 1.5
            ax.loglog([16, 32], [top, top * 2.0 ** -slope], color="0.8", lw=1, zorder=0)
        ax.set_ylim(low, high)
        ax.set_title(problem, fontsize=8)
        ax.set_xticks([10, 16, 24, 32], ["10", "16", "24", "32"], fontsize=7), ax.set_xticks([], minor=True)
        ax.tick_params(axis="y", labelsize=7)
    for ax in axes[:, 0]:
        ax.set_ylabel("relative error", fontsize=8)
    handles = [plt.Line2D([], [], color=STYLE[s][0], marker=STYLE[s][1], ls=STYLE[s][2], mfc="none") for s in FINALISTS]
    fig.legend(handles, [LABELS.get(s, s) for s in FINALISTS], loc="lower center", ncol=7, fontsize=7.5, bbox_to_anchor=(.5, -.03), columnspacing=1)
    fig.tight_layout()
    save(fig, "orders")

    show = ["plane wave, box", "cavity, wavy", "TM mode, sector"]
    fig, axes = plt.subplots(1, 3, figsize=(7.4, 2.7))
    for ax, problem in zip(axes, show):
        for star in FINALISTS:
            p = points(star, problem)
            if p:
                colour, marker, line = STYLE[star]
                ax.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
        ax.set_title(problem, fontsize=9), ax.set_xlabel("$N$")
        ax.set_xticks([10, 16, 24, 32], ["10", "16", "24", "32"]), ax.set_xticks([], minor=True)
    axes[0].set_ylabel("relative error")
    fig.legend(handles, [LABELS.get(s, s) for s in FINALISTS], loc="lower center", ncol=7, fontsize=7.5, bbox_to_anchor=(.5, -.09), columnspacing=1)
    fig.tight_layout()
    save(fig, "orders_slides")

    lines = []
    for problem in PROBLEMS:
        cells = []
        for star in FINALISTS:
            p = points(star, problem)
            o = order(p)
            small = f"$N={p[-1][0]}$" + (f", {o:.1f}" if o is not None else "") if p else ""
            cells.append(f"\\shortstack{{{tex(p[-1][1])}\\\\{{\\scriptsize {small}}}}}" if p else "--")
        lines.append(problem + " & " + " & ".join(cells) + "\\\\[3pt]")
    (TAB / "orders.tex").write_text(
        "\\begin{table}[p]\\centering\\scriptsize\n\\caption{(G) Relative error of $\\sE$ and $B$ at $t=1$ in the norm of the field energy, on the finest grid run, with its $N$ and the "
        "order between the two finest grids. 4.2e$-$3 is $4.2\\cdot10^{-3}$. A dash: the star does not exist on that grid.}\\label{tab:orders}\n"
        "\\setlength{\\tabcolsep}{4pt}\\makebox[\\linewidth]{\\begin{tabular}{@{}l" + "c" * len(FINALISTS) + "@{}}\\toprule\n & "
        + " & ".join(LABELS.get(s, s) for s in FINALISTS) + "\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}}\\end{table}\n")

    # What the text quotes.
    half = {(r["star"], r["problem"], r["cells"]): float(r["error_fields"]) for r in rows if float(r["cfl"]) == 0.2}
    full = {(r["star"], r["problem"], r["cells"]): float(r["error_fields"]) for r in rows if float(r["cfl"]) == 0.4}
    change = sorted(((abs(full[k] / half[k] - 1), *k) for k in half if k in full), reverse=True)
    print("largest change with half the step:", change[:6])
    print("largest energy change:", sorted(((float(r["energy_change"]), r["star"], r["problem"], r["cells"], r["cfl"]) for r in rows), reverse=True)[:5])
    print("largest dB:", max(float(r["max_divB"]) for r in rows), "charge:", max(float(r["charge_drift"]) for r in rows))
    for r in read("orders.csv"):
        if r["message"]:
            print("no result:", r["star"], r["problem"], r["cells"], r["message"])


if __name__ == "__main__":
    spectrum()
    orders()
