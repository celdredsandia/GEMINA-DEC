"""The figure and tables of stage 7 from data/damping_*.csv: python3 programs/make_damping_results.py"""
import csv
import math

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

from make_figures import DATA, TAB, save
from make_stage_results import tex
from run_damping import METHODS, SETUPS

# method: (colour, marker, line). Green and blue: unsplit; orange and red: split; purple: conduction in the step of D.
STYLE = {
    "rk4": ("#444444", "o", "-"), "energy-conserving 1": ("#1f78b4", "s", "-"), "energy-conserving 2": ("#1f78b4", "D", "--"),
    "sdirk2": ("#33a02c", "^", "-"), "sdirk3": ("#33a02c", "v", "--"),
    "SV + exact": ("#d95f02", "o", "-"), "SV + energy-conserving 1": ("#d95f02", "s", ":"), "ME4 + exact": ("#e7298a", "P", "-"),
    "ME4 + energy-conserving 1": ("#e7298a", "s", ":"),
    "leapfrog-ohmic midpoint": ("#7570b3", "h", "-"), "leapfrog-ohmic exact": ("#7570b3", "x", "--"),
}


def rows(part):
    with (DATA / f"damping_{part}.csv").open() as f:
        return list(csv.DictReader(f))


def pick(data, setup, problem, method):
    return sorted((r for r in data if (r["setup"], r["problem"], r["method"]) == (setup, problem, method) and not r["message"]), key=lambda r: int(r["steps"]))


def figure(accuracy, stiff):
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.7))
    for ax, (setup, title) in zip(axes, (("diagonal, box", "diagonal, box"), ("collocation4, wavy walls", "collocation 4, wavy, walls"))):
        for method, (colour, marker, line) in STYLE.items():
            p = pick(accuracy, setup, "Ohmic", method)
            if p:
                ax.loglog([float(r["seconds"]) for r in p], [float(r["error_time"]) for r in p], color=colour, marker=marker, ls=line, mfc="none")
        ax.set_ylim(1e-7, 1), ax.set_title(title, fontsize=8), ax.set_xlabel("time (s)", fontsize=8)
    for method, (colour, marker, line) in STYLE.items():
        p = [(0.02 * float(r["problem"].split("=")[1]), float(r["error_time"])) for r in stiff if r["method"] == method and not r["message"]]
        axes[2].loglog([x for x, _ in p], [y for _, y in p], color=colour, marker=marker, ls=line, mfc="none")
    axes[2].set_title("better conductors, one step", fontsize=8), axes[2].set_xlabel(r"$\sigma\Delta t/\varepsilon$", fontsize=8)
    axes[2].set_ylim(1e-9, 2)
    axes[0].set_ylabel("error of the time step", fontsize=8)
    for ax in axes:
        ax.tick_params(labelsize=7)
    fig.legend([plt.Line2D([], [], color=c, marker=m, ls=l, mfc="none") for c, m, l in STYLE.values()], [name(m) for m in STYLE],
               loc="lower center", ncol=6, fontsize=7.2, bbox_to_anchor=(.5, -.17), columnspacing=1)
    fig.tight_layout()
    save(fig, "damping")


def name(method):
    return {"rk4": "RK4", "sdirk2": "SDIRK2", "sdirk3": "SDIRK3", "leapfrog-ohmic midpoint": "LO midpoint", "leapfrog-ohmic exact": "LO exact"}.get(method, method.replace("energy-conserving", "EC").replace("sdirk2", "SDIRK2"))


def seconds_for(p, error):
    """The time for an error as text, on straight lines in the logarithms; "< t" if the longest step is better, "> t" if none is."""
    if not p:
        return "--"
    p = [(float(r["seconds"]), float(r["error_time"])) for r in p]
    if p[0][1] <= error:
        return f"$<${p[0][0]:.2g}"
    for (t0, e0), (t1, e1) in zip(p, p[1:]):
        if e1 <= error <= e0:
            return f"{t0 * (t1 / t0) ** (math.log(e0 / error) / math.log(e0 / e1)):.2g}"
    return f"$>${p[-1][0]:.2g}"


def table(accuracy):
    methods = [m for m in METHODS if any(r["method"] == m for r in accuracy)]
    lines = []
    for method in methods:
        cells = [seconds_for(pick(accuracy, setup, problem, method), 5e-3) for problem in ("Ohmic", "all") for setup in SETUPS]
        change = max((float(r["energy_change"]) for r in accuracy if r["method"] == method and r["energy_change"] and float(r["error_time"]) < 1), default=0)
        lines.append(f"{name(method)} & " + " & ".join(cells) + f" & {tex(change)}\\\\")
    (TAB / "damping.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(G) Stage 7. Seconds of time stepping for an error of the time step of $5\\cdot10^{-3}$ at $t=1$, interpolated between four steps; "
        "$<$ where the longest step is already more accurate, $>$ where the shortest is not, -- where the method did not run. Box: $16\\times16\\times4$ cells, wavy grid with walls: $12^3$. "
        "Last column: the largest relative change of the total energy in these runs, without those of ME4 beyond its stability limit.}\\label{tab:damping}\n\\setlength{\\tabcolsep}{3.5pt}\\begin{tabular}{@{}l" + "r" * 9 + "@{}}\\toprule\n"
        "& \\multicolumn{4}{c}{conduction, $\\sigma=2$} & \\multicolumn{4}{c}{all processes}\\\\\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\n"
        "& \\multicolumn{2}{c}{box} & \\multicolumn{2}{c}{wavy, walls} & \\multicolumn{2}{c}{box} & \\multicolumn{2}{c}{wavy, walls}\\\\\n"
        "method" + " & diag. & coll.\\ 4 & aver. & coll.\\ 4" * 2 + " & $|\\Delta H|/H$\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


def long_table(data):
    lines = [f"{r['setup'].replace('collocation4', 'collocation 4').replace(', ', ' star, ')} & {name(r['method'])} & {'conduction' if r['problem'] == 'Ohmic' else 'all'} & {r['steps']} & {tex(float(r['energy_change']))} & "
             f"{tex(float(r['rise'])) if abs(float(r['rise'])) > 1e-13 else '0'} & {tex(float(r['spread']))} & {float(r['seconds']):.0f}\\\\" for r in data if not r["message"]]
    (TAB / "damping_long.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(G) Stage 7. Closed boxes on their way to equilibrium, $\\Delta t=0.025$. Largest relative change of the total energy, smallest change of the entropy in a step (0: below $10^{-13}$, round-off), "
        "$\\max T-\\min T$ at the end, and seconds on one core.}\\label{tab:damping-long}\n\\begin{tabular}{@{}lllrrrrr@{}}\\toprule\n"
        "grid & method & processes & steps & $|\\Delta H|/H$ & $\\min\\Delta S$ & spread of $T$ & time\\\\\\midrule\n" + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


if __name__ == "__main__":
    ACCURACY, STIFF = rows("accuracy"), rows("stiff")
    figure(ACCURACY, STIFF)
    table(ACCURACY)
    long_table(rows("long"))
