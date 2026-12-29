"""The tables and figures of stage 3 from data/integrators_*.csv: python3 programs/make_integrator_results.py"""
import csv
import math

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

from make_figures import DATA, TAB, save
from make_stage_results import tex
from run_integrators import METHODS

LABELS = {"stormer-verlet": "St\\\"ormer--Verlet", "leapfrog-me4": "ME4 leapfrog", "stormer-verlet 4": "St\\\"ormer--Verlet, order 4", "yoshida4": "Yoshida 4",
          "suzuki4": "Suzuki 4", "blanes-moan-prk4": "Blanes--Moan 4", "yoshida6": "Yoshida 6", "kahan-li6": "Kahan--Li 6", "blanes-moan-prk6": "Blanes--Moan 6",
          "kahan-li8": "Kahan--Li 8", "ssprk3": "SSPRK3", "rk4": "RK4", "kinnmark-gray 5": "Kinnmark--Gray 5", "energy-conserving 1": "energy-conserving, $s=1$",
          "energy-conserving 2": "energy-conserving, $s=2$", "implicit-midpoint": "implicit midpoint", "sdirk2": "SDIRK2", "sdirk3": "SDIRK3"}
STYLE = {"stormer-verlet": ("#257de0", "o", "-"), "leapfrog-me4": ("#f47230", "s", "-"), "blanes-moan-prk4": ("#00b894", "D", "-"), "rk4": ("#f2a600", "v", "--"),
         "energy-conserving 1": ("#ee7fac", "^", "--"), "blanes-moan-prk6": ("#008a17", "P", "-"), "energy-conserving 2": ("#6a4ce2", "<", "--"),
         "implicit-midpoint": ("#191919", "d", ":"),
         "sdirk3": ("#ec4647", "x", ":")}
SHOWN = {"diagonal, box, 32": "diagonal\nuniform, periodic, $N=32$", "collocation4, box, 32": "collocation 4\nuniform, periodic, $N=32$",
         "collocation6, box, 32": "collocation 6\nuniform, periodic, $N=32$", "collocation4, wavy walls, 14": "collocation 4\nwavy, walls, $N=14$"}


def read(part):
    with (DATA / f"integrators_{part}.csv").open() as f:
        return list(csv.DictReader(f))


def label(method):
    return LABELS[method].replace('St\\"ormer', "Störmer").replace("--", "–")


def legend(fig, methods, y):
    handles = [plt.Line2D([], [], color=STYLE[m][0], marker=STYLE[m][1], ls=STYLE[m][2], mfc="none") for m in methods]
    fig.legend(handles, [label(m) for m in methods], loc="lower center", ncol=len(methods), fontsize=8, bbox_to_anchor=(.5, y), columnspacing=1)


def draw(ax, rows, method, x, y):
    p = [(float(r[x]), float(r[y])) for r in sorted(rows, key=lambda r: int(r["steps"])) if r["method"] == method and r[y] and float(r[y]) < 1]
    colour, marker, line = STYLE[method]
    ax.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")


def accuracy(rows):
    methods = ["stormer-verlet", "leapfrog-me4", "blanes-moan-prk4", "blanes-moan-prk6", "rk4"]
    for name, setups in (("integrators", list(SHOWN)), ("integrators_slides", list(SHOWN)[:2] + list(SHOWN)[3:])):
        lines = ("error_time", "error_fields") if name == "integrators" else ("error_fields",)
        fig, axes = plt.subplots(len(lines), len(setups), figsize=(7.4, 2.4 * len(lines) + .3), squeeze=False)
        for i, y in enumerate(lines):
            for ax, setup in zip(axes[i], setups):
                for m in methods:
                    draw(ax, [r for r in rows if r["setup"] == setup], m, "pairs", y)
                ax.tick_params(labelsize=7)
                if i == 0:
                    ax.set_title(SHOWN[setup], fontsize=8)
                if i == len(lines) - 1:
                    ax.set_xlabel("pairs of stars", fontsize=8)
            axes[i][0].set_ylabel({"error_time": "error in time", "error_fields": "total error"}[y], fontsize=8)
        legend(fig, methods, -.04 if len(lines) == 2 else -.1)
        fig.tight_layout()
        save(fig, name)


def floor(rows, setup):
    """The error in space: the total error of the run with the smallest error in time."""
    return min((float(r["error_time"]), float(r["error_fields"])) for r in rows if r["setup"] == setup and r["error_time"])[1]


def needed(rows, setup, method, target, cost):
    """Cost at which the error in time reaches the target, interpolated; with a star when the longest step run is good enough."""
    p = sorted((float(r[cost]), float(r["error_time"])) for r in rows if r["setup"] == setup and r["method"] == method and r["error_time"])
    if not p:
        return "--"
    if p[0][1] <= target:
        return f"{p[0][0]:.0f}*"
    for (c0, e0), (c1, e1) in zip(p, p[1:]):
        if e1 <= target:
            return f"{math.exp(math.log(c0) + math.log(e0 / target) / math.log(e0 / e1) * math.log(c1 / c0)):.0f}"
    (c0, e0), (c1, e1) = p[-2:]
    return f"({c1 * (e1 / target) ** (math.log(c1 / c0) / math.log(e0 / e1)):.0f})"


def partners(rows):
    setups = list(dict.fromkeys(r["setup"] for r in rows))
    heads = [s.replace("collocation", "colloc.~").replace("averaged", "averaged").split(", ") for s in setups]
    lines = [LABELS[m] + f" & {METHODS[m][1]} & " + " & ".join(needed(rows, s, m, floor(rows, s) / 10, "pairs") for s in setups) + "\\\\"
             for m in METHODS if METHODS[m][2]]
    top = " & ".join("\\shortstack{" + "\\\\".join((h[0], h[1], f"$N={h[2]}$")) + "}" for h in heads)
    (TAB / "partners.tex").write_text(
        "\\begin{table}[ht]\\centering\\scriptsize\n\\caption{(G) Pairs of stars per unit of time that bring the error in time to a tenth of the error in space. A star: the "
        "longest step run, 90\\,\\% of the stability limit, is already good enough. In parentheses: extrapolated from the two smallest steps.}\\label{tab:partners}\n"
        "\\setlength{\\tabcolsep}{3.5pt}\\makebox[\\linewidth]{\\begin{tabular}{@{}lc" + "r" * len(setups) + "@{}}\\toprule\nMethod & order & " + top
        + "\\\\\\midrule\nerror in space & & " + " & ".join(tex(floor(rows, s)) for s in setups) + "\\\\\n" + "\n".join(lines)
        + "\n\\bottomrule\\end{tabular}}\\end{table}\n")


def cells(rows):
    methods = ["stormer-verlet", "blanes-moan-prk4", "energy-conserving 1", "energy-conserving 2", "sdirk3", "implicit-midpoint"]
    setups = list(dict.fromkeys(r["setup"] for r in rows))
    fig, axes = plt.subplots(1, 2, figsize=(7.4, 2.7))
    for ax, setup in zip(axes, setups):
        for m in methods:
            draw(ax, [r for r in rows if r["setup"] == setup and float(r["seconds"] or 0) > 0], m, "seconds", "error_time")
        ax.set_title(setup, fontsize=9), ax.set_xlabel("seconds")
    axes[0].set_ylabel("error in time")
    legend(fig, methods, -.1)
    fig.tight_layout()
    save(fig, "small_cells")


def long(rows):
    lines = []
    for r in rows:
        name = LABELS[r["method"]] + (f", solves to $10^{{{round(math.log10(float(r['tolerance'])))}}}$" if r["tolerance"] else "")
        values = [r["message"]] if r["message"] else [tex(float(r[k])) if r[k] else "--" for k in ("energy_change", "energy_range", "shadow_change", "max_divB", "charge_drift")]
        lines.append(name + f" & {float(r['omega_dt']):.2f} & " + " & ".join(values) + "\\\\")
    (TAB / "long.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(G) $10^4$ steps with collocation 4. Upper part: uniform periodic box, $16^2\\times4$ cells, at 90\\,\\% of the stability limit. "
        "Lower part: wavy grid with walls, $14^3$ cells, with the relative tolerance of the solves of the star. Energies are relative to the initial energy; "
        "``range'' is the largest minus the smallest energy.}\\label{tab:long}\n\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{@{}lcccccc@{}}\\toprule\n"
        "Method & $\\omega_{\\max}\\dt$ & energy, end & range & shadow energy & $dB$ & charge\\\\\\midrule\n"
        + "\n".join(x + ("\\midrule" if not r["tolerance"] and n["tolerance"] else "") for x, r, n in zip(lines, rows, rows[1:] + rows[-1:]))
        + "\n\\bottomrule\\end{tabular}\\end{table}\n")


if __name__ == "__main__":
    accuracy(read("accuracy"))
    partners(read("accuracy"))
    cells(read("cells"))
    long(read("long"))
