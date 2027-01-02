"""The figure and the table of the conductors from data/conductors.csv: python3 programs/make_conductor_results.py"""
import csv
import math

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt

from make_figures import DATA, TAB, save

STYLE = {
    "leapfrog-ohmic midpoint": ("midpoint", "#1f78b4", "o", "-"), "leapfrog-ohmic exact": ("exact", "#1f78b4", "D", "--"),
    "SV + exact": ("SV + exact, split", "#d95f02", "s", "-"), "energy-conserving 1": ("EC 1", "#444444", "v", ":"), "sdirk2": ("SDIRK2", "#33a02c", "^", ":"),
}
STARS = {"diagonal": ("diagonal", "#444444", "o"), "whitney": ("Whitney", "#33a02c", "^"), "collocation4": ("collocation 4", "#d95f02", "D"),
         "collocation6": ("collocation 6", "#7570b3", "d")}
MEDIA = ("slab", "smooth")


def figure(rows):
    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.6))
    for ax, sigma in zip(axes, (100, 1000)):
        for method, (_, colour, marker, line) in STYLE.items():
            p = [(1 / int(r["steps"]), float(r["error"])) for r in rows if r["part"] == "time" and r["medium"] == f"slab {sigma}" and r["method"] == method and r["error"]]
            ax.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
        ax.set_title(f"slab, $\\sigma={sigma}$", fontsize=8), ax.set_xlabel(r"$\Delta t$", fontsize=8), ax.set_ylim(1e-3, .6)
    axes[0].set_ylabel("error of the time step", fontsize=8)
    for star, (_, colour, marker) in STARS.items():
        for medium, line in (("slab", ":"), ("smooth", "-")):
            p = [(int(r["n"]), float(r["error"])) for r in rows if (r["part"], r["medium"], r["star"]) == ("space", medium, star) and r["error"]]
            axes[2].loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
    axes[2].set_title("in space: smooth (solid), slab (dotted)", fontsize=8), axes[2].set_xlabel("cells", fontsize=8)
    axes[2].set_ylabel("error of $B$", fontsize=8)
    for ax in axes:
        ax.tick_params(labelsize=7)
        ax.minorticks_off()
    for ax, ticks, names in ((axes[0], (1 / 64, 1 / 128, 1 / 256, 1 / 512), ("1/64", "1/128", "1/256", "1/512")),
                             (axes[1], (1 / 64, 1 / 128, 1 / 256, 1 / 512), ("1/64", "1/128", "1/256", "1/512")), (axes[2], (20, 40, 80), ("20", "40", "80"))):
        ax.set_xticks(ticks, names)
    fig.legend([plt.Line2D([], [], color=c, marker=m, ls=l, mfc="none") for _, c, m, l in STYLE.values()], [v[0] for v in STYLE.values()],
               loc="lower center", ncol=5, fontsize=7.5, bbox_to_anchor=(.35, -.1), columnspacing=1)
    fig.legend([plt.Line2D([], [], color=c, marker=m, ls="", mfc="none") for _, c, m in STARS.values()], [v[0] for v in STARS.values()],
               loc="lower center", ncol=2, fontsize=7.5, bbox_to_anchor=(.85, -.15), columnspacing=1)
    fig.tight_layout()
    save(fig, "conductors")


def table(rows):
    lines = []
    for star, (label, _, _) in STARS.items():
        cells = []
        for medium in MEDIA:
            e = {int(r["n"]): float(r["error"]) for r in rows if (r["part"], r["medium"], r["star"]) == ("space", medium, star) and r["error"]}
            cells += [f"{e[n]:.1e}".replace("e-0", "e$-$") for n in (20, 40, 80)] + [f"{math.log2(e[40] / e[80]):.1f}"]
        lines.append(f"{label} & " + " & ".join(cells) + "\\\\")
    (TAB / "conductors.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(G) A conductivity that varies in space, \\code{leapfrog-ohmic} with the midpoint rule: error of $B$ against a fine grid, and the order between the two finest grids. "
        "Slab: a pulse meets $\\sigma=20$ in $0.6<x<0.9$. Smooth: a wave in $\\sigma=50+25\\sin2\\pi x$.}\\label{tab:conductors}\n\\begin{tabular}{@{}lrrrrrrrr@{}}\\toprule\n"
        "& \\multicolumn{4}{c}{slab} & \\multicolumn{4}{c}{smooth}\\\\\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\nstar" + " & 20 & 40 & 80 & order" * 2 + "\\\\\\midrule\n"
        + "\n".join(lines) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


if __name__ == "__main__":
    with (DATA / "conductors.csv").open() as f:
        ROWS = list(csv.DictReader(f))
    figure(ROWS)
    table(ROWS)
