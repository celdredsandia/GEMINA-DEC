"""Figures and generated tables of the report and the slides, from data/ and docs/verification/generated/."""
import json
import math
import pathlib
import re

import matplotlib
matplotlib.use("pdf")
import matplotlib.pyplot as plt
import numpy as np

HERE = pathlib.Path(__file__).resolve().parents[1]
DATA, FIG, TAB = HERE / "data", HERE / "figures", HERE / "tables"
VER = HERE.parents[1] / "docs" / "verification" / "generated"
plt.rcParams.update({"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "legend.frameon": False,
                     "font.family": "serif", "mathtext.fontset": "cm", "lines.linewidth": 1.4, "lines.markersize": 4.5})

STARS = {  # name: (label, colour, marker, line)
    "diagonal": ("diagonal", "#444444", "o", "-"),
    "whitney": ("Whitney", "#a6761d", "v", "-"),
    "geometric": ("discrete geometric", "#e6ab02", "^", "-"),
    "averaged": ("metric-averaged", "#66a61e", "<", "-"),
    "averaged-dual": ("metric-averaged, dual", "#66a61e", ">", "--"),
    "whitney-dual": ("Whitney, dual", "#a6761d", "x", "--"),
    "pam4": ("Pam 4", "#999999", "+", "-"),
    "full4": ("Full 4", "#1f78b4", "s", "-"),
    "full6": ("Full 6", "#1f78b4", "s", "--"),
    "sbp4": ("Sbp 4", "#7570b3", "d", ":"),
    "colloc4": ("collocation 4", "#d95f02", "D", "-"),
    "colloc6": ("collocation 6", "#d95f02", "D", "--"),
    "mgd4": ("MGD 4", "#e7298a", "P", "-"),
    "mgd6": ("MGD 6", "#e7298a", "P", "--"),
}
CASES = [("up", "uniform, periodic"), ("sp", "stretched, periodic"), ("wp", "wavy, periodic"),
         ("uw", "uniform, walls"), ("sw", "stretched, walls"), ("ww", "wavy, walls"), ("aw", "annulus, walls")]


def tex(x, digits=1):
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)))
    m = f"{x / 10**e:.{digits}f}"
    if float(m) >= 10:
        m, e = f"{float(m) / 10:.{digits}f}", e + 1
    return f"${m}\\cdot10^{{{e}}}$"


def runs(name):
    out = []
    for line in (DATA / name).read_text().splitlines():
        f = line.split()
        if f and f[0] == "run":
            out.append(dict(case=f[1], N=int(f[2]), star=f[3], scheme=f[4], frac=float(f[5]), steps=int(f[6]), err=float(f[9]),
                            drift=float(f[10]), omega=float(f[11]), time=float(f[12]), init=float(f[14]),
                            coupled=int(f[15]), its=float(f[16])))
    return out


def save(fig, name):
    fig.savefig(FIG / f"{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None})
    plt.close(fig)


def convergence():
    data = runs("convergence.txt")
    fig, ax = plt.subplots(3, 3, figsize=(7.2, 7.6))
    used = {}
    for a, (case, title) in zip(ax.flat, CASES):
        for s, (label, colour, marker, line) in STARS.items():
            p = sorted((r["N"], r["err"]) for r in data if r["case"] == case and r["star"] == s)
            if p:
                h, = a.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
                used[label] = h
        n = np.array([8, 24]) if case[1] == "p" else np.array([10, 28])
        for order, start in ((2, .5), (4, .05)):
            a.loglog(n, start * (n / n[0]) ** -float(order), color="0.75", lw=1, zorder=0)
            a.annotate(str(order), (n[1], start * (n[1] / n[0]) ** -float(order)), color="0.5", fontsize=7)
        a.set_title(title, fontsize=9)
        t = [8, 12, 16, 24] if case[1] == "p" else [10, 14, 20, 28]
        a.set_xticks(t, [str(x) for x in t]), a.set_xticks([], minor=True), a.set_xlabel("$N$")
    for a in ax[:, 0]:
        a.set_ylabel("relative error")
    ax[2, 1].axis("off"), ax[2, 2].axis("off")
    leg = ax[2, 1].legend(used.values(), used.keys(), loc="upper left", ncol=2, fontsize=8.5)
    leg.set_in_layout(False)
    fig.tight_layout()
    leg.set_in_layout(True)
    save(fig, "convergence")
    # the same data in one wide row for the slides
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.7))
    show = ["diagonal", "averaged-dual", "full4", "colloc4", "colloc6", "mgd4"]
    for a, case in zip(ax, ("wp", "uw", "ww")):
        for s in show:
            label, colour, marker, line = STARS[s]
            p = sorted((r["N"], r["err"]) for r in data if r["case"] == case and r["star"] == s)
            if p:
                a.loglog(*zip(*p), color=colour, marker=marker, ls=line, mfc="none")
        a.set_title(dict(CASES)[case], fontsize=9), a.set_xlabel("$N$")
        t = [8, 12, 16, 24] if case[1] == "p" else [10, 14, 20, 28]
        a.set_xticks(t, [str(x) for x in t]), a.set_xticks([], minor=True)
    ax[0].set_ylabel("relative error")
    h = [plt.Line2D([], [], color=STARS[s][1], marker=STARS[s][2], ls=STARS[s][3], mfc="none") for s in show]
    fig.legend(h, [STARS[s][0] for s in show], loc="lower center", ncol=6, fontsize=7.5, bbox_to_anchor=(.5, -.09), columnspacing=1)
    fig.tight_layout()
    save(fig, "convergence_slides")

    rows = []
    for s, (label, *_ ) in STARS.items():
        cells = []
        for case, _ in CASES:
            p = sorted((r["N"], r["err"]) for r in data if r["case"] == case and r["star"] == s)
            if not p:
                cells.append("--")
            else:
                order = f", {math.log(p[-2][1] / p[-1][1]) / math.log(p[-1][0] / p[-2][0]):.1f}" if len(p) > 1 else ""
                cells.append(f"\\shortstack{{{tex(p[-1][1])}\\\\{{\\scriptsize $N={p[-1][0]}${order}}}}}")
        rows.append(label + " & " + " & ".join(cells) + r"\\[3pt]")
    (TAB / "conv.tex").write_text(
        "\\begin{table}[p]\\centering\\footnotesize\n\\caption{(P) Error on the finest grid run, with its $N$ and the order between the two finest grids. "
        "A dash means that the star does not exist on that grid or was not run.}\\label{tab:conv}\n"
        "\\setlength{\\tabcolsep}{4pt}\\begin{tabular}{@{}l" + "c" * len(CASES) + "@{}}\\toprule\n & "
        + " & ".join("\\shortstack{" + t.replace(", ", "\\\\") + "}" for _, t in CASES) + "\\\\\\midrule\n" + "\n".join(rows)
        + "\n\\bottomrule\\end{tabular}\\end{table}\n")
    e = {(r["case"], r["star"], r["N"]): r["err"] for r in data}
    best = [min(e[c, s, 24] for s in ("diagonal", "whitney", "geometric", "averaged", "averaged-dual") if (c, s, 24) in e) / e[c, "colloc4", 24]
            for c in ("up", "sp", "wp")]
    (TAB / "ratioup.tex").write_text(", ".join(f"{x:.0f}" for x in best[:2]) + f" and {best[2]:.0f} ")
    ratio = [e[c, "whitney-dual", n] / e[c, "whitney", n] for c, s, n in e if s == "whitney-dual" and (c, "whitney", n) in e]
    (TAB / "dualratio.tex").write_text(f"{min(ratio):.1f} to {max(ratio):.1f} ")
    # largest stable step of Stoermer-Verlet, c dt / (L / N)
    rows = []
    for s, (label, *_ ) in STARS.items():
        cells = []
        for case, _ in CASES:
            p = sorted((r["N"], 2 / r["omega"]) for r in data if r["case"] == case and r["star"] == s)
            cells.append(f"{p[-1][1]:.2f}" if p else "--")
        rows.append(label + " & " + " & ".join(cells) + r"\\")
    (TAB / "cfl.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(P) Largest stable step $c\\,\\dt\\,N$ of St\\\"ormer--Verlet on the finest grid run, from 60 power iterations, "
        "so the values may be a few percent high. The unit is $1/N$, not the smallest cell.}\\label{tab:cfl}\n"
        "\\begin{tabular}{@{}l" + "c" * len(CASES) + "@{}}\\toprule\n & "
        + " & ".join("\\shortstack{" + t.replace(", ", "\\\\") + "}" for _, t in CASES) + "\\\\\\midrule\n" + "\n".join(rows)
        + "\n\\bottomrule\\end{tabular}\\end{table}\n")


def walls():
    data = {(r["case"], r["star"], r["N"]): r for r in runs("convergence.txt")}
    proj = {(r["case"], r["star"], r["N"]): r for r in runs("walls_projected.txt")}
    order = lambda d, c, s, a, b: math.log(d[c, s, a]["err"] / d[c, s, b]["err"]) / math.log(b / a)
    rows, prev, slide = [], None, []
    for c, s in sorted({k[:2] for k in proj}, key=lambda k: ([x for x, _ in CASES].index(k[0]), list(STARS).index(k[1]))):
        ns = sorted(k[2] for k in proj if k[:2] == (c, s) and k in data)
        a, b = ns[-2:]
        rows.append(("" if c == prev else dict(CASES)[c].split(",")[0]) + f" & {STARS[s][0]} & {b} & {tex(proj[c, s, b]['err'])} & {order(proj, c, s, a, b):.1f} & "
                    f"{tex(data[c, s, b]['err'])} & {order(data, c, s, a, b):.1f}\\\\")
        prev = c
        if (c, s) in (("uw", "whitney"), ("uw", "mgd4"), ("ww", "averaged-dual"), ("ww", "colloc4")):
            slide.append(f"{dict(CASES)[c].split(',')[0]} & {STARS[s][0]} & {b} & {tex(proj[c, s, b]['err'])} & {order(proj, c, s, a, b):.1f} & "
                         f"{tex(data[c, s, b]['err'])} & {order(data, c, s, a, b):.1f}\\\\")
    (TAB / "walls_slide.tex").write_text(
        "\\begin{center}\\small\\begin{tabular}{@{}llccccc@{}}\\toprule\n & & & \\multicolumn{2}{c}{projected} & \\multicolumn{2}{c}{essential}\\\\\n"
        "Grid & Star & $N$ & error & order & error & order\\\\\\midrule\n" + "\n".join(slide) + "\n\\bottomrule\\end{tabular}\\end{center}\n")
    (TAB / "walls.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(P) Error of the cavity mode with the two ways to impose $\\sE=0$ on the walls, "
        "and the order from the next coarser grid.}\\label{tab:walls}\n\\begin{tabular}{@{}llccccc@{}}\\toprule\n"
        " & & & \\multicolumn{2}{c}{projected \\eqref{eq:proj}} & \\multicolumn{2}{c}{essential \\eqref{eq:ess}}\\\\\n"
        "Grid & Star & $N$ & error & order & error & order\\\\\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


def work():
    data = runs("work.txt")
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 3.0))
    names = []
    for a, case in zip(ax, ("up", "aw", "ww")):
        for s, (label, colour, marker, _) in STARS.items():
            for scheme, line in (("sv", "-"), ("blanes-moan4", "--")):
                p = sorted((r["N"], r["time"], r["err"]) for r in data if (r["case"], r["star"], r["scheme"]) == (case, s, scheme))
                if p:
                    a.loglog([x[1] for x in p], [x[2] for x in p], color=colour, marker=marker, ls=line, mfc="none")
                    if s not in names:
                        names.append(s)
        a.set_title(dict(CASES)[case], fontsize=9), a.set_xlabel("time for the run [s]")
    ax[0].set_ylabel("relative error")
    h = [plt.Line2D([], [], color=STARS[s][1], marker=STARS[s][2], mfc="none") for s in names]
    h += [plt.Line2D([], [], color="k", ls=x) for x in ("-", "--")]
    fig.legend(h, [STARS[s][0] for s in names] + ["Störmer–Verlet", "Blanes–Moan 4"], loc="lower center", ncol=4, fontsize=8,
               bbox_to_anchor=(.5, -.17))
    fig.tight_layout()
    save(fig, "work")


def long():
    fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.6))
    d = {}
    for line in (DATA / "long.txt").read_text().splitlines():
        f = line.split()
        if f and f[0] == "random":
            d.setdefault(f[3], []).append((int(f[6]), float(f[7]), abs(float(f[8]))))
    lab = {"averaged-dual": ("metric-averaged, dual", "#66a61e"), "colloc4": ("collocation 4", "#d95f02"),
           "crosscol4-dual": ("cross-paired collocation 4", "#1b9e77")}
    for s, (l, c) in lab.items():
        if s not in d:
            continue
        x = np.array(d[s])
        ax[0].plot(x[:, 0], x[:, 1], color=c, label=l)
        ax[1].semilogy(x[1:, 0], np.maximum(x[1:, 2], 1e-17), color=c, label=l)
    ax[0].set_ylabel("$H(t)/H(0)$"), ax[1].set_ylabel(r"$|\widetilde H/\widetilde H_0-1|$")
    for a in ax:
        a.set_xlabel("step")
    ax[1].legend(fontsize=8, loc="center right")
    fig.tight_layout()
    save(fig, "long")


def verification():
    text = (VER / "maxwell-temporal.md").read_text()
    pick = [("stormer-verlet", "Störmer–Verlet", "o"), ("energy-conserving-s1", "energy-conserving, $s=1$", "s"), ("ssprk3", "SSPRK3", "v"),
            ("yoshida4", "Yoshida 4", "^"), ("rk4", "RK4", "x"), ("energy-conserving-s2", "energy-conserving, $s=2$", "D"),
            ("leapfrog-me4", "ME4", "P"), ("kahan-li6", "Kahan–Li 6", "*")]
    fig, a = plt.subplots(figsize=(4.2, 3))
    for i, (key, label, m) in enumerate(pick):
        block = text.split(f"**{key}** ")[1].split("**")[0]
        p = [[float(x) for x in (r[0], r[1])] for r in re.findall(r"^\| ([\d.e-]+) \| ([\d.e+-]+) \|", block, re.M)]
        a.loglog(*zip(*p), marker=m, label=label, color=plt.cm.tab10(i), mfc="none")
    a.set_xlabel(r"$\Delta t$"), a.set_ylabel("error of $B$"), a.legend(fontsize=7.5, bbox_to_anchor=(1, 1), loc="upper left")
    a.set_xticks([.011, .022, .044], ["0.011", "0.022", "0.044"]), a.set_xticks([], minor=True)
    save(fig, "temporal")

    def table(page, block):
        t = (VER / f"{page}.md").read_text().split(f"**{block}**")[1].split("**")[0]
        return [r for r in re.findall(r"^\| (\d+) \| (\S+) \| (\S+) \| (\S+) \| (\S+) \|", t, re.M)]
    rows = []
    for page, block, label in (("maxwell-spatial", "plane-wave, method=stormer-verlet", "plane wave, periodic"),
                               ("maxwell-spatial", "cavity, method=stormer-verlet", "cavity mode, walls"),
                               ("maxwell-interfaces", "fresnel-slab", r"pulse through a slab, $\varepsilon=4$"),
                               ("maxwell-interfaces", "high-contrast-slab", r"pulse through a slab, $\varepsilon=100$"),
                               ("maxwell-layered-cavity", "root-1", "half-filled cavity, first mode"),
                               ("maxwell-sources", "current-sheet", "current sheet"),
                               ("maxwell-sources", "skin-effect", "skin effect (dissipative)")):
        n, eD, oD, eB, oB = table(page, block)[-1]
        rows.append(f"{label} & {n} & {tex(float(eD))} & {oD} & {tex(float(eB))} & {oB}\\\\")
    (TAB / "verif.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(V) GEMINA-DEC with the diagonal star: relative $L^2$ errors on the finest grid ($N$ cells along the wave) and order from the previous grid.}"
        "\\label{tab:verif}\n\\begin{tabular}{@{}lccccc@{}}\\toprule\nProblem & $N$ & error of $D$ & order & error of $B$ & order\\\\\\midrule\n"
        + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{table}\n")
    t = (VER / "maxwell-conservation.md").read_text()
    names = {"stormer-verlet": "St\\\"ormer--Verlet", "leapfrog-me4": "ME4", "yoshida4": "Yoshida 4", "blanes-moan-prk4": "Blanes--Moan 4",
             "kahan-li6": "Kahan--Li 6", "energy-conserving-s1": "energy-conserving, $s=1$", "energy-conserving-s2": "energy-conserving, $s=2$", "rk4": "RK4"}
    rows = []
    for k, l in names.items():
        c = [x.strip().replace(" ✓", "") for x in re.search(rf"^\| {k} \|(.*)\|$", t, re.M).group(1).split("|")]
        rows.append(l + " & " + " & ".join("--" if x == "–" else tex(float(x)) for x in c) + r"\\")
    (TAB / "invariants.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(V) Invariants in a cavity with varying $\\varepsilon$ and $\\mu$, $16^3$ cells, 200 steps. Energies: largest relative change. "
        "Charges: largest absolute value of $dB$, and change of $dD$ in the interior.}\\label{tab:invariants}\n\\begin{tabular}{@{}lcccc@{}}\\toprule\n"
        "Method & energy & shadow energy & $dB$ & change of $dD$\\\\\\midrule\n" + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{table}\n")


LABEL = {"ec1": "energy-conserving, $s=1$", "ec2": "energy-conserving, $s=2$", "implicit-midpoint": "implicit midpoint", "sdirk2": "SDIRK2",
         "sdirk3": "SDIRK3", "rk4": "RK4"}


def dissipative():
    d = json.loads((DATA / "dissipative.json").read_text())
    rows = []
    for m, r in d["order"].items():
        e = [r[k] for k in ("0.04", "0.02", "0.01")]
        rows.append(f"{LABEL[m]} & {tex(e[2]['error_D'])} & {math.log2(e[1]['error_D'] / e[2]['error_D']):.1f} & {tex(e[2]['error_B'])} & "
                    f"{math.log2(e[1]['error_B'] / e[2]['error_B']):.1f} & {tex(e[0]['energy'])} & {tex(e[2]['energy'])}\\\\")
    (TAB / "disstable.tex").write_text(
        "\\begin{table}[ht]\\centering\\small\n\\caption{(G) Damped cavity mode with $\\hat C_{jj}=0.5$ and $\\hat C_{HH}=\\hat C_{EE}=0.01$ on $8^3$ cells to $t=1$. Errors are relative to the exact "
        "solution of the semi-discrete equations at $\\dt=0.01$, with the order from $\\dt=0.02$. Energy: largest relative change of the total energy.}\\label{tab:diss}\n"
        "\\begin{tabular}{@{}lcccccc@{}}\\toprule\n & & & & & \\multicolumn{2}{c}{energy change}\\\\\nMethod & error of $D$ & order & error of $B$ & order & $\\dt=0.04$ & $\\dt=0.01$\\\\\\midrule\n"
        + "\n".join(rows) + "\n\\bottomrule\\end{tabular}\\end{table}\n")
    fig, a = plt.subplots(figsize=(4.2, 2.8))
    z = np.logspace(-1, 1.8, 200)
    a.loglog(z, np.exp(-z), "k:", label="exact")
    for (m, r), mk in zip(d["stiff"].items(), "osx^D"):
        a.loglog([float(k) for k in r], [v["factor"] for v in r.values()], marker=mk, mfc="none", label=LABEL[m], ls="--" if m == "implicit-midpoint" else "-")
    a.set_xlim(.008, 70), a.set_ylim(1e-3, 1.5), a.set_xlabel(r"$z=\sigma\Delta t/\varepsilon$"), a.set_ylabel("damping per step"), a.legend(fontsize=7.5, loc="lower left")
    save(fig, "stiff")
    fig, ax = plt.subplots(1, 3, figsize=(7.4, 2.6))
    for name, c, l in (("box", "#1f78b4", "box"), ("annulus", "#d95f02", "annulus")):
        s = d["equilibrium"][name]
        t = np.array(s["time"])
        ax[0].semilogy(t, s["electric_energy"], color=c, label=f"{l}, electric")
        if name == "box":
            ax[0].semilogy(t[1:], s["magnetic_energy"][1:], color=c, ls="--", label=f"{l}, magnetic")
        ax[1].plot(t, s["max_T"], color=c, label=l), ax[1].plot(t, s["min_T"], color=c)
        ax[1].axhline(s["predicted_T"], color=c, ls=":", lw=1)
        ax[2].semilogy(t[1:], np.maximum(np.abs(s["energy_change"][1:]), 1e-17), color=c, label=l)
    ax[0].set_ylabel("energy"), ax[1].set_ylabel("$\\min T$, $\\max T$"), ax[2].set_ylabel("change of $H$")
    ax[2].set_ylim(1e-17, 1e-12)
    for a in ax:
        a.set_xlabel("$t$"), a.legend(fontsize=7)
    fig.tight_layout()
    save(fig, "equilibrium")


def weights():
    d = {}
    for line in (DATA / "metric_weights_smooth.txt").read_text().splitlines():
        f = line.split()
        if f[0] == "0.5":
            for k, v in zip(f[2::2], f[3::2]):
                d.setdefault(k, []).append((int(f[1]), float(v)))
    fig, a = plt.subplots(figsize=(4.6, 2.9))
    for (k, p), m, ls in zip(d.items(), "os^D", ("-", "--", ":", "-")):
        a.loglog(*zip(*p), marker=m, mfc="none", ls=ls, label=k)
    a.set_xlabel("cells"), a.set_ylabel("relative error of $D_t$"), a.legend(fontsize=8, loc="center right")
    a.set_xticks([16, 32, 64, 128, 256], ["16", "32", "64", "128", "256"]), a.set_xticks([], minor=True)
    save(fig, "weights")


if __name__ == "__main__":
    for f in (verification, dissipative, weights, convergence, walls, work, long):
        try:
            f()
        except FileNotFoundError as e:
            print("missing:", e.filename)
