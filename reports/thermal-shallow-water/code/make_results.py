#!/usr/bin/env python3
"""Tables and figures of the report and the slides from the data of `runs.py`.

    python make_results.py <data directory> <output directory>
"""
import csv
import math
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

import growth

DATA, OUT = pathlib.Path(sys.argv[1]), pathlib.Path(sys.argv[2])
OUT.mkdir(parents=True, exist_ok=True)
GRIDS = ["periodic", "stretched", "channel", "box", "stretched box", "annulus"]
S0 = 9.80616
COLORS = {"curl-form": "#0072B2", "lie-poisson": "#D55E00"}


def read(stage):
    with open(DATA / f"{stage}.csv") as f:
        return list(csv.DictReader(f))


def num(r, key):
    return float(r[key]) if r and r.get(key) not in (None, "") else math.nan


def tex(x, digits=0):
    """A number as 3\\cdot10^{-5}; below 1e-12 in bold, as round-off."""
    if math.isnan(x):
        return "--"
    if x == 0:
        return r"\exact{0}"
    m, e = f"{x:.{digits}e}".split("e")
    s = rf"{m}\cdot10^{{{int(e)}}}" if int(e) not in (0,) else m
    return rf"\exact{{{s}}}" if abs(x) < 1e-12 else f"${s}$"


def write(name, text):
    (OUT / name).write_text(text)


def table(name, columns, head, rows):
    write(name, "\n".join([rf"\begin{{tabular}}{{@{{}}{columns}@{{}}}}", r"\toprule", head + r" \\", r"\midrule",
                           *(r if r == r"\midrule" else r + r" \\" for r in rows), r"\bottomrule", r"\end{tabular}", ""]))


runs = read("properties")
ok = {(r["problem"], r["scheme"], r["grid"], r["integrator"]): r for r in runs if r["status"] == "ok"}
get = lambda problem, scheme, grid="periodic", integrator="ssprk3": ok.get((problem, scheme, grid, integrator))
EXCEPT = ["CF depth centred, buoyancy weno5", "LP S weno3"]   # h and S with different schemes
schemes = sorted(dict.fromkeys(r["scheme"] for r in runs), key=lambda s: s in EXCEPT)


def spread(r):
    """The width of the range of S / h where the buoyancy is uniform, relative."""
    return (num(r, "max_buoyancy") - num(r, "min_buoyancy")) / S0


# Every scheme on the periodic box ----------------------------------------------------------------------------------

def label(s):
    s = s.split(" ", 1)[1]
    return s.replace("transport, q", ", q").replace(" ,", ",").replace("lie ", r"\texttt{lie}: ").replace("K ", "$K$ ").replace("q ", "$q$ ").replace("f ", "$f$ ").replace(" h and S", " $h$ and $S$") \
        .replace("h and S", "$h$ and $S$").replace("S weno3", "$S$ weno3").replace("m centred", "$m$ centred").replace("_", r"\_")


for form, short in (("curl-form", "cf"), ("lie-poisson", "lp")):
    rows = []
    for s in schemes:
        if not s.startswith(short.upper()):
            continue
        patch = get("sharp patch", s)
        over = max(num(patch, "max_buoyancy") - num(patch, "max_buoyancy_0"), num(patch, "min_buoyancy_0") - num(patch, "min_buoyancy"), 0) / (0.2 * S0)
        rows.append(" & ".join([label(s), tex(num(get("vortices", s, integrator="converged sweeps"), "energy")), tex(spread(get("uniform buoyancy", s))),
                                tex(num(get("lake a", s), "speed")), tex(num(get("lake b", s), "speed")), tex(num(get("lake c", s), "speed")),
                                tex(num(get("carried vortex", s), "momentum")), tex(num(get("vortices", s), "buoyancy_variance")),
                                tex(num(get("vortices", s), "potential_enstrophy")), f"{100 * over:.1f}" if over > 1e-9 else r"\exact{0}"]))
    table(f"schemes-{short}.tex", "l" + "r" * 9,
          r"Scheme & energy & uniform $s$ & lake a & lake b & lake c & momentum & $\sum S^2/h$ & $\sum q^2h$ & over, \%", rows)


# The worst value of every property on every grid -------------------------------------------------------------------

def worst(form, grid, problem, key, integrator="ssprk3", skip=()):
    v = [spread(r) if key == "spread" else num(r, key) for (p, s, g, i), r in ok.items()
         if p == problem and g == grid and i == integrator and r["form"] == form and s not in skip]
    v = [x for x in v if not math.isnan(x)]
    return max(v) if v else math.nan


ROWS = [("mass $\\sum h$", "vortices", "mass_h", "ssprk3"), ("buoyancy $\\sum S$", "vortices", "mass_S", "ssprk3"),
        ("energy, converged steps", "vortices", "energy", "converged sweeps"),
        ("total vorticity, uniform $s$", "uniform buoyancy", "vorticity_change", "ssprk3"), ("total vorticity, varying $s$", "vortices", "vorticity_change", "ssprk3"),
        ("circulation of a wall less its source", "vortices", "wall_circulation", "converged sweeps"),
        ("uniform buoyancy stays uniform", "uniform buoyancy", "spread", "ssprk3"),
        ("lake a: speed, m/s", "lake a", "speed", "ssprk3"), ("lake b: speed, m/s", "lake b", "speed", "ssprk3"), ("lake c: speed, m/s", "lake c", "speed", "ssprk3"),
        ("uniform flow: change of $h$", "uniform flow", "error_h", "ssprk3"), ("carried vortex: momentum", "carried vortex", "momentum", "ssprk3")]
for form, short in (("curl-form", "cf"), ("lie-poisson", "lp")):
    rows = []
    for name, problem, key, integrator in ROWS:
        v = [worst(form, g, problem, key, integrator, EXCEPT) for g in GRIDS]
        if not all(math.isnan(x) for x in v):
            rows.append(" & ".join([name, *map(tex, v)]))
    table(f"grids-{short}.tex", "l" + "r" * len(GRIDS), " & ".join(["", *GRIDS]), rows)


# Time integrators ---------------------------------------------------------------------------------------------------

steps = [r for r in read("integrators") if r["status"] == "ok"]
at = {(r["scheme"], r["integrator"], r["grid"], r["cfl"]): r for r in steps}
names = list(dict.fromkeys(r["integrator"] for r in steps))
rows = []
for i in names:
    cells = [i]
    for s in ("CF baseline", "LP baseline"):
        r = at.get((s, i, "periodic", ""))
        it = num(r, "iterations")
        cells += [tex(num(r, "energy")), tex(num(r, "energy_closure")), tex(num(r, "vorticity_change")), "--" if math.isnan(it) else f"{it:.0f}"]
    rows.append(" & ".join(cells))
table("integrators.tex", "l" + "r" * 8, r"& \multicolumn{4}{c}{curl form} & \multicolumn{4}{c}{Lie--Poisson} \\ Step & energy & closure & vorticity & it. & energy & closure & vorticity & it.", rows)

fig, ax = plt.subplots(figsize=(4.6, 3.5))
style = {"ssprk3": "o-", "ssprk104": "s--", "rk4": "^:"}
orders = {}
for s in ("CF baseline", "LP baseline"):
    for i, m in style.items():
        x = [0.4, 0.2, 0.1]
        y = [num(at.get((s, i, "periodic", c)), "energy") for c in ("", "0.2", "0.1")]
        orders[s, i] = math.log2(y[1] / y[2])
        ax.loglog(x, y, m, color=COLORS["curl-form" if s.startswith("CF") else "lie-poisson"], label=f"{s[:2]} {i}", markersize=4, linewidth=1.3)
ax.set_xticks([0.1, 0.2, 0.4], ["0.1", "0.2", "0.4"])
ax.minorticks_off()
ax.set_xlabel("Courant number")
ax.set_ylabel("relative change of the energy")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="0.9")
fig.legend(*ax.get_legend_handles_labels(), frameon=False, fontsize=7, ncol=2, loc="upper center")
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig(OUT / "energy-steps.pdf")
write("energy-orders.tex", ", ".join(f"{orders['CF baseline', i]:.1f} and {orders['LP baseline', i]:.1f} for \\texttt{{{i}}}" for i in style))


# Limiters -----------------------------------------------------------------------------------------------------------

rows = []
low, high = S0, 1.2 * S0
for r in read("limiters"):
    if r["status"] != "ok" or r["problem"] != "sharp patch":
        continue
    bound = r["limiter"].split("/")[1]
    out = max(num(r, "max_buoyancy") - high, low - num(r, "min_buoyancy"), 0) / (high - low)
    rows.append((r["scheme"], r["integrator"], bound, out, num(r, "energy")))
bounds = ["positive", "local", "global"]
lines = []
last = None
SCHEMES = ["CF baseline", "CF lie weno5", "LP baseline"]
STEPS = ["ssprk3", "ssprk43", "ssprk104", "ssprk3, closed", "3 sweeps, closed", "converged sweeps"]
for s, i in sorted(dict.fromkeys((r[0], r[1]) for r in rows), key=lambda k: (SCHEMES.index(k[0]), STEPS.index(k[1]))):
    if last and s != last:
        lines.append(r"\midrule")
    row = {r[2]: r for r in rows if r[0] == s and r[1] == i}
    lines.append(" & ".join([s.replace("lie", r"\texttt{lie}") if s != last else "", i,
                             *((f"{100 * row[b][3]:.1f}" if row[b][3] > 1e-9 else r"\exact{0}") if b in row else "failed" for b in bounds),
                             tex(max(row[b][4] for b in row))]))
    last = s
table("limiters.tex", "ll" + "r" * 4, r"& Step & positive & local & global & energy", lines)


# Numbers of the text --------------------------------------------------------------------------------------------------

facts = {"runs": sum(len(read(s)) for s in ("properties", "integrators", "limiters", "ranks")), "schemes": len(schemes),
         "schemesCf": sum(s.startswith("CF") for s in schemes), "schemesLp": sum(s.startswith("LP") for s in schemes),
         "failed": sum(r["status"] != "ok" for s in ("properties", "integrators", "limiters", "ranks") for r in read(s))}
one, four = {}, {}
for r in read("ranks"):
    (one if r["ranks"] == "1" else four)[r["name"]] = r
gap = 0.0
for n, r in four.items():
    for k in ("speed", "kinetic_energy", "min_h", "max_buoyancy", "buoyancy_variance", "potential_enstrophy"):
        a, b = num(one[n], k), num(r, k)
        scale = 1 if k in ("buoyancy_variance", "potential_enstrophy") else abs(a)
        if scale and not math.isnan(a):
            gap = max(gap, abs(a - b) / scale)
facts["rankRuns"] = len(four)
write("facts.tex", "".join(rf"\newcommand{{\fact{k[0].upper() + k[1:]}}}{{{v}}}" + "\n" for k, v in facts.items()) + rf"\newcommand{{\factRankGap}}{{{tex(gap)}}}" + "\n")
print(facts, gap, orders)


# Growth rates (stage 2) -------------------------------------------------------------------------------------------------

def rates(stage, *columns):
    """The largest growth over the runs that share the scheme and @p columns."""
    best = {}
    for r in read(f"growth-{stage}"):
        key = (r["scheme"], *(float(r[c]) if c != "flow" else r[c] for c in columns))
        best[key] = max(best.get(key, -math.inf), num(r, "growth") if r["status"] == "ok" else math.nan)
    return best


def rate(x):
    """A growth rate in units of U / L with two digits; small ones as a power of ten, zero below 1e-5."""
    if math.isnan(x):
        return "--"
    if x < 1e-5:
        return "0"
    return f"{x:.0f}" if x >= 9.95 else f"{x:.1f}" if x >= 0.995 else f"{x:.2f}" if x >= 0.00995 else f"{x:.0e}".replace("e-0", r"\,e--")


growing = rates("jet", "c", "cells")
SPEEDS, CELLS = [5.0, 1.0, 0.3, 0.1], [16, 32, 48]
growing_schemes = list(dict.fromkeys(k[0] for k in growing))
order = {s: (list(growth.KINETIC).index(s[3:].split(",")[0]) if s.startswith("CF") else 9, i) for i, s in enumerate(growth.SCHEMES)}
growing_schemes.sort(key=order.get)
for short in ("CF", "LP"):
    rows = []
    last = None
    balanced = False
    for s in (s for s in growing_schemes if s.startswith(short)):
        name = s[3:]
        if short == "CF":
            energy, name = name.split(", ", 1)
            if last and energy != last:
                rows.append(r"\midrule")
            name = f"{energy if energy != last else ''} & " + name.replace("h S ", "$h,S$ ").replace("q ", "$q$ ").replace("h centered", "$h$ centered").replace("S mean", "$S$ mean").replace("lie", r"\texttt{lie}")
            last = energy
        else:
            name = name.replace("h S ", "$h,S$ ").replace("m ", "$m$ ")
        if short == "LP" and "balanced" in name and not balanced:
            rows.append(r"\midrule")
        balanced = "balanced" in name
        rows.append(" & ".join([name, *(rate(growing.get((s, c, n), math.nan)) for c in SPEEDS for n in CELLS)]))
    lead = 2 if short == "CF" else 1
    head = "&" * lead + " & ".join(rf"\multicolumn{{3}}{{c}}{{$c/U={c:g}$}}" for c in SPEEDS) + r" \\ " + ("$K$ & " if lead == 2 else "") + "Scheme & " + " & ".join(["16 & 32 & 48"] * 4)
    table(f"growth-{short.lower()}.tex", "l" * lead + "rrr" * 4, head, rows)

calm = rates("uniform", "c", "flow")
loud = sorted(((v, k) for k, v in calm.items() if v > 1e-9), reverse=True)
write("growth-uniform.tex", "\n".join([r"\begin{tabular}{@{}lrrrr@{}}", r"\toprule", r"& \multicolumn{2}{c}{$c/U=1$} & \multicolumn{2}{c}{$c/U=0.1$} \\ Scheme & along $x$ & diagonal & along $x$ & diagonal \\", r"\midrule",
    *(s.replace("h S ", "$h,S$ ").replace(" m ", " $m$ ") + " & " + " & ".join(rate(calm[s, c, f]) for c in (1.0, 0.1) for f in ("uniform", "uniform, diagonal")) + r" \\"
      for s in sorted({k[0] for _, k in loud}, key=order.get)), r"\bottomrule", r"\end{tabular}", ""]))

fig, ax = plt.subplots(figsize=(5.4, 3.5))
for s, name, color, line in (("CF combinatorial, q centered", "CF, centred", "#0072B2", "o-"), ("CF hollingsworth 1/4, q centered", "CF, centred, hollingsworth 1/4", "#56B4E9", "s-"),
                             ("CF combinatorial, h S weno5, q weno5", "CF, WENO5", "#009E73", "^-"), ("LP centered", "LP, centred", "#D55E00", "o--"), ("LP weno5", "LP, WENO5", "#E69F00", "^--"),
                             ("LP centered, balanced", "LP, centred, balanced Coriolis", "#CC79A7", "o:")):
    ax.loglog(SPEEDS, [max(growing.get((s, c, 32), math.nan), 1e-5) for c in SPEEDS], line, color=color, label=name, markersize=4.5, linewidth=1.4)
ax.set_xticks(SPEEDS, [f"{c:g}" for c in SPEEDS])
ax.minorticks_off()
ax.set_xlabel("wave speed over flow speed, $c/U$")
ax.set_ylabel("growth rate, $U/L$")
ax.spines[["top", "right"]].set_visible(False)
ax.grid(axis="y", color="0.9")
fig.legend(*ax.get_legend_handles_labels(), frameon=False, fontsize=7, ncol=2, loc="upper center")
fig.tight_layout(rect=(0, 0, 1, 0.84))
fig.savefig(OUT / "growth.pdf")
count = sum(len(read(f"growth-{s}")) for s in ("jet", "uniform"))
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factGrowthRuns}}{{{count}}}" + "\n" + rf"\newcommand{{\factGrowthSchemes}}{{{len(growing_schemes)}}}" + "\n")
print(count, [(round(v, 2), k) for v, k in loud])


# The two Coriolis forces of LP --------------------------------------------------------------------------------------------

coriolis = read("coriolis")
jet = {(r["scheme"], r["force"], r["grid"], int(r["cells"])): r for r in coriolis if r["kind"] == "jet"}
table("coriolis.tex", "llrrrrrrrr", r"& & \multicolumn{4}{c}{error of $m$ in $10^{-3}$} & \multicolumn{4}{c}{error of $h$ in $10^{-4}$} \\ "
      r"& & \multicolumn{2}{c}{pointwise} & \multicolumn{2}{c}{balanced} & \multicolumn{2}{c}{pointwise} & \multicolumn{2}{c}{balanced} \\ "
      "Face values & Grid & " + " & ".join(["$16^2$ & $32^2$"] * 4),
      [" & ".join([("centred" if s == "centered" else "WENO5") if g == "periodic" else "", g, *(f"{num(jet[s, force, g, n], f'error_{v}') * unit:.1f}" for v, unit in (("m", 1e3), ("h", 1e4)) for force in ("pointwise", "balanced") for n in (16, 32))])
       for s in ("centered", "weno5") for g in ("periodic", "stretched", "channel")])
kept = [r for r in coriolis if r["kind"] == "conservation"]
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factBalancedEnergy}}{{{tex(max(num(r, 'energy') for r in kept))}}}" + "\n" + rf"\newcommand{{\factBalancedMass}}{{{tex(max(num(r, 'mass') for r in kept))}}}" + "\n")
print(len(kept), "runs with the balanced force, failed:", sum(r["status"] != "ok" for r in coriolis))
