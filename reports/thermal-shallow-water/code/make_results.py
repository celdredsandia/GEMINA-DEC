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
import numpy as np

import accuracy
import cost
import grids
import growth
import openings
import stars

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

MEANS = r"$\hatv m=\mean h\,\mean u$"   # the face value of the momentum with face_means: gibbs-duhem


def label(s):
    s = s.split(" ", 1)[1].replace("momentum of the means", MEANS)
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

damped = {**{(*k, 0.0): v for k, v in growing.items()}, **rates("viscosity", "c", "cells", "nu")}
VISCOSITIES = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2]
rows = []
for s in growth.DAMPED:
    for i, c in enumerate((5.0, 1.0, 0.3)):
        name = s.replace("CF combinatorial, h S weno5, q weno5", "CF WENO5").replace("weno5", "WENO5").replace("h S ", "$h,S$ ").replace(", m ", ", $m$ ").replace("order 4 velocity", "$u$ order 4").replace(", balanced", "")
        rows.append(" & ".join([name if not i else "", f"{c:g}", *(rate(damped[s, c, n, v]) for n in (16, 32) for v in VISCOSITIES)]))
    rows.append(r"\midrule")
table("growth-viscosity.tex", "lr" + "r" * 12, r"& & \multicolumn{6}{c}{$16^2$ cells, $\nu/UL$ in $10^{-4}$} & \multicolumn{6}{c}{$32^2$ cells} \\ Scheme & $c/U$ & " + " & ".join([f"{1e4 * v:g}" for v in VISCOSITIES] * 2), rows[:-1])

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
count = sum(len(read(f"growth-{s}")) for s in ("jet", "uniform", "viscosity"))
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


# Accuracy (stage 3) ------------------------------------------------------------------------------------------------------

exact = {(r["problem"], r["scheme"], int(r["cells"])): r for r in read("accuracy-exact") + read("accuracy-finalists") if r["status"] == "ok"}
double = {k[1:]: r for k, r in exact.items() if k[0] == "double vortex"} | {(r["scheme"], int(r["cells"])): r for r in read("accuracy-nonlinear") if r["status"] == "ok"}
long = {(r["problem"], r["scheme"]): r for r in read("accuracy-long") if r["status"] == "ok"}


def label(s):
    s = s[3:].replace("h S ", "$h,S$ ").replace(", m ", ", $m$ ").replace(" q ", " $q$ ").replace(" K ", " $K$ ").replace(" S ", " $S$ ").replace(" f ", " $f$ ")
    return s.replace("momentum of the means", MEANS).replace("weno", "WENO").replace("-z", "-Z").replace("teno6", "TENO6").replace("mp5", "MP5").replace("ppm", "PPM").replace("lie ", r"\texttt{lie} ").replace("order 4 velocity", "$u$ order 4").replace("hollingsworth", "holl.").replace("S/h", "$S/h$")


def short(x, unit, digits=1):
    return "--" if math.isnan(x) else f"{x * unit:.{digits}f}" if x * unit < 99.5 else f"{x * unit:.0f}"


for form in ("CF", "LP"):
    mine = [s for s in accuracy.SCHEMES if s.startswith(form)]
    table(f"accuracy-{form.lower()}.tex", "l" + "r" * 10, r"& \multicolumn{2}{c}{jet} & \multicolumn{2}{c}{diagonal jet} & \multicolumn{2}{c}{vortex} & \multicolumn{2}{c}{carried vortex} & patch & 2 days \\ "
          r"Scheme & $S$ & $u$ & $S$ & $u$ & $S$ & $u$ & $S$ & $u$ & $S$ & $S$",
          [" & ".join([label(s), *(short(num(exact.get((p, s, 64)), k), 1e5 if k == "error_S" else 1e4) for p in ("jet", "diagonal jet", "vortex", "carried vortex") for k in ("error_S", "error_u")),
                       short(num(exact.get(("smooth patch", s, 64)), "error_S"), 1e4), short(num(double.get((s, 64)), "end_S"), 1e2)]) for s in mine])

    def share(r, k):
        x = num(r, k)
        return "--" if math.isnan(x) else f"{100 * x:.1f}" if x >= 0.00095 else f"{100 * x:.2f}" if x >= 5e-5 else "0"

    def beyond(r):   # how far the buoyancy leaves its first range, relative to the size of the range
        if not r:
            return "--"
        a, b = num(r, "min_buoyancy_0"), num(r, "max_buoyancy_0")
        x = max(a - num(r, "min_buoyancy"), num(r, "max_buoyancy") - b, 0) / (b - a)
        return f"{100 * x:.1f}" if x >= 5e-4 else "0"
    table(f"long-{form.lower()}.tex", "l" + "r" * 7, r"& \multicolumn{4}{c}{double vortex, 20 days, $48^2$} & \multicolumn{3}{c}{thermal instability, $64^2$} \\ "
          r"Scheme & noise $s$ & noise $\zeta$ & beyond & enstrophy & noise $s$ & noise $\zeta$ & beyond",
          [" & ".join([label(s), *(x for p in ("double vortex, 20 days", "thermal instability") for r in [long.get((p, s))] for x in
                                   [share(r, "noise_buoyancy"), share(r, "noise_vorticity"), beyond(r), *([short(num(r, "enstrophy"), 1e2)] if "days" in p else [])])]) for s in mine])

table("finalists.tex", "l" + "rrr" * 3 + "r", r"& \multicolumn{3}{c}{double vortex, 2 days} & \multicolumn{3}{c}{carried vortex, $S$} & \multicolumn{3}{c}{smooth patch, $S$} & seconds \\ "
      "Scheme & " + " & ".join(["32 & 64 & 128"] * 3) + " & 128",
      [" & ".join([s[:3] + label(s), *(short(num(double.get((s, n)), "end_S"), 1e2) for n in (32, 64, 128)), *(short(num(exact.get(("carried vortex", s, n)), "error_S"), 1e5) for n in (32, 64, 128)),
                   *(short(num(exact.get(("smooth patch", s, n)), "error_S"), 1e4) for n in (32, 64, 128)), short(num(double.get((s, 128)), "seconds"), 1, 0)]) for s in accuracy.FINALISTS])

fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.0))
for s, name, color, line in (("CF centred, q weno5", "CF, $h,S$ centred", "#56B4E9", "s-"), ("CF weno5, q weno5", "CF, WENO5", "#0072B2", "o-"), ("CF lie weno7-z, q weno5", "CF, lie WENO7-Z", "#009E73", "^-"),
                             ("LP weno5", "LP, WENO5, balanced", "#E69F00", "s--"), ("LP weno5, order 4 velocity, pointwise", "LP, WENO5, $u$ order 4", "#D55E00", "o--"), ("LP weno7-z, order 4 velocity, pointwise", "LP, WENO7-Z, $u$ order 4", "#CC79A7", "^--")):
    for ax, source, key in ((axes[0], double, "end_S"), (axes[1], {k[1:]: r for k, r in exact.items() if k[0] == "smooth patch"}, "error_S")):
        ax.loglog([32, 64, 128], [num(source.get((s, n)), key) for n in (32, 64, 128)], line, color=color, label=name, markersize=4, linewidth=1.3)
for ax, title in zip(axes, ("Double vortex, 2 days", "Smooth buoyancy patch")):
    ax.set_xticks([32, 64, 128], ["32", "64", "128"])
    ax.minorticks_off()
    ax.set_xlabel("cells along an axis")
    ax.set_title(title, fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="0.9")
axes[0].set_ylabel("error of $S$")
fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=7, ncol=3, loc="upper center")
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig(OUT / "accuracy.pdf")
stage3 = [r for k in ("exact", "nonlinear", "long", "finalists") for r in read(f"accuracy-{k}")]
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factAccuracyRuns}}{{{len(stage3)}}}" + "\n" + rf"\newcommand{{\factAccuracySchemes}}{{{len({r['scheme'] for r in stage3})}}}" + "\n")
print(len(stage3), "accuracy runs, failed:", [r["name"] for r in stage3 if r["status"] != "ok"])


# Other grids and thin layers (stage 4) -------------------------------------------------------------------------------------

grid_runs = {k: read(f"grids-{k}") for k in ("exact", "nonlinear", "steps", "thin")}


def keyed(rows, *more):
    return {(r["problem"], r["grid"], r["scheme"], int(r["cells"]), *(r[c] for c in more)): r for r in rows}


def named(s):
    return s[:3] + label(s).replace("velocity gradient", "grad.").replace("mixing ratios", "ratios")


def grid_table(name, columns, head, rows, cells=64):
    """One line per scheme; a column is (problem, grid, quantity, unit)."""
    lines = []
    for i, s in enumerate(rows):
        if i and s[:2] != rows[i - 1][:2]:
            lines.append(r"\midrule")
        lines.append(" & ".join([named(s), *(short(num(found.get((q, g, s, cells)), k), u) for q, g, k, u in columns)]))
    table(name, "l" + "r" * len(columns), head, lines)


found = keyed(grid_runs["exact"] + grid_runs["nonlinear"])
flat = [s for s in grids.SCHEMES if s in grids.schemes("stretched") and "gradient" not in s]
walled = grids.schemes("channel")
S5, U4 = ("error_S", 1e5), ("error_u", 1e4)
pairs = " & ".join([r"$S$ & $u$"] * 4)
grid_table("grids-stretched.tex", [(q, "stretched", *k) for q in ("jet", "diagonal jet", "vortex", "carried vortex") for k in (S5, U4)] + [("smooth patch", "stretched", "error_S", 1e4), ("double vortex", "stretched", "end_S", 1e2)],
           r"& \multicolumn{2}{c}{jet} & \multicolumn{2}{c}{diagonal jet} & \multicolumn{2}{c}{vortex} & \multicolumn{2}{c}{carried vortex} & patch & 2 days \\ Scheme & " + pairs + " & $S$ & $S$", flat)
grid_table("grids-walls.tex", [(q, g, k, u * scale) for q, g, scale in (("jet", "channel", 1), ("wall jet", "channel", 100), ("wall jet", "stretched channel", 1), ("vortex", "box", 1), ("round vortex", "annulus", 10)) for k, u in (S5, U4)],
           r"& \multicolumn{4}{c}{channel} & \multicolumn{2}{c}{stretched ch.} & \multicolumn{2}{c}{box} & \multicolumn{2}{c}{annulus} \\ "
           r"& \multicolumn{2}{c}{sine jet} & \multicolumn{2}{c}{uniform jet} & \multicolumn{2}{c}{uniform jet} & \multicolumn{2}{c}{vortex} & \multicolumn{2}{c}{vortex} \\ Scheme & " + pairs + " & $S$ & $u$", walled)
places = (("double vortex", "box"), ("double vortex", "stretched box"), ("disturbed vortex", "annulus"))
rows = []
for i, s in enumerate(s for s in walled if "dual" not in s):
    if s.startswith("LP") and not any(r"\midrule" in r for r in rows):
        rows.append(r"\midrule")
    rows.append(" & ".join([named(s), *(short(num(found.get((q, g, s, n)), k), 1e2, 2) for q, g in places for k in ("end_S", "inner_S") for n in (32, 64))]))
table("grids-nonlinear.tex", "l" + "r" * 12, " & ".join(["", *(rf"\multicolumn{{4}}{{c}}{{{n}}}" for n in ("box", "stretched box", "annulus"))]) + r" \\ " + " & ".join(["", *[r"\multicolumn{2}{c}{all} & \multicolumn{2}{c}{inner}"] * 3])
      + r" \\ Scheme & " + " & ".join(["32 & 64"] * 6), rows)

stepped = keyed(grid_runs["steps"], "integrator", "cfl")
rows = []
for q, g in (("double vortex", "stretched"), ("double vortex", "box"), ("disturbed vortex", "annulus")):
    for s in dict.fromkeys(r["scheme"] for r in grid_runs["steps"] if (r["problem"], r["grid"]) == (q, g)):
        rows.append(r"\midrule") if rows and "CF lie" in s else None
        for i, step in enumerate(s for s in grids.STEPS if g != "annulus" or s != "converged sweeps"):
            two = [stepped.get((q, g, s, 64, step, c)) for c in ("0.4", "0.8")]
            rows.append(" & ".join([g if not i and "CF lie" in s else "", named(s) if not i else "", step, *(short(num(r, "end_S"), 1e2, 2) if r and r["status"] == "ok" else "--" for r in two), *(tex(num(r, "energy")) if r and r["status"] == "ok" else "--" for r in two)]))
table("grids-steps.tex", "lll" + "rr" * 2, r"& & & \multicolumn{2}{c}{error of $S$, \%} & \multicolumn{2}{c}{energy} \\ Grid & Scheme & Step & 0.4 & 0.8 & 0.4 & 0.8", rows)

slow = keyed(grid_runs["thin"])
thin = [s for s in grids.SCHEMES if s in {r["scheme"] for r in grid_runs["thin"]}]


def thin_entries(s):
    for n in (32, 64):
        r = slow.get(("thin jet", "periodic", s, n))
        yield "failed" if r and r["status"] != "ok" else short(num(r, "error_h"), 1e2, 2)
    for q in ("thin vortex, c/U = 1", "thin vortex, c/U = 0.5"):
        r = slow.get((q, "periodic", s, 64))
        yield from (("failed", "", "") if r and r["status"] != "ok" else (share(r, "noise_h"), share(r, "noise_buoyancy"), share(r, "noise_vorticity")))
    r = slow.get(("thin vortex, c/U = 0.5", "box", s, 64))
    yield "failed" if r and r["status"] != "ok" else share(r, "noise_vorticity")


table("grids-thin.tex", "l" + "r" * 9, r"& \multicolumn{2}{c}{jet, 0.1} & \multicolumn{3}{c}{vortex, 1} & \multicolumn{3}{c}{vortex, 0.5} & box, 0.5 \\ Scheme & 32 & 64 & $h$ & $s$ & $\zeta$ & $h$ & $s$ & $\zeta$ & $\zeta$",
      [x for i, s in enumerate(thin) for x in ([r"\midrule"] if i and s[:2] != thin[i - 1][:2] else []) + [" & ".join([named(s), *thin_entries(s)])]])
apart = np.load(DATA / "grids-reference.npz")
stage4 = [r for k in grid_runs.values() for r in k]
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factGridRuns}}{{{len(stage4)}}}" + "\n" + rf"\newcommand{{\factGridFailed}}{{{sum(r['status'] != 'ok' for r in stage4)}}}" + "\n")
print(len(stage4), "runs on other grids, failed:", [r["name"] for r in stage4 if r["status"] != "ok"], {k: round(float(apart[k]), 4) for k in apart if k.startswith("apart")})


# Hodge stars and bent grids ------------------------------------------------------------------------------------------------------

star_runs = read("stars")
star_found = {(r["problem"], r["grid"], r["scheme"].replace(", dual cells", ""), int(r["cells"])): r for r in star_runs if float(r["cfl"]) == 0.4}


def star_table(name, rows, columns, head, cells=64):
    lines = []
    for i, s in enumerate(rows):
        lines += [r"\midrule"] if i and s[:2] != rows[i - 1][:2] else []
        lines.append(" & ".join([named(s).replace("densities", "$h$, $S$:"), *(short(num(star_found.get((q, g, s, cells)), k), u) for q, g, k, u in columns)]))
    table(name, "l" + "r" * len(columns), head, lines)


star_rows = [s for s in stars.SCHEMES if not any(k in s for k in ("K blended", "K metric", "collocation 6", "densities galerkin 2"))]
star_table("stars.tex", star_rows, [(q, g, *k) for g in ("periodic", "wavy 0.05") for q, *k in (("jet", *U4), ("vortex", *U4), ("vortex", *S5), ("carried vortex", *S5), ("double vortex", "end_S", 1e2))],
           r"& \multicolumn{5}{c}{uniform} & \multicolumn{5}{c}{wavy, 0.05} \\ " + " & ".join(["", *[r"jet & \multicolumn{2}{c}{vortex} & carried & 2 days"] * 2]) + r" \\ Star & " + " & ".join(["$u$ & $u$ & $S$ & $S$ & $S$"] * 2))
star_table("stars-walls.tex", star_rows, [("vortex", g, *k) for g in ("wavy 0.1", "box", "wavy 0.05 box", "wavy 0.1 box") for k in (U4, S5)] + [("double vortex", g, "end_S", 1e2) for g in ("stretched", "box")],
           r"& \multicolumn{2}{c}{wavy, 0.1} & \multicolumn{2}{c}{box} & \multicolumn{2}{c}{wavy box, 0.05} & \multicolumn{2}{c}{wavy box, 0.1} & stretched & box \\ Star & " + " & ".join(["$u$ & $S$"] * 4 + ["2 days"] * 2))
star_orders = {k: math.log2(num(star_found[(*k, 32)], "error_S") / num(r, "error_S")) for (*k, n), r in star_found.items()
               for k in [tuple(k)] if n == 64 and k[0] != "double vortex" and r["status"] == "ok" and (*k, 32) in star_found and star_found[(*k, 32)]["status"] == "ok"}
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factStarRuns}}{{{len(star_runs)}}}" + "\n")
print(len(star_runs), "runs with Hodge stars, failed:", [r["name"] for r in star_runs if r["status"] != "ok" and float(r["cfl"]) == 0.4], "orders of S:", {k: round(v, 2) for k, v in sorted(star_orders.items(), key=lambda x: x[1])[:6]})

# Open sides --------------------------------------------------------------------------------------------------------------------

opened = {(r["problem"], r["scheme"], int(r["cells"])): r for r in read("openings")}
sound = {k: r for k, r in opened.items() if r["status"] == "ok" and max(num(r, "error_S") if r["error_S"] else 0, num(r, "left") / 10 if r["left"] else 0) < 1}   # the others grew without bound
plain = [q for q in openings.PROBLEMS if q.split(", ")[-1] not in openings.OTHER]
lines = []
for i, s in enumerate(openings.SCHEMES):
    lines += [r"\midrule"] if i and s.startswith("LP") and list(openings.SCHEMES)[i - 1].startswith("CF") else []
    cells = [short(num(sound.get((q, s, n)), "error_S"), 1e4, 2 if q.startswith("uniform") else 1) for q in plain if q != "hump" for n in (32, 64)]
    lines.append(" & ".join([named(s).replace("ratio", "$S/h$ WENO5"), *cells, *(short(num(sound.get(("hump", s, n)), "left"), 1, 2) for n in (32, 64))]))
table("openings.tex", "l" + "r" * 12, r"& \multicolumn{2}{c}{jet, inflow} & \multicolumn{2}{c}{jet, transm.} & \multicolumn{2}{c}{uniform flow} & \multicolumn{2}{c}{disc leaves} & \multicolumn{2}{c}{disc enters} & \multicolumn{2}{c}{hump, m} \\ Scheme & "
      + " & ".join(["32 & 64"] * 6), lines)
lines = []
for g in openings.OTHER:
    lines += [r"\midrule"] if lines else []
    for i, s in enumerate(x for x in openings.ELSEWHERE if g != "wavy" or x.startswith("LP")):
        cells = [short(num(sound.get((f"{q}, {g}", s, n)), "left" if q == "hump" else "error_S"), 1 if q == "hump" else 1e4, 2 if q == "hump" else 1)
                 for q in ("uniform flow", "disc leaves", "disc enters", "hump") for n in (32, 64)]
        lines.append(" & ".join([g if i == 0 else "", named(s).replace("ratio", "$S/h$ WENO5"), *cells]))
table("openings-grids.tex", "ll" + "r" * 8, r"& & \multicolumn{2}{c}{uniform flow} & \multicolumn{2}{c}{disc leaves} & \multicolumn{2}{c}{disc enters} & \multicolumn{2}{c}{hump, m} \\ Grid & Scheme & "
      + " & ".join(["32 & 64"] * 4), lines)
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factOpeningRuns}}{{{len(opened)}}}" + "\n")
    for name, key in (("Mass", "mass_budget"), ("Energy", "energy_budget")):
        f.write(rf"\newcommand{{\factOpening{name}}}{{{tex(max(abs(num(r, key)) for r in sound.values() if (num(r, "left") < 2 if r["left"] else r["problem"] == "hump" or num(r, "error_S") < 0.05)))}}}" + "\n")
print(len(opened), "runs with open sides, failed:", [r["name"] for k, r in opened.items() if k not in sound], "without bound included")


# Cost (stage 5) --------------------------------------------------------------------------------------------------------------

limits = cost.largest(DATA)
cost_error = {(r["grid"], r["scheme"], r["integrator"], int(r["cells"])): r for r in read("cost-errors")}
times = {}
for r in read("cost-times"):
    times.setdefault((r["grid"], r["scheme"], r["integrator"], int(r["cells"])), []).append(num(r, "seconds") / num(r, "steps"))


def curve(*key):
    """Seconds of a run of two days at 0.9 of the largest stable step, and its error, on 32, 64 and 128 cells along an axis."""
    rows = [cost_error[(*key, n)] for n in (32, 64, 128)]
    return np.array([[num(r, "steps") * min(times[(*key, n)]) for r, n in zip(rows, (32, 64, 128))], [num(r, "end_S") for r in rows]])


def time_to(key, error):
    """Seconds to reach an error, between the runs on a line in the logarithms, or a bound if the finest run does not reach it."""
    t, e = np.log(curve(*key))
    return f"$>${np.exp(t[-1]):.0f}" if e[-1] > np.log(error) else f"{np.exp(np.interp(-np.log(error), -e, t)):.1f}"


COST_ERROR = 0.05


def cost_lines(jobs, first):
    for k in jobs:
        (t, e) = curve(*k)
        yield " & ".join([*first(k), f"{limits[k]:.2f}", f"{1e3 * min(times[(*k, 128)]):.0f}", f"{t[2]:.1f}", *(f"{100 * x:.1f}" for x in e[1:]), time_to(k, COST_ERROR)])


cost_head = r"largest & ms per & seconds & \multicolumn{2}{c}{error of $S$, \%} & seconds \\ "
for grid in ("periodic", "box"):
    jobs = [(g, s, m) for g, s, m in cost.combinations() if g == grid and m == "ssprk3"]
    lines = list(cost_lines(jobs, lambda k: [named(k[1])]))
    lines.insert(next(i for i, k in enumerate(jobs) if k[1].startswith("LP")), r"\midrule")
    table(f"cost-{grid}.tex", "l" + "r" * 6, "& " + cost_head + r"Scheme & step & step, 128 & 128 & 64 & 128 & for 5\,\%", lines)
lines = []
for g, schemes in cost.COMPARED.items():
    for s in schemes:
        jobs = [k for k in cost.combinations() if k[:2] == (g, s)]
        lines += ([r"\midrule"] if lines else []) + list(cost_lines(jobs, lambda k: [g if k == jobs[0] else "", named(s) if k == jobs[0] else "", k[2].replace(", closed", "")]))
table("cost-steps.tex", "lll" + "r" * 6, "& & & " + cost_head + r"Grid & Scheme & Step & step & step, 128 & 128 & 64 & 128 & for 5\,\%", lines)

fig, axes = plt.subplots(1, 2, figsize=(6.3, 3.1), sharey=True)
for ax, grid, chosen in ((axes[0], "periodic", (("CF centred, q weno5", "CF, $h,S$ centred", "#56B4E9", "s-"), ("CF weno5, q weno5", "CF, WENO5", "#0072B2", "o-"), ("CF centred, S/h weno5, q weno5, star", "CF, $S/h$ WENO5, star", "#009E73", "^-"),
                                                ("LP weno5, balanced", "LP, WENO5, balanced", "#E69F00", "s--"), ("LP weno5, order 4 velocity, pointwise", "LP, WENO5, $u$ order 4", "#D55E00", "o--"),
                                                ("LP weno7-z, order 4 velocity, pointwise, star", "LP, WENO7-Z, $u$ order 4, star", "#CC79A7", "^--"))),
                         (axes[1], "box", (("CF centred, q weno5", "", "#56B4E9", "s-"), ("CF weno5, q weno5", "", "#0072B2", "o-"), ("LP weno5, balanced", "", "#E69F00", "s--"),
                                           ("LP weno5, order 4 velocity, pointwise", "", "#D55E00", "o--"), ("LP weno7-z, order 4 velocity, pointwise, star", "", "#CC79A7", "^--")))):
    for s, name, color, line in chosen:
        t, e = curve(grid, s, "ssprk3")
        ax.loglog(t, 100 * e, line, color=color, label=name, markersize=4, linewidth=1.3)
    ax.set_xlabel("seconds for two days, one core")
    ax.set_title("Periodic" if grid == "periodic" else "Box", fontsize=9)
    ax.spines[["top", "right"]].set_visible(False)
    ax.grid(axis="y", color="0.9")
    ax.set_yticks([1, 2, 5, 10, 20], ["1", "2", "5", "10", "20"])
    ax.minorticks_off()
axes[0].set_ylabel(r"error of $S$, %")
fig.legend(*axes[0].get_legend_handles_labels(), frameon=False, fontsize=7, ncol=3, loc="upper center")
fig.tight_layout(rect=(0, 0, 1, 0.86))
fig.savefig(OUT / "cost.pdf")

stage5 = [r for k in ("limits", "errors", "times", "ranks", "compile", "kernels-pernode", "kernels-compiled") for r in read(f"cost-{k}")]
with open(OUT / "facts.tex", "a") as f:
    f.write(rf"\newcommand{{\factCostRuns}}{{{len(stage5)}}}" + "\n")
lines, best = [], {}
for r in read("cost-ranks"):
    best.setdefault((r["scheme"], int(r["ranks"])), []).append(1e3 * num(r, "seconds") / num(r, "steps"))
for s in cost.COMPARED["periodic"][:3]:
    lines.append(" & ".join([named(s), *(f"{min(best[s, k]):.0f}" for k in (1, 2, 4)), f"{min(best[s, 1]) / min(best[s, 4]):.1f}"]))
table("cost-ranks.tex", "lrrrr", r"& \multicolumn{3}{c}{ms per step} & \\ Scheme & 1 & 2 & 4 & speed-up", lines)
lines = []
for grid, schemes in cost.FUSED.items():
    for s in schemes:
        two = [min(1e3 * num(r, "seconds") / num(r, "steps") for r in read(f"cost-kernels-{k}") if (r["grid"], r["scheme"]) == (grid, s) and r["repeat"] != "0") for k in ("pernode", "compiled")]
        lines += ([r"\midrule"] if lines and s == schemes[0] else []) + [" & ".join([grid if s == schemes[0] else "", named(s), *(f"{x:.0f}" for x in two)])]
table("cost-kernels.tex", "llrr", r"& & \multicolumn{2}{c}{ms per step} \\ Grid & Scheme & one per term & fused", lines)
spread = [max(v) / min(v) - 1 for v in times.values()]
print("cost: spread of the repeats, median and largest:", round(float(np.median(spread)), 3), round(max(spread), 3), "| first step with and without compiling:",
      [(r["scheme"], r["grid"], r["repeat"], r["seconds"]) for r in read("cost-compile")])
