"""Tables and figures of the advection report from the CSV files of kform_study.

python make_results.py <directory with *.csv> <directory with field files> <output directory>
"""
import csv
import glob
import math
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

runs, fields, out = sys.argv[1:4]
os.makedirs(out, exist_ok=True)

NAMES = {
    "centered": "Centred 2", "centered4": "Centred 4", "upwind": "Upwind", "weno3": "WENO3", "weno5": "WENO5",
    "weno:5:z:auto": "WENO5-Z", "weno:7:z:auto": "WENO7-Z", "teno:6:auto": "TENO6", "limited:mc": "MC",
    "limited:superbee": "Superbee", "mp5": "MP5", "ppm": "PPM", "weno:5:z:auto:bvd": "WENO5-Z + BVD",
    "limited:barth_jespersen": "Barth--Jespersen",
}
ORDER = ["upwind", "centered", "centered4", "weno3", "weno5", "weno:5:z:auto", "weno:7:z:auto", "teno:6:auto", "limited:mc",
         "limited:superbee", "mp5", "ppm", "weno:5:z:auto:bvd"]
# Fixed colours: one per scheme family member, the same in every figure (Okabe and Ito's palette).
STYLE = {
    "upwind": ("#999999", "o", "-"), "centered": ("#999999", "s", "--"), "weno5": ("#0072B2", "o", "-"),
    "weno:5:z:auto": ("#56B4E9", "s", "-"), "weno:7:z:auto": ("#009E73", "^", "-"), "teno:6:auto": ("#000000", "v", "-"),
    "limited:mc": ("#E69F00", "o", "--"), "limited:superbee": ("#D55E00", "D", "--"), "mp5": ("#CC79A7", "s", "--"),
    "weno:5:z:auto:bvd": ("#D55E00", "*", "-"),
}
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm", "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "savefig.bbox": "tight", "lines.markersize": 4})


def base(spec):
    return spec.split("/")[0]


def rows(prefix):
    for f in sorted(glob.glob(os.path.join(runs, prefix + "*.csv"))):
        with open(f) as fh:
            yield from csv.DictReader(line for line in fh if "," in line)


def num(x, digits=1):
    """A number in TeX: 1.2e-3 as 1.2(-3)."""
    if x is None or not math.isfinite(x):
        return "--"
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)) + 1e-12)
    m = x / 10**e
    if round(m, digits) >= 10:
        m, e = m / 10, e + 1
    return f"{m:.{digits}f}\\,({e})"


def fix(x, d=3):
    if x is None or not math.isfinite(x):
        return "--"
    return f"{x:.{d}f}" if abs(x) < 100 else num(x, 0)


def write(name, spec, head, body, group=None):
    with open(os.path.join(out, name + ".tex"), "w") as f:
        f.write(f"\\begin{{tabular}}{{{spec}}}\n\\toprule\n")
        if group:
            f.write(group + "\n")
        f.write(" & ".join(head) + " \\\\\n\\midrule\n")
        for r in body:
            f.write((r if isinstance(r, str) else " & ".join(r) + " \\\\") + "\n")
        f.write("\\bottomrule\n\\end{tabular}\n")


# ---- The operator ------------------------------------------------------------------------------------------------
op = {}
for r in rows("op-"):
    if r["max"] != "refused":
        op[r["grid"], base(r["scheme"]) + "".join("/" + t for t in ("geo", "vec") if t in r["scheme"].split("/")), int(r["k"]), r["case"], int(r["N"])] = {
            c: float(r[c]) for c in ("max", "l1", "max_interior", "l1_interior", "constant")}


def rate(g, s, k, case, what, N=128):
    a, b = op.get((g, s, k, case, N // 2)), op.get((g, s, k, case, N))
    if not a or not b or a[what] == 0 or b[what] == 0:
        return float("nan")
    return math.log2(a[what] / b[what])


schemes = [s for s in ORDER if ("box", s, 0, "straight-primal", 128) in op]
P, D, T = "straight-primal", "straight-dual", "twisted-primal"
write("order-box", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$k=0$", "$k=1$", "$k=2$"] * 2,
      [[NAMES[s]] + [num(op["box", s, k, P, 128]["max"]) for k in range(3)] + [fix(rate("box", s, k, P, "max"), 1) for k in range(3)]
       for s in schemes], " & \\multicolumn{3}{c}{maximum error, $128^2$} & \\multicolumn{3}{c}{rate} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")
C5 = [(0, P), (1, P), (1, D), (2, P), (2, D)]
H5 = ["$k=0$", "$1$, p", "$1$, d", "$2$, p", "$2$, d"]
write("order-open", "@{}l" + "r" * 10 + "@{}", ["Scheme"] + H5 * 2,
      [[NAMES[s]] + [fix(rate("box-open", s, k, c, w), 1) for w in ("max", "max_interior") for k, c in C5] for s in schemes],
      " & \\multicolumn{5}{c}{all cells} & \\multicolumn{5}{c}{farther than $1/8$ from the boundary} \\\\\n\\cmidrule(lr){2-6}\\cmidrule(l){7-11}")
write("error-open", "@{}l" + "r" * 5 + "@{}", ["Scheme"] + H5,
      [[NAMES[s]] + [num(op["box-open", s, k, c, 128]["max"]) for k, c in C5] for s in schemes])
G = ["wavy", "quarter"]
write("order-mapped", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$0$", "$1$", "$2$"] * 4,
      [[NAMES[s]] + sum([[num(op[g, s, k, P, 128]["l1_interior"]) for k in range(3)] + [fix(rate(g, s, k, P, "l1_interior"), 1) for k in range(3)]
                         for g in G], []) for s in schemes],
      " & \\multicolumn{6}{c}{wavy, periodic} & \\multicolumn{6}{c}{quarter annulus, interior} \\\\\n"
      " & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}")
write("vector", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$0$", "$1$", "$2$"] * 4,
      [[NAMES[s]] + sum([[num(op["wavy", s + v, k, P, 128]["max"]) for k in range(3)] + [fix(rate("wavy", s + v, k, P, "max"), 1) for k in range(3)]
                         for v in ("", "/vec")], []) for s in ("weno5", "weno:7:z:auto", "teno:6:auto")],
      " & \\multicolumn{6}{c}{velocity as a flux} & \\multicolumn{6}{c}{velocity as a vector} \\\\\n"
      " & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}")
gs = ["wavy", "quarter", "jitter"]
CC = [(1, P), (1, T), (2, P), (2, T)]
body = []
for s in ["upwind", "centered", "limited:superbee", "weno5", "weno:7:z:auto", "mp5", "weno5/geo"]:
    body.append([NAMES[s.split("/")[0]] + (", carrier" if "geo" in s else "")]
                + [num(op[g, s, k, c, 128]["constant"], 0) if (g, s, k, c, 128) in op else "--" for g in gs for k, c in CC])
write("constant", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$1$, s", "$1$, t", "$2$, s", "$2$, t"] * 3, body,
      " & \\multicolumn{4}{c}{wavy} & \\multicolumn{4}{c}{quarter annulus} & \\multicolumn{4}{c}{jittered} \\\\\n"
      "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-13}")

fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.3), sharey=True)
for a, (g, title) in zip(ax, [("wavy", "wavy"), ("quarter", "quarter annulus"), ("jitter", "jittered")]):
    N = [16, 32, 64, 128]
    for s, k, c, lab, st in [("upwind", 1, T, "$k=1$, upwind", ("#999999", "o", "-")), ("weno5", 1, T, "$k=1$, WENO5", ("#0072B2", "o", "-")),
                             ("weno5", 2, T, "$k=2$, WENO5", ("#E69F00", "s", "-")),
                             ("weno5/geo", 2, T, "$k=2$, WENO5, carrier", ("#009E73", "^", "-"))]:
        y = [max(op[g, s, k, c, n]["constant"], 1e-16) for n in N if (g, s, k, c, n) in op]
        a.loglog(N[: len(y)], y, color=st[0], marker=st[1], ls=st[2], label=lab)
    a.set_title(title, fontsize=9)
    a.set_xticks(N, [str(n) for n in N])
    a.minorticks_off()
    a.set_xlabel("$N$")
ax[0].set_ylabel(r"$h\,\max|\mathcal{L}_X\alpha|/\max|\alpha|$")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=4, bbox_to_anchor=(0.5, -0.2), fontsize=8)
fig.savefig(os.path.join(out, "constant.pdf"))

# ---- Transport -----------------------------------------------------------------------------------------------------
tr = {}
for p in ("tr-", "sw-", "an-", "th-", "lim-", "geo-"):
    for r in rows(p):
        if r["l1"] == "refused":
            continue
        tr[r["mode"], r["grid"], r["scheme"].replace("/u4", ""), r["data"], int(r["N"])] = {
            c: float(r[c]) if r.get(c) not in (None, "") else float("nan") for c in ("l1", "energy", "max", "min", "closed", "mass")}


def get(m, g, s, d, N, c):
    return tr.get((m, g, s, d, N), {}).get(c, float("nan"))


moving = [s for s in ORDER if ("transport", "box", s, "loop", 128) in tr]
write("transport-box", "@{}l" + "r" * 9 + "@{}",
      ["Scheme", "$L^1$", "energy", "max", "$L^1$", "max", "$L^1$", "max", "$L^1$", "max"],
      [[NAMES[s]] + [fix(get("transport", "box", s, "loop", 128, c), 3 if c == "l1" else 2) for c in ("l1", "energy", "max")]
       + [fix(get("transport", "box", s, d, 128, c), 3 if c == "l1" else 2) for d in ("patch", "disc", "density") for c in ("l1", "max")]
       for s in moving],
      " & \\multicolumn{3}{c}{loop, $k=1$} & \\multicolumn{2}{c}{patch, $k=1$} & \\multicolumn{2}{c}{disc, $k=0$} & \\multicolumn{2}{c}{density, $k=2$} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(l){9-10}")
write("transport-grids", "@{}l" + "r" * 9 + "@{}", ["Scheme"] + ["box", "wavy", "jittered"] * 3,
      [[NAMES[s]] + [fix(get("transport", g, s, d, 128, "l1")) for d in ("disc", "loop", "density") for g in ("box", "wavy", "jitter")] for s in moving],
      " & \\multicolumn{3}{c}{disc, $k=0$} & \\multicolumn{3}{c}{loop, $k=1$} & \\multicolumn{3}{c}{density, $k=2$} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}")
write("swirl", "@{}l" + "r" * 9 + "@{}", ["Scheme"] + ["box", "wavy", "jittered"] * 3,
      [[NAMES[s]] + [fix(get("swirl", g, s, d, 64, "l1")) for d in ("disc", "loop", "density") for g in ("box", "wavy", "jitter")] for s in moving],
      " & \\multicolumn{3}{c}{disc, $k=0$} & \\multicolumn{3}{c}{loop, $k=1$} & \\multicolumn{3}{c}{density, $k=2$} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}")
write("annulus", "@{}l" + "r" * 6 + "@{}", ["Scheme", "disc", "loop", "patch", "density", "loop max", "density max"],
      [[NAMES[s]] + [fix(get("annulus", "annulus", s, d, 32, "l1")) for d in ("disc", "loop", "patch", "density")]
       + [fix(get("annulus", "annulus", s, d, 32, "max"), 2) for d in ("loop", "density")] for s in moving])
write("through", "@{}l" + "r" * 10 + "@{}", ["Scheme"] + ["loop", "patch", "density", "disc", "disc, gone"] * 2,
      [[NAMES[s]] + [fix(get("through", g, s, d, 64, "l1")) for g in ("box-open", "wavy-open")
                     for d in ("loop-centred", "patch-centred", "density-centred", "disc-centred", "disc-gone")] for s in moving],
      " & \\multicolumn{5}{c}{open box} & \\multicolumn{5}{c}{open wavy box} \\\\\n\\cmidrule(lr){2-6}\\cmidrule(l){7-11}")
LIM = [("weno5", "none"), ("weno5/geo", "carrier, no bound"), ("weno5/pos", "positive"), ("weno5/pos/global", "global"), ("weno5/pos/relaxed", "relaxed, axis"),
       ("weno5/pos/wide", "local, block"), ("weno5/pos/star", "local, star"), ("weno5/pos/local", "local, axis"), ("weno5/geo/fct", "flux limiter"),
       ("limited:superbee", "superbee, none"), ("limited:superbee/pos/star", "superbee, local, star"), ("mp5", "MP5, none"),
       ("mp5/pos/star", "MP5, local, star"), ("mp5/geo/fct", "MP5, flux limiter"), ("weno:5:z:auto:bvd", "BVD, none"), ("weno:5:z:auto:bvd/pos/star", "BVD, local, star"),
       ("weno:5:z:auto:bvd/geo/fct", "BVD, flux limiter")]


def clean(x):
    return "0" if abs(x) < 1e-12 else num(x)


write("limiters", "@{}l" + "r" * 9 + "@{}", ["Bound"] + ["$L^1$", "min", "max$-1$"] * 3,
      [[n] + sum([[fix(get("transport", g, s, "density", 64, "l1")), clean(get("transport", g, s, "density", 64, "min")),
                   clean(get("transport", g, s, "density", 64, "max") - 1)] for g in ("box", "wavy", "jitter")], []) for s, n in LIM],
      " & \\multicolumn{3}{c}{box} & \\multicolumn{3}{c}{wavy} & \\multicolumn{3}{c}{jittered} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}")
ZERO = [("weno5", "WENO5"), ("weno5/pos", "WENO5, positive"), ("weno5/mono", "WENO5, monotone"), ("weno5/monosmooth", "WENO5, smooth extrema"),
        ("weno:7:z:auto", "WENO7-Z"), ("weno:7:z:auto/mono", "WENO7-Z, monotone"), ("mp5", "MP5"), ("mp5/mono", "MP5, monotone"),
        ("limited:superbee", "Superbee"), ("limited:superbee/mono", "Superbee, monotone"),
        ("weno:5:z:auto:bvd", "BVD"), ("weno:5:z:auto:bvd/mono", "BVD, monotone")]
write("zero-forms", "@{}l" + "r" * 9 + "@{}", ["Scheme and bound"] + ["$L^1$", "min", "max$-1$"] * 3,
      [[n] + sum([[fix(get("transport", g, s, "disc", 64, "l1")), clean(min(get("transport", g, s, "disc", 64, "min"), 0)),
                   clean(max(get("transport", g, s, "disc", 64, "max") - 1, 0))] for g in ("box", "wavy", "jitter")], []) for s, n in ZERO],
      " & \\multicolumn{3}{c}{box} & \\multicolumn{3}{c}{wavy} & \\multicolumn{3}{c}{jittered} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}")
write("positive", "@{}l" + "r" * 6 + "@{}", ["Scheme", "disc, $k=0$", "loop, $k=1$", "patch, $k=1$", "density, $k=2$", "loop energy", "disc energy"],
      [[n] + [fix(get("transport", "box", s, d, 64, "l1")) for d in ("disc", "loop", "patch", "density")]
       + [fix(get("transport", "box", s, d, 64, "energy"), 2) for d in ("loop", "disc")]
       for s, n in (("weno5", "WENO5"), ("weno5/pos", "WENO5, positive"), ("upwind", "Upwind"))])

fig, ax = plt.subplots(1, 4, figsize=(6.6, 2.3), sharey=True)
for a, (d, title) in zip(ax, [("disc", "disc, $k=0$"), ("loop", "loop, $k=1$"), ("patch", "patch, $k=1$"), ("density", "density, $k=2$")]):
    N = [32, 64, 128]
    for s in STYLE:
        c, m, ls = STYLE[s]
        a.loglog(N, [get("transport", "box", s, d, n, "l1") for n in N], color=c, marker=m, ls=ls, lw=1, label=NAMES[s])
    a.set_title(title, fontsize=9)
    a.set_xticks(N, [str(n) for n in N])
    a.minorticks_off()
    a.set_xlabel("$N$")
ax[0].set_ylabel("relative $L^1$ error")
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.33), fontsize=8)
fig.savefig(os.path.join(out, "convergence.pdf"))


def loop_field(spec, grid="box", mode="transport"):
    f = os.path.join(fields, f"x-{mode}-{grid}-loop-{spec.replace(':', '_').replace('/', '_')}.txt")
    v = np.loadtxt(f)
    n = int(round(math.sqrt(len(v) / 2)))
    size = 1.0 / n
    return [np.hypot(v[0::2, j], v[1::2, j]).reshape(n, n) / size for j in (0, 1)]


fig, ax = plt.subplots(2, 4, figsize=(6.6, 3.6))
panels = [("exact", None)] + [(NAMES[s], s) for s in ("upwind", "centered", "weno5", "teno:6:auto", "limited:mc", "limited:superbee", "weno:5:z:auto:bvd")]
for a, (title, s) in zip(ax.flat, panels):
    z = loop_field(s or "weno5")[0 if s else 1]
    im = a.imshow(z, origin="lower", extent=(0, 1, 0, 1), vmin=0, vmax=1.4, cmap="viridis")
    a.set_title(title, fontsize=9)
    a.set_xticks([])
    a.set_yticks([])
fig.colorbar(im, ax=ax, shrink=0.8, label=r"$|\alpha|$")
fig.savefig(os.path.join(out, "loop.pdf"))

# ---- 1D --------------------------------------------------------------------------------------------------------------
line = {(r["scheme"], int(r["k"]), int(r["N"])): r for r in rows("line-")}
write("line", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$L^1$", "max$-1$", "min"] * 2,
      [[NAMES[s]] + sum([[fix(float(line[s, k, 200]["l1"])), num(max(float(line[s, k, 200]["max"]) - 1, 0)), num(min(float(line[s, k, 200]["min"]), 0))]
                         for k in (0, 1)], []) for s in ORDER if (s, 0, 200) in line],
      " & \\multicolumn{3}{c}{$k=0$} & \\multicolumn{3}{c}{$k=1$} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")
fig, ax = plt.subplots(3, 1, figsize=(6.6, 4.4), sharex=True, sharey=True)
for a, s in zip(ax, ("weno5", "limited:superbee", "weno:5:z:auto:bvd")):
    for k, c, m in ((0, "#0072B2", "o"), (1, "#D55E00", "x")):
        v = np.loadtxt(os.path.join(fields, f"x-line-jiangshu{k}-{s.replace(':', '_')}.txt"))
        n = len(v)
        x = (np.arange(n) + 0.5 * k) / n
        if k == 0:
            a.plot(x, v[:, 1], color="#999999", lw=1, label="exact")
        a.plot(x, v[:, 0], color=c, marker=m, ms=2.5, lw=0, label=f"$k={k}$")
    a.set_title(NAMES[s], fontsize=9, loc="left")
ax[0].legend(ncol=3, fontsize=8, loc="upper right")
ax[-1].set_xlabel("$x$")
fig.savefig(os.path.join(out, "line.pdf"))

wall = {(r["scheme"], int(r["k"]), r["case"], int(r["N"])): float(r["left"]) for r in rows("wall")}
wave = {(r["scheme"], int(r["k"]), r["case"], int(r["N"])): float(r["max"]) for r in rows("wave-step")}
WAVE = [("weno5/u4", "as it is"), ("weno5/u4/ownwall", "own wall value"), ("weno5/u4/stage", "stage data"), ("weno5/u4/ownwall/stage", "both")]
write("wave", "@{}l" + "r" * 9 + "@{}", ["Inflow"] + ["64", "128", "rate"] * 3,
      [[n] + sum([[num(wave[s, k, c, 64]), num(wave[s, k, c, 128]), fix(math.log2(wave[s, k, c, 64] / wave[s, k, c, 128]), 1)]
                  for k, c in ((0, "straight-primal"), (1, "straight-primal"), (0, "straight-dual"))], []) for s, n in WAVE],
      " & \\multicolumn{3}{c}{0-form, primal} & \\multicolumn{3}{c}{1-form, primal} & \\multicolumn{3}{c}{0-form, dual} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-10}")
write("wall", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$k=0$", "$k=1$", "$k=2$"] * 2,
      [[NAMES[s]] + [num(wall[s, k, c, 64], 0) if wall[s, k, c, 64] < 0.99 else fix(wall[s, k, c, 64], 3) for c in (P, D) for k in range(3)] for s in ("upwind", "weno5")],
      " & \\multicolumn{3}{c}{primal-hosted} & \\multicolumn{3}{c}{dual-hosted} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")

# Shorter tables for the slides.
KEY = [s for s in ("upwind", "weno5", "weno:5:z:auto", "weno:7:z:auto", "teno:6:auto", "mp5", "limited:superbee", "weno:5:z:auto:bvd") if s in moving]
write("slide-transport", "@{}l" + "r" * 6 + "@{}", ["Scheme", "disc", "loop", "patch", "density", "loop", "density"],
      [[NAMES[s]] + [fix(get("transport", "box", s, d, 128, "l1")) for d in ("disc", "loop", "patch", "density")]
       + [fix(get("transport", "box", s, d, 128, "max"), 2) for d in ("loop", "density")] for s in KEY],
      " & \\multicolumn{4}{c}{$L^1$ error} & \\multicolumn{2}{c}{largest value} \\\\\n\\cmidrule(lr){2-5}\\cmidrule(l){6-7}")
write("slide-grids", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["box", "wavy", "jittered"] * 2,
      [[NAMES[s]] + [fix(get("transport", g, s, d, 128, "l1")) for d in ("disc", "loop") for g in ("box", "wavy", "jitter")] for s in KEY],
      " & \\multicolumn{3}{c}{disc, $k=0$} & \\multicolumn{3}{c}{loop, $k=1$} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")
write("slide-walls", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$k=0$", "$1$, p", "$1$, d"] * 2,
      [[NAMES[s]] + [num(op["box-open", s, k, c, 128][w]) for w in ("max", "max_interior") for k, c in C5[:3]]
       for s in ("upwind", "weno3", "weno5", "weno:7:z:auto", "teno:6:auto", "mp5")],
      " & \\multicolumn{3}{c}{all cells} & \\multicolumn{3}{c}{interior} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")

# ---- Cost ------------------------------------------------------------------------------------------------------------
cost = {(r["grid"], r["scheme"], int(r["k"])): float(r["seconds"]) for r in rows("cost") if r.get("seconds") not in (None, "refused")}
if cost:
    ref = {k: cost["box", "weno5", k] for k in range(3)}
    names = [(s, NAMES[s]) for s in ORDER] + [("weno5/u4", "WENO5, velocity order 4"), ("weno5/u6", "WENO5, velocity order 6"),
                                              ("weno5/mono", "WENO5, monotone"),
                                              ("weno5/pos/star", "WENO5, local bounds"), ("weno5/geo/fct", "WENO5, flux limiter"), ("weno5/block", "WENO5 on blocks")]
    write("cost", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$k=0$", "$k=1$", "$k=2$"] * 2,
          [[n] + [fix(cost.get((g, s, k), float("nan")) / ref[k], 2) for g in ("box", "wavy") for k in range(3)] for s, n in names if ("box", s, 2) in cost],
          " & \\multicolumn{3}{c}{box} & \\multicolumn{3}{c}{wavy} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")
    paths = {(r["grid"], r["scheme"], int(r["k"])): 1e3 * float(r["seconds"]) for r in rows("paths")}
    write("paths", "@{}lrrrrrr@{}", ["Grid and velocity"] + ["$k=0$", "$k=1$", "$k=2$"] * 2,
          [[n] + [fix(paths[g, s, k], 2) for s in ("upwind", "weno5") for k in range(3)] if not v
           else [n, "", "", ""] + [fix(paths[g, "weno5" + v, k], 2) for k in range(3)]
           for g, v, n in (("box", "", "box, flux"), ("box", "/vec", "box, vector"), ("box-open", "", "open box, flux"), ("wavy", "", "wavy, flux"),
                           ("wavy", "/vec", "wavy, vector"), ("wavy-open", "", "open wavy box, flux"), ("jitter", "", "jittered, flux"))],
          " & \\multicolumn{3}{c}{upwind} & \\multicolumn{3}{c}{WENO5} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")
    fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.4), sharey=True)
    for a, (d, k, title) in zip(ax, [("disc", 0, "disc, $k=0$"), ("loop", 1, "loop, $k=1$"), ("density", 2, "density, $k=2$")]):
        for s in STYLE:
            c, m, ls = STYLE[s]
            # Work of a run: applications (three per step, 2.5 N steps) times the time of one, scaled by cells.
            x = [cost["box", s, k] * (n / 128) ** 2 * 7.5 * n for n in (32, 64, 128)]
            a.loglog(x, [get("transport", "box", s, d, n, "l1") for n in (32, 64, 128)], color=c, marker=m, ls=ls, lw=1, label=NAMES[s])
        a.set_title(title, fontsize=9)
        a.set_xlabel("seconds per period")
    ax[0].set_ylabel("relative $L^1$ error")
    fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.33), fontsize=8)
    fig.savefig(os.path.join(out, "work.pdf"))

    # The error at equal work: that of WENO5 at 96 cells, read off the lines of the figure.
    def at_work(s, d, k):
        n = np.array([32, 64, 128])
        x = np.log(cost["box", s, k] * n**3)
        return math.exp(np.interp(math.log(cost["box", "weno5", k] * 96**3), x, np.log([get("transport", "box", s, d, m, "l1") for m in n])))

    write("equal-work", "@{}lrrr@{}", ["Scheme", "disc, $k=0$", "loop, $k=1$", "density, $k=2$"],
          [[NAMES[s]] + [fix(at_work(s, d, k)) for d, k in (("disc", 0), ("loop", 1), ("density", 2))]
           for s in ("weno5", "weno:5:z:auto", "weno:7:z:auto", "teno:6:auto", "limited:mc", "limited:superbee", "mp5", "ppm", "weno:5:z:auto:bvd")])

# ---- The grids -------------------------------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 4, figsize=(6.6, 1.9))
n = 16
u, v = np.meshgrid(np.linspace(0, 1, n + 1), np.linspace(0, 1, n + 1), indexing="ij")


def jitter(i, j, c):
    s = np.sin(12.9898 * (i % n) + 78.233 * (j % n) + 37.7 * c) * 43758.5453
    return 0.25 / n * (2 * (s - np.floor(s)) - 1)


i, j = np.meshgrid(np.arange(n + 1), np.arange(n + 1), indexing="ij")
maps = {"box": (u, v), "wavy": (u + 0.05 * np.sin(2 * np.pi * v), v + 0.05 * np.sin(2 * np.pi * u)),
        "jittered": (u + jitter(i, j, 0), v + jitter(i, j, 1)),
        "quarter annulus": ((1 + u) * np.cos(np.pi / 2 * v), (1 + u) * np.sin(np.pi / 2 * v))}
for a, (t, (x, y)) in zip(ax, maps.items()):
    a.plot(x, y, color="#0072B2", lw=0.5)
    a.plot(x.T, y.T, color="#0072B2", lw=0.5)
    a.set_aspect("equal")
    a.axis("off")
    a.set_title(t, fontsize=9)
fig.savefig(os.path.join(out, "grids.pdf"))
