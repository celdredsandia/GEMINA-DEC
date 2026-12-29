"""Tables and figures of the runs of GEMINA-DEC's advection model (model_runs.py).

    python make_model_results.py <directory with model-*.csv> <output directory>
"""
import csv
import math
import pathlib
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

data, out = map(pathlib.Path, sys.argv[1:3])
NAMES = {"upwind": "Upwind", "centered": "Centred 2", "centered4": "Centred 4", "centered6": "Centred 6", "weno3": "WENO3",
         "weno5": "WENO5", "weno5-z": "WENO5-Z", "weno7-z": "WENO7-Z", "teno6": "TENO6", "mc": "MC", "superbee": "Superbee",
         "mp5": "MP5", "ppm": "PPM", "weno5-z-bvd": "WENO5-Z + BVD"}
STYLE = {"upwind": ("#999999", "o", "-"), "centered6": ("#999999", "s", "--"), "weno5": ("#0072B2", "o", "-"),
         "weno5-z": ("#56B4E9", "s", "-"), "weno7-z": ("#009E73", "^", "-"), "teno6": ("#000000", "v", "-"),
         "mc": ("#E69F00", "o", "--"), "superbee": ("#D55E00", "D", "--"), "mp5": ("#CC79A7", "s", "--"),
         "weno5-z-bvd": ("#D55E00", "*", "-")}
plt.rcParams.update({"font.size": 9, "font.family": "serif", "mathtext.fontset": "cm", "axes.spines.top": False,
                     "axes.spines.right": False, "legend.frameon": False, "savefig.bbox": "tight", "lines.markersize": 4})


def read(stage):
    with (data / f"model-{stage}.csv").open() as f:
        for r in csv.DictReader(f):
            yield {c: (float(v) if v else math.nan) if c in FLOATS else int(v) if c in ("dim", "degree", "cells", "velocity_order", "steps")
                   else v for c, v in r.items()}


FLOATS = {"cfl", "seconds", "error_l1", "error_l2", "error_linf", "energy_ratio", "linf_ratio", "undershoot", "overshoot",
          "min_component", "max_component", "linf_d", "mass_change", "error_l1_interior", "error_linf_interior"}


def num(x, digits=1):
    """A number in TeX: 1.2e-3 as 1.2 (-3)."""
    if not math.isfinite(x):
        return "--"
    if x == 0:
        return "0"
    e = math.floor(math.log10(abs(x)) + 1e-12)
    m = x / 10**e
    if round(abs(m), digits) >= 10:
        m, e = m / 10, e + 1
    return f"{m:.{digits}f}\\,({e})"


def fix(x, d=3):
    return f"{x:.{d}f}" if math.isfinite(x) else "--"


def excess(x):
    """A violation of a bound; round-off counts as none."""
    return "--" if math.isnan(x) else "0" if abs(x) < 1e-12 else fix(x) if abs(x) >= 1e-3 else num(x, 0)


def write(name, spec, head, body, group=""):
    with (out / f"{name}.tex").open("w") as f:
        f.write(f"\\begin{{tabular}}{{{spec}}}\n\\toprule\n{group}" + " & ".join(head) + " \\\\\n\\midrule\n")
        for r in body:
            f.write((r if isinstance(r, str) else " & ".join(r) + " \\\\") + "\n")
        f.write("\\bottomrule\n\\end{tabular}\n")


# ---- Stage 2: orders -------------------------------------------------------------------------------------------------
smooth = {(r["problem"], r["scheme"], r["dim"], r["degree"], r["representation"], r["velocity_order"], r["cells"]):
          r["error_l1" if r["problem"] == "shear" else "error_linf"]
          for r in read("orders")}


def order(problem, scheme, dim, k, rep="flux", u=None, n=128):
    u = u or {"centered4": 4, "centered6": 6}.get(scheme, 2)
    e = [smooth.get((problem, scheme, dim, k, rep, u, m), math.nan) for m in (n // 2, n)]
    return e[1], math.log2(e[0] / e[1])


write("model-order", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$0$", "$1$", "$2$"] * 4,
      [[NAMES[s]] + sum([[num(order(p, s, 2, k)[0]) for k in range(3)] + [fix(order(p, s, 2, k)[1], 1) for k in range(3)]
                         for p in ("sine", "critical")], []) for s in NAMES],
      " & \\multicolumn{6}{c}{sine} & \\multicolumn{6}{c}{critical sine} \\\\\n"
      " & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}")
SHEAR = [s for s in NAMES if ("shear", s, 2, 0, "flux", 2, 128) in smooth]
write("model-velocity", "@{}ll" + "r" * 12 + "@{}", ["Scheme", "Order of $X$"] + ["$0$", "$1$", "$2$"] * 4,
      [[NAMES[s] if u == 2 else "", str(u)] + sum([[num(order("shear", s, 2, k, rep, u)[0]) for k in range(3)]
                                                   + [fix(order("shear", s, 2, k, rep, u)[1], 1) for k in range(3)]
                                                   for rep in ("flux", "vector")], []) for s in SHEAR for u in (2, 4, 6)],
      " & & \\multicolumn{6}{c}{velocity as a flux} & \\multicolumn{6}{c}{velocity as a vector} \\\\\n"
      " & & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} \\\\\n"
      "\\cmidrule(lr){3-5}\\cmidrule(lr){6-8}\\cmidrule(lr){9-11}\\cmidrule(l){12-14}")

# ---- Stage 3: jumps --------------------------------------------------------------------------------------------------
# The exact forms' integrals of the sum of the components' magnitudes, by which the errors are divided.
R = 0.15
x = (np.arange(4000) + 0.5) / 4000
X, Y = np.meshgrid(x, x)
slotted = float(np.mean((np.hypot(X - 0.5, Y - 0.75) < R) & ~((np.abs(X - 0.5) < R / 6) & (Y < 0.75 - R + 5 * R / 3))))
s = 2 * x - 1
z, a, delta = -0.7, 0.5, 0.005
beta = math.log(2) / (36 * delta**2)


def gauss(c):
    return np.exp(-beta * (s - c) ** 2)


def ellipse(c):
    return np.sqrt(np.maximum(1 - 100 * (s - c) ** 2, 0))


profile = np.select([(s >= -0.8) & (s <= -0.6), (s >= -0.4) & (s <= -0.2), (s >= 0) & (s <= 0.2), (s >= 0.4) & (s <= 0.6)],
                    [(gauss(z - delta) + gauss(z + delta) + 4 * gauss(z)) / 6, np.ones_like(s), 1 - np.abs(10 * (s - 0.1)),
                     (ellipse(a - delta) + ellipse(a + delta) + 4 * ellipse(a)) / 6])
disc = math.pi * 0.25**2
NORM = {("line", "q"): float(profile.mean()), ("loop", "loop"): 4 * 0.3**2, ("patch", "along"): disc, ("patch", "across"): disc,
        ("patch", "both"): 2 * disc, ("rotation", "slotted"): slotted, ("rotation", "cone"): math.pi * R**2 / 3,
        ("rotation", "bell"): math.pi * R**2 * (0.5 - 2 / math.pi**2), ("rotation", "cone", 1): 4 * R, ("rotation", "bell", 1): 2 * R}
jump = {}
for stage in ("jumps", "limiters", "courant"):
    for r in read(stage):
        key = r["problem"], r["field"]
        r["relative"] = r["error_l1"] / NORM.get((*key, r["degree"]), NORM[key])
        jump[r["problem"], r["field"], r["scheme"], r["degree"], r["cells"], r["bound"], r["cfl"]] = r


def get(what, problem, field, scheme, k, n, bound="free", cfl=0.4):
    return jump.get((problem, field, scheme, k, n, bound, cfl), {}).get(what, math.nan)


COLS = [("line", "q", 0, 400), ("rotation", "slotted", 0, 128), ("rotation", "cone", 0, 128), ("rotation", "bell", 0, 128),
        ("line", "q", 1, 400), ("rotation", "slotted", 2, 128), ("rotation", "cone", 2, 128), ("rotation", "bell", 2, 128),
        ("loop", "loop", 1, 128), ("patch", "both", 1, 128), ("rotation", "cone", 1, 128), ("rotation", "bell", 1, 128)]
HEAD = ["1D", "slot", "cone", "bell"] * 2 + ["loop", "patch", "$\\dd$cone", "$\\dd$bell"]
GROUP = (" & \\multicolumn{4}{c}{0-forms} & \\multicolumn{4}{c}{densities} & \\multicolumn{4}{c}{1-forms in 2D} \\\\\n"
         "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-13}")


def best(column, digits=3, among=None):
    """Cells of a column with the smallest of the column (of the rows `among`) in bold."""
    low = min(v for i, v in enumerate(column) if math.isfinite(v) and (among is None or i in among))
    return [f"\\textbf{{{fix(v, digits)}}}" if v == low else fix(v, digits) for v in column]


def table(name, what, digits=3, bold=True):
    cols = [[get(what, p, f, s, k, n) for s in NAMES] for p, f, k, n in COLS]
    text = [best(c, digits) if bold else [fix(v, digits) for v in c] for c in cols]
    write(name, "@{}l" + "r" * 12 + "@{}", ["Scheme"] + HEAD, [[NAMES[s]] + [c[i] for c in text] for i, s in enumerate(NAMES)], GROUP)


table("model-jumps", "relative")
table("model-range", "linf_ratio", 2, False)

# ---- Stage 3: bounds -------------------------------------------------------------------------------------------------
LIMITED = ["weno5", "weno5-z", "mp5", "weno5-z-bvd"]


def bounds(name, k, rows, n=128):
    body = []
    for bound, cfl, label in rows:
        row = [label]
        for s in LIMITED:
            row += [fix(get("relative", "rotation", "slotted", s, k, n, bound, cfl)), fix(get("relative", "rotation", "bell", s, k, n, bound, cfl)),
                    excess(max(get(w, "rotation", "slotted", s, k, n, bound, cfl) for w in ("undershoot", "overshoot")))]
        body.append(row)
    write(name, "@{}l" + "r" * 12 + "@{}", ["Bound"] + ["slot", "bell", "excess"] * 4, body,
          "".join(f" & \\multicolumn{{3}}{{c}}{{{NAMES[s]}}}" for s in LIMITED)
          + " \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}")


bounds("model-zero-bounds", 0, [("free", 0.4, "none"), ("monotone", 0.4, "monotone"), ("smooth-extrema", 0.4, "smooth extrema")])
bounds("model-density-bounds", 2, [("free", 0.4, "none"), ("positive", 0.4, "positive"), ("global", 0.4, "global"), ("relaxed", 0.4, "relaxed, star"),
                                   ("local-axis", 0.4, "local, axis"), ("local-star", 0.4, "local, star"), ("local-block", 0.4, "local, block"),
                                   ("smooth-extrema", 0.4, "smooth extrema, star"), ("flux-limiter", 0.4, "flux limiter"),
                                   ("free", 0.8, "none, 0.8"), ("local-star", 0.8, "local, star, 0.8"), ("flux-limiter", 0.8, "flux limiter, 0.8")])

# ---- Stage 3: the size of the step -----------------------------------------------------------------------------------
fig, ax = plt.subplots(1, 3, figsize=(6.6, 2.4))
CFL = [0.1, 0.2, 0.4, 0.6, 0.8, 0.95]
for a, (p, f, k, n, title) in zip(ax, [("rotation", "slotted", 0, 64, "slotted cylinder, $k=0$"), ("loop", "loop", 1, 64, "loop, $k=1$"),
                                       ("line", "q", 1, 200, "1D profile, $k=1$")]):
    for s, (c, m, ls) in STYLE.items():
        a.plot(CFL, [get("relative", p, f, s, k, n, cfl=v) for v in CFL], color=c, marker=m, ls=ls, lw=1, label=NAMES[s])
    a.set_title(title, fontsize=9)
    a.set_xlabel("Courant number")
    a.set_yscale("log")
    a.set_ylim(top=min(a.get_ylim()[1], 2))
ax[0].set_ylabel("relative $L^1$ error")
fig.subplots_adjust(wspace=0.4)
fig.legend(*ax[0].get_legend_handles_labels(), loc="lower center", ncol=5, bbox_to_anchor=(0.5, -0.27), fontsize=8)
fig.savefig(out / "model-courant.pdf")

# ---- Cost ------------------------------------------------------------------------------------------------------------
seconds = {}
for r in read("timing"):
    key = r["scheme"], r["degree"]
    seconds[key] = min(r["seconds"], seconds.get(key, math.inf))
write("model-cost", "@{}lrrr@{}", ["Scheme", "$k=0$", "$k=1$", "$k=2$"],
      [[NAMES[s]] + [fix(seconds[s, k] / seconds["weno5", k], 2) for k in range(3)] for s in NAMES])

# Shorter tables for the slides.
KEY = ["weno5", "weno5-z", "weno7-z", "teno6", "mp5", "superbee", "weno5-z-bvd"]
PICK = [1, 5, 8, 9]
picked = [best([get("relative", *COLS[i][:2], s, *COLS[i][2:]) for s in KEY]) for i in PICK]
write("slide-model-jumps", "@{}l" + "r" * 7 + "@{}", ["Scheme", "cylinder, $k=0$", "cylinder, $k=2$", "loop", "patch", "cylinder, $k=0$", "loop", "patch"],
      [[NAMES[s]] + [c[i] for c in picked] + [fix(get("linf_ratio", *COLS[j][:2], s, *COLS[j][2:]), 2) for j in (1, 8, 9)]
       for i, s in enumerate(KEY)],
      " & \\multicolumn{4}{c}{relative $L^1$ error} & \\multicolumn{3}{c}{largest component} \\\\\n\\cmidrule(lr){2-5}\\cmidrule(l){6-8}")
write("slide-model-bounds", "@{}l" + "r" * 4 + "@{}", ["Bound of the density"] + [NAMES[s] for s in LIMITED],
      [[label] + [fix(get("relative", "rotation", "slotted", s, 2, 128, b)) for s in LIMITED]
       for b, label in (("free", "none"), ("global", "global"), ("local-star", "local, star"), ("flux-limiter", "flux limiter"))])
write("slide-model-order", "@{}l" + "r" * 3 + "@{}", ["Scheme", "$k=0$", "$k=1$", "$k=2$"],
      [[NAMES[s]] + [fix(order("critical", s, 2, k)[1], 1) for k in range(3)] for s in ("weno5", "mp5", "weno5-z", "weno7-z", "teno6")])

# ---- Boxes with walls ------------------------------------------------------------------------------------------------
PRIMAL, DUAL = "straight-on-primal", "twisted-on-primal"  # the complex of a straight form; twisted densities are on the other one
HOST = {"primal": lambda k: DUAL if k == 2 else PRIMAL, "dual": lambda k: PRIMAL if k == 2 else DUAL}
wall = {(r["problem"], r["field"], r["scheme"], r["degree"], r["cells"], r["bound"], r["mapping"]): r
        for stage in ("walls_orders", "walls_jumps", "walls_limiters") for r in read(stage)}


def at(what, problem, field, scheme, k, n, bound="free", host="primal"):
    return wall.get((problem, field, scheme, k, n, bound, HOST[host](k)), {}).get(what, math.nan)


FINEST = {"primal": 128, "dual": 64}  # the grids that every scheme has run on


def wall_order(what, scheme, k, host):
    n = FINEST[host]
    e = [at(what, "sine-open", "q", scheme, k, m, host=host) for m in (n // 2, n)]
    return e[1], math.log2(e[0] / e[1])


def order_rows(schemes, what):
    return [[NAMES[s]] + sum([[num(wall_order(what, s, k, h)[0]) for k in range(3)] + [fix(wall_order(what, s, k, h)[1], 1) for k in range(3)]
                              for h in HOST], []) for s in schemes]


write("model-wall-order", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$0$", "$1$", "$2$"] * 4,
      [f"\\multicolumn{{13}}{{@{{}}l}}{{\\emph{{{title}}}}} \\\\\n" + "\n".join(" & ".join(r) + " \\\\" for r in order_rows(NAMES, what))
       + ("\n\\addlinespace" if what == "error_linf" else "")
       for title, what in (("largest error, all cells", "error_linf"),
                           ("largest error, cells more than $1/8$ from the boundary", "error_linf_interior"))],
      " & \\multicolumn{6}{c}{forms on the primal complex, $128^2$} & \\multicolumn{6}{c}{forms on the dual complex, $64^2$} \\\\\n"
      " & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}")

# The disc of radius 0.3 (its 1-form has two components), and the cone that swirls between slip walls.
AREA = {0: math.pi * 0.3**2, 1: 2 * math.pi * 0.3**2, 2: math.pi * 0.3**2}
through = [[at("error_l1", "through-0.9", "disc", s, k, 128, host=h) / AREA[k] for s in NAMES] for h, k in
           (("primal", 0), ("primal", 1), ("primal", 2), ("dual", 0), ("dual", 1))]
left = [[at("error_l1", "through-1.8", "disc", s, k, 64, host=h) / AREA[k] for s in NAMES] for h, k in
        (("primal", 0), ("primal", 1), ("primal", 2), ("dual", 0), ("dual", 1))]
swirl = [[at("error_l1", "swirl-slip", f, s, k, 64, host=h) / NORM.get(("rotation", f, k), NORM["rotation", f]) for s in NAMES]
         for f, k, h in (("slotted", 0, "dual"), ("slotted", 2, "primal"), ("cone", 1, "dual"))]
upwinded = [i for i, s in enumerate(NAMES) if not s.startswith("centered")]  # the swirl returns, and centred errors with it
write("model-wall-jumps", "@{}l" + "r" * 13 + "@{}", ["Scheme"] + ["$0$", "$1$", "$2$", "$0^*$", "$1^*$"] * 2 + ["$0^*$", "$2$", "$1^*$"],
      [[NAMES[s]] + [best(c)[i] for c in through] + [num(c[i], 0) for c in left] + [best(c, among=upwinded)[i] for c in swirl] for i, s in enumerate(NAMES)],
      " & \\multicolumn{5}{c}{disc inside, $t=0.9$} & \\multicolumn{5}{c}{disc gone, $t=1.8$} & \\multicolumn{3}{c}{swirl, slip walls} \\\\\n"
      "\\cmidrule(lr){2-6}\\cmidrule(lr){7-11}\\cmidrule(l){12-14}")


def wall_bounds(rows):
    body = []
    for label, k, host, bound in rows:
        row = [label]
        for s in LIMITED:
            row += [fix(at("error_l1", "through-0.9", "disc", s, k, 64, bound, host) / AREA[k]),
                    excess(max(at("undershoot", "through-1.8", "disc", s, k, 64, bound, host),
                               at("overshoot", "through-1.8", "disc", s, k, 64, bound, host) - 1))]
        body.append(row)
    write("model-wall-bounds", "@{}l" + "r" * 8 + "@{}", ["Bound"] + ["error", "excess"] * 4, body,
          "".join(f" & \\multicolumn{{2}}{{c}}{{{NAMES[s]}}}" for s in LIMITED)
          + " \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}")


wall_bounds([(f"$k=0$, {h}: {label}", 0, h, b) for h in HOST for b, label in (("free", "none"), ("monotone", "monotone"),
                                                                              ("smooth-extrema", "smooth extrema"))]
            + [(f"$k=2$: {label}", 2, "primal", b) for b, label in (("free", "none"), ("positive", "positive"), ("global", "global"),
                                                                    ("local-star", "local, star"), ("flux-limiter", "flux limiter"))])
write("slide-model-walls", "@{}l" + "r" * 7 + "@{}", ["Scheme", "all", "inside", "all", "inside", "$k=0$", "$k=1$", "$k=2$"],
      [[NAMES[s]] + [num(at(w, "sine-open", "q", s, 1, FINEST[h], host=h)) for h in HOST for w in ("error_linf", "error_linf_interior")]
       + [fix(at("error_l1", "through-0.9", "disc", s, k, 128) / AREA[k]) for k in range(3)] for s in KEY],
      " & \\multicolumn{2}{c}{sine, primal, $128^2$} & \\multicolumn{2}{c}{sine, dual, $64^2$} & \\multicolumn{3}{c}{disc that entered} \\\\\n"
      "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(l){6-8}")

# ---- Mapped grids ----------------------------------------------------------------------------------------------------
GRID = {"stretched": "stretched", "wavy-0.05": "wavy, 0.05", "wavy-0.1": "wavy, 0.1", "wavy-transverse": "wavy, transverse", "rough": "rough"}
FINALISTS = ["weno5", "weno5-z", "weno7-z", "teno6", "mp5", "weno5-z-bvd"]
AREA_SLOTTED, AREA_BELL = NORM["rotation", "slotted"], NORM["rotation", "bell"]
NORM.update({("cross", "slotted"): AREA_SLOTTED, ("cross", "bell"): AREA_BELL})
moved = {}
for stage in ("grids_properties", "grids_orders", "grids_jumps", "grids_limiters"):
    for r in read(stage):
        if r["mapping"] != "twisted-on-primal" or r["orientation"] != ("twisted" if r["degree"] == 2 else "straight"):
            continue  # stage 1 only
        r["relative"] = r["error_l1"] / NORM.get((r["problem"], r["field"]), math.nan)
        r["excess"] = max(r["undershoot"], r["overshoot"])
        moved[r["grid"], r["problem"], r["field"], r["scheme"], r["degree"], r["cells"], r["representation"], r["bound"], r["cfl"]] = r


def on(what, grid, problem, field, scheme, k, n, rep, bound="free", cfl=0.4):
    return moved.get((grid, problem, field, scheme, k, n, rep, bound, cfl), {}).get(what, math.nan)


def grid_order(grid, scheme, k, rep, n=128):
    e = [on("error_l1", grid, "sine", "q", scheme, k, m, rep, cfl=round(1.6 * (16 / m) ** 0.5, 4)) for m in (n // 2, n)]
    return e[1], math.log2(e[0] / e[1])


def order_cells(grid, scheme, n=128):
    return sum([[num(grid_order(grid, scheme, k, rep, n)[0]) for k in range(3)] + [fix(grid_order(grid, scheme, k, rep, n)[1], 1) for k in range(3)]
                for rep in ("vector", "flux")], [])


ORDER_HEAD = (" & \\multicolumn{6}{c}{velocity as a vector} & \\multicolumn{6}{c}{velocity as a flux} \\\\\n"
              " & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} & \\multicolumn{3}{c}{error} & \\multicolumn{3}{c}{rate} \\\\\n"
              "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(lr){8-10}\\cmidrule(l){11-13}")


def titled(title, columns, rows, last=False):
    return (f"\\multicolumn{{{columns}}}{{@{{}}l}}{{\\emph{{{title}}}}} \\\\\n" + "\n".join(" & ".join(r) + " \\\\" for r in rows)
            + ("" if last else "\n\\addlinespace"))


write("model-grid-order", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$0$", "$1$", "$2$"] * 4,
      [[NAMES[s]] + order_cells("wavy-0.1", s, 64) for s in NAMES], ORDER_HEAD)
write("model-grid-orders", "@{}l" + "r" * 12 + "@{}", ["Grid"] + ["$0$", "$1$", "$2$"] * 4,
      [titled(NAMES[s], 13, [[GRID[g]] + order_cells(g, s) for g in GRID], s == "teno6") for s in ("weno5", "weno7-z", "teno6")], ORDER_HEAD)


def constant(grid, scheme, k, rep, bound="free", n=128):
    e = [on("error_l1", grid, "constant-moving", "q", scheme, k, m, rep, bound) for m in (n // 2, n)]
    return ["0", "--"] if e[1] < 1e-12 else [num(e[1]), fix(math.log2(e[0] / e[1]), 1)]


write("model-grid-constant", "@{}l" + "r" * 12 + "@{}", ["Grid"] + ["error", "rate"] * 6,
      [titled(NAMES[s], 13, [[GRID[g]] + sum([constant(g, s, k, rep, b) for rep in ("vector", "flux") for k, b in ((1, "free"), (2, "free"), (2, "carrier"))],
                                             []) for g in GRID], s == "weno7-z") for s in ("upwind", "weno7-z")],
      " & \\multicolumn{6}{c}{velocity as a vector} & \\multicolumn{6}{c}{velocity as a flux} \\\\\n"
      + " & \\multicolumn{2}{c}{$k=1$} & \\multicolumn{2}{c}{$k=2$} & \\multicolumn{2}{c}{$k=2$, carrier}" * 2
      + " \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}\\cmidrule(l){12-13}")

CASES = [("cross", "slotted", 0), ("cross", "slotted", 2), ("loop", "loop", 1), ("patch", "both", 1)]
cols = [best([on("relative", g, p, f, s, k, 64, "flux" if g == "box" else "vector") for s in NAMES]) for g in ("box", "wavy-0.1", "rough") for p, f, k in CASES]
write("model-grid-jumps", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$0$", "$2$", "loop", "patch"] * 3,
      [[NAMES[s]] + [c[i] for c in cols] for i, s in enumerate(NAMES)],
      " & \\multicolumn{4}{c}{box} & \\multicolumn{4}{c}{wavy, 0.1} & \\multicolumn{4}{c}{rough} \\\\\n"
      "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-13}")
VARIANTS = [(0, "cross", "slotted", "vector", "free"), (0, "cross", "slotted", "flux", "free"), (1, "loop", "loop", "vector", "free"),
            (1, "loop", "loop", "flux", "free"), (2, "cross", "slotted", "vector", "free"), (2, "cross", "slotted", "flux", "free"),
            (2, "cross", "slotted", "flux", "carrier")]
write("model-grid-velocity", "@{}ll" + "r" * 7 + "@{}", ["Grid", "Scheme"] + ["vector", "flux"] * 3 + ["carrier"],
      [[GRID[g] if i == 0 else "", NAMES[s]] + [fix(on("relative", g, p, f, s, k, 64, rep, b)) for k, p, f, rep, b in VARIANTS]
       for g in ("stretched", "wavy-0.1", "rough") for i, s in enumerate(FINALISTS)],
      " & & \\multicolumn{2}{c}{cylinder, $k=0$} & \\multicolumn{2}{c}{loop, $k=1$} & \\multicolumn{3}{c}{cylinder, $k=2$} \\\\\n"
      "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(l){7-9}")
BOUNDS = [(0, "vector", "free", "$k=0$: none"), (0, "vector", "monotone", "$k=0$: monotone"), (0, "vector", "smooth-extrema", "$k=0$: smooth extrema"),
          (2, "flux", "free", "$k=2$: none"), (2, "flux", "carrier", "$k=2$: none, carrier"), (2, "flux", "positive", "$k=2$: positive"),
          (2, "flux", "global", "$k=2$: global"), (2, "flux", "local-star", "$k=2$: local, star"), (2, "flux", "flux-limiter", "$k=2$: flux limiter"),
          (2, "flux", "flux-limiter+carrier", "$k=2$: flux limiter, carrier")]
write("model-grid-bounds", "@{}l" + "r" * 8 + "@{}", ["Bound"] + ["error", "excess"] * 4,
      [titled(GRID[g], 9, [[label] + sum([[fix(on("relative", g, "cross", "slotted", s, k, 64, rep, b)),
                                           excess(on("excess", g, "cross", "slotted", s, k, 64, rep, b))] for s in LIMITED], [])
                           for k, rep, b, label in BOUNDS], g == "rough") for g in ("wavy-0.1", "rough")],
      "".join(f" & \\multicolumn{{2}}{{c}}{{{NAMES[s]}}}" for s in LIMITED)
      + " \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}")

drift = {(r["problem"], r["scheme"], r["cells"], r["cfl"]): r for r in read("grids_drift")}
CONSTANT_RUNS = [(32, 0.4, 1), (32, 0.4, 2), (32, 0.4, 4), (64, 0.4, 1), (64, 0.4, 2), (32, 0.2, 4), (32, 0.1, 4)]
write("model-grid-drift", "@{}l" + "r" * 10 + "@{}", ["Scheme"] + [f"${t}$" for _, _, t in CONSTANT_RUNS] + ["$1$", "$2$", "$4$"],
      [[NAMES[s]] + [num(drift[f"constant-t{t}", s, n, c]["error_linf"], 0) for n, c, t in CONSTANT_RUNS]
       + [fix(drift[f"sine-t{t}", s, 64, 0.4]["error_l1"]) for t in (1, 2, 4)] for s in FINALISTS],
      " & \\multicolumn{7}{c}{constant, largest error} & \\multicolumn{3}{c}{sine, $L^1$ error} \\\\\n"
      " & \\multicolumn{3}{c}{$32^2$, $C=0.4$} & \\multicolumn{2}{c}{$64^2$, $0.4$} & $32^2$, $0.2$ & $32^2$, $0.1$ & \\multicolumn{3}{c}{$64^2$, $0.4$} \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-7}\\cmidrule(lr){8-8}\\cmidrule(l){9-11}")
write("slide-grid-order", "@{}l" + "r" * 8 + "@{}", ["Scheme"] + ["error", "rate"] * 4,
      [[NAMES[s]] + sum([[num(e), fix(p, 1)] for e, p in (grid_order("wavy-0.1", s, k, rep) for k in (0, 1) for rep in ("vector", "flux"))], [])
       for s in ("weno5", "weno7-z", "teno6")],
      " & \\multicolumn{4}{c}{0-form} & \\multicolumn{4}{c}{1-form} \\\\\n"
      + " & \\multicolumn{2}{c}{vector} & \\multicolumn{2}{c}{flux}" * 2
      + " \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}")
write("slide-grid-rough", "@{}l" + "r" * 7 + "@{}", ["Scheme", "vector", "flux", "vector", "flux", "flux", "+ carrier", "constant"],
      [[NAMES[s]] + [fix(on("relative", "rough", p, f, s, k, 64, rep, b)) for k, p, f, rep, b in VARIANTS if (k, rep) != (2, "vector")]
       + [num(drift["constant-t4", s, 32, 0.4]["error_linf"], 0)] for s in FINALISTS],
      " & \\multicolumn{2}{c}{cylinder, $k=0$} & \\multicolumn{2}{c}{loop, $k=1$} & \\multicolumn{2}{c}{cylinder, $k=2$} & drift, $t=4$ \\\\\n"
      "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-8}")

# ---- Stage 4: the finalists ------------------------------------------------------------------------------------------
final = {}
for stage in ("swirl", "long", "fine", "compressible", "walls", "bundles"):
    for r in read("finalists_" + stage):
        k = r["degree"]
        norm = {("loop-long", "loop"): 4 * 0.3**2, ("loop", "loop"): 4 * 0.3**2, ("patch", "both"): 2 * disc, ("patch", "along"): disc,
                ("compressible-1", "disc"): 2 * disc, ("compressible-5", "disc"): 2 * disc, ("rotation", "disc"): math.pi * 0.15**2,
                ("any", "cone"): NORM["rotation", "cone", 1] if k == 1 else NORM["rotation", "cone"],
                ("any", "bell"): NORM["rotation", "bell", 1] if k == 1 else NORM["rotation", "bell"], ("any", "slotted"): AREA_SLOTTED}
        r["relative"] = r["error_l1"] / norm.get((r["problem"], r["field"]), norm.get(("any", r["field"]), math.nan))
        r["excess"] = max(r["undershoot"], r["overshoot"])
        carried = r["grid"] != "box" and k == 2
        final[stage, r["grid"], r["problem"], r["field"], r["scheme"], k, r["cells"], "free" if carried else r["bound"], r["bundle"]] = r


def fin(what, stage, problem, field, scheme, k, n, grid="box", bound="free", bundle="scalar"):
    return final.get((stage, grid, problem, field, scheme, k, n, bound, bundle), {}).get(what, math.nan)


def bold_rows(rows, digits=3):
    """Each row's smallest number in bold."""
    return [[fix(x, digits) if not x == min(v for v in [*r, math.inf] if not math.isnan(v)) else f"\\textbf{{{fix(x, digits)}}}" for x in r] for r in rows]


SWIRLED = [("slotted", 0, "cylinder, $k=0$"), ("cone", 1, "$\\dd$ of the cone"), ("slotted", 2, "cylinder, $k=2$")]
write("model-final-swirl", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["$T=1$", "$2$", "$4$", "$2$, $256^2$"] * 3,
      [[NAMES[s]] + [fix(fin("relative", "swirl", f"swirl-{t}", f, s, k, n)) for f, k, _ in SWIRLED for t, n in ((1, 128), (2, 128), (4, 128), (2, 256))]
       for s in FINALISTS],
      "".join(f" & \\multicolumn{{4}}{{c}}{{{label}}}" for _, _, label in SWIRLED)
      + " \\\\\n\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(l){10-13}")
PLACES = [("box", "box"), ("walls", "box, slip walls"), ("stretched", "stretched"), ("wavy-0.1", "wavy, 0.1"), ("rough", "rough")]
write("model-final-grids", "@{}l" + "r" * 6 + "@{}", ["Grid"] + [NAMES[s] for s in FINALISTS],
      [titled(label, 7, [[name] + row for (_, name), row in zip(PLACES, bold_rows(
          [[fin("relative", "walls" if g == "walls" else "swirl", "swirl-2", f, s, k, 64, "box" if g == "walls" else g) for s in FINALISTS]
           for g, _ in PLACES]))], k == 2) for f, k, label in SWIRLED])
FLOW_BOUNDS = [(0, "free", "$k=0$: none"), (0, "monotone", "$k=0$: monotone"), (0, "smooth-extrema", "$k=0$: smooth extrema"),
               (2, "free", "$k=2$: none"), (2, "global", "$k=2$: global"), (2, "flux-limiter", "$k=2$: flux limiter")]
write("model-final-bounds", "@{}l" + "r" * 8 + "@{}", ["Bound"] + ["error", "excess"] * 4,
      [[label] + sum([[fix(fin("relative", "swirl", "swirl-2", "slotted", s, k, 128, bound=b)),
                       num(fin("excess", "swirl", "swirl-2", "slotted", s, k, 128, bound=b), 0)] for s in LIMITED], []) for k, b, label in FLOW_BOUNDS],
      "".join(f" & \\multicolumn{{2}}{{c}}{{{NAMES[s]}}}" for s in LIMITED)
      + " \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}")


def once(field, k, s, n, grid):
    """The error of the same problem after one crossing (stage 3)."""
    return on("relative", grid, "loop" if field == "loop" else "cross", field, s, k, n, "flux" if grid == "box" or k == 2 else "vector",
              "carrier" if grid != "box" and k == 2 else "free")


LASTING = [("cross-long", "slotted", 0), ("cross-long", "slotted", 2), ("loop-long", "loop", 1)]
write("model-final-long", "@{}ll" + "r" * 10 + "@{}", ["Grid", "Scheme"] + ["$1$", "$10$"] * 3 + ["energy", "$0$", "$1$", "$2$"],
      [[name if i == 0 else "", NAMES[s]]
       + sum([[fix(once(f, k, s, n, g)), fix(fin("relative", "long", p, f, s, k, n, g))] for p, f, k in LASTING], [])
       + [fix(fin("energy_ratio", "long", "loop-long", "loop", s, 1, n, g))] + [num(fin("error_l1", "long", "sine-long", "q", s, k, n, g)) for k in range(3)]
       for g, n, name in (("box", 64, "box, $64^2$"), ("box", 128, "box, $128^2$"), ("wavy-0.1", 64, "wavy, $64^2$")) for i, s in enumerate(FINALISTS)],
      " & & \\multicolumn{2}{c}{cylinder, $k=0$} & \\multicolumn{2}{c}{cylinder, $k=2$} & \\multicolumn{3}{c}{loop} & \\multicolumn{3}{c}{sine, $k$} \\\\\n"
      "\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-9}\\cmidrule(l){10-12}")
FINE = [("rotation", "slotted", 0), ("rotation", "slotted", 2), ("loop", "loop", 1), ("patch", "both", 1)]


def refined(s, p, f, k):
    e = [get("relative", p, f, s, k, 64), get("relative", p, f, s, k, 128), fin("relative", "fine", p, f, s, k, 256)]
    return [fix(x) for x in e] + [fix(math.log2(e[1] / e[2]), 2)]


write("model-final-fine", "@{}l" + "r" * 16 + "@{}", ["Scheme"] + ["$64$", "$128$", "$256$", "rate"] * 4,
      [[NAMES[s]] + sum([refined(s, *q) for q in FINE], []) for s in ("weno5", "weno7-z", "mp5")],
      " & \\multicolumn{4}{c}{cylinder, $k=0$} & \\multicolumn{4}{c}{cylinder, $k=2$} & \\multicolumn{4}{c}{loop} & \\multicolumn{4}{c}{patch} \\\\\n"
      "\\cmidrule(lr){2-5}\\cmidrule(lr){6-9}\\cmidrule(lr){10-13}\\cmidrule(l){14-17}")
SQUEEZED = [("slotted", 0), ("slotted", 2), ("disc", 1)]
write("model-final-compressible", "@{}l" + "r" * 9 + "@{}", ["Scheme"] + ["$1$", "$5$"] * 3 + ["$0$", "$1$", "$2$"],
      [[NAMES[s]] + [fix(fin("relative", "compressible", f"compressible-{t}", f, s, k, 128)) for f, k in SQUEEZED for t in (1, 5)]
       + [num(fin("error_l1", "compressible", "compressible-1", "sine", s, k, 128)) for k in range(3)] for s in FINALISTS],
      " & \\multicolumn{2}{c}{cylinder, $k=0$} & \\multicolumn{2}{c}{cylinder, $k=2$} & \\multicolumn{2}{c}{disc, $k=1$}"
      " & \\multicolumn{3}{c}{sine, $k$} \\\\\n"
      "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-10}")


def fibered(s, bundle, k):
    e = [fin("error_l1", "bundles", "shear", "q", s, k, n, bundle=bundle) for n in (64, 128)]
    return [num(e[1]), fix(math.log2(e[0] / e[1]), 1)]


write("model-final-bundles", "@{}l" + "r" * 12 + "@{}", ["Scheme"] + ["error", "rate"] * 4 + ["$k=0$", "$1$"] * 2,
      [[NAMES[s]] + sum([fibered(s, b, k) for b in ("tangent", "cotangent") for k in (0, 1)], [])
       + [fix(fin("relative", "bundles", "rotation", "disc", s, k, 128, bundle=b) / (2 if k == 0 else 4)) for b in ("tangent", "cotangent") for k in (0, 1)]
       for s in FINALISTS],
      " & \\multicolumn{4}{c}{vectors, smooth} & \\multicolumn{4}{c}{covectors, smooth} & \\multicolumn{2}{c}{vectors} & \\multicolumn{2}{c}{covectors} \\\\\n"
      + " & \\multicolumn{2}{c}{$k=0$} & \\multicolumn{2}{c}{$k=1$}" * 2 + " & \\multicolumn{2}{c}{disc} & \\multicolumn{2}{c}{disc} \\\\\n"
      "\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(lr){8-9}\\cmidrule(lr){10-11}\\cmidrule(l){12-13}")
write("slide-final", "@{}l" + "r" * 7 + "@{}", ["Scheme", "$k=0$", "$k=1$", "$k=2$", "$k=0$", "loop", "$k=2$", "$k=1$"],
      [[NAMES[s]] + [fix(fin("relative", "swirl", "swirl-4", f, s, k, 128)) for f, k, _ in SWIRLED]
       + [fix(fin("relative", "long", p, f, s, k, 128)) for p, f, k in (LASTING[0], LASTING[2], LASTING[1])]
       + [num(fin("error_l1", "compressible", "compressible-5", "sine", s, 1, 128))] for s in FINALISTS],
      " & \\multicolumn{3}{c}{filaments, $T=4$} & \\multicolumn{3}{c}{ten crossings} & compressed \\\\\n"
      "\\cmidrule(lr){2-4}\\cmidrule(lr){5-7}\\cmidrule(l){8-8}")
growth = {(r["scheme"], r["problem"]): r["error_l1"] for r in read("finalists_growth")
          if (r["cfl"], r["velocity_order"], r["representation"]) == (0.8, 4, "vector")}
write("model-final-growth", "@{}lrrr@{}", ["Scheme", "$t=2$", "$5$", "$10$"],
      [[NAMES[s]] + [num(growth[s, f"sine-{t}"]) for t in (2, 5, 10)] for s in ("centered6", "teno6", "weno7-z", "weno5")])

# ---- Stage 5: three dimensions ----------------------------------------------------------------------------------------
SOLID = ["weno5", "weno7-z", "teno6", "mp5"]
solid = {}
for stage in ("properties", "orders", "jumps", "swirl", "growth"):
    for r in read("solids_" + stage):
        k, radius = r["degree"], {"cross": 0.25, "swirl-1.5": 0.15, "swirl-3": 0.15, "swirl-1.5-slip": 0.15}.get(r["problem"], 0.3)
        # The L1 norm of the initial form: of a ball with one component for k = 0 and 3 and three otherwise, of d of the cone max(1 - r/R, 0)
        # and of d of cone dz, where the mean of |x| over a sphere is r/2.
        ball = 4 / 3 * math.pi * radius**3
        norm = {"ball": ball * (3 if k in (1, 2) else 1), "closed": ball / radius * (1.5 if k == 1 else 1.0)}.get(r["field"], math.nan)
        r["relative"] = r["error_l1"] / norm
        r["excess"] = max(r["undershoot"], r["overshoot"])
        solid[r["grid"], r["problem"], r["field"], r["scheme"], k, r["cells"], "free" if r["bound"] == "carrier" else r["bound"], r["representation"]] = r


def sol(what, problem, field, scheme, k, n, grid="box", bound="free"):
    """A result of stage 5: 0-, 1- and 2-forms have a vector velocity on maps and between slip walls."""
    rep = "flux" if k == 3 or grid == "box" and not problem.endswith("slip") else "vector"
    return solid.get((grid, problem, field, scheme, k, n, bound, rep), {}).get(what, math.nan)


def solid_order(s, k, grid, n):
    e = [sol("error_l1", "sine", "q", s, k, m, grid) for m in (n // 2, n)]
    return [num(e[1]), fix(math.log2(e[0] / e[1]), 1)]


write("model-solid-order", "@{}ll" + "r" * 8 + "@{}", ["Grid", "Scheme"] + ["error", "rate"] * 4,
      [[name if i == 0 else "", NAMES[s]] + sum([solid_order(s, k, g, n) for k in range(4)], [])
       for g, n, name in (("box", 64, "box, $64^3$"), ("wavy-0.1", 32, "wavy, $32^3$")) for i, s in enumerate(SOLID)],
      "".join(f" & \\multicolumn{{2}}{{c}}{{$k={k}$}}" for k in range(4)).replace(" &", " & &", 1)
      + " \\\\\n\\cmidrule(lr){3-4}\\cmidrule(lr){5-6}\\cmidrule(lr){7-8}\\cmidrule(l){9-10}")
BODIES = [("ball", 0, "ball, $k=0$"), ("ball", 1, "$1$"), ("ball", 2, "$2$"), ("ball", 3, "$3$"), ("closed", 1, "closed, $1$"), ("closed", 2, "$2$")]
write("model-solid-jumps", "@{}ll" + "r" * 6 + "@{}", ["Grid", "Scheme"] + [b[2] for b in BODIES],
      [[name if i == 0 else "", NAMES[s]] + [fix(sol("relative", "cross", f, s, k, n, g)) for f, k, _ in BODIES]
       for g, n, name in (("box", 32, "box, $32^3$"), ("box", 64, "box, $64^3$"), ("wavy-0.1", 32, "wavy, $32^3$")) for i, s in enumerate(SOLID)])
SHEETS = (("swirl-1.5", "box", 32, "$T=1.5$, $32^3$", SOLID), ("swirl-1.5", "box", 64, "$T=1.5$, $64^3$", SOLID),
          ("swirl-1.5-slip", "box", 32, "slip walls, $32^3$", ["weno5", "weno7-z"]), ("swirl-1.5", "wavy-0.1", 32, "wavy, $32^3$", ["weno7-z", "teno6"]))
write("model-solid-swirl", "@{}ll" + "r" * 6 + "@{}", ["Case", "Scheme"] + [b[2] for b in BODIES],
      [[name if i == 0 else "", NAMES[s]] + [fix(sol("relative", p, f, s, k, n, g)) for f, k, _ in BODIES]
       for p, g, n, name, schemes in SHEETS for i, s in enumerate(schemes)])
SOLID_BOUNDS = [(0, "free", "$k=0$: none"), (0, "monotone", "$k=0$: monotone"), (0, "smooth-extrema", "$k=0$: smooth extrema"),
                (3, "free", "$k=3$: none"), (3, "global", "$k=3$: global"), (3, "flux-limiter", "$k=3$: flux limiter")]
write("model-solid-bounds", "@{}l" + "r" * 8 + "@{}", ["Bound"] + ["error", "excess"] * 4,
      [[label] + sum([[fix(sol("relative", "swirl-1.5", "ball", s, k, 32, bound=b)), num(sol("excess", "swirl-1.5", "ball", s, k, 32, bound=b), 0)]
                      for s in SOLID], []) for k, b, label in SOLID_BOUNDS],
      "".join(f" & \\multicolumn{{2}}{{c}}{{{NAMES[s]}}}" for s in SOLID)
      + " \\\\\n\\cmidrule(lr){2-3}\\cmidrule(lr){4-5}\\cmidrule(lr){6-7}\\cmidrule(l){8-9}")
write("slide-solid", "@{}l" + "r" * 6 + "@{}", ["Scheme", "ball, $k=0$", "ball, $k=2$", "closed, $k=2$", "sheet, $k=0$", "sheet, $k=1$", "smooth, $k=1$"],
      [[NAMES[s]] + [fix(sol("relative", "cross", f, s, k, 64)) for f, k in (("ball", 0), ("ball", 2), ("closed", 2))]
       + [fix(sol("relative", "swirl-1.5", "ball", s, k, 64)) for k in (0, 1)] + [num(sol("error_l1", "sine", "q", s, 1, 32, "wavy-0.1"))] for s in SOLID])
write("model-solid-growth", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$t=2$", "$5$", "$10$"] * 2,
      [[NAMES[s]] + [num(sol("error_l1", f"sine-{t}", "q", s, k, 16, "wavy-0.1")) for k in (1, 2) for t in (2, 5, 10)] for s in ["centered6", *SOLID]],
      " & \\multicolumn{3}{c}{$k=1$} & \\multicolumn{3}{c}{$k=2$} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}")

# ---- Stage 6: cost ----------------------------------------------------------------------------------------------------
# The fastest of the three repeats of a run, and the error over the integral of the form.
cost, spread = {}, {}
for r in read("cost_error"):
    problem, _ = r["problem"].rsplit("-r", 1)
    k, ball = r["degree"], 4 / 3 * math.pi * 0.15**3
    norm = {"ball": ball * (3 if k in (1, 2) else 1), "slotted": slotted, "cone": 4 * R}.get(r["field"], math.nan)
    key = problem.split("-")[0], r["dim"], k, r["scheme"], r["cells"]
    e = r["error_l1"] / (norm if r["field"] != "q" else 1.0)
    cost[key] = min(cost.get(key, (math.inf, e)), (r["seconds"], e))
    spread.setdefault(key, []).append(r["seconds"])
CELLS = {(2, k): (32, 64, 128) for k in range(3)} | {(3, k): (16, 32, 48) if k in (0, 3) else (16, 24, 32) for k in range(4)}


def work(problem, dim, k, s):
    """[(seconds, error)] of a scheme, one for each grid."""
    return [cost.get((problem, dim, k, s, n), (math.nan, math.nan)) for n in CELLS[dim, k]]


def time_to(problem, dim, k, s):
    """The time a scheme takes for the error of WENO5 on its finest grid, over that of WENO5, read off the lines of the figure."""
    (goal_time, goal), points = work(problem, dim, k, "weno5")[-1], work(problem, dim, k, s)
    if points[0][1] < goal:
        return f"$<${points[0][0] / goal_time:.2g}"
    for (t0, e0), (t1, e1) in zip(points, points[1:]):
        if e1 <= goal or (t1, e1) == points[-1]:
            return fix(t0 * (t1 / t0) ** (math.log(goal / e0) / math.log(e1 / e0)) / goal_time, 2)


COLUMNS = [(p, d, k) for p in ("sine", "swirl") for d in (2, 3) for k in range(d + 1)]
HEAD = (" & \\multicolumn{7}{c}{smooth} & \\multicolumn{7}{c}{filaments and sheets} \\\\\n\\cmidrule(lr){2-8}\\cmidrule(l){9-15}\n"
        + (" & \\multicolumn{3}{c}{2D} & \\multicolumn{4}{c}{3D}" * 2)
        + " \\\\\n\\cmidrule(lr){2-4}\\cmidrule(lr){5-8}\\cmidrule(lr){9-11}\\cmidrule(l){12-15}\n")
KS = [f"${k}$" for _, _, k in COLUMNS]
write("model-cost-run", "@{}l" + "r" * 14 + "@{}", ["$k$", *KS],
      [[NAMES[s]] + [fix(work(*c, s)[-1][0] / work(*c, "weno5")[-1][0], 2) for c in COLUMNS] for s in FINALISTS], HEAD)
write("model-cost-equal", "@{}l" + "r" * 14 + "@{}", ["$k$", *KS],
      [[NAMES[s]] + ["--" if math.isnan(work(*c, s)[-1][0]) else time_to(*c, s) for c in COLUMNS] for s in FINALISTS[1:]], HEAD)
write("slide-cost", "@{}l" + "r" * 6 + "@{}", ["Scheme"] + ["$k=0$, 2D", "$k=1$, 2D", "$k=2$, 2D", "$k=0$, 3D", "$k=2$, 3D", "$k=3$, 3D"],
      [[NAMES[s]] + [fix(work("swirl", d, k, s)[-1][0] / work("swirl", d, k, "weno5")[-1][0], 1) + " / " + time_to("swirl", d, k, s)
                     for d, k in ((2, 0), (2, 1), (2, 2), (3, 0), (3, 2), (3, 3))] for s in FINALISTS[1:5]])

fig, axes = plt.subplots(2, 4, figsize=(7.6, 4.1))
PANELS = [("sine", 2, 1), ("swirl", 2, 0), ("swirl", 2, 1), ("swirl", 2, 2), ("sine", 3, 2), ("swirl", 3, 0), ("swirl", 3, 2), ("swirl", 3, 3)]
for a, (problem, dim, k) in zip(axes.flat, PANELS):
    for s in FINALISTS:
        points = work(problem, dim, k, s)
        if not math.isnan(points[0][0]):
            c, m, ls = STYLE[s]
            a.loglog(*zip(*points), color=c, marker=m, ls=ls, lw=1.2, label=NAMES[s])
    if (problem, dim) == ("sine", 3):
        a.set_xticks([3, 10, 30], ["3", "10", "30"])
    a.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.set_title(("smooth" if problem == "sine" else "filaments" if dim == 2 else "sheet") + f", {dim}D, $k={k}$", fontsize=9)
    if problem == "swirl":
        ticks = [v for v in (0.02, 0.03, 0.05, 0.1, 0.2, 0.3, 0.5, 1.0) if a.get_ylim()[0] < v < a.get_ylim()[1]]
        a.set_yticks(ticks, [f"{v:g}" for v in ticks])
        a.yaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    a.grid(axis="y", lw=0.4, color="#dddddd")
for a in axes[:, 0]:
    a.set_ylabel("$L^1$ error")
for a in axes[1]:
    a.set_xlabel("time of the run [s]")
fig.tight_layout()
fig.legend(*axes[0, 0].get_legend_handles_labels(), loc="lower center", ncol=6, bbox_to_anchor=(0.5, -0.05), fontsize=8)
fig.savefig(out / "model-cost.pdf")

step = {}
for r in read("cost_options"):
    key = r["scheme"], r["degree"], "slip" if "slip" in r["problem"] else r["grid"] if r["grid"] != "box" else r["bound"]
    step[key] = min(step.get(key, math.inf), 1e3 * r["seconds"] / r["steps"])
OPTIONS = [("monotone", "monotone bound"), ("smooth-extrema", "smooth extrema"), ("positive", "positive"), ("global", "global bound"),
           ("local-star", "local bound, star"), ("flux-limiter", "flux limiter"), ("wavy-0.1", "wavy grid"), ("rough", "rough grid"), ("slip", "slip walls")]
write("model-cost-options", "@{}l" + "r" * 6 + "@{}", ["A step with"] + ["$k=0$", "$1$", "$2$"] * 2,
      [["nothing else [ms]"] + [fix(step[s, k, "free"], 2) for s in ("weno5", "weno7-z") for k in range(3)], "\\midrule"]
      + [[label] + [fix(step[s, k, o] / step[s, k, "free"], 2) if (s, k, o) in step else "--" for s in ("weno5", "weno7-z") for k in range(3)]
         for o, label in OPTIONS],
      " & \\multicolumn{3}{c}{WENO5} & \\multicolumn{3}{c}{WENO7-Z} \\\\\n\\cmidrule(lr){2-4}\\cmidrule(l){5-7}\n")
far = [max(v) / min(v) for v in spread.values() if min(v) > 1]
print(f"cost: {len(far)} runs over a second, slowest over fastest repeat: median {np.median(far):.2f}, largest {max(far):.2f}")
