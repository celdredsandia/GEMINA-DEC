#!/usr/bin/env python3
"""The finalists on other grids, stage 4 of the thermal shallow water study: stretched, with walls, the annulus, and thin layers.

    python grids.py <gemina-run> <data directory> [--stage exact reference nonlinear steps thin] [--jobs 3] [--only TEXT] [--cells N ...]

exact:      steady and carried flows with a known solution. Errors are the largest over the run, relative.
reference:  flows without one on a fine grid with one scheme of each form; averages over the coarse cells are kept.
nonlinear:  these flows on coarser grids against that reference, over all cells and over those away from walls.
steps:      time integrators, for one scheme of each form.
thin:       layers whose waves are as slow as the flow or slower.
Lines that are in the data already are skipped. The Lie-Poisson form takes a face velocity of order 4 only without walls, or with
`momentum_advection: velocity-gradient`: DecLib++'s adjoint fiber term, its default for the momentum, has no fourth order next to a wall.
"""
import argparse
import concurrent.futures
import copy
import csv
import os
import pathlib
import subprocess
import tempfile
import threading

import h5py
import numpy as np
import yaml

import accuracy
from accuracy import BALANCED, DAY, bal
from runs import F, GRIDS, L, S_RATIO, SWEEPS, cf, cf_lie, lp

GRIDS = dict(GRIDS, **{"stretched channel": dict(periodic=[True, False], geometry=dict(type="stretched", amplitude=0.053))})
WALLS = [g for g in GRIDS if g not in ("periodic", "stretched")]
GRADIENT = dict(momentum_advection="velocity-gradient")


def dual(scheme):
    return dict(copy.deepcopy(scheme), mapping="straight-on-primal")


CF = {
    "CF weno5, q weno5": cf(),
    "CF lie weno5-z, q weno5": cf_lie("weno5-z"),
    "CF lie weno7-z, q weno5": cf_lie("weno7-z"),
    "CF lie weno5, mixing ratios, q weno5": cf_lie("weno5", S_RATIO),
    "CF centred, q weno5": cf("centered", "ratio-of-means", "weno5"),
    "CF centred, S/h weno5, q weno5": cf("centered", "ratio-weno5", "weno5"),
    "CF weno5, q weno5, dual cells": dual(cf()),
}
LP = {
    "LP weno5, pointwise": lp(),
    "LP weno7-z, pointwise": lp("weno7-z"),
    "LP weno5, balanced": bal(),
    "LP weno7-z, balanced": bal("weno7-z"),
    "LP weno5, mixing ratios, balanced": bal(extra=S_RATIO),
    "LP weno5, order 4 velocity, velocity gradient, pointwise": lp(extra=GRADIENT, velocity_order=4),
    "LP weno5, order 4 velocity, velocity gradient, balanced": bal(extra=GRADIENT, velocity_order=4),
}
LP4 = {
    "LP weno5, order 4 velocity, pointwise": lp(velocity_order=4),
    "LP weno5-z, order 4 velocity, pointwise": lp("weno5-z", velocity_order=4),
    "LP weno7-z, order 4 velocity, pointwise": lp("weno7-z", velocity_order=4),
    "LP weno5, order 4 velocity, mixing ratios, pointwise": lp(extra=S_RATIO, velocity_order=4),
    "LP weno5, order 4 velocity, balanced": bal(velocity_order=4),
}
# Not on the grids with walls: they add nothing to the other three there.
PERIODIC_ONLY = ("LP weno5-z, order 4 velocity, pointwise", "LP weno5, order 4 velocity, mixing ratios, pointwise")
# For thin layers only: is a failure of CF due to its kinetic energy or to its upwinding?
CF_THIN = {
    "CF centred, q centred": cf("centered", "ratio-of-means", "centered"),
    "CF weno5, q weno5, K blended 0.75": cf(energy=dict(scheme="blended", blend=0.75)),
    "CF weno5, q weno5, K hollingsworth 1/3": cf(energy=dict(scheme="hollingsworth", cross_weight=1 / 3)),
    "CF centred, q centred, K hollingsworth 1/3": cf("centered", "ratio-of-means", "centered", energy=dict(scheme="hollingsworth", cross_weight=1 / 3)),
    "CF centred, q weno5, K hollingsworth 1/3": cf("centered", "ratio-of-means", "weno5", energy=dict(scheme="hollingsworth", cross_weight=1 / 3)),
}
SCHEMES = {**CF, **CF_THIN, **LP, **LP4}


def schemes(grid):
    """The schemes that @p grid takes."""
    return [s for s in SCHEMES if s not in CF_THIN and (s not in PERIODIC_ONLY or grid not in WALLS)]


# Problems: grids, Coriolis parameter, final time, initial conditions, box ------------------------------------------------

JET = dict(U0=20.0, f0=F, H0=3000.0, delta=0.05)
THIN = dict(shape="sine", wavenumbers=[0, 1], phase=[np.pi / 2, np.pi / 2], amplitude=1.0e-4 * 20.0 * 2.0e6 / (2 * np.pi * 9.80616))
EXACT = {
    "jet": (("stretched", "channel", "stretched channel"), F, DAY, dict(name="zonal-flow", params=dict(JET, profile="sine"))),
    "wall jet": (("channel", "stretched channel"), F, DAY, dict(name="zonal-flow", params=dict(JET, profile="uniform"))),
    "diagonal jet": (("stretched",), F, DAY, dict(name="zonal-flow", params=dict(JET, profile="sine", diagonal=True))),
    "vortex": (("stretched", "box", "stretched box"), F, DAY, dict(name="thermal-vortex", params=dict(U0=20.0, f=F, radius=2.0e6, power=4.0))),
    "carried vortex": (("stretched",), 0.0, DAY, dict(name="thermal-vortex", params=dict(U0=20.0, f=0.0, radius=2.0e6, power=4.0, velocity=[30.0, 20.0]))),
    "smooth patch": (("stretched",), 0.0, DAY, dict(name="buoyancy-patch", params=dict(velocity=[30.0, 20.0], jump=0.2))),
    "round vortex": (("annulus",), F, DAY, dict(name="thermal-vortex", params=dict(profile="gaussian", U0=12.0, f=F, H0=1500.0, radius=3.0e6))),
}
NONLINEAR = {
    "double vortex": (("stretched", "box", "stretched box"), F, 2 * DAY, dict(name="double-vortex", params=dict(f=F))),
    "disturbed vortex": (("annulus",), F, 2 * DAY, dict(name="thermal-vortex", params=dict(profile="gaussian", U0=12.0, f=F, H0=1500.0, radius=3.0e6, perturbation=dict(amplitude=0.1, waves=3)))),
}
# c/U is 0.1 for the jet, over a topography that follows its surface, and 1 and 0.5 for a vortex with the rotation against f, which fills the box with filaments.
SLOW = {
    "thin jet": (("periodic",), 1.0e-4, 2 * DAY, dict(name="zonal-flow", params=dict(profile="sine", U0=20.0, f0=1.0e-4, H0=0.4079069, topography=THIN)), dict(lengths=[2.0e6, 2.0e6]), THIN),
    **{f"thin vortex, c/U = {c:g}": (("periodic", "box"), 1.0, 40.0, dict(name="thermal-vortex", params=dict(profile="gaussian", U0=-0.5, f=1.0, s0=(0.5 * c)**2, H0=1.0, radius=0.5, perturbation=dict(amplitude=0.05, waves=4))),
                                     dict(origin=[-2.0, -2.0], lengths=[4.0, 4.0]), None) for c in (1.0, 0.5)},
}
PROBLEMS = {**EXACT, **NONLINEAR, **SLOW}
REFERENCES = {g: (("CF lie weno7-z, q weno5", "LP weno7-z, order 4 velocity, pointwise") if g not in WALLS else ("CF lie weno7-z, q weno5", "LP weno7-z, balanced")) for g in GRIDS}
STEPS = {"ssprk3": ("ssprk3", None), "ssprk104": ("ssprk104", None), "3 sweeps, closed": ("energy-conserving", dict(solver="sweeps", sweeps=3, quadrature_points=3)),
         "converged sweeps": ("energy-conserving", dict(SWEEPS, quadrature_points=3))}
STORES = ("grids-reference.npz", "stars-reference.npz")   # the reference fields of the nonlinear problems
FIELDS = ("name", "problem", "grid", "scheme", "cells", "integrator", "cfl", "status", "steps", "seconds", "error_h", "error_S", "error_u", "linf_S", "end_h", "end_S", "inner_h", "inner_S",
          "energy", "enstrophy", "variance", "noise_h", "noise_buoyancy", "noise_vorticity", "min_h", "min_buoyancy", "max_buoyancy", "min_buoyancy_0", "max_buoyancy_0")


def configuration(problem, grid, scheme, n, integrator, cfl):
    s = SCHEMES[scheme]
    _, f, time, ic, box, topography = (*PROBLEMS[problem], dict(lengths=[L, L]), None)[:6] if len(PROBLEMS[problem]) == 4 else PROBLEMS[problem]
    wide = s["form"] == "lie-poisson" or s["bracket"]["transport"].get("scheme") == "lie"
    mesh = dict(dim=2, cells=[n, 4 * n] if grid == "annulus" else [n, n], grid_mapping=s["mapping"], stencil_width=4 if wide else 3, **GRIDS[grid])
    if grid != "annulus":
        mesh |= box
    bracket = dict(s["bracket"], type=s["form"])
    if f:
        bracket["coriolis"] = f
    else:
        bracket.pop("coriolis_force", None)
    method, options = STEPS[integrator]
    return {"mesh": mesh, "model": dict(poisson_brackets=[bracket], hamiltonian=dict(type="thermal-shallow-water", **s["hamiltonian"], **(dict(topography=topography) if topography else {}))),
            "initial-conditions": copy.deepcopy(ic), "timestepping": dict(method=method, cfl=cfl, final_time=time, **({method: options} if options else {})), "output": dict(stats_every=4)}


# Fields: integrals over the cells, whose sums over the coarse cells need no geometry --------------------------------------

def coarse(a, shape):
    k, m = a.shape[0] // shape[0], a.shape[1] // shape[1]
    return a.reshape(shape[0], k, shape[1], m).sum((1, 3))


def integrals(path):
    """h and S, and the areas of the cells from their corners (1 on a uniform grid, whose file has no corners)."""
    with h5py.File(path) as f:
        x = np.asarray(f["meshes/mesh/coordinates/vertex"]) if "coordinates" in f["meshes/mesh"] else None
        out = {k: np.asarray(f[f"forms/{k}/element"][-1]).squeeze() for k in ("h", "S")}
    if x is None:
        return out, np.ones(out["h"].shape)
    a, b = x[1:, 1:] - x[:-1, :-1], x[1:, :-1] - x[:-1, 1:]
    return out, 0.5 * np.abs(a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0])


def difference(a, b, area, part):
    """The L2 norm of the difference of two densities, relative to the variation of the second."""
    a, b, w = (v[part] for v in (a, b, area))
    mean = b.sum() / w.sum()
    return np.sqrt(((a - b)**2 / w).sum() / ((b - mean * w)**2 / w).sum())


def inner(shape, grid):
    """The cells away from walls by at least an eighth of the grid."""
    part = np.ones(shape, bool)
    for axis in (0, 1):   # the arrays have y first
        periodic = GRIDS[grid]["periodic"]
        if not (periodic if isinstance(periodic, bool) else periodic[1 - axis]):
            k = shape[axis] // 8
            part &= np.moveaxis((np.arange(shape[axis]) >= k) & (np.arange(shape[axis]) < shape[axis] - k) & np.ones(shape[1 - axis], bool)[:, None], -1, axis)
    return part


# One run --------------------------------------------------------------------------------------------------------------------

def execute(binary, data, problem, grid, scheme, n, integrator="ssprk3", cfl=0.4, keep=False):
    row = dict(name=" | ".join(map(str, (problem, grid, scheme, n, integrator, cfl))), problem=problem, grid=grid, scheme=scheme, cells=n, integrator=integrator, cfl=cfl, status="ok")
    c = configuration(problem, grid, scheme, n, integrator, cfl)
    with tempfile.TemporaryDirectory() as tmp:
        c["output"]["directory"] = f"{tmp}/out"
        if problem in NONLINEAR:
            c["output"]["fields_every"] = 10**9
        path = pathlib.Path(tmp, "run.yaml")
        yaml.Dumper.ignore_aliases = lambda *_: True
        path.write_text(yaml.dump(c))
        start = os.times().elapsed
        r = subprocess.run([binary, str(path), "-declib_kernels", "pernode"], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        row["seconds"] = round(os.times().elapsed - start, 2)
        if r.returncode:
            lines = [x for x in (r.stderr + r.stdout).splitlines() if x.strip()]
            return dict(row, status="failed: " + next((x for x in lines if "rror" in x), lines[-1] if lines else "?")[:200]), {}
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            d = {k: np.asarray(v[()], float) for k, v in f["statistics"].items() if v.ndim == 1}
        known = problem in EXACT or problem == "thin jet"
        out = accuracy.measure(d, "jet" if known else "")
        row.update({k: v for k, v in out.items() if k in FIELDS})
        if known:
            box = c["mesh"].get("lengths", [np.pi * 7.0e6, 3.0e6])   # or the area of the annulus
            row["linf_S"] = f"{d['error_linf_S'].max() * box[0] * box[1] / d['mass_S'][0]:.6e}"   # relative to the mean of S
        if not np.isfinite(float(row["energy"])):
            return dict(row, status="failed: not finite"), {}
        if problem in NONLINEAR and SCHEMES[scheme]["mapping"] == "twisted-on-primal":   # other cells have no common averages
            q, area = integrals(f"{tmp}/out/fields.h5")
            small = (256, 64) if grid == "annulus" else (64, 64)
            if keep:
                return row, {f"{problem} {grid} {k}": (coarse(v, small), coarse(area, small)) for k, v in q.items()}
            ref = next((r for r in (np.load(data / f) for f in STORES if (data / f).exists()) if f"{problem} {grid} S" in r), None)
            if ref is not None:
                shape = tuple(min(a, b) for a, b in zip(small, area.shape))
                w = coarse(area, shape)
                for k in ("h", "S"):
                    b = coarse(ref[f"{problem} {grid} {k}"], shape)
                    row[f"end_{k}"] = f"{difference(coarse(q[k], shape), b, w, np.ones(shape, bool)):.6e}"
                    row[f"inner_{k}"] = f"{difference(coarse(q[k], shape), b, w, inner(shape, grid)):.6e}"
    return row, {}


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binary")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", default=["exact", "reference", "nonlinear", "steps", "thin"])
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--only", default="", help="names with this text")
    p.add_argument("--cells", type=int, nargs="+", help="cells along an axis, in place of the stage's own")
    a = p.parse_args()
    if "reference" in a.stage:
        jobs = [(q, g, s) for q, v in NONLINEAR.items() for g in v[0] for s in REFERENCES[g]]
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            fields, apart = {}, {}
            for row, q in pool.map(lambda j: execute(a.binary, a.data, *j, 128 if j[1] == "annulus" else 256, keep=True), jobs):
                print(row["name"], row["seconds"], row["status"], flush=True)
                for k, (v, w) in q.items():   # the mean of the two forms, and how far they are apart
                    apart[k] = difference(fields[k], v, w, np.ones(v.shape, bool)) if k in fields else 0
                    fields[k] = (fields[k] + v) / 2 if k in fields else v
        np.savez_compressed(a.data / "grids-reference.npz", **fields, **{f"apart {k}": v for k, v in apart.items()})
        print({k: round(float(v), 4) for k, v in apart.items()})
    size = a.cells or (32, 64)
    few = ("CF lie weno7-z, q weno5", "CF weno5, q weno5")
    jobs = {"exact": [(q, g, s, n) for n in size for g in GRIDS for s in schemes(g) for q, v in EXACT.items() if g in v[0]],
            "nonlinear": [(q, g, s, n) for n in size for g in GRIDS for s in schemes(g) for q, v in NONLINEAR.items() if g in v[0]],
            "steps": [(q, g, s, 64, i, c) for q, v in NONLINEAR.items() for g in v[0] if g != "stretched box" for s in (*few, REFERENCES[g][1]) for i in STEPS for c in (0.4, 0.8)
                      if g != "annulus" or i != "converged sweeps"],   # hours, for no gain on the other grids
            "thin": [(q, g, s, n) for q, v in SLOW.items() for n in size for g in v[0]
                     for s in (*schemes(g), *CF_THIN) if g not in WALLS or "gradient" not in s]}   # ten times slower between walls
    lock = threading.Lock()
    for stage in (s for s in a.stage if s != "reference"):
        out = a.data / f"grids-{stage}.csv"
        done = {r["name"] for r in csv.DictReader(open(out))} if out.exists() else set()
        todo = [j for j in jobs[stage] if (name := " | ".join(map(str, (*j, "ssprk3", 0.4)[:6]))) not in done and a.only in name]
        print(f"{stage}: {len(todo)} runs, {len(done)} done before", flush=True)
        with open(out, "a", newline="") as f, concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            w = csv.DictWriter(f, FIELDS, restval="", lineterminator="\n")
            if not done:
                w.writeheader()

            def work(j):
                row, _ = execute(a.binary, a.data, *j)
                with lock:
                    w.writerow(row)
                    f.flush()
                    if row["status"] != "ok":
                        print(row["name"], row["status"], flush=True)
            list(pool.map(work, todo))


if __name__ == "__main__":
    main()
