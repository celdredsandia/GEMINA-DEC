#!/usr/bin/env python3
"""Accuracy of the schemes, stage 3 of the thermal shallow water study, on the periodic box.

    python accuracy.py <gemina-run> <data directory> [--stage exact reference nonlinear long finalists] [--jobs 3] [--only TEXT] [--cells N ...]

exact:      steady and carried flows with a known solution. Errors are the largest over the run, relative.
finalists:  the problems of `exact` and `nonlinear` on 128 x 128 cells with the schemes of FINALISTS.
reference:  the double vortex on 256 x 256 cells with one scheme of each form; its depth and buoyancy, averaged over the coarse cells, are kept.
nonlinear:  the double vortex on coarser grids against that reference.
long:       the double vortex for 20 days and the thermal instability of a vortex, for noise, bounds and failures.
Lines that are in the data already are skipped.
"""
import argparse
import concurrent.futures
import csv
import os
import pathlib
import subprocess
import tempfile
import threading

import h5py
import numpy as np
import yaml

from runs import F, L, MEANS, S_RATIO, cf, cf_lie, lp

BALANCED = dict(coriolis_force="balanced")
CENTRED = ("centered", "ratio-of-means")


def bal(reconstruction="weno5", extra=None, **transport):
    return lp(reconstruction, dict(BALANCED, **(extra or {})), **transport)


def m(reconstruction):
    return dict(per_variable=dict(m=dict(reconstruction=reconstruction)))


def lie_centred_q(reconstruction, edge):
    s = cf_lie(reconstruction)
    s["bracket"]["vorticity"] = dict(edge=edge)
    return s


BLEND, H4, H3 = dict(scheme="blended", blend=0.75), dict(scheme="hollingsworth", cross_weight=0.25), dict(scheme="hollingsworth", cross_weight=1 / 3)
SCHEMES = {
    # Curl form with centred transport: the edge value of q, then the kinetic energy.
    "CF centred, q centred": cf(*CENTRED, "centered"),
    "CF centred, q centered4": cf(*CENTRED, "centered4"),
    "CF centred, q weno3": cf(*CENTRED, "weno3"),
    "CF centred, q weno5": cf(*CENTRED, "weno5"),
    "CF centred, q apvm": cf(*CENTRED, "apvm"),
    "CF centred, q weno5, K blended 0.75": cf(*CENTRED, "weno5", energy=BLEND),
    "CF centred, q weno5, K hollingsworth 1/4": cf(*CENTRED, "weno5", energy=H4),
    "CF centred, q weno5, K hollingsworth 1/3": cf(*CENTRED, "weno5", energy=H3),
    "CF centred, q weno5, f combined": cf(*CENTRED, "weno5", coriolis_edge="combined"),
    # Upwinded transport in index space.
    "CF upwind, q weno5": cf("upwind", "upwind", "weno5"),
    "CF weno3, q weno3": cf("weno3", "weno3", "weno3"),
    "CF weno5, q weno5": cf(),
    "CF weno5, q apvm": cf(edge="apvm"),
    "CF weno5, q weno5, K hollingsworth 1/3": cf(energy=H3),
    "CF weno5, S centred, q weno5": cf("weno5", "ratio-of-means", "weno5"),
    "CF centred, S/h weno5, q weno5": cf("centered", "ratio-weno5", "weno5"),
    "CF weno5, S/h weno5, q weno5": cf("weno5", "ratio-weno5", "weno5"),
    # Transport of the Lie-Poisson form.
    "CF lie centered4, q centered4": lie_centred_q("centered4", "centered4"),
    "CF lie centered4, q weno5": lie_centred_q("centered4", "weno5"),
    **{f"CF lie {r}, q weno5": cf_lie(r) for r in ("weno5", "weno5-z", "weno7-z", "teno6", "mp5")},
    "CF lie weno5, order 4 velocity, q weno5": cf_lie("weno5", velocity_order=4),
    "CF lie weno5, mixing ratios, q weno5": cf_lie("weno5", S_RATIO),
    # Lie-Poisson form.
    "LP centred, pointwise": lp("centered"),
    "LP weno5, pointwise": lp(),
    "LP centred": bal("centered"),
    "LP centred, momentum of the means": bal("centered", MEANS),
    "LP centred, momentum of the means, pointwise": lp("centered", MEANS),
    "LP centred, momentum of the means, order 4 velocity, pointwise": lp("centered", MEANS, velocity_order=4),
    **{f"LP {r}": bal(r) for r in ("centered4", "centered6", "upwind", "weno3", "weno5", "weno5-z", "weno7-z", "teno6", "mp5", "ppm")},
    **{f"LP h S centred, m {r}": bal("centered", m(r)) for r in ("weno3", "weno5", "weno7-z", "teno6", "mp5")},
    "LP h S centered4, m weno5": bal("centered4", m("weno5")),
    "LP h S centred, m weno5, velocity gradient": bal("centered", dict(m("weno5"), momentum_advection="velocity-gradient")),
    "LP weno5, order 4 velocity": bal(velocity_order=4),
    "LP centred, order 4 velocity": bal("centered", velocity_order=4),
    "LP centered4, order 4 velocity": bal("centered4", velocity_order=4),
    "LP h S centred, m weno5, order 4 velocity": bal("centered", m("weno5"), velocity_order=4),
    "LP weno5, order 4 velocity, pointwise": lp(velocity_order=4),
    "LP weno7-z, order 4 velocity, pointwise": lp("weno7-z", velocity_order=4),
    "LP weno5, order 4 velocity, mixing ratios, pointwise": lp(extra=S_RATIO, velocity_order=4),
    "LP weno5-z, order 4 velocity": bal("weno5-z", velocity_order=4),
    "LP weno7-z, order 4 velocity": bal("weno7-z", velocity_order=4),
    "LP weno5, order 4 velocity, mixing ratios": bal(extra=S_RATIO, velocity_order=4),
    "LP weno5, sharp switch": bal(upwind_switch="sign"),
    "LP weno5, mixing ratios": bal(extra=S_RATIO),
}
REFERENCES = ("CF centred, q weno5", "LP h S centred, m weno5")
# Kept for the finer grid: the best of each form for flows with a varying buoyancy, and the plain second order scheme of each to compare.
FINALISTS = ("CF weno5, q weno5", "CF lie weno5-z, q weno5", "CF lie weno7-z, q weno5", "CF lie weno5, mixing ratios, q weno5", "CF centred, q weno5", "CF centred, S/h weno5, q weno5",
             "LP weno5, order 4 velocity", "LP weno5-z, order 4 velocity", "LP weno7-z, order 4 velocity", "LP weno5, order 4 velocity, mixing ratios", "LP weno5",
             "LP weno5, order 4 velocity, pointwise", "LP weno7-z, order 4 velocity, pointwise", "LP weno5, order 4 velocity, mixing ratios, pointwise")


# Problems: Coriolis parameter, box, final time, initial conditions -----------------------------------------------------------

DAY = 86400.0
BOX = dict(lengths=[L, L])
PROBLEMS = {
    # Thermal jets of 20 m/s, c/U about 9, along the grid and at 45 degrees to it.
    "jet": (F, BOX, DAY, dict(name="zonal-flow", params=dict(profile="sine", U0=20.0, f0=F, H0=3000.0, delta=0.05))),
    "diagonal jet": (F, BOX, DAY, dict(name="zonal-flow", params=dict(profile="sine", U0=20.0, f0=F, H0=3000.0, delta=0.05, diagonal=True))),
    "vortex": (F, BOX, DAY, dict(name="thermal-vortex", params=dict(U0=20.0, f=F, radius=2.0e6, power=4.0))),
    "carried vortex": (0.0, BOX, DAY, dict(name="thermal-vortex", params=dict(U0=20.0, f=0.0, radius=2.0e6, power=4.0, velocity=[30.0, 20.0]))),
    "smooth patch": (0.0, BOX, DAY, dict(name="buoyancy-patch", params=dict(velocity=[30.0, 20.0], jump=0.2))),
    "sharp patch": (0.0, BOX, DAY, dict(name="buoyancy-patch", params=dict(velocity=[30.0, 20.0], jump=0.2, width=0.0))),
    "double vortex": (F, BOX, 2 * DAY, dict(name="double-vortex", params=dict(f=F))),
    "double vortex, 20 days": (F, BOX, 20 * DAY, dict(name="double-vortex", params=dict(f=F))),
    "thermal instability": (1.0, dict(origin=[-4.0, -4.0], lengths=[8.0, 8.0]), 100.0,
                            dict(name="thermal-vortex", params=dict(profile="gaussian", U0=0.1, f=1.0, s0=1.0, H0=1.0, radius=1.0, perturbation=dict(amplitude=0.01, waves=4)))),
}
EXACT = ("jet", "diagonal jet", "vortex", "carried vortex", "smooth patch", "sharp patch")
FIELDS = ("name", "problem", "scheme", "cells", "cfl", "status", "steps", "seconds", "error_h", "error_S", "error_u", "end_h", "end_S", "energy", "enstrophy", "variance",
          "noise_h", "noise_buoyancy", "noise_vorticity", "min_h", "min_buoyancy", "max_buoyancy", "min_buoyancy_0", "max_buoyancy_0", "momentum")


def configuration(problem, scheme, n, cfl):
    s = SCHEMES[scheme]
    f, box, time, ic = PROBLEMS[problem]
    wide = s["form"] == "lie-poisson" or s["bracket"]["transport"].get("scheme") == "lie"
    return {"mesh": dict(dim=2, cells=[n, n], periodic=True, grid_mapping=s["mapping"], stencil_width=4 if wide else 3, **box),
            "model": dict(poisson_brackets=[dict(type=s["form"], coriolis=f, **s["bracket"]) if f else dict({k: v for k, v in s["bracket"].items() if k != "coriolis_force"}, type=s["form"])],
                          hamiltonian=dict(type="thermal-shallow-water", **s["hamiltonian"])),
            "initial-conditions": ic, "timestepping": dict(method="ssprk3", cfl=cfl, final_time=time), "output": dict(stats_every=4)}


def coarse(a, n):
    k = a.shape[0] // n
    return a.reshape(n, k, n, k).mean((1, 3))


def scalars(path):
    """Depth and buoyancy density of the last output in every cell, times the area of the box (the file has integrals over the cells)."""
    with h5py.File(path) as f:
        return {k: (a := np.asarray(f[f"forms/{k}/element"][-1]).squeeze()) * a.size for k in ("h", "S")}


def measure(d, problem):
    e = d["energy"] if "energy" in d else d["kinetic_energy"] + d["potential_energy"]
    out = dict(steps=int(d["step"][-1]), energy=e[-1] / e[0] - 1, enstrophy=d["potential_enstrophy"][-1] / d["potential_enstrophy"][0] - 1 if d["potential_enstrophy"][0] else "",
               variance=d["buoyancy_variance"][-1] / d["buoyancy_variance"][0] - 1, min_h=d["min_h"].min(), min_buoyancy=d["min_buoyancy"].min(), max_buoyancy=d["max_buoyancy"].max(),
               min_buoyancy_0=d["min_buoyancy"][0], max_buoyancy_0=d["max_buoyancy"][0],
               momentum=max(np.abs(d[k] - d[k][0]).max() for k in ("momentum_x", "momentum_y")) / d["mass_h"][0])
    for k in ("noise_h", "noise_buoyancy", "noise_vorticity"):
        out[k] = d[k][-1]
    if problem in EXACT:
        out |= dict(error_h=d["error_h"].max(), error_S=d["error_S"].max(), error_u=d["error_v" if "error_v" in d else "error_m"].max(), end_h=d["error_h"][-1], end_S=d["error_S"][-1])
    return {k: v if isinstance(v, (int, str)) else f"{v:.6e}" for k, v in out.items()}


def execute(binary, data, problem, scheme, n, cfl, keep=False):
    row = dict(name=f"{problem} | {scheme} | {n} | {cfl}", problem=problem, scheme=scheme, cells=n, cfl=cfl, status="ok")
    c = configuration(problem, scheme, n, cfl)
    with tempfile.TemporaryDirectory() as tmp:
        c["output"]["directory"] = f"{tmp}/out"
        if problem == "double vortex":
            c["output"]["fields_every"] = 10**9
        path = pathlib.Path(tmp, "run.yaml")
        path.write_text(yaml.safe_dump(c))
        start = os.times().elapsed
        r = subprocess.run([binary, str(path), "-declib_kernels", "pernode"], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        row["seconds"] = round(os.times().elapsed - start, 2)
        if r.returncode:
            lines = [x for x in (r.stderr + r.stdout).splitlines() if x.strip()]
            return dict(row, status="failed: " + next((x for x in lines if "rror" in x), lines[-1] if lines else "?")[:200])
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            row.update(measure({k: np.asarray(v[()], float) for k, v in f["statistics"].items() if v.ndim == 1}, problem))
        if problem == "double vortex":
            q = scalars(f"{tmp}/out/fields.h5")
            store = data / "double-vortex-reference.npz"
            if keep:
                return row, {f"{scheme} {k}": coarse(v, 64) for k, v in q.items()}
            if store.exists():   # the error against the mean of the two references, relative to the variation of the field
                ref = np.load(store)
                for k in ("h", "S"):
                    r = coarse(np.mean([ref[f"{s} {k}"] for s in REFERENCES], 0), min(n, 64))
                    row[f"end_{k}"] = f"{np.linalg.norm(coarse(q[k], min(n, 64)) - r) / np.linalg.norm(r - r.mean()):.6e}"
    if not np.isfinite(float(row["energy"])):
        row["status"] = "failed: not finite"
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binary")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", default=["exact", "reference", "nonlinear", "long", "finalists"])
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--only", default="", help="names with this text")
    p.add_argument("--cells", type=int, nargs="+", help="cells along an axis, in place of the stage's own")
    p.add_argument("--schemes", nargs="+", default=list(SCHEMES))
    p.add_argument("--cfl", type=float, default=0.4)
    a = p.parse_args()
    if "reference" in a.stage:
        with concurrent.futures.ThreadPoolExecutor(2) as pool:
            fields = {}
            for row, q in pool.map(lambda s: execute(a.binary, a.data, "double vortex", s, 256, 0.4, True), REFERENCES):
                fields |= q
                print(row["name"], row["seconds"], flush=True)
        np.savez_compressed(a.data / "double-vortex-reference.npz", **fields)
    jobs = {"exact": [(q, s, n) for n in a.cells or (32, 64) for s in a.schemes for q in EXACT], "nonlinear": [("double vortex", s, n) for n in a.cells or (32, 64) for s in a.schemes],
            "finalists": [(q, s, 128) for s in FINALISTS for q in ("double vortex", *EXACT)],
            "long": [(q, s, n) for q, n in (("double vortex, 20 days", 48), ("thermal instability", 64)) for s in a.schemes]}
    lock = threading.Lock()
    for stage in (s for s in a.stage if s != "reference"):
        out = a.data / f"accuracy-{stage}.csv"
        done = {r["name"] for r in csv.DictReader(open(out))} if out.exists() else set()
        todo = [j for j in jobs[stage] if (name := f"{j[0]} | {j[1]} | {j[2]} | {a.cfl}") not in done and a.only in name]
        print(f"{stage}: {len(todo)} runs, {len(done)} done before", flush=True)
        with open(out, "a", newline="") as f, concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            w = csv.DictWriter(f, FIELDS, restval="", lineterminator="\n")
            if not done:
                w.writeheader()

            def work(j):
                row = execute(a.binary, a.data, *j, a.cfl)
                with lock:
                    w.writerow(row)
                    f.flush()
                    if row["status"] != "ok":
                        print(row["name"], row["status"], flush=True)
            list(pool.map(work, todo))


if __name__ == "__main__":
    main()
