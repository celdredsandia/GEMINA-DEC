#!/usr/bin/env python3
"""The Hodge stars of the energy, on uniform and on bent grids, for the thermal shallow water study.

    python stars.py <gemina-run> <data directory> [--stage reference runs limits] [--jobs 4] [--only TEXT]

reference:  the double vortex on 256 x 256 cells of the uniform and a `wavy` grid, the mean of one scheme of each form.
runs:       flows with a known solution, and the double vortex against that reference.
limits:     the largest Courant number of the double vortex on 32 x 32 cells over a day, from a ladder of steps of 9 %.
Lines that are in the data already are skipped.
"""
import argparse
import concurrent.futures
import csv
import pathlib
import threading

import numpy as np

import cost
import grids
from runs import cf, cf_lie, lp

BEST = ("centered", "ratio-weno5", "weno5")
STARS = {
    "diagonal": None, "metric-averaged": dict(scheme="metric-averaged"), "discrete-geometric": dict(scheme="discrete-geometric"),
    "galerkin 2": dict(scheme="galerkin"), "galerkin 4": dict(scheme="galerkin", order=4),
    "collocation 4": dict(scheme="collocation"), "collocation 6": dict(scheme="collocation", order=6),
}
ENERGIES = {"K blended 0.75": dict(scheme="blended", blend=0.75), "K metric": "metric"}
MAPS = {"wavy 0.05": dict(type="wavy", amplitude=0.05), "wavy 0.1": dict(type="wavy", amplitude=0.1)}


def starred(scheme, velocity=None, density=None):
    stars = {k: v for k, v in dict(velocity=velocity, density=density).items() if v}
    return dict(scheme, hamiltonian=dict(scheme["hamiltonian"], **(dict(hodge_star=stars) if stars else {})))


SCHEMES = {f"CF, {name}": starred(cf(*BEST), star) for name, star in STARS.items()}
SCHEMES |= {f"CF, collocation 4, {k}": starred(cf(*BEST, energy=v), STARS["collocation 4"]) for k, v in ENERGIES.items()}
SCHEMES |= {f"CF, collocation 4, densities {d}": starred(cf(*BEST), STARS["collocation 4"], STARS[d]) for d in ("galerkin 2", "galerkin 4", "collocation 4")}
SCHEMES |= {f"CF, galerkin 4, densities {d}": starred(cf(*BEST), STARS["galerkin 4"], STARS[d]) for d in ("galerkin 4", "collocation 4")}
LP = {"LP weno7-z": lp("weno7-z", velocity_order=4), "LP weno5, balanced": lp("weno5", dict(coriolis_force="balanced"))}
SCHEMES |= LP | {f"LP weno7-z, densities {d}": starred(LP["LP weno7-z"], density=STARS[d]) for d in ("galerkin 2", "galerkin 4", "collocation 4")}
SCHEMES["LP weno5, balanced, densities collocation 4"] = starred(LP["LP weno5, balanced"], density=STARS["collocation 4"])
REFERENCES = {"CF reference": starred(cf_lie("weno7-z"), STARS["collocation 4"]), "LP reference": LP["LP weno7-z"]}
PROBLEMS = {"jet": 1, "vortex": 1, "carried vortex": 1, "double vortex": 0}


def register():
    for name, periodic in (("", True), (" box", False)):
        for m, geometry in MAPS.items():
            grids.GRIDS[m + name] = dict(periodic=periodic, geometry=geometry)
    grids.WALLS = (*grids.WALLS, *(f"{m} box" for m in MAPS))
    grids.SCHEMES.update(SCHEMES | REFERENCES)
    grids.SCHEMES.update({f"{s}, dual cells": dict(v, mapping="straight-on-primal") for s, v in SCHEMES.items() if s.startswith("CF")})


def runs():
    for grid in ("periodic", *MAPS, "box", *(f"{m} box" for m in MAPS)):
        walls = "box" in grid
        for problem in ("vortex",) if walls else PROBLEMS:
            if problem == "double vortex" and grid == "wavy 0.1":
                continue
            for s in SCHEMES:
                if s.startswith("CF, diagonal") and "wavy" in grid:
                    continue
                for n in (32, 64):
                    yield problem, grid, f"{s}, dual cells" if walls and s.startswith("CF") else s, n
    for grid in ("stretched", "box"):   # against the references of stage 4, which need cells of the primal grid
        for s in SCHEMES:
            if grid == "stretched" or s.startswith("LP"):
                yield "double vortex", grid, s, 64


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binary")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", default=["reference", "runs", "limits"])
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--only", default="", help="names with this text")
    a = p.parse_args()
    register()
    store, path = a.data / "stars-reference.npz", a.data / "stars.csv"
    if "reference" in a.stage and not store.exists():
        fields, apart = {}, {}
        jobs = [(g, s) for g in ("periodic", "wavy 0.05") for s in REFERENCES]
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            for row, q in pool.map(lambda j: grids.execute(a.binary, a.data, "double vortex", *j, 256, keep=True), jobs):
                print(row["name"], row["status"], row["seconds"], flush=True)
                for k, (v, w) in q.items():
                    apart[k] = grids.difference(fields[k], v, w, np.ones(v.shape, bool)) if k in fields else 0
                    fields[k] = (fields[k] + v) / 2 if k in fields else v
        np.savez_compressed(store, **fields, **{f"apart {k}": v for k, v in apart.items()})
        print({k: round(float(v), 4) for k, v in apart.items()})
    done = {r["name"]: r for r in csv.DictReader(open(path))} if path.exists() else {}
    lock = threading.Lock()
    with open(path, "a", newline="") as f:
        out = csv.DictWriter(f, grids.FIELDS, extrasaction="ignore")
        if not done:
            out.writeheader()

        def work(args):
            key = " | ".join(map(str, (*args[:4], "ssprk3", args[4])))
            if key in done or a.only not in key:
                return done.get(key)
            row, _ = grids.execute(a.binary, a.data, *args[:4], "ssprk3", args[4])
            with lock:
                out.writerow(row)
                f.flush()
            return {k: str(v) for k, v in row.items()}

        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            if "runs" in a.stage:
                list(pool.map(work, [(*r, 0.4) for r in runs()]))
            if "limits" in a.stage:
                def ladder(s):
                    first = None
                    for c in cost.LADDER:
                        row = work(("double vortex", "periodic", s, 32, c))
                        first = first or row
                        if not row or not cost.stable(row, first):
                            return
                list(pool.map(ladder, [s for s in SCHEMES if s.startswith("LP") or "densities" not in s]))


if __name__ == "__main__":
    main()
