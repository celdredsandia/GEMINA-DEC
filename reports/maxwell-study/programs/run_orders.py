#!/usr/bin/env python3
"""Stage 2 of the Maxwell study: the finalists of stage 1 in time, against exact solutions.

    python run_orders.py <gemina-run> <data directory> [--jobs 4] [--only TEXT]

Each run is one line of `<data directory>/orders.csv`; runs that are in the file are skipped. The time integrator is the
fourth-order Blanes-Moan composition at a CFL number of 0.4; the runs with half of it, left out for the costly stars on
grids that are not orthogonal, show that the error is that of space.
"""
import argparse
import concurrent.futures
import csv
import os
import pathlib
import subprocess
import tempfile
import time

import h5py

from cases import GRIDS, STARS, config, exists

FINALISTS = ["diagonal", "whitney", "averaged", "full4", "collocation4", "collocation6", "mgd4"]
PLANE = "{name: plane-wave, params: {wavenumbers: [1, 2, 0], polarization: [2, -1, 1]}}"
CAVITY = "{name: cavity-mode, params: {modes: [1, 1, 1], polarization: [1, -2, 1]}}"
STATIC = "{name: electrostatic, params: {wavenumbers: [1, 1, 1]}}"


def annulus(polarization, mode):
    return f"{{name: annulus-mode, params: {{polarization: {polarization}, mode: {mode}}}}}"


# name: (grid, periodic axes or None for the grid's own, initial condition, cells for n and for m cells along an axis that the
# solution does not depend on, if the spacing along it is uniform: a few stretched cells would add an error that stays).
PROBLEMS = {
    "plane wave, box": ("box periodic", None, PLANE, lambda n, m: (n, n, m)),
    "cavity, box": ("box walls", None, CAVITY, lambda n, m: (n, n, n)),
    "plane wave, stretched": ("stretched periodic", None, PLANE, lambda n, m: (n, n, n)),
    "cavity, stretched": ("stretched walls", None, CAVITY, lambda n, m: (n, n, n)),
    "plane wave, wavy": ("wavy periodic", None, PLANE, lambda n, m: (n, n, n)),
    "plane wave, strongly wavy": ("strongly wavy periodic", None, PLANE, lambda n, m: (n, n, n)),
    "cavity, wavy": ("wavy walls", None, CAVITY, lambda n, m: (n, n, n)),
    "cavity, strongly wavy": ("strongly wavy walls", None, CAVITY, lambda n, m: (n, n, n)),
    "TM mode, sector": ("sector", None, annulus("tm", 1), lambda n, m: (n, 2 * n, m)),
    "TE mode, sector": ("sector", [False, False, True], annulus("te", 1), lambda n, m: (n, 2 * n, m)),
    "TE mode, ring": ("ring", None, annulus("te", 1), lambda n, m: (n, 6 * n, m)),
    "coaxial wave, ring": ("ring", None, annulus("tem", 1), lambda n, m: (n, 6 * n, n)),
    "static, box": ("box walls", None, STATIC, lambda n, m: (n, n, n)),
    "static, wavy": ("wavy walls", None, STATIC, lambda n, m: (n, n, n)),
    "static, ring": ("ring", None, annulus("tem", 0), lambda n, m: (n, 6 * n, m)),
}
COLUMNS = ["star", "problem", "cells", "cfl", "steps", "error_fields", "error_fields_E", "error_fields_B", "error_linf_E",
           "energy_change", "max_divB", "charge_drift", "seconds", "message"]


def cases():
    for problem, (grid, *_) in PROBLEMS.items():
        for star in FINALISTS:
            if not exists(star, grid):
                continue
            static = problem.startswith("static")
            mapped = GRIDS[grid][2] == "any"  # not orthogonal: runs of ten minutes and more
            if star == "mgd4" and mapped:
                sizes = (10, 14)
            elif star == "mgd4" and GRIDS[grid][2] != "uniform":
                sizes = (10, 14, 18)
            elif static or (star == "mgd4" and grid == "box walls"):  # with walls 24^3 cells take a quarter of an hour
                sizes = (16, 24)
            else:
                sizes = (16, 24, 32)
            for n in sizes:
                yield star, problem, n, 0.4
            if not static and (star == "averaged" or not mapped):
                yield star, problem, sizes[1], 0.2


def run(program, star, problem, n, cfl):
    grid, periodic, initial, shape = PROBLEMS[problem]
    periodic = periodic or GRIDS[grid][0]
    # A periodic axis needs as many cells as the star's stencil is wide, one with walls what its closures take.
    order6 = STARS[star][1] == 12
    thin = (8 if order6 else 4) if periodic[2] else {8: 10, 12: 14}.get(STARS[star][1], 6)
    row = dict(star=star, problem=problem, cells=n, cfl=cfl)
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        path.write_text(config(star, grid, shape(n, thin), (1, 1, 1), initial,
                               f"{{method: composition, composition: {{table: blanes-moan-prk4}}, cfl: {cfl}, final_time: 1.0}}", periodic)
                        + f"output: {{directory: {tmp}/out, stats_every: 1000000}}\n")
        environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false"}
        if star != "diagonal":  # these stars multiply assembled matrices: compiled kernels take minutes and gain little
            environment["PETSC_OPTIONS"] = "-declib_kernels pernode"
        start = time.time()
        try:
            p = subprocess.run([program, str(path)], capture_output=True, text=True, timeout=3000,
                               env=environment)
        except subprocess.TimeoutExpired:
            return {**row, "message": "more than 50 minutes"}
        if p.returncode:
            lines = [x for x in (p.stderr + p.stdout).splitlines() if "rror" in x] or ["failed"]
            return {**row, "message": lines[0].replace(str(path), "").strip()[:300]}
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            s = {k: d[:] for k, d in f["statistics"].items()}
    return {**row, "steps": int(s["step"][-1]), **{k: s[k][-1] for k in COLUMNS if k.startswith("error")},
            "energy_change": abs(s["energy"][-1] / s["energy"][0] - 1), "max_divB": s["max_divB"][-1],
            "charge_drift": s["charge_drift"][-1], "seconds": time.time() - start}


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--only", default="", help="cases whose 'star/problem/cells/cfl' contains this text")
    args = a.parse_args()
    file = args.data / "orders.csv"
    done = set()
    if file.exists():
        with file.open() as f:
            done = {(r["star"], r["problem"], int(r["cells"]), float(r["cfl"])) for r in csv.DictReader(f)}
    todo = sorted((c for c in cases() if args.only in "/".join(map(str, c)) and c not in done), key=lambda c: (c[2], c[3]))
    args.data.mkdir(parents=True, exist_ok=True)
    with file.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        w = csv.DictWriter(f, COLUMNS)
        if not done:
            w.writeheader()
        for i, job in enumerate(concurrent.futures.as_completed([pool.submit(run, args.program, *c) for c in todo])):
            r = job.result()
            w.writerow(r)
            f.flush()
            print(f"[{i + 1}/{len(todo)}]", r["star"], "|", r["problem"], r["cells"], r["cfl"],
                  r.get("message") or f"{r['error_fields']:.2e} in {r['seconds']:.0f} s", flush=True)


if __name__ == "__main__":
    main()
