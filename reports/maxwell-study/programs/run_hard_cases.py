#!/usr/bin/env python3
"""Stage 4 of the Maxwell study: materials, sources and long times, with each star and its partner from stage 3.

    python run_hard_cases.py <gemina-run> <data directory> [--jobs 3] [--only TEXT]

Each run is one line of `<data directory>/hard_cases.csv`; runs that are in the file are skipped. The problems have exact solutions and depend on
one or two coordinates, so they run on N x m x m or N x N x m cubic cells with m as small as the star allows.
"""
import argparse
import concurrent.futures
import csv
import math
import os
import pathlib
import re
import subprocess
import tempfile

import h5py
import numpy as np

from cases import STARS
from run_integrators import METHODS, simulate
from run_orders import CAVITY

# star: (method, largest stable c dt / h of Stormer-Verlet on a uniform periodic box, from data/operators.csv).
PAIRS = {"diagonal": ("stormer-verlet", 0.57735), "whitney": ("stormer-verlet", 0.33333), "averaged": ("stormer-verlet", 0.57735),
         "collocation4": ("leapfrog-me4", 0.49487), "collocation6": ("leapfrog-me4", 0.46498), "mgd4": ("blanes-moan-prk4", 0.352)}


def step(low, high, inside, lateral):
    return f"{{shape: step, low: [{low}, 0.0, 0.0], high: [{high}, {lateral}, {lateral}], inside: {inside}, outside: 1.0}}"


def matched(index, center, width):
    """A pulse in an impedance-matched medium: it does not reflect."""
    return lambda w: (index(w), index(w), "", f"name: matched-pulse, params: {{index: {index(w)}, center: {center}, width: {width}, polarization: [0, 0, 1], direction: 1}}")


def slab(contrast, width):
    """A pulse that hits a slab, with every reflection."""
    def terms(w):
        epsilon = step(2.0, 3.0, contrast, w)
        return epsilon, "1.0", "", f"name: layered-pulse, params: {{epsilon: {epsilon}, center: 0.5, width: {width}, polarization: [0, 0, 1], direction: 1}}"
    return terms


def cavity(w):
    epsilon = f"{{shape: step, low: [0.0, 0.0, 0.0], high: [0.5, 1.0, {w}], inside: 4.0, outside: 1.0}}"
    return epsilon, "1.0", "", f"name: layered-cavity, params: {{epsilon: {epsilon}, root: 1, mode_y: 1}}"


def sheet(w):
    current = (f"{{type: current, amplitude: 1.0, direction: [0, 0, 1], profile: {{shape: gaussian, center: [2.0, {w / 2}, {w / 2}], widths: [0.1, 0, 0]}}, "
               "time: {shape: gaussian-pulse, center: 0.6, width: 0.2}}")
    return "1.0", "1.0", f"  forcings: [{current}]\n", f"name: current-driven, params: {{current: {current}}}"


# name: (length of the box, final time, walls in x and y, cells along x, blocks for a lateral size).
PROBLEMS = {
    "pulse, 50 lengths": (1.0, 50.0, False, (32, 64), matched(lambda w: "1.0", 0.5, 0.1)),
    "graded index 1 to 4": (1.0, 2.5, False, (64, 128, 256), matched(lambda w: "{shape: sine, wavenumbers: [1, 0, 0], amplitude: 1.5, background: 2.5}", 0.5, 0.15)),
    "matched slab, index 4": (1.0, 1.4, False, (128, 256, 512), matched(lambda w: step(0.375, 0.625, 4.0, w), 0.15, 0.04)),
    "slab, contrast 4": (4.0, 3.0, False, (128, 256, 512), slab(4.0, 0.1)),
    "slab, contrast 100": (4.0, 3.0, False, (512, 1024), slab(100.0, 0.1)),
    "layered cavity, jump on vertices": (1.0, 1.0, True, (16, 32, 64), cavity),
    "layered cavity, jump inside cells": (1.0, 1.0, True, (17, 33, 65), cavity),
    "current sheet": (4.0, 1.5, False, (64, 128, 256), sheet),
}
COLUMNS = ["problem", "star", "method", "cells", "steps", "error_fields", "error_fields_E", "error_fields_B", "error_linf_E", "energy_range", "energy_balance",
           "shadow_change", "max_divB", "charge_drift", "seconds", "message"]


def run(program, problem, star, n):
    length, final, walls, _, blocks = PROBLEMS[problem]
    method, limit = PAIRS[star]
    thin = max({7: 6, 8: 4, 12: 8}.get(STARS[star][1], STARS[star][1]), 4)
    if walls:  # on every side, though the solution does not depend on z
        thin = {"collocation4": 10, "collocation6": 14, "mgd4": 10}.get(star, 6)
    h = length / n
    w = thin * h
    steps = math.ceil(final * 2 / (limit * h) / (0.8 * METHODS[method][3]))
    epsilon, mu, forcings, initial = blocks(w)
    cells, lengths = ([n, n, thin], [length, length, w]) if walls else ([n, thin, thin], [length, w, w])
    row = dict(problem=problem, star=star, method=method, cells=n, steps=steps)
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        path.write_text(f"""mesh:
  dim: 3
  cells: {cells}
  lengths: {lengths}
  periodic: {"false" if walls else "true"}
  grid_mapping: straight-on-primal
  stencil_width: {6 if star == "collocation6" else 4}
model:
  poisson_brackets: [{{type: born-infeld}}]
  hamiltonian: {{type: maxwell, epsilon: {epsilon}, mu: {mu}{"" if star == "diagonal" else ", hodge_star: " + STARS[star][0]}}}
{forcings}initial-conditions: {{{initial}}}
timestepping: {{{METHODS[method][0]}, dt: {final / steps!r}, num_steps: {steps}}}
output: {{directory: {tmp}/out, stats_every: {max(steps // 50, 1)}}}
""")
        environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false", "PETSC_OPTIONS": "-declib_kernels pernode"}
        try:
            p = subprocess.run([program, str(path)], capture_output=True, text=True, timeout=1500, env=environment)
        except subprocess.TimeoutExpired:
            return {**row, "message": "more than 25 minutes"}
        if p.returncode:
            lines = [x for x in (p.stderr + p.stdout).splitlines() if "rror" in x] or ["failed"]
            return {**row, "message": lines[0].replace(str(path), "").strip()[:300]}
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            s = {k: d[:] for k, d in f["statistics"].items()}
    row |= {k: s[k][-1] for k in COLUMNS if k in s and k.startswith(("error", "max_divB", "charge_drift"))}
    if not forcings:
        row["energy_range"] = np.ptp(s["energy"]) / s["energy"][0]
    if "energy_balance" in s:
        row["energy_balance"] = np.abs(s["energy_balance"] - s["energy_balance"][0]).max() / np.abs(s["energy"]).max()
    if "shadow_energy_change" in s and not forcings:
        row["shadow_change"] = np.abs(s["shadow_energy_change"]).max()
    return {**row, "seconds": float(re.search(r"finished \d+ steps in (\S+) s", p.stdout).group(1))}


def late(program, star, grid):
    """10^5 steps (2 10^4 for collocation on the strongly wavy grid, which takes many iterations) at 95 % of the stability limit: round-off excites every mode, and an unstable one would grow."""
    limits = {("averaged", "wavy walls"): 0.53555, ("collocation4", "wavy walls"): 0.46862, ("averaged", "strongly wavy walls"): None,
              ("collocation4", "strongly wavy walls"): None}
    limit = limits[star, grid]
    if limit is None:  # from the runs of stage 1
        with (pathlib.Path(__file__).parents[1] / "data" / "operators.csv").open() as f:
            limit = next(float(r["limit"]) for r in csv.DictReader(f) if r["star"] == star and r["grid"] == grid and r["cells"] == "10" and r["limit"])
    method = PAIRS[star][0]
    dt = 0.95 * METHODS[method][3] * limit / 10 / 2
    steps = 20000 if (star, grid) == ("collocation4", "strongly wavy walls") else 100000
    result = simulate(program, (star, grid, CAVITY, (10, 10, 10), None), METHODS[method][0], steps, steps * dt, every=steps // 100)
    row = dict(problem=f"{steps} steps, {grid}", star=star, method=method, cells=10, steps=steps)
    if isinstance(result, str):
        return {**row, "message": result}
    s, _, seconds = result
    return row | dict(energy_range=np.ptp(s["energy"]) / s["energy"][0], shadow_change=np.abs(s["shadow_energy_change"]).max(), max_divB=s["max_divB"][-1],
                      charge_drift=s["charge_drift"][-1], seconds=seconds)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=3)
    a.add_argument("--only", default="", help="runs whose 'problem/star/cells' contains this text")
    a.add_argument("--late", action="store_true", help="instead the runs of 10^5 steps on wavy grids with walls")
    args = a.parse_args()
    file = args.data / "hard_cases.csv"
    done = set()
    if file.exists():
        with file.open() as f:
            done = {(r["problem"], r["star"], int(r["cells"])) for r in csv.DictReader(f)}
    todo = [(p, s, n) for p, problem in PROBLEMS.items() for s in PAIRS for n in problem[3] if (p, s, n) not in done
            and not (s == "mgd4" and n > (40 if problem[2] else 300)) and args.only in f"{p}/{s}/{n}"]
    if args.late:
        todo = []
    todo.sort(key=lambda c: c[2])
    args.data.mkdir(parents=True, exist_ok=True)
    with file.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        w = csv.DictWriter(f, COLUMNS)
        if not done:
            w.writeheader()
        jobs = [pool.submit(run, args.program, *c) for c in todo]
        if args.late:
            jobs = [pool.submit(late, args.program, s, g) for s in ("averaged", "collocation4") for g in ("wavy walls", "strongly wavy walls")]
        for i, job in enumerate(concurrent.futures.as_completed(jobs)):
            r = job.result()
            w.writerow(r)
            f.flush()
            print(f"[{i + 1}/{len(jobs)}]", r["problem"], "|", r["star"], r["cells"], r.get("message") or f"{r.get('error_fields', math.nan):.2e} in {r['seconds']:.1f} s", flush=True)


if __name__ == "__main__":
    main()
