#!/usr/bin/env python3
"""Stage 3 of the Maxwell study: the time integrators with the chosen stars.

    python run_integrators.py <gemina-run> <data directory> [--jobs 3] [--part accuracy|limits|cells|long] [--only TEXT]

Parts, one file `<data directory>/integrators_<part>.csv` each; runs that are in the file are skipped:

- accuracy: every method at four steps, given as fractions of its own stability limit. `error_time` compares the fields with those of
  the same grid and star at a much smaller step, `error_fields` with the exact solution.
- limits: every explicit method 3 % below and 5 % above its stability limit.
- cells: a few small cells, which set the step of the explicit methods: a ring with a small inner radius and a strongly stretched box.
  `seconds` leaves out the first set-up and the output.
- long: 10^4 steps, and the tolerance of the solves of the star.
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

import cases
from run_orders import CAVITY, PLANE, annulus

# name: (the method's keys, order, pairs of stars per step without those of an inner iteration, limit of omega dt; None for the implicit ones).
METHODS = {
    "stormer-verlet": ("method: stormer-verlet", 2, 1, 2.0),
    "leapfrog-me4": ("method: leapfrog-me4", 4, 3, 5.69),
    "stormer-verlet 4": ("method: stormer-verlet, stormer-verlet: {order: 4}", 4, 4.5, 2 * math.sqrt(2)),
    "yoshida4": ("method: composition, composition: {table: yoshida4}", 4, 3, 1.574),
    "suzuki4": ("method: composition, composition: {table: suzuki4}", 4, 5, 2.721),
    "blanes-moan-prk4": ("method: composition, composition: {table: blanes-moan-prk4}", 4, 6, 3.133),
    "yoshida6": ("method: composition, composition: {table: yoshida6}", 6, 7, 2.270),
    "kahan-li6": ("method: composition, composition: {table: kahan-li6}", 6, 9, 2.533),
    "blanes-moan-prk6": ("method: composition, composition: {table: blanes-moan-prk6}", 6, 10, 3.135),
    "kahan-li8": ("method: composition, composition: {table: kahan-li8}", 8, 15, 3.394),
    "ssprk3": ("method: ssprk3", 3, 3, math.sqrt(3)),
    "rk4": ("method: rk4", 4, 4, 2 * math.sqrt(2)),
    "kinnmark-gray 5": ("method: kinnmark-gray-s5-n3", 3, 5, math.sqrt(15)),
    "energy-conserving 1": ("method: energy-conserving", 2, None, None),
    "energy-conserving 2": ("method: energy-conserving, energy-conserving: {stages: 2}", 4, None, None),
    "implicit-midpoint": ("method: implicit-midpoint", 2, None, None),
    "sdirk2": ("method: sdirk2", 2, None, None),
    "sdirk3": ("method: sdirk3", 3, None, None),
}
SPARSE_ONLY = ("implicit-midpoint", "sdirk2", "sdirk3")  # they assemble a matrix, so the star of E may not be a solve
REFERENCE = "method: composition, composition: {table: kahan-li8}"

# name: (star, grid, initial condition, cells, largest frequency times the largest cell size 1/N from data/operators.csv).
SETUPS = {
    "diagonal, box, 16": ("diagonal", "box periodic", PLANE, (16, 16, 4), 2 / 0.57735),
    "diagonal, box, 32": ("diagonal", "box periodic", PLANE, (32, 32, 4), 2 / 0.57735),
    "collocation4, box, 16": ("collocation4", "box periodic", PLANE, (16, 16, 4), 2 / 0.49487),
    "collocation4, box, 32": ("collocation4", "box periodic", PLANE, (32, 32, 4), 2 / 0.49487),
    "collocation6, box, 16": ("collocation6", "box periodic", PLANE, (16, 16, 8), 2 / 0.46498),
    "collocation6, box, 32": ("collocation6", "box periodic", PLANE, (32, 32, 8), 2 / 0.46498),
    "averaged, wavy walls, 14": ("averaged", "wavy walls", CAVITY, (14, 14, 14), 2 / 0.52165),
    "collocation4, wavy walls, 14": ("collocation4", "wavy walls", CAVITY, (14, 14, 14), 2 / 0.46038),
}
# Grids with a few small cells; the largest frequency is found from the step at which Stormer-Verlet stops being stable.
cases.GRIDS["ring, small hole"] = ([False, True, True], "{type: annulus, radii: [0.05, 1.0], angles: [0.0, 360.0]}", "orthogonal")
cases.GRIDS["box, strongly stretched"] = ([True] * 3, "{type: stretched, amplitude: 0.15}", "orthogonal")
OBLIQUE = "{name: plane-wave, params: {wavenumbers: [1, 2, 1], polarization: [1, -1, 1]}}"
KEYS = ["part", "setup", "method", "steps", "tolerance"]
COLUMNS = KEYS + ["omega_dt", "pairs", "error_time", "error_fields", "energy_change", "energy_range", "shadow_change", "max_divB", "charge_drift",
                  "iterations", "seconds", "message"]


def fields(file):
    """The last B and D of a run as one vector."""
    with h5py.File(file) as f:
        return np.concatenate([d[-1].ravel() for form in ("B", "D") for name, d in f["forms"][form].items() if name != "time"])


def simulate(program, setup, method, steps, final=1.0, tolerance=None, every=None, star=None):
    """One run: (statistics, last fields, seconds of stepping), or an error message."""
    kind, grid, initial, cells, _ = setup
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        text = cases.config(kind, grid, cells, (1, 1, 1), initial, f"{{{method}, dt: {final / steps!r}, num_steps: {steps}}}")
        if tolerance:
            text = text.replace("hodge_star: {", f"hodge_star: {{tolerance: {tolerance}, ")
        path.write_text(text + f"output: {{directory: {tmp}/out, stats_every: {every or steps}}}\n")
        environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false", "PETSC_OPTIONS": "-declib_kernels pernode"}
        try:
            p = subprocess.run([program, str(path)], capture_output=True, text=True, timeout=3000, env=environment)
        except subprocess.TimeoutExpired:
            return "more than 50 minutes"
        if p.returncode:
            lines = [x for x in (p.stderr + p.stdout).splitlines() if "rror" in x] or ["failed"]
            return lines[0].strip()[:300]
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            statistics = {k: d[:] for k, d in f["statistics"].items()}
        return statistics, fields(f"{tmp}/out/fields.h5"), float(re.search(r"finished \d+ steps in (\S+) s", p.stdout).group(1))


def row(job, result, reference=None):
    part, name, method, steps, tolerance, omega_dt = job
    r = dict(part=part, setup=name, method=method, steps=steps, tolerance=tolerance, omega_dt=f"{omega_dt:.4g}")
    pairs = METHODS[method][2]
    if pairs:
        r["pairs"] = pairs * steps
    if isinstance(result, str):
        return {**r, "message": result}
    s, x, seconds = result
    energy = s["energy"] / s["energy"][0] - 1
    r |= dict(error_fields=s["error_fields"][-1], energy_change=abs(energy[-1]), energy_range=np.ptp(energy), max_divB=s["max_divB"][-1],
              charge_drift=s["charge_drift"][-1], seconds=seconds)
    if "shadow_energy_change" in s:
        r["shadow_change"] = np.abs(s["shadow_energy_change"]).max()
    if "solver_iterations" in s:
        r["iterations"] = s["solver_iterations"][-1]
        if method == "stormer-verlet 4":  # two evaluations for every fixed-point iteration, those of the last step taken for all
            r["pairs"] += steps * r["iterations"]
    elif "linear_iterations" in s:
        r["iterations"] = s["linear_iterations"][-1]
    if reference is not None:
        r["error_time"] = np.linalg.norm(x - reference) / np.linalg.norm(reference)
    return r


def frequency(setup):
    return setup[4] * setup[3][0]


def accuracy_jobs():
    for name, setup in SETUPS.items():
        for method, (_, _, _, limit) in METHODS.items():
            if method in SPARSE_ONLY and setup[0] != "diagonal":
                continue
            for part in (0.9, 0.6, 0.4, 0.2) if limit else (4.0, 2.0, 1.0, 0.5):
                steps = math.ceil(frequency(setup) / (part * (limit or 1)))
                yield "accuracy", name, method, steps, "", frequency(setup) / steps


def limit_setups():
    """A wave along no axis plane: round-off then excites every mode of the grid."""
    return {f"{star}, box, 8": (star, "box periodic", OBLIQUE, (8, 8, 8), SETUPS[f"{star}, box, 16"][4]) for star in ("diagonal", "collocation4")}


def limit_jobs():
    for name in limit_setups():
        for method, (_, _, _, limit) in METHODS.items():
            for part in (0.97, 1.05) if limit else ():
                yield "limits", name, method, 2000, "", part * limit


def cell_setups():
    return {"ring, small hole": ("diagonal", "ring, small hole", annulus("te", 1), (16, 48, 4), None),
            "box, strongly stretched": ("diagonal", "box, strongly stretched", PLANE, (32, 32, 4), None)}


def cell_jobs():
    for name in cell_setups():
        for method in ("stormer-verlet", "blanes-moan-prk4", "leapfrog-me4", "rk4"):
            for steps in (25, 50, 100, 200, 400, 800, 1600, 3200):
                yield "cells", name, method, steps, "", 0.0
        for method in ("energy-conserving 1", "energy-conserving 2", "implicit-midpoint", "sdirk2", "sdirk3"):
            for steps in (100, 200) if (name, method) == ("box, strongly stretched", "energy-conserving 2") else (12, 25, 50, 100, 200):  # else too slow
                yield "cells", name, method, steps, "", 0.0


def long_jobs():
    for method in ("stormer-verlet", "leapfrog-me4", "blanes-moan-prk4", "kahan-li6", "rk4", "ssprk3", "energy-conserving 1"):
        limit = METHODS[method][3] or 2.0
        yield "long", "collocation4, box, 16", method, 10000, "", 0.9 * limit
    for tolerance in ("1.0e-4", "1.0e-6", "1.0e-9", "1.0e-12"):
        yield "long", "collocation4, wavy walls, 14", "stormer-verlet", 10000, tolerance, 1.8


JOBS = {"accuracy": accuracy_jobs, "limits": limit_jobs, "cells": cell_jobs, "long": long_jobs}


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=3)
    a.add_argument("--part", choices=JOBS, default="accuracy")
    a.add_argument("--only", default="", help="runs whose 'setup/method/steps/tolerance' contains this text")
    args = a.parse_args()
    setups = SETUPS | limit_setups() | cell_setups()
    file = args.data / f"integrators_{args.part}.csv"
    done = set()
    if file.exists():
        with file.open() as f:
            done = {(r["setup"], r["method"], int(r["steps"]), r["tolerance"]) + ((r["omega_dt"],) if args.part == "limits" else ())
                    for r in csv.DictReader(f)}

    def key(job):
        return job[1:5] + ((f"{job[5]:.4g}",) if args.part == "limits" else ())

    todo = [j for j in JOBS[args.part]() if key(j) not in done and args.only in "/".join(map(str, j[1:5]))]
    args.data.mkdir(parents=True, exist_ok=True)
    with file.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        w = csv.DictWriter(f, COLUMNS)
        if not done:
            w.writeheader()
        references = {}
        if args.part in ("accuracy", "cells"):  # on the same grid, with a step far below that of every run
            names = sorted({j[1] for j in todo})
            steps = {n: 3200 if args.part == "cells" else math.ceil(frequency(setups[n]) / 0.5) for n in names}
            references = dict(zip(names, pool.map(lambda n: simulate(args.program, setups[n], REFERENCE, steps[n])[1], names)))

        # The time that a run reports includes the first set-up and the output of the fields: take off that of a single step.
        pairs = sorted({j[1:3] for j in todo}) if args.part in ("accuracy", "cells") else []
        single = {}
        for (name, method), r in zip(pairs, pool.map(lambda p: simulate(args.program, setups[p[0]], METHODS[p[1]][0], 1, 1e-3), pairs)):
            single[name, method] = r[2] if not isinstance(r, str) else 0.0

        def run(job):
            _, name, method, steps, tolerance, omega_dt = job
            setup = setups[name]
            final = 1.0 if args.part in ("accuracy", "cells") else steps * omega_dt / frequency(setup)
            result = simulate(args.program, setup, METHODS[method][0], steps, final, tolerance, 20 if args.part == "long" else None)
            r = row(job, result, references.get(name))
            if "seconds" in r and (name, method) in single:
                r["seconds"] = max(r["seconds"] - single[name, method], 0.0) * steps / (steps - 1)
            return r

        for i, job in enumerate(concurrent.futures.as_completed([pool.submit(run, j) for j in todo])):
            r = job.result()
            w.writerow(r)
            f.flush()
            print(f"[{i + 1}/{len(todo)}]", r["setup"], "|", r["method"], r["steps"], r["tolerance"],
                  r.get("message") or f"time {r.get('error_time', math.nan):.2e} total {r['error_fields']:.2e} in {r['seconds']:.2f} s", flush=True)


if __name__ == "__main__":
    main()
