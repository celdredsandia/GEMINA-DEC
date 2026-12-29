#!/usr/bin/env python3
"""Stage 5 of the Maxwell study: error against time, for the best pairs of star and integrator.

    python run_work.py <gemina-run> <data directory> [--repeats 3] [--only TEXT]

One run at a time, on one thread, on a machine that does nothing else. Every repeat is one line of `<data directory>/work.csv`; repeats that are
in the file are skipped. The step is 90 % of the stability limit of the method on that grid. `seconds` is the time of the steps to t = 1, from the
difference of a long and a one-step run; `fixed` is what the one-step run takes after the set-up, mostly the exact solution and the output.
A pair stops growing the grid once the steps take more than LONGEST seconds, or start and end twice that.
"""
import argparse
import csv
import math
import os
import pathlib
import re
import subprocess
import tempfile

import h5py

from cases import config, exists
from run_integrators import METHODS
from run_orders import CAVITY, PLANE, annulus

LONGEST = 10
LEAST = 2  # seconds of stepping in a measurement, and at least as long as the start and the end, whose time varies
# star: (integrator, cells per axis).
PAIRS = {"diagonal": ("stormer-verlet", (16, 24, 32, 48, 64)), "averaged": ("stormer-verlet", (16, 24, 32, 48, 64)),
         "collocation4": ("leapfrog-me4", (10, 14, 20, 28, 40)), "collocation6": ("leapfrog-me4", (14, 18, 24, 32)),
         "mgd4": ("blanes-moan-prk4", (8, 10, 14, 20, 28))}
# name: (grid, initial condition, cells).
PROBLEMS = {
    "plane wave, box": ("box periodic", PLANE, lambda n: (n, n, n)),
    "cavity, box": ("box walls", CAVITY, lambda n: (n, n, n)),
    "plane wave, wavy": ("wavy periodic", PLANE, lambda n: (n, n, n)),
    "cavity, wavy": ("wavy walls", CAVITY, lambda n: (n, n, n)),
    "coaxial wave, ring": ("ring", annulus("tem", 1), lambda n: (n, 3 * n, n)),  # the wave does not depend on the angle
}
COLUMNS = ["problem", "star", "method", "cells", "repeat", "steps", "error_fields", "seconds", "fixed", "message"]


def simulate(program, problem, star, n, time_keys):
    """(steps, error at the end, seconds after the set-up), or an error message."""
    grid, initial, shape = PROBLEMS[problem]
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        path.write_text(config(star, grid, shape(n), (1, 1, 1), initial, f"{{{METHODS[PAIRS[star][0]][0]}, {time_keys}}}")
                        + f"output: {{directory: {tmp}/out, stats_every: 1000000}}\n")
        environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false"}
        if star != "diagonal":  # assembled matrices, for which compiled kernels gain little
            environment["PETSC_OPTIONS"] = "-declib_kernels pernode"
        p = subprocess.run([program, str(path)], capture_output=True, text=True, timeout=1500, env=environment)
        if p.returncode:
            return ([x for x in (p.stderr + p.stdout).splitlines() if "rror" in x] or ["failed"])[0][:300]
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            error = f["statistics/error_fields"][-1]
    count, seconds = re.search(r"finished (\d+) steps in (\S+) s", p.stdout).groups()
    return int(count), error, float(seconds)


def run(program, problem, star, n, first):
    """One repeat. @p first is the row of an earlier one, whose steps and error it takes over."""
    if not first:
        # cfl = 1 / sqrt(3) is omega dt = 2 with every star but the diagonal one, which takes over the steps of the metric-averaged one.
        r = simulate(program, problem, star, n, f"cfl: {0.9 * METHODS[PAIRS[star][0]][3] / (2 * math.sqrt(3))!r}, final_time: 1.0")
    elif first["star"] != star:
        r = simulate(program, problem, star, n, f"dt: {1 / int(first['steps'])!r}, num_steps: {first['steps']}")
    else:
        r = int(first["steps"]), float(first["error_fields"]), 0
    if isinstance(r, str):
        return {"message": r}
    steps, error, whole = r
    # The start and the end, with the exact solution and the output, take longer than many steps: the difference of two runs leaves the steps.
    keys = f"dt: {1 / steps!r}, num_steps: "
    fixed = simulate(program, problem, star, n, keys + "1")[2]
    extra = steps - 1
    seconds = whole - fixed
    least = max(LEAST, fixed)
    while seconds < least:
        extra = math.ceil(extra * min(max(1.3 * least / max(seconds, 1e-3), 2), 40)) if seconds > 0 else 2 * extra
        seconds = simulate(program, problem, star, n, keys + str(1 + extra))[2] - fixed
    return dict(steps=steps, error_fields=error, seconds=seconds * steps / extra, fixed=fixed)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--repeats", type=int, default=3)
    a.add_argument("--only", default="", help="cases whose 'problem/star' contains this text")
    args = a.parse_args()
    file, done = args.data / "work.csv", {}
    if file.exists():
        with file.open() as f:
            done = {(r["problem"], r["star"], int(r["cells"]), int(r["repeat"])): r for r in csv.DictReader(f)}
    fresh = not done
    with file.open("a", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        if fresh:
            w.writeheader()
        for repeat in range(args.repeats):
            for problem, (grid, *_) in PROBLEMS.items():
                for star in ("averaged", *(s for s in PAIRS if s != "averaged")):
                    if not exists(star, grid) or args.only not in f"{problem}/{star}":
                        continue
                    for n in PAIRS[star][1]:
                        key = (problem, star, n, repeat)
                        if key not in done:
                            first = done.get((problem, star, n, 0))
                            if star == "diagonal" and not first:  # on an orthogonal grid the metric-averaged star is the diagonal one
                                first = done.get((problem, "averaged", n, 0))
                                if not first:
                                    break
                            done[key] = dict(problem=problem, star=star, method=PAIRS[star][0], cells=n, repeat=repeat) | run(args.program, problem, star, n, first)
                            w.writerow(done[key])
                            f.flush()
                            print(*done[key].values(), flush=True)
                        if done[key].get("message") or float(done[key]["seconds"]) > LONGEST or float(done[key]["fixed"]) > 2 * LONGEST:
                            break


if __name__ == "__main__":
    main()
