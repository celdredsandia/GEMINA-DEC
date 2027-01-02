#!/usr/bin/env python3
"""Stage 7 of the Maxwell study: time stepping with dissipation, unsplit and split.

    python run_damping.py <gemina-run> <data directory> [--jobs 3] [--part accuracy|stiff|long] [--only TEXT]

One file `<data directory>/damping_<part>.csv` each; runs that are in the file are skipped. The split methods are Strang splittings: half a step of
the bracket, a step of the waves, half a step of the bracket.

- accuracy: a damped wave with Ohmic conduction alone and with every process, at several steps. `error_time` compares B and D with those of
  RK4 on the same grid at a much smaller step.
- stiff: a plane wave in ever better conductors at one step, dt = 0.02.
- long: a closed box on its way to equilibrium, dt = 0.025. `rise` is the smallest change of the entropy in a step, `spread` the last max T - min T.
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
from run_integrators import fields

EC = "energy-conserving: {{stages: {}, quadrature_points: 4, rtol: 1.0e-12}}"
SV, ME4 = "method: stormer-verlet", "method: leapfrog-me4"
EC1, EC2 = (f"method: energy-conserving, {EC.format(s)}" for s in (1, 2))


def split(waves, losses):
    return f"method: split, split: {{scheme: strang, groups: [{{terms: [dissipative-em], {losses}}}, {{terms: [model], {waves}}}]}}"


# name: (keys, limit of omega dt; None for the implicit ones).
METHODS = {
    "rk4": ("method: rk4", 2 * math.sqrt(2)),
    "energy-conserving 1": (EC1, None),
    "energy-conserving 2": (EC2, None),
    "sdirk2": ("method: sdirk2", None),
    "sdirk3": ("method: sdirk3", None),
    "SV + exact": (split(SV, "method: exact-ohmic"), 2.0),
    "SV + energy-conserving 1": (split(SV, EC1), 2.0),
    "SV + sdirk2": (split(SV, "method: sdirk2"), 2.0),
    "ME4 + exact": (split(ME4, "method: exact-ohmic"), 5.69),
    "ME4 + energy-conserving 1": (split(ME4, EC1), 5.69),
    # Conduction solved in the step of D, unsplit.
    "leapfrog-ohmic midpoint": ("method: leapfrog-ohmic", 2.0),
    "leapfrog-ohmic exact": ("method: leapfrog-ohmic, leapfrog-ohmic: {conduction: exact}", 2.0),
}
CONDUCTION = ("exact", "leapfrog-ohmic")  # in the names of the methods that take conduction alone
PROCESSES = {"Ohmic": (2.0, 0.0, 0.0, 0.0), "all": (2.0, 0.005, 0.005, 0.02)}
PLANE = "name: plane-wave, params: {{wavenumbers: [1, 1, 0], polarization: [1, -1, 1], {}}}"
CAVITY = "name: cavity-mode, params: {{modes: [1, 1, 1], polarization: [1, -2, 1], {}}}"
# name: (star, grid, initial condition, cells, largest frequency: 2 cells / limit of cfl from data/operators.csv).
SETUPS = {
    "diagonal, box": ("diagonal", "box periodic", PLANE, (16, 16, 4), 2 * 16 / 0.57735),
    "collocation4, box": ("collocation4", "box periodic", PLANE, (16, 16, 4), 2 * 16 / 0.49487),
    "averaged, wavy walls": ("averaged", "wavy walls", CAVITY, (12, 12, 12), 2 * 12 / 0.52165),
    "collocation4, wavy walls": ("collocation4", "wavy walls", CAVITY, (12, 12, 12), 2 * 12 / 0.46038),
}
COLUMNS = ["part", "setup", "problem", "method", "steps", "omega_dt", "error_time", "error_fields", "energy_change", "rise", "spread", "seconds", "message"]


def simulate(program, setup, coefficients, method, steps, final=1.0, every=None):
    """One run: (statistics, last B and D, seconds after the set-up), or an error message."""
    star, grid, initial, cells, _ = setup
    ohm, magnetization, polarization, heat = coefficients
    damping = f"conductivity: {ohm}, magnetization_relaxation: {magnetization}, polarization_relaxation: {polarization}"
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        lengths = [1, 1, cells[2] / cells[0]] if "periodic" in grid else [1, 1, 1]
        text = cases.config(star, grid, cells, lengths, "{" + initial.format(damping) + "}", f"{{{method}, dt: {final / steps!r}, num_steps: {steps}}}")
        text = text.replace("  hamiltonian: {type: maxwell", f"  metric_brackets: [{{type: dissipative-em, {damping}, heat_conduction: {heat}}}]\n"
                            "  entropy: {type: total-entropy}\n  hamiltonian: {type: maxwell, internal_energy: {heat_capacity: 1.0}")
        path.write_text(text + f"output: {{directory: {tmp}/out, stats_every: {every or steps}}}\n")
        environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false", "PETSC_OPTIONS": "-declib_kernels pernode"}
        try:
            p = subprocess.run([program, str(path)], capture_output=True, text=True, timeout=1500, env=environment)
        except subprocess.TimeoutExpired:
            return "more than 25 minutes"
        if p.returncode:
            lines = [x for x in (p.stderr + p.stdout).splitlines() if "rror" in x] or ["failed"]
            return lines[0].replace(str(path), "").strip()[:300]
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            statistics = {k: d[:] for k, d in f["statistics"].items()}
        return statistics, fields(f"{tmp}/out/fields.h5"), float(re.search(r"finished \d+ steps in (\S+) s", p.stdout).group(1))


def coefficients(problem):
    return PROCESSES[problem] if problem in PROCESSES else (float(problem.split("=")[1]), 0.0, 0.0, 0.0)


def accuracy():
    for name, setup in SETUPS.items():
        for problem in PROCESSES:
            for method, (_, limit) in METHODS.items():
                if problem == "all" and any(c in method for c in CONDUCTION):
                    continue
                for part in (0.9, 0.6, 0.3, 0.15) if limit else (4.0, 2.0, 1.0, 0.5):
                    yield name, problem, method, math.ceil(setup[4] / (part * (limit or 1))), 1.0


def stiff():
    for sigma in (1, 5, 20, 50, 200, 1000):
        for method in METHODS:
            if method != "rk4" or sigma < 100:
                yield "diagonal, box", f"sigma={sigma}", method, 50, 1.0


def long():
    for name in ("diagonal, box walls", "collocation4, wavy walls"):
        for method in METHODS:
            if method not in ("energy-conserving 2", "sdirk3") and ("sdirk2" not in method or "box" in name):
                steps = 1000 if "box" in name else 300
                yield name, "Ohmic" if any(c in method for c in CONDUCTION) else "all", method, steps, steps / 40


PARTS = {"accuracy": accuracy, "stiff": stiff, "long": long}
SETUPS_LONG = {"diagonal, box walls": ("diagonal", "box walls", CAVITY, (12, 12, 12), None)}


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=3)
    a.add_argument("--part", choices=PARTS, default="accuracy")
    a.add_argument("--only", default="", help="runs whose 'setup/problem/method/steps' contains this text")
    args = a.parse_args()
    setups = SETUPS | SETUPS_LONG
    args.data.mkdir(parents=True, exist_ok=True)
    file = args.data / f"damping_{args.part}.csv"
    done = set()
    if file.exists():
        with file.open() as f:
            done = {(r["setup"], r["problem"], r["method"], int(r["steps"])) for r in csv.DictReader(f)}
    todo = [j for j in PARTS[args.part]() if j[:4] not in done and args.only in "/".join(map(str, j[:4]))]
    with file.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        if not done:
            w.writeheader()
        references = {}
        if args.part != "long":
            names = sorted({j[:2] for j in todo})
            for n, r in zip(names, pool.map(lambda n: simulate(args.program, setups[n[0]], coefficients(n[1]), METHODS["rk4"][0],
                                                               max(1000, int(10 * coefficients(n[1])[0]))), names)):
                if isinstance(r, str):
                    raise SystemExit(f"reference {n}: {r}")
                references[n] = r[1]

        def job(j):
            name, problem, method, steps, final = j
            r = simulate(args.program, setups[name], coefficients(problem), METHODS[method][0], steps, final, 1 if args.part == "long" else None)
            row = dict(part=args.part, setup=name, problem=problem, method=method, steps=steps)
            if isinstance(r, str):
                return row | {"message": r}
            s, x, seconds = r
            row |= dict(energy_change=np.abs(s["energy_change"]).max(), seconds=seconds)
            if args.part == "long":
                return row | dict(rise=np.diff(s["entropy"]).min(), spread=s["max_T"][-1] - s["min_T"][-1])
            # The time of a run includes the first set-up and the output of the fields: take off that of a single step.
            single = simulate(args.program, setups[name], coefficients(problem), METHODS[method][0], 1, final / steps)
            reference = references[name, problem]
            return row | dict(error_time=np.linalg.norm(x - reference) / np.linalg.norm(reference), error_fields=s["error_fields"][-1],
                              omega_dt=f"{setups[name][4] * final / steps:.4g}", seconds=max(seconds - single[2], 0) * steps / (steps - 1))

        for row in pool.map(job, todo):
            w.writerow(row)
            f.flush()
            print(*row.values(), flush=True)


if __name__ == "__main__":
    main()
