#!/usr/bin/env python3
"""The two Coriolis forces of the Lie-Poisson form, `pointwise` and `balanced`: conservation on every grid and errors on steady jets.
The error oscillates in time, with the waves that the start sends out, so the columns have its largest value over the day.

    python coriolis.py <gemina-run> <data directory> [--jobs 4]
"""
import argparse
import concurrent.futures
import copy
import csv
import os
import pathlib
import subprocess
import tempfile

import h5py
import yaml

import runs

BASE = {"centered": "LP centered", "weno5": "LP baseline"}
FORCES = ("pointwise", "balanced")
FIELDS = ("kind", "scheme", "force", "grid", "cells", "energy", "mass", "steps", "error_m", "error_h", "status")


def scheme(name, force):
    s = copy.deepcopy(runs.SCHEMES[BASE[name]])
    s["bracket"]["coriolis_force"] = force
    return s


def configuration(kind, name, force, grid, cells):
    key = f"{name}, {force}"
    runs.SCHEMES[key] = scheme(name, force)
    if kind == "conservation":
        return runs.run("vortices", key, grid, "converged sweeps", steps=4)[1]
    c = runs.run("vortices", key, grid)[1]
    c["mesh"]["cells"] = [cells, cells]
    c["initial-conditions"] = dict(name="zonal-flow", params=dict(profile="sine", U0=20.0, f0=runs.F, H0=3000.0))
    c["timestepping"] = dict(method="ssprk3", cfl=0.4, final_time=86400.0)
    return c


def execute(binary, job):
    kind, name, force, grid, cells = job
    row = dict(kind=kind, scheme=name, force=force, grid=grid, cells=cells, status="ok")
    config = configuration(*job)
    with tempfile.TemporaryDirectory() as d:
        config["output"]["directory"] = f"{d}/out"
        path = pathlib.Path(d, "run.yaml")
        path.write_text(yaml.safe_dump(config))
        r = subprocess.run([binary, str(path)], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        if r.returncode:
            return dict(row, status=(r.stdout + r.stderr).strip()[-200:].replace("\n", " "))
        with h5py.File(f"{d}/out/statistics.h5") as h:
            s = {k: v[()] for k, v in h["statistics"].items()}
    if kind == "conservation":
        energy = s["kinetic_energy"] + s["potential_energy"]
        return dict(row, energy=f"{abs(energy / energy[0] - 1).max():.3e}", mass=f"{abs(s['mass_h'] / s['mass_h'][0] - 1).max():.3e}")
    return dict(row, steps=len(s["error_m"]) - 1, error_m=f"{s['error_m'].max():.4e}", error_h=f"{s['error_h'].max():.4e}")


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binary")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--jobs", type=int, default=4)
    a = p.parse_args()
    jobs = [("conservation", s, "balanced", g, 16) for s in BASE for g in runs.GRIDS]
    jobs += [("jet", s, f, g, n) for s in BASE for g in ("periodic", "stretched", "channel") for n in (16, 32) for f in FORCES]
    with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool, open(a.data / "coriolis.csv", "w", newline="") as f:
        out = csv.DictWriter(f, FIELDS, restval="", lineterminator="\n")
        out.writeheader()
        for row in pool.map(lambda j: execute(a.binary, j), jobs):
            out.writerow(row)
            if row["status"] != "ok":
                print(row)


if __name__ == "__main__":
    main()
