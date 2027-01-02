#!/usr/bin/env python3
"""Open boundaries for the thermal shallow water study: flows that enter and leave through the sides of a box.

    python openings.py <gemina-run> <data directory> [--jobs 3] [--only TEXT]

jet, uniform flow:  steady flows through a channel, `inflow` on the left and `inflow` or `transmissive` on the right, for 5 days.
disc:               a disc of buoyancy that a uniform flow carries out of the box, or into it, against the exact solution.
hump:               a round hump of the surface spreads and leaves through four `transmissive` sides; what is left after 1.5 crossings.
The problems with a grid in their name have all four sides open, on a stretched or wavy box or in a quarter of a ring.
Lines that are in openings.csv already are skipped.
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

import grids
from runs import cf, lp
from stars import BEST, STARS, starred

GRADIENT, WAVES = dict(momentum_advection="velocity-gradient"), dict(open_condition="characteristic")
FACES = dict(open_values="faces")
SCHEMES = {
    "CF centred, q weno5": cf("centered", "ratio-of-means", "weno5"), "CF weno5, q weno5": cf(), "CF ratio": cf(*BEST),
    "CF ratio, dual cells": cf(*BEST, mapping="straight-on-primal"),
    "LP centred": lp("centered"), "LP weno5": lp("weno5"), "LP weno5, velocity gradient": lp("weno5", GRADIENT),
    "LP weno5, order 4 velocity": lp("weno5", velocity_order=4), "LP weno5, order 4 velocity, velocity gradient": lp("weno5", GRADIENT, velocity_order=4),
    "LP weno5, order 4 velocity, star": starred(lp("weno5", velocity_order=4), density=STARS["collocation 4"]),
    "LP weno7-z, order 4 velocity": lp("weno7-z", velocity_order=4),
    "LP weno5, characteristic": lp("weno5", WAVES), "LP weno5, order 4 velocity, characteristic": lp("weno5", WAVES, velocity_order=4),
    "LP weno7-z, order 4 velocity, characteristic": lp("weno7-z", WAVES, velocity_order=4),
    "LP centred, face values": lp("centered", FACES), "LP weno5, face values": lp("weno5", FACES),
    "LP weno5, characteristic, face values": lp("weno5", WAVES | FACES),
    "LP weno5, order 4 velocity, characteristic, face values": lp("weno5", WAVES | FACES, velocity_order=4),
    "LP weno7-z, order 4 velocity, characteristic, face values": lp("weno7-z", WAVES | FACES, velocity_order=4),
}
F, DAY = 1.0313e-4, 86400.0
CHANNEL = dict(default="slip-wall", **{"x-low": "inflow", "x-high": "inflow"})


def zonal(**more):
    return dict(name="zonal-flow", params=dict(U0=20.0, f0=F, H0=3059.2, delta=0.05, **more))


def disc(center):
    return dict(name="buoyancy-patch", params=dict(velocity=[40.0, 40.0], jump=0.2, radius=1.25e6, width=5.0e5, center=center))


# side of the box, boundaries, Coriolis parameter, initial state, end
PROBLEMS = {
    "jet, inflow": (2.0016e7, CHANNEL, F, zonal(profile="sine"), 5 * DAY),
    "jet, transmissive": (2.0016e7, dict(CHANNEL, **{"x-high": "transmissive"}), F, zonal(profile="sine"), 5 * DAY),
    "uniform flow, inflow": (2.0016e7, CHANNEL, F, zonal(profile="uniform"), 5 * DAY),
    "disc leaves": (5.0e6, dict(default=dict(type="inflow", moving=True)), 0.0, disc([3.0e6, 3.5e6]), 6.0e4),
    "disc enters": (5.0e6, dict(default=dict(type="inflow", moving=True)), 0.0, disc([-0.5e6, 0.0]), 6.0e4),
    "hump": (1.0e6, dict(default="transmissive"), 0.0, dict(name="shallow-water-gaussian", params=dict(H0=1000.0, dh=10.0, sigma=1.0e5, c=0.0)), 1.5e4),
}
# The same on other grids: for a quarter of a ring the side is the outer radius.
OTHER = {"stretched": dict(type="stretched", amplitude=0.05), "wavy": dict(type="wavy", amplitude=0.05), "sector": None}
OPEN = dict(default=dict(type="inflow", moving=True))
for g in OTHER:   # wavy grids take `transmissive` sides only, and only in `lie-poisson`
    ring, still = g == "sector", OPEN if g != "wavy" else dict(default="transmissive")
    PROBLEMS |= {
        f"uniform flow, {g}": (5.0e6, dict(default="inflow"), F, dict(name="zonal-flow", params=dict(U0=20.0, f0=F, H0=3059.2, delta=0.05, profile="uniform", diagonal=False)), 1 * DAY),
        f"disc leaves, {g}": (5.0e6, still, 0.0, disc([2.5e6, 2.5e6] if ring else [3.0e6, 3.5e6]), 6.0e4),
        f"disc enters, {g}": (5.0e6, OPEN, 0.0, disc([0.3e6, 0.3e6] if ring else [-0.5e6, 0.0]), 6.0e4),
        f"hump, {g}": (1.0e6, dict(default="transmissive"), 0.0,
                       dict(name="shallow-water-gaussian", params=dict(H0=1000.0, dh=10.0, sigma=1.0e5, c=0.0, **(dict(center=[5.0e5, 5.0e5]) if ring else {}))), 1.5e4),
    }
for q in ("uniform flow, wavy", "disc enters, wavy"):
    del PROBLEMS[q]
ELSEWHERE = ("CF ratio", "LP weno5", "LP weno5, characteristic", "LP weno5, characteristic, face values", "LP weno5, order 4 velocity, characteristic",
             "LP weno5, order 4 velocity, characteristic, face values")
FIELDS = ("name", "problem", "scheme", "cells", "status", "steps", "seconds", "error_h", "error_S", "error_u", "left", "mean", "mass_budget", "energy_budget")


def execute(binary, problem, scheme, n):
    side, boundaries, f, initial, end = PROBLEMS[problem]
    s = SCHEMES[scheme]
    row = dict(name=f"{problem} | {scheme} | {n}", problem=problem, scheme=scheme, cells=n, status="ok")
    with tempfile.TemporaryDirectory() as tmp:
        config = copy.deepcopy(dict(
            mesh=dict(dim=2, cells=[n, n], lengths=[side, side], periodic=False, boundaries=boundaries, grid_mapping=s["mapping"], stencil_width=4),
            model=dict(poisson_brackets=[dict(type=s["form"], **(dict(coriolis=f) if f else {}), **s["bracket"])], hamiltonian=dict(type="thermal-shallow-water", **s["hamiltonian"])),
            timestepping=dict(method="ssprk3", cfl=0.4, final_time=end), output=dict(directory=f"{tmp}/out", stats_every=1, fields_every=10**9)))
        if s["form"] == "lie-poisson":   # the defaults of the runs without these options
            config["model"]["poisson_brackets"][0] = dict(open_condition="central", open_values="cells") | config["model"]["poisson_brackets"][0]
        config["initial-conditions"] = initial
        grid = problem.split(", ")[-1]
        if grid == "sector":
            del config["mesh"]["lengths"]
            config["mesh"]["geometry"] = dict(type="annulus", radii=[0.4 * side, side], angles=[0, 90])
        elif grid in OTHER:
            config["mesh"]["geometry"] = OTHER[grid]
        if not f:
            config["model"]["poisson_brackets"][0].pop("coriolis_force", None)
        path = pathlib.Path(tmp, "run.yaml")
        yaml.Dumper.ignore_aliases = lambda *_: True
        path.write_text(yaml.dump(config))
        start = os.times().elapsed
        r = subprocess.run([binary, str(path), "-declib_kernels", "pernode"], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        row["seconds"] = round(os.times().elapsed - start, 2)
        if r.returncode:
            lines = [x for x in (r.stderr + r.stdout).splitlines() if x.strip()]
            return dict(row, status="failed: " + next((x for x in lines if "rror" in x), lines[-1] if lines else "?")[:200])
        with h5py.File(f"{tmp}/out/statistics.h5") as h:
            d = {k: np.asarray(v[()], float) for k, v in h["statistics"].items() if v.ndim == 1}
        t, energy = d["time"], d["kinetic_energy"] + d["potential_energy"]
        row["steps"] = len(t) - 1
        for k, e in (("error_h", "error_h"), ("error_S", "error_S"), ("error_u", "error_m" if "error_m" in d else "error_v")):
            if e in d and not problem.startswith("hump"):
                row[k] = f"{d[e].max():.6e}"
        if problem.startswith("hump") and s["mapping"] == "twisted-on-primal":   # in metres
            fields, area = grids.integrals(f"{tmp}/out/fields.h5")
            if grid == "sector":   # from the area between chords to that between arcs
                area *= 0.5 * np.pi / n / np.sin(0.5 * np.pi / n)
            h = fields["h"] / (area if grid in OTHER else (side / n)**2)
            row.update(left=f"{abs(h - 1000.0).max():.6e}", mean=f"{h.mean() - 1000.0:.6e}")
        for name, total, rate in (("mass_budget", d["mass_h"], d["boundary_mass_rate_h"]), ("energy_budget", energy, d["boundary_energy_rate"])):
            row[name] = f"{(total[-1] - total[0] - np.trapezoid(rate, t)) / total[0]:.6e}"   # the rate is that of the total
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binary")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--only", default="", help="names with this text")
    a = p.parse_args()
    path, lock = a.data / "openings.csv", threading.Lock()
    done = {r["name"] for r in csv.DictReader(open(path))} if path.exists() else set()
    todo = [(q, s, n) for n in (32, 64) for q in PROBLEMS for s in (ELSEWHERE if q.split(", ")[-1] in OTHER else SCHEMES) if not ("wavy" in q and s.startswith("CF")) and f"{q} | {s} | {n}" not in done and a.only in f"{q} | {s} | {n}"]
    with open(path, "a", newline="") as f:
        out = csv.DictWriter(f, FIELDS, extrasaction="ignore")
        if f.tell() == 0:
            out.writeheader()

        def work(job):
            row = execute(a.binary, *job)
            with lock:
                out.writerow(row)
                f.flush()

        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            list(pool.map(work, todo))


if __name__ == "__main__":
    main()
