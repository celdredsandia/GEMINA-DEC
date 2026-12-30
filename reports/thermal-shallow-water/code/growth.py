#!/usr/bin/env python3
"""Growth rates of small disturbances of steady flows, stage 2 of the thermal shallow water study.

    python growth.py <gemina-run> <data directory> [--stage jet uniform viscosity reference] [--jobs 3] [--only TEXT]

An eigen run of GEMINA-DEC writes the matrix of its linearized tendency. The flows do not change along x, so a Fourier transform along x
splits the matrix into one block for each wave number, whose eigenvalues NumPy finds. Rates are in units of U / L, with
the largest speed U = 1, the side of the box L = 1 and the depth H = 1. Lines that are in the data already are skipped.
"""
import argparse
import concurrent.futures
import csv
import math
import os
import pathlib
import subprocess
import tempfile
import threading

import numpy as np
import yaml

from runs import cf, cf_lie, lp

KINETIC = {"combinatorial": None, "blended 0.75": dict(scheme="blended", blend=0.75), "blended 0.625": dict(scheme="blended", blend=0.625),
           "hollingsworth 1/4": dict(scheme="hollingsworth", cross_weight=0.25), "hollingsworth 1/3": dict(scheme="hollingsworth", cross_weight=1 / 3)}
CENTRED = ("centered", "ratio-of-means")
EDGES = {"centered": {}, "centered4": {}, "weno5": {}, "apvm": {}}
SCHEMES = {
    **{f"CF {k}, q {e}": cf(*CENTRED, edge=e, energy=v) for k, v in KINETIC.items() for e in EDGES},
    **{f"CF {k}, h S {t}, q weno5": cf(t, t, "weno5", energy=v) for k, v in KINETIC.items() for t in ("weno5",)},
    "CF combinatorial, h S weno5, q centered": cf(edge="centered"),
    "CF combinatorial, h S upwind, q weno5": cf("upwind", "upwind"),
    "CF combinatorial, h centered, S mean of ratios, q centered": cf("centered", "mean-of-ratios", "centered"),
    "CF combinatorial, q centered, dual cells": cf(*CENTRED, "centered", mapping="straight-on-primal"),
    "CF combinatorial, lie centered, q centered": dict(cf_lie("centered"), bracket=dict(transport=dict(scheme="lie", reconstruction="centered"), vorticity=dict(edge="centered"))),
    "CF combinatorial, lie centered4, q centered4": dict(cf_lie("centered4"), bracket=dict(transport=dict(scheme="lie", reconstruction="centered4"), vorticity=dict(edge="centered4"))),
    "LP centered": lp("centered"), "LP centered4": lp("centered4"), "LP centered6": lp("centered6"),
    "LP centered, velocity gradient": lp("centered", dict(momentum_advection="velocity-gradient")),
    "LP upwind": lp("upwind"), "LP weno3": lp("weno3"), "LP weno5": lp(),
    "LP h S centered, m weno5": lp("centered", dict(per_variable=dict(m=dict(reconstruction="weno5")))),
    "LP h S weno5, m centered": lp(extra=dict(per_variable=dict(m=dict(reconstruction="centered")))),
}
SCHEMES |= {"LP weno5, order 4 velocity": lp(velocity_order=4)}   # WENO-Z weights have no usable derivative at the uniform depth of the jet
# The Coriolis force with the means of the pressure force.
for _name in ("LP centered", "LP centered6", "LP upwind", "LP weno5", "LP h S centered, m weno5"):
    _scheme = SCHEMES[_name]
    SCHEMES[f"{_name}, balanced"] = dict(_scheme, bracket=dict(_scheme["bracket"], coriolis_force="balanced"))
    if _name in ("LP centered", "LP weno5", "LP h S centered, m weno5"):
        SCHEMES[f"{_name}, order 4 velocity, balanced"] = dict(_scheme, bracket=dict(_scheme["bracket"], coriolis_force="balanced",
                                                                                     transport=dict(_scheme["bracket"]["transport"], velocity_order=4)))
# Hodge stars of order 4: of the velocity in CF (collocation takes a solve, so its matrix cannot be written), of the densities in LP.
for _name, _scheme in list(SCHEMES.items()):
    for _star, _form in (("galerkin", "CF"), ("collocation", "LP")):
        if _name in (("CF combinatorial, q centered", "CF combinatorial, q weno5", "CF blended 0.75, q centered", "CF blended 0.75, q weno5") if _form == "CF"
                     else ("LP centered", "LP centered, balanced", "LP weno5, order 4 velocity", "LP weno5, balanced")):
            _where = dict(CF="velocity", LP="density")[_form]
            SCHEMES[f"{_name}, star {_star}"] = dict(_scheme, hamiltonian=dict(_scheme["hamiltonian"], hodge_star={_where: dict(scheme=_star, order=4)}))


# The matrix ------------------------------------------------------------------------------------------------------------

def blocks(path, n):
    """The matrix for every wave number along x, from the rows of the first column of cells. The state is the velocity or the
    momentum, two values per cell one after the other, then h and S."""
    d = np.memmap(path, np.uint8, "r")
    _, rows, _, entries = (int(v) for v in np.frombuffer(d[:16], ">i4"))
    if rows != 4 * n * n:
        raise ValueError(f"{rows} unknowns on {n} x {n} cells")
    a, b, c = 16 + 4 * rows, 16 + 4 * (rows + entries), 16 + 4 * rows + 12 * entries
    start = np.concatenate([[0], np.cumsum(np.frombuffer(d[16:a], ">i4").astype(int))])
    column, value = np.frombuffer(d[a:b], ">i4"), np.frombuffer(d[b:c], ">f8")
    cell = np.arange(n * n)
    ix, at = np.zeros(rows, int), np.zeros(rows, int)
    for k in range(4):
        where = 2 * cell + k if k < 2 else k * n * n + cell
        ix[where], at[where] = cell % n, 4 * (cell // n) + k
    m = np.zeros((n, 4 * n, 4 * n))
    for r in np.flatnonzero(ix == 0):
        j = column[start[r]:start[r + 1]].astype(int)
        np.add.at(m, (ix[j], at[r], at[j]), value[start[r]:start[r + 1]])
    return np.fft.fft(m, axis=0)[:n // 2 + 1]


def growth(path, n):
    """The largest growth rate and the wave number along x of its mode."""
    rates = [np.linalg.eigvals(m).real.max() for m in blocks(path, n)]
    k = int(np.argmax(rates))
    return rates[k], k, rates[0]


# Cases -----------------------------------------------------------------------------------------------------------------

def case(scheme, flow, n, c, f=0.0, shift=0.0, nu=None):
    """c is the ratio of the wave speed to U, f the Coriolis parameter times L / U, shift the position of the jet in cells."""
    s, g = SCHEMES[scheme], c * c
    initial = dict(U0=1.0, f0=f, H0=1.0, g=g)
    topography = None
    if flow == "jet":   # u = sin(2 pi y); the topography follows the free surface, so the depth is 1 everywhere
        initial.update(profile="sine", shift=shift / n)
        if f:
            topography = dict(shape="sine", wavenumbers=[0, 1], phase=[math.pi / 2, math.pi / 2 - 2 * math.pi * shift / n], amplitude=f / (2 * math.pi * g))
            initial["topography"] = topography
    else:
        initial.update(profile="uniform", diagonal=flow == "uniform, diagonal")
    wide = s["form"] == "lie-poisson" or s["bracket"]["transport"].get("scheme") == "lie"
    config = {"mesh": dict(dim=2, cells=[n, n], lengths=[1.0, 1.0], periodic=True, grid_mapping=s["mapping"], stencil_width=4 if wide else 3),
              "model": dict(poisson_brackets=[dict(type=s["form"], coriolis=f, **s["bracket"])],
                            hamiltonian=dict(type="thermal-shallow-water", **s["hamiltonian"], **(dict(topography=topography) if topography else {}))),
              "initial-conditions": dict(name="zonal-flow", params=initial), "eigen": dict(count=0, write_matrix=True)}
    info = dict(scheme=scheme, flow=flow, cells=n, c=c, f=f, shift=shift)
    if nu is not None:   # the heat of the viscosity needs h / 2 + b > 0: the bottom and the surface are raised together, which changes no force
        info["nu"] = nu
        topography["background"] = topography["amplitude"]
        initial["H0"] += topography["background"]
        config["model"].update(entropy=dict(type="total-entropy", variable="S"), metric_brackets=[dict(type="shallow-water-viscosity", nu=nu)])
    return " | ".join(map(str, info.values())), config, info


def jet():
    for scheme in SCHEMES:
        for c in (5.0, 1.0, 0.3, 0.1):
            for shift in (0.0, 0.5):
                for n in (16, 32) if "LP weno" in scheme or "m weno5" in scheme or "S weno5" in scheme else (16, 32, 48):
                    yield case(scheme, "jet", n, c, 10.0, shift)


def uniform():
    for scheme in SCHEMES:
        for flow in ("uniform", "uniform, diagonal"):
            for c in (1.0, 0.1):
                if "balanced" not in scheme:   # f = 0 here
                    yield case(scheme, flow, 16, c)


DAMPED = ("CF combinatorial, h S weno5, q weno5", "LP centered, balanced", "LP centered, order 4 velocity, balanced", "LP h S centered, m weno5, order 4 velocity, balanced", "LP weno5, order 4 velocity, balanced")


def viscosity():
    """The jet with a viscosity, in units of U L."""
    for scheme in DAMPED:
        for c in (5.0, 1.0, 0.3):
            for n in (16, 32):
                for nu in (1e-4, 3e-4, 1e-3, 3e-3, 1e-2):
                    yield case(scheme, "jet", n, c, 10.0, nu=nu)


# Reference -------------------------------------------------------------------------------------------------------------

def spectrum(n, c, f, k):
    """Eigenvalues of the continuous equations about the jet for the wave number k along x, by Fourier collocation in y. The buoyancy
    is uniform and its disturbances are carried along, so u, v and h / c are enough."""
    y, m, p = np.arange(n) / n, np.fft.fftfreq(n, 1 / n), 2 * np.pi
    m[n // 2] = 0
    d = np.real(np.fft.ifft(1j * p * m[:, None] * np.fft.fft(np.eye(n), axis=0), axis=0))
    one, carry = np.eye(n), -1j * p * k * np.diag(np.sin(p * y))
    dx = 1j * p * k * c * one
    return np.linalg.eigvals(np.block([[carry, f * one - np.diag(p * np.cos(p * y)), -dx], [-f * one, carry, -c * d], [-dx, -c * d, carry]]))


def reference(c, f, waves, sizes=(64, 96)):
    """The largest growth rate among the eigenvalues that two resolutions share. The others belong to the continuous spectrum of the
    critical layers, which a finite resolution turns into spurious growth."""
    best = 0.0
    for k in waves:
        a, b = (spectrum(n, c, f, k) for n in sizes)
        shared = [x.real for x in b if x.real > 1e-3 and abs(a - x).min() < 1e-3 * max(x.real, 0.05)]
        best = max([best, *shared])
    return best


# Main ------------------------------------------------------------------------------------------------------------------

COLUMNS = ["name", "scheme", "flow", "cells", "c", "f", "shift", "status", "growth", "wave", "growth_k0"]


def execute(program, name, config, info):
    row = dict(name=name, **info)
    with tempfile.TemporaryDirectory() as tmp:
        config["output"] = dict(directory=f"{tmp}/out")
        path = pathlib.Path(tmp, "run.yaml")
        path.write_text(yaml.safe_dump(config))
        r = subprocess.run([program, str(path)], capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        if r.returncode:
            return dict(row, status="failed: " + (r.stderr + r.stdout).strip().replace("\n", " ")[-200:])
        try:
            rate, k, zero = growth(f"{tmp}/out/matrix.petsc", info["cells"])
        except np.linalg.LinAlgError as e:
            return dict(row, status=f"failed: {e}")
        return dict(row, status="ok", growth=rate, wave=k, growth_k0=zero)


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("program")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", default=["jet", "uniform", "viscosity", "reference"])
    p.add_argument("--jobs", type=int, default=3)
    p.add_argument("--only", default="")
    a = p.parse_args()
    if "reference" in a.stage:
        with open(a.data / "growth-reference.csv", "w", newline="") as f:
            out = csv.writer(f)
            out.writerow(["c", "f", "waves", "growth"])
            for c in (5.0, 1.0, 0.3, 0.1):
                out.writerow([c, 10.0, "0 to 16", reference(c, 10.0, range(17))])
            out.writerow([5.0, 10.0, "0.25 to 0.9", reference(5.0, 10.0, (0.25, 0.5, 0.7, 0.9))])   # known to be unstable
    for stage in (s for s in a.stage if s != "reference"):
        path = a.data / f"growth-{stage}.csv"
        done = {r["name"] for r in csv.DictReader(open(path))} if path.exists() else set()
        todo = [t for t in dict(jet=jet, uniform=uniform, viscosity=viscosity)[stage]() if t[0] not in done and a.only in t[0]]
        groups = {}
        for t in todo:   # one scheme after the other: its first run compiles the kernels for the rest
            groups.setdefault(t[2]["scheme"], []).append(t)
        lock = threading.Lock()
        with open(path, "a", newline="") as f:
            out = csv.DictWriter(f, [*COLUMNS, "nu"] if stage == "viscosity" else COLUMNS)
            if not done and f.tell() == 0:
                out.writeheader()

            def work(group):
                for t in group:
                    row = execute(a.program, *t)
                    with lock:
                        out.writerow(row)
                        f.flush()

            with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
                list(pool.map(work, groups.values()))
        print(f"{stage}: {len(todo)} runs, {len(done)} done before")


if __name__ == "__main__":
    main()
