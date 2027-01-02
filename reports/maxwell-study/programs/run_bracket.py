#!/usr/bin/env python3
"""Stage 6 of the Maxwell study: the metric bracket `dissipative-em` in space, with each star.

    python run_bracket.py <gemina-run> <data directory> [--jobs 4] [--only TEXT]

Each run is one line of `<data directory>/bracket.csv`; runs that are in the file are skipped. RK4 with steps far below its stability limit
leaves the error of space. Parts:

  damped       the exact damped waves, one process at a time and all together, from a uniform temperature; "T held" has a heat
               capacity of 10^8, so that the heat of the damping does not make T vary
  temperature  the same plane wave with a temperature that varies: the fields should not feel it
  heat         a sine of T without fields that decays by Fourier's law, against the exact profile put on the grid by GEMINA-DEC itself
  thermo       thermoelectric relaxation of a small temperature wave, against the solution of the linear equations
  vertices     the varying temperature again, on every grid, with the bracket's `temperature: vertices` (bracket_star = "vertices"),
               against its `edges`; and Fourier's law and the hot spots with it
  spot         a hot spot of the size of a cell: does T leave its initial range, does the entropy fall?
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

from cases import GRIDS, STARS, exists

FINALISTS = ["diagonal", "whitney", "averaged", "collocation4", "collocation6", "mgd4"]
PROCESSES = {"Ohmic": (2.0, 0, 0), "magnetization": (0, 0.02, 0), "polarization": (0, 0, 0.02), "both": (2.0, 0.02, 0), "all": (2.0, 0.02, 0.02)}
# shape of T: (block, largest T).
GAUSSIAN = "{{shape: gaussian, amplitude: {}, background: 1.0, widths: [0.15, 0.15, 0]}}"
TEMPERATURES = {"uniform": ("1.0", 1.0), "held": ("1.0", 1.0), "1 to 1.5": (GAUSSIAN.format(0.5), 1.5), "1 to 6": (GAUSSIAN.format(5.0), 6.0), "1 to 100": (GAUSSIAN.format(99.0), 100.0)}
COLUMNS = ["part", "problem", "star", "bracket_star", "grid", "cells", "steps", "error_E", "error_B", "error_T", "error_T_max", "min_T", "max_T",
           "entropy_min_rise", "energy_change", "seconds", "message"]


def simulate(program, star, own, grid, cells, lengths, bracket, initial, final, diffusivity, capacity="{heat_capacity: 1.0}", every=None, steps=None):
    """One run: (statistics, first and last s at the vertices, steps, seconds), or an error message."""
    axes, geometry, _ = GRIDS[grid]
    h = min(l / n for l, n in zip(lengths, cells))
    steps = steps or math.ceil(final / min(0.15 * h, 0.4 * h * h / (12 * diffusivity) if diffusivity else 1))
    width = {2: 3, 3: 3, 5: 4, 7: 6, 8: 4, 12: 6}[STARS[star][1]]
    if own == "vertices":
        bracket, own = bracket + ", temperature: vertices", ""
    hodge = lambda s: f", hodge_star: {STARS[s][0]}"
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        path.write_text(f"""mesh:
  dim: 3
  cells: {list(cells)}
  lengths: {[float(x) for x in lengths]}
  periodic: [{", ".join("true" if p else "false" for p in axes)}]
  grid_mapping: straight-on-primal
  stencil_width: {width}
{f'  geometry: {geometry}' if geometry else ''}
model:
  poisson_brackets: [{{type: born-infeld}}]
  metric_brackets: [{{type: dissipative-em, {bracket}{hodge(own) if own else ""}}}]
  hamiltonian: {{type: maxwell, internal_energy: {capacity}{hodge(star) if star != "diagonal" else ""}}}
  entropy: {{type: total-entropy}}
initial-conditions: {{{initial}}}
timestepping: {{method: rk4, dt: {final / steps!r}, num_steps: {steps}}}
output: {{directory: {tmp}/out, stats_every: {every or steps}}}
""")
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
        with h5py.File(f"{tmp}/out/fields.h5") as f:
            s = f["forms/s/vertex"][:]
    return statistics, s, steps, float(re.search(r"finished \d+ steps in (\S+) s", p.stdout).group(1))


def shape(star, grid, n, flat):
    """Cells and lengths: a periodic box is thin along z when the solution does not depend on z."""
    if flat and grid == "box periodic":
        thin = 8 if STARS[star][1] == 12 else 5 if star == "mgd4" else 4
        return (n, n, thin), (1.0, 1.0, thin / n)
    return (n, n, n), (1.0, 1.0, 1.0)


def fields(program, problem, star, own, grid, n):
    process, temperature = problem.split(", T ")
    ohm, magnetization, polarization = PROCESSES[process]
    damping = f"conductivity: {ohm}, magnetization_relaxation: {magnetization}, polarization_relaxation: {polarization}"
    initial = ("name: cavity-mode, params: {modes: [1, 1, 1], polarization: [1, -2, 1], " if "walls" in grid
               else "name: plane-wave, params: {wavenumbers: [1, 1, 0], polarization: [1, -1, 1], ")
    cells, lengths = shape(star, grid, n, True)
    r = simulate(program, star, own, grid, cells, lengths, damping, initial + damping + f", temperature: {TEMPERATURES[temperature][0]}}}", 0.2,
                 max(magnetization, polarization) * (4 if own not in ("", "vertices") else 1),  # two different stars: a stiffer product, most for the Galerkin stars
                 "{heat_capacity: 1.0e8}" if temperature == "held" else "{heat_capacity: 1.0}")
    if isinstance(r, str):
        return {"message": r}
    s, _, steps, seconds = r
    return dict(steps=steps, error_E=s["error_fields_E"][-1], error_B=s["error_fields_B"][-1], energy_change=abs(s["energy_change"][-1]), seconds=seconds)


def heat(program, problem, star, own, grid, n):
    """T = 1 + A sin(2 pi x) or 1 + A cos(pi x) with walls; the relative error of c T, from exp(s / V)."""
    amplitude = {"1 to 1.5": 0.2, "1 to 19": 0.9}[problem]
    walls, kappa, final = "walls" in grid, 0.1, 0.2
    k = 0.5 if walls else 1
    profile = lambda a: f"{{shape: sine, wavenumbers: [{k}, 0, 0], phase: [{math.pi / 2 if walls else 0.0!r}, 0, 0], amplitude: {a!r}, background: 1.0}}"
    initial = lambda t: f"name: electrostatic, params: {{amplitude: 0.0, temperature: {t}}}"
    cells, lengths = shape(star, grid, n, True)
    r = simulate(program, star, own, grid, cells, lengths, f"heat_law: fourier, heat_conduction: {kappa}", initial(profile(amplitude)), final, kappa)
    if isinstance(r, str):
        return {"message": r}
    s, entropy, steps, seconds = r
    still = lambda t: simulate(program, star, own, grid, cells, lengths, "heat_conduction: 0.0", initial(t), 1e-6, 0, steps=1)[1][0]
    volume = still("2.718281828459045")  # s = V log T
    exact = np.exp(still(profile(amplitude * math.exp(-kappa * (2 * math.pi * k) ** 2 * final))) / volume)
    error = np.exp(entropy[-1] / volume) - exact
    if not walls:  # the last vertices repeat the first ones
        error, volume, exact = (x[:-1, :-1, :-1] for x in (error, volume, exact))
    norm = lambda x: math.sqrt((volume * x * x).sum() / volume.sum())
    return dict(steps=steps, error_T=norm(error) / norm(exact - 1), error_T_max=np.abs(error).max(), min_T=s["min_T"][-1], max_T=s["max_T"][-1],
                energy_change=abs(s["energy_change"][-1]), seconds=seconds)


def thermo(program, problem, star, own, grid, n):
    cqq, cqj, cjj, final = 0.05, 0.1, 1.0, 1.0
    thin = 8 if STARS[star][1] == 12 else 5 if star == "mgd4" else 4
    r = simulate(program, star, own, grid, (n, thin, thin), (1.0, thin / n, thin / n), f"heat_conduction: {cqq}, thermoelectric: {cqj}, conductivity: {cjj}",
                 "name: electrostatic, params: {amplitude: 0.0, temperature: {shape: sine, wavenumbers: [1, 0, 0], amplitude: 1.0e-5, background: 1.0}}", final, cqq)
    if isinstance(r, str):
        return {"message": r}
    s, entropy, steps, seconds = r
    # theta = a sin kx, E = b cos kx: a' = -cqq k^2 a - cqj k b, b' = -cqj k a - cjj b.
    k = 2 * math.pi
    values, vectors = np.linalg.eigh(np.array([[-cqq * k * k, -cqj * k], [-cqj * k, -cjj]]))
    ratio = (vectors @ (np.exp(values * final) * vectors[0]))[0]
    mode = [np.fft.fft(x[0, 0, :-1])[1] for x in (entropy[0], entropy[-1])]
    return dict(steps=steps, error_T=abs(mode[1] / mode[0] - ratio) / ratio, energy_change=abs(s["energy_change"][-1]), seconds=seconds)


def spot(program, problem, star, own, grid, n):
    law, contrast = re.fullmatch(r"(\w+), 1 to (\d+)", problem).groups()
    top = float(contrast)
    kappa = 0.1 if law == "fourier" else 0.1 / top  # hat: the conductivity is kappa T
    cells, lengths = shape(star, grid, n, False)
    r = simulate(program, star, own, grid, cells, lengths, f"heat_law: {law}, heat_conduction: {kappa}",
                 f"name: electrostatic, params: {{amplitude: 0.0, temperature: {{shape: gaussian, amplitude: {top - 1}, background: 1.0, width: {0.8 / n!r}}}}}",
                 20 * 0.4 / (12 * 0.1 * n * n), 0.1, every=1)
    if isinstance(r, str):
        return {"message": r}
    s, _, steps, seconds = r
    return dict(steps=steps, min_T=s["min_T"].min(), max_T=s["max_T"].max(), entropy_min_rise=np.diff(s["entropy"]).min(), energy_change=abs(s["energy_change"][-1]), seconds=seconds)


def vertices(program, problem, star, own, grid, n):
    kind, _, rest = problem.partition(": ")
    return PARTS[kind](program, rest, star, own, grid, n)


PARTS = {"damped": fields, "temperature": fields, "vertices": vertices, "heat": heat, "thermo": thermo, "spot": spot}


def cases():
    for star in FINALISTS:
        for grid in ("box periodic", "box walls", "wavy periodic", "wavy walls"):
            if not exists(star, grid):
                continue
            full = grid != "box periodic"  # n^3 cells
            mapped = "wavy" in grid
            sizes = ((10, 14) if star == "mgd4" else (14, 20) if star == "collocation6" else (10, 20)) if full else (10, 20, 40) if star != "collocation6" else (14, 20, 40)
            if star == "mgd4" and not full:
                sizes = (10, 20, 30)
            if star not in ("mgd4", "collocation6") and full:
                sizes += (30,)
            for process in PROCESSES:
                if star == "mgd4" and full and process != "all":
                    continue
                for n in sizes:
                    yield "damped", process + ", T uniform", star, "", grid, n
            for process in ("Ohmic", "all"):
                for n in sizes:
                    if star != "mgd4" or not full:
                        yield "damped", process + ", T held", star, "", grid, n
            for contrast in ("1 to 1.5", "1 to 19"):
                if star != "mgd4" or not full:
                    for n in sizes:
                        yield "heat", contrast, star, "", grid, n
        for contrast in ("uniform", "1 to 1.5", "1 to 6", "1 to 100"):
            for own in ("", "diagonal") if star != "diagonal" else ("",):
                for n in (14 if star == "collocation6" else 10, 20, 40) if star != "mgd4" else (10, 20, 30):
                    for process in ("Ohmic", "all"):
                        if own or contrast != "uniform":
                            yield "temperature", f"{process}, T {contrast}", star, own, "box periodic", n
        for contrast in ("uniform", "1 to 1.5", "1 to 6", "1 to 100"):  # "both": Ohmic and magnetization
            for own in ("", "vertices"):
                for n in (14 if star == "collocation6" else 10, 20, 40) if star != "mgd4" else (10, 20, 30):
                    yield "vertices", f"temperature: both, T {contrast}", star, own, "box periodic", n
        for grid in ("box walls", "wavy periodic", "wavy walls"):
            if exists(star, grid) and star != "mgd4":
                for own in ("", "vertices"):
                    # The Galerkin star integrates over the cells anew in every application with weights: no 30^3 cells.
                    for n in (14, 20) if star == "collocation6" else (10, 20) if star == "whitney" else (10, 20, 30):
                        yield "vertices", "temperature: both, T 1 to 6", star, own, grid, n
        for contrast in ("1 to 1.5", "1 to 19"):
            for n in (14 if star == "collocation6" else 10, 20, 40) if star != "mgd4" else (10, 20, 30):
                yield "vertices", f"heat: {contrast}", star, "vertices", "box periodic", n
        for law in ("fourier", "coefficients"):
            for contrast in (2, 100):
                yield "vertices", f"spot: {law}, 1 to {contrast}", star, "vertices", "box periodic", 14
        for n in (16, 32, 64):
            yield "thermo", "linear", star, "", "box periodic", n
        for grid in ("box periodic", "wavy periodic"):
            if exists(star, grid) and not (star == "mgd4" and grid != "box periodic"):
                for law in ("fourier", "coefficients"):
                    for contrast in (2, 10, 100):
                        yield "spot", f"{law}, 1 to {contrast}", star, "", grid, 14


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--only", default="", help="runs whose 'part/problem/star/bracket star/grid/cells' contains this text")
    args = a.parse_args()
    file, key = args.data / "bracket.csv", COLUMNS[:6]
    done = set()
    if file.exists():
        with file.open() as f:
            done = {tuple(r[k] for k in key) for r in csv.DictReader(f)}
    todo = [c for c in cases() if tuple(map(str, c)) not in done and args.only in "/".join(map(str, c))]
    # Cheap ones first: by the number of cells, then by the star's solves.
    todo.sort(key=lambda c: (c[5] ** (2 if c[4] == "box periodic" else 3)) * (20 if c[2] == "mgd4" else 1))
    args.data.mkdir(parents=True, exist_ok=True)
    with file.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        if not done:
            w.writeheader()
        jobs = {pool.submit(PARTS[c[0]], args.program, *c[1:]): c for c in todo}
        for i, job in enumerate(concurrent.futures.as_completed(jobs)):
            c, r = jobs[job], job.result()
            w.writerow(dict(zip(key, c)) | r)
            f.flush()
            print(f"[{i + 1}/{len(jobs)}]", "/".join(map(str, c)), {k: f"{v:.3g}" if isinstance(v, float) else v for k, v in r.items()}, flush=True)


if __name__ == "__main__":
    main()
