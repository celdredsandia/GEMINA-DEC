#!/usr/bin/env python3
"""Conductors in the Maxwell study: a conductivity that varies in space, and the step that solves conduction with the drift.

    python run_conductors.py <gemina-run> <data directory> [--jobs 3]

Writes <data directory>/conductors.csv. A wave that varies along x alone, E along y, on n x 8 x 8 equal cells of a periodic box of
length 1, epsilon = mu = 1.

- time: a slab of conductivity 0.25 < x < 0.75 in vacuum, n = 32, to t = 1, for the peak conductivities 10, 100, 1000 and several steps.
  `error` compares B and D with `leapfrog-ohmic` at a step of 1/16384.
- space: a pulse from a current sheet at x = 0.3 that meets a slab of conductivity 20 in 0.6 < x < 0.9, and the wave in a smooth
  sigma = 50 + 25 sin(2 pi x), at one step for all grids, 1/1280, so that the error in time cancels. `error` compares B with that of the diagonal
  star on n = 320 (the slab) or collocation 6 on n = 160 (smooth), summed over the cells of the coarse grid. The wave of `time` starts out of
  balance with its slab, which sends out kinks: with those every star is of first order.
"""
import argparse
import concurrent.futures
import csv
import os
import pathlib
import subprocess
import tempfile

import h5py
import numpy as np

import cases
from run_damping import METHODS

SLAB = "{{shape: layers, axis: 0, interfaces: [0.25, 0.75], values: [0.0, {0}, 0.0]}}"
AWAY = SLAB.replace("[0.25, 0.75]", "[0.6, 0.9]")
SMOOTH = "{{shape: sine, background: {0}, amplitude: {1}, wavenumbers: [1, 0, 0]}}"
OHMIC = "leapfrog-ohmic midpoint"
COLUMNS = ["part", "medium", "star", "method", "n", "steps", "z", "error", "energy_change", "shadow_change", "entropy_rise", "message"]


def simulate(program, star, n, medium, method, steps, final=1.0, driven=False):
    """The statistics and the last fields {form: array (components, z, y, x)}, or a message."""
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        width = 12 if star == "collocation6" else 8
        text = cases.config(star, "box periodic", (n, width, width), (1, width / n, width / n),
                            f"{{name: plane-wave, params: {{wavenumbers: [1, 0, 0], polarization: [0, 1, 0], phase: 0.7, amplitude: {1.0e-9 if driven else 1.0}}}}}",
                            f"{{{METHODS[method][0]}, dt: {final / steps!r}, num_steps: {steps}}}")
        text = text.replace("  hamiltonian: {type: maxwell", f"  metric_brackets: [{{type: dissipative-em, conductivity: {medium}}}]\n"
                            "  entropy: {type: total-entropy}\n  hamiltonian: {type: maxwell, internal_energy: {heat_capacity: 1.0}")
        if driven:
            text = text.replace("  hamiltonian:", "  forcings: [{type: current, amplitude: 10.0, direction: [0, 1, 0], profile: {shape: gaussian, amplitude: 1.0,"
                                " center: [0.3, 0, 0], widths: [0.06, 0, 0]}, time: {shape: gaussian-pulse, center: 0.3, width: 0.08}}]\n  hamiltonian:")
        path.write_text(text + f"output: {{directory: {tmp}/out, stats_every: {max(1, steps // 64)}}}\n")
        environment = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false", "PETSC_OPTIONS": "-declib_kernels pernode"}
        p = subprocess.run([program, str(path)], capture_output=True, text=True, env=environment)
        if p.returncode:
            lines = [x for x in (p.stderr + p.stdout).splitlines() if "rror" in x] or ["failed"]
            return lines[0].replace(str(path), "").strip()[:300]
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            statistics = {k: d[:] for k, d in f["statistics"].items()}
        with h5py.File(f"{tmp}/out/fields.h5") as f:
            fields = {form: [d[-1] for name, d in sorted(f["forms"][form].items()) if name != "time"] for form in ("B", "D")}
        return statistics, fields


def vector(fields):
    return np.concatenate([a.ravel() for form in ("B", "D") for a in fields[form]])


def flux_z(fields):
    """The flux of B through the faces in z along x, over the area of the face in y, from the largest component."""
    a = max(fields["B"], key=lambda v: np.abs(v).max())
    return np.take(np.take(a, 0, axis=0), 0, axis=0) if a.shape[-1] >= max(a.shape) else np.take(np.take(a, 0, axis=-1), 0, axis=-1)


def numbers(statistics):
    out = dict(energy_change=np.abs(statistics["energy_change"]).max(), entropy_rise=np.diff(statistics["entropy"]).min())
    if "shadow_energy" in statistics:
        s = statistics["shadow_energy"]
        out["shadow_change"] = np.abs(s / s[0] - 1).max()
    return out


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=3)
    args = a.parse_args()
    rows = []
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        run = lambda *k: pool.submit(simulate, args.program, *k)
        reference = {s: run("diagonal", 32, SLAB.format(s), OHMIC, 16384) for s in (10, 100, 1000)}
        methods = (OHMIC, "leapfrog-ohmic exact", "SV + exact", "energy-conserving 1", "sdirk2")
        times = {(s, m, k): run("diagonal", 32, SLAB.format(s), m, k) for s in reference for m in methods for k in (64, 128, 256, 512)}
        space = {(name, star, n): run(star, n, medium, OHMIC, 1280, 1.0, name == "slab")
                 for name, medium in (("slab", AWAY.format(20)), ("smooth", SMOOTH.format(50, 25)))
                 for star in ("diagonal", "whitney", "collocation4", "collocation6") for n in ((20, 40, 80) if star != "diagonal" else (20, 40, 80, 320))}
        finest = {"smooth": run("collocation6", 160, SMOOTH.format(50, 25), OHMIC, 1280)}
        for (s, m, k), job in times.items():
            r, ref = job.result(), vector(reference[s].result()[1])
            row = dict(part="time", medium=f"slab {s}", star="diagonal", method=m, n=32, steps=k, z=s / k)
            rows.append(row | ({"message": r} if isinstance(r, str) else dict(error=np.linalg.norm(vector(r[1]) - ref) / np.linalg.norm(ref)) | numbers(r[0])))
        for (name, star, n), job in space.items():
            if n == 320:
                continue
            r = job.result()
            row = dict(part="space", medium=name, star=star, method=OHMIC, n=n, steps=1280, z="")
            if isinstance(r, str):
                rows.append(row | {"message": r})
                continue
            best = finest[name].result() if name == "smooth" else space[name, "diagonal", 320].result()
            # Fluxes per length in y: the cells of a coarser grid are longer in y too.
            fine = flux_z(best[1])
            fine = fine.reshape(n, -1).sum(axis=1) * len(fine)
            coarse = flux_z(r[1]) * n
            rows.append(row | dict(error=np.linalg.norm(coarse - fine) / np.linalg.norm(fine)) | numbers(r[0]))
    with (args.data / "conductors.csv").open("w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS, lineterminator="\n")
        w.writeheader()
        w.writerows(rows)
    for r in rows:
        print(*(f"{v:.3g}" if isinstance(v, float) else v for v in r.values()), flush=True)


if __name__ == "__main__":
    main()
