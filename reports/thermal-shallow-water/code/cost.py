#!/usr/bin/env python3
"""Stage 5 of the thermal shallow water study: the largest stable steps of the finalists, and their cost on one quiet machine.

    python cost.py <gemina-run> <data directory> [--stage limits errors times ranks compile kernels] [--jobs 4] [--only TEXT]

limits:   the largest Courant number of the double vortex, 64^2 cells, two days, from a ladder of steps of 9 %. Uses --jobs runs at once.
errors:   the double vortex at 0.9 of that Courant number, on 32^2 to 128^2 cells. Uses --jobs runs at once: its times mean nothing.
times:    the time of a step of these runs, from short ones, three repeats in three rounds. A run costs its number of steps times this.
ranks:    20 steps on 256^2 cells with 1, 2 and 4 MPI ranks, three repeats.
compile:  one step with an empty cache of kernels and once more.
kernels:  20 steps on 128^2 cells with one kernel per term, as in all the others, and with DecLib++'s default, which fuses the terms.
The last four stages run one simulation at a time: leave the machine alone meanwhile. Lines that are in the data already are skipped.
"""
import argparse
import concurrent.futures
import csv
import os
import pathlib
import subprocess
import tempfile
import threading

import h5py
import numpy as np
import yaml

import accuracy
import grids
import stars
from accuracy import DAY
from runs import F

LADDER = [round(0.4 * 2**(k / 8), 3) for k in range(41)]   # 0.4 to 12.8
PROBLEM = "double vortex, cost"
LIMITED = {"ssprk3 + step limiter": "ssprk3", "3 sweeps, closed + step limiter": "3 sweeps, closed"}
POSITIVE = dict(default=dict(bounds="positive"), per_variable=dict(S=dict(bounds="local")))
METHODS = ("ssprk3", "ssprk43", "ssprk104", "3 sweeps, closed")
COMPARED = {"periodic": ("CF weno5, q weno5", "CF lie weno7-z, q weno5", "LP weno5, order 4 velocity, pointwise", "LP weno7-z, order 4 velocity, pointwise"),
            "box": ("CF weno5, q weno5", "LP weno5, balanced")}
FUSED = {"periodic": ("CF weno5, q weno5", "CF centred, S/h weno5, q weno5", "LP weno5, balanced", "LP weno7-z, order 4 velocity, pointwise"),
         "box": ("CF weno5, q weno5", "CF centred, S/h weno5, q weno5", "LP weno5, balanced", "LP weno7-z, order 4 velocity, pointwise")}
FIELDS = ("name", "grid", "scheme", "integrator", "cells", "ranks", "repeat", "cfl", "status", "steps", "seconds", "end_h", "end_S", "energy", "noise_h", "noise_buoyancy", "noise_vorticity")


STARRED = {"CF centred, S/h weno5, q weno5, star": dict(velocity=stars.STARS["galerkin 4"]), "LP weno7-z, order 4 velocity, pointwise, star": dict(density=stars.STARS["collocation 4"])}


def register():
    """The problem and the time steps of this stage, next to those of stage 4, and the finalists with a star of order 4."""
    grids.SCHEMES.update({s: stars.starred(grids.SCHEMES[s.removesuffix(", star")], **v) for s, v in STARRED.items()})
    grids.PROBLEMS[PROBLEM] = (("periodic", "box"), F, 2 * DAY, dict(name="double-vortex", params=dict(f=F)))
    grids.STEPS["ssprk43"] = ("ssprk43", None)
    grids.STEPS.update({k: grids.STEPS[v] for k, v in LIMITED.items()})


def schemes(grid):
    listed = [s for s in grids.schemes(grid) if s not in STARRED and "dual" not in s and "gradient" not in s and (grid != "periodic" or s in grids.CF or s in grids.LP4 or s == "LP weno5, balanced")]
    # The star of CF takes other cells next to walls. CF comes first.
    return sorted(listed + [s for s in STARRED if grid == "periodic" or s.startswith("LP")], key=lambda s: s.startswith("LP"))


def combinations():
    """Every scheme with ssprk3, and the other methods for a few."""
    for grid in ("periodic", "box"):
        for s in schemes(grid):
            yield grid, s, "ssprk3"
        for s in COMPARED[grid]:
            for m in METHODS[1:] + (tuple(LIMITED) if grid == "periodic" and "weno5" in s and "lie" not in s else ()):
                yield grid, s, m


def error(tmp, data, grid, row):
    """Against the references of stages 3 and 4, relative to the variation."""
    n = min(row["cells"], 64)
    if grid == "box":
        ref, q = np.load(data / "grids-reference.npz"), grids.integrals(f"{tmp}/out/fields.h5")[0]
        pairs = {k: (grids.coarse(q[k], (n, n)), grids.coarse(ref[f"double vortex box {k}"], (n, n))) for k in ("h", "S")}
    else:
        ref, q = np.load(data / "double-vortex-reference.npz"), accuracy.scalars(f"{tmp}/out/fields.h5")
        pairs = {k: (accuracy.coarse(q[k], n), accuracy.coarse(np.mean([ref[f"{s} {k}"] for s in accuracy.REFERENCES], 0), n)) for k in ("h", "S")}
    for k, (a, b) in pairs.items():
        row[f"end_{k}"] = f"{np.linalg.norm(a - b) / np.linalg.norm(b - b.mean()):.6e}"


def execute(binary, data, grid, scheme, integrator, n, cfl, ranks=1, repeat=1, steps=None, cache=None, kernels="pernode"):
    row = dict(name=" | ".join(map(str, (grid, scheme, integrator, n, cfl, ranks, repeat))), grid=grid, scheme=scheme, integrator=integrator, cells=n, ranks=ranks, repeat=repeat, cfl=cfl, status="ok")
    c = grids.configuration(PROBLEM, grid, scheme, n, integrator, cfl)
    if integrator in LIMITED:
        c["model"]["poisson_brackets"][0]["step_limiter"] = POSITIVE
    if steps:
        del c["timestepping"]["final_time"]
        c["timestepping"]["num_steps"] = steps
    yaml.Dumper.ignore_aliases = lambda *_: True
    with tempfile.TemporaryDirectory() as tmp:
        c["output"] = dict(directory=f"{tmp}/out", stats_every=10**9, **({} if steps else dict(fields_every=10**9)))
        path = pathlib.Path(tmp, "run.yaml")
        path.write_text(yaml.dump(c))
        env = dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false", **({"DECLIB_KERNEL_CACHE": cache} if cache else {}))
        command = ["mpiexec", "--allow-run-as-root", "--oversubscribe", "-n", str(ranks)] if ranks > 1 else []
        start = os.times().elapsed
        r = subprocess.run([*command, binary, str(path), "-declib_kernels", kernels], capture_output=True, text=True, env=env)
        total = os.times().elapsed - start
        if r.returncode:
            lines = [x for x in (r.stderr + r.stdout).splitlines() if x.strip()]
            return dict(row, status="failed: " + next((x for x in lines if "rror" in x), lines[-1] if lines else "?")[:200])
        meta = next(iter(yaml.safe_load_all(open(f"{tmp}/out/run-metadata.yaml"))))
        meta = meta.get("run", meta)
        row.update(steps=meta["steps"], seconds=round(total, 3) if cache else round(meta["wall_seconds"], 4))   # the whole run, or its time loop
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            d = {k: np.asarray(v[()], float) for k, v in f["statistics"].items() if v.ndim == 1}
        row.update({k: v for k, v in accuracy.measure(d, "").items() if k in FIELDS and k != "steps"})
        if not np.isfinite(float(row["energy"])):
            row["status"] = "failed: not finite"
        elif not steps:
            error(tmp, data, grid, row)
    return row


def stable(row, first):
    """The run ends, and has no more noise than twice that of the smallest step."""
    return row["status"] == "ok" and all(float(row[k]) <= 2 * float(first[k]) + 1e-4 for k in ("noise_h", "noise_buoyancy", "noise_vorticity"))


def rows_of(path):
    return list(csv.DictReader(open(path))) if path.exists() else []


def largest(data):
    """The largest stable Courant number of (grid, scheme, method)."""
    found = {}
    for r in rows_of(data / "cost-limits.csv"):
        found.setdefault((r["grid"], r["scheme"], r["integrator"]), []).append(r)
    out = {}
    for k, v in found.items():
        v.sort(key=lambda r: float(r["cfl"]))
        good = [float(r["cfl"]) for r in v if stable(r, v[0])]
        bad = [float(r["cfl"]) for r in v if not stable(r, v[0])]
        out[k] = max((c for c in good if not bad or c < min(bad)), default=float("nan"))
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("binary")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", default=["limits", "errors", "times", "ranks", "compile", "kernels"])
    p.add_argument("--jobs", type=int, default=4, help="for the limits and the errors only")
    p.add_argument("--only", default="", help="names with this text")
    a = p.parse_args()
    register()
    lock = threading.Lock()

    def table(stage):
        path = a.data / f"cost-{stage}.csv"
        rows = {r["name"]: r for r in rows_of(path)}
        f = open(path, "a", newline="")
        w = csv.DictWriter(f, FIELDS, restval="", lineterminator="\n")
        if not rows:
            w.writeheader()

        def get(*job, **options):
            row = dict(repeat=1, ranks=1) | options
            name = " | ".join(map(str, (*job, row["ranks"], row["repeat"])))
            if name not in rows:
                r = execute(a.binary, a.data, *job, **options)
                with lock:
                    rows[name] = {k: str(v) for k, v in r.items()}
                    w.writerow(r)
                    f.flush()
            return rows[name]
        return get

    if "limits" in a.stage:
        get = table("limits")

        def search(job):
            first = get(*job, 64, LADDER[0])
            if not stable(first, first):
                return job, 0
            low, high = 0, len(LADDER)
            step = 4
            while high == len(LADDER) and low + step < high:   # up in larger strides, then halve
                if stable(get(*job, 64, LADDER[low + step]), first):
                    low += step
                else:
                    high = low + step
            while high - low > 1:
                k = (low + high) // 2
                low, high = (k, high) if stable(get(*job, 64, LADDER[k]), first) else (low, k)
            return job, LADDER[low]
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            for job, c in pool.map(search, [j for j in combinations() if a.only in " | ".join(j)]):
                print(*job, c, sep=" | ", flush=True)
    limit = largest(a.data)
    chosen = [(g, s, m, n, round(0.9 * limit[g, s, m], 3)) for g, s, m in combinations() if limit.get((g, s, m), 0) > 0 and a.only in f"{g} | {s} | {m}" for n in (128, 64, 32)]
    if "errors" in a.stage:
        get = table("errors")
        with concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            for r in pool.map(lambda job: get(*job), chosen):
                if r["status"] != "ok":
                    print(r["name"], r["status"], flush=True)
    if "times" in a.stage:
        get = table("times")
        for repeat in (1, 2, 3):   # in rounds, so that a slow spell of the machine does not hit one scheme only
            for g, s, m, n, c in chosen:
                steps = {32: 200, 64: 80, 128: 30}[n] // (1 if m in ("ssprk3", "ssprk43") else 3)
                get(g, s, m, n, c, repeat=repeat, steps=steps)
    if "ranks" in a.stage:
        get = table("ranks")
        for repeat in (1, 2, 3):
            for s in COMPARED["periodic"][:3]:
                for ranks in (1, 2, 4):
                    r = get("periodic", s, "ssprk3", 256, 0.4, ranks=ranks, repeat=repeat, steps=20)
                    print(r["name"], r["seconds"], r["status"], flush=True)
    if "compile" in a.stage:
        get = table("compile")
        for g, s in ((g, s) for g in COMPARED for s in COMPARED[g]):
            with tempfile.TemporaryDirectory() as cache:
                for repeat in (1, 2):
                    r = get(g, s, "ssprk3", 32, 0.4, repeat=repeat, steps=1, cache=cache)
                    print(r["name"], r["seconds"], r["status"], flush=True)
    if "kernels" in a.stage:
        for kernels in ("pernode", "compiled"):
            get = table(f"kernels-{kernels}")
            for g, s in ((g, s) for g in FUSED for s in FUSED[g]):
                for repeat in (0, 1, 2, 3):   # the first one compiles
                    r = get(g, s, "ssprk3", 128, 0.4, repeat=repeat, steps=20 if repeat else 1, kernels=kernels)
                    print(r["name"], kernels, r["seconds"], r["status"], flush=True)


if __name__ == "__main__":
    main()
