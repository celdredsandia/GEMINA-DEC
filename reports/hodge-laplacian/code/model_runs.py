#!/usr/bin/env python3
"""Runs of GEMINA-DEC's hodge-laplacian model for the Hodge star study.

    model_runs.py STAGE [--gemina-run build/gemina-run] [--jobs 4] [--limit SECONDS]

Stages (sections of plans/hodge-laplacian-study.md): b1 source problems, b2 lowest eigenvalues, b3 whole spectra,
b4 three dimensions; on mapped grids: c1 source problems, c2 lowest eigenvalues, c3 harmonic forms of a full annulus,
c4 skewness, c5 rough grids, c6 three dimensions. Writes ../data/model-STAGE.csv, one row per measured value. A stage can be stopped and started
again: runs that the file has already are skipped. A refused combination of star and grid gives one row, `refused`.
"""
from __future__ import annotations

import argparse
import csv
import itertools
import math
import os
import subprocess
import sys
import tempfile
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import yaml

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2] / "workflows"))
from gemina_workflows.statistics import read_statistics, statistics_rows  # noqa: E402

STARS = {
    "diagonal": {"scheme": "diagonal"},
    "metric-averaged": {"scheme": "metric-averaged"},
    "discrete-geometric": {"scheme": "discrete-geometric"},
    "whitney": {"scheme": "galerkin"},
    "pam-4": {"scheme": "high-order", "variant": "pam", "order": 4},
    "pam-6": {"scheme": "high-order", "variant": "pam", "order": 6},
    "full-4": {"scheme": "high-order", "variant": "full", "order": 4},
    "full-6": {"scheme": "high-order", "variant": "full", "order": 6},
    "collocation-4": {"scheme": "collocation", "order": 4},
    "collocation-6": {"scheme": "collocation", "order": 6},
    "mgd-4": {"scheme": "galerkin", "order": 4},
    "mgd-6": {"scheme": "galerkin", "order": 6},
}
STARS |= {f"split-{p}": {"scheme": "collocation", "order": p, "metric_stencil": "split"} for p in (4, 6)}
BOX = [s for s in STARS if not s.startswith(("metric", "split"))]  # metric-averaged is the diagonal star on these grids
CORE = [s for s in BOX if not s.startswith(("pam", "full"))]
MAPPED = ["metric-averaged", *CORE[1:]]  # grids that are not orthogonal
GRIDS = {"uniform": {}, "uniform-dual": {"layout": "uniform-dual"}, "stretched": {"geometry": {"type": "stretched", "amplitude": 0.1}}}
MAPS = {"annulus": {"geometry": {"type": "annulus", "radii": [1, 2], "angles": [0, 90]}},
        "ring": {"geometry": {"type": "annulus", "radii": [1, 2], "angles": [0, 360]}},
        "bent": {"geometry": {"type": "wavy", "shape": "transverse", "amplitude": 0.06}},
        "sheared": {"geometry": {"type": "sheared", "shear": 0.25}}}


def grid(name: str) -> dict:
    """The mesh keys of a grid. wavy-A and rough-A have the amplitude A in their names."""
    if name in GRIDS or name in MAPS:
        return {**GRIDS, **MAPS}[name]
    kind, amplitude = name.split("-")
    return {"geometry": {"type": kind, "amplitude": float(amplitude)}}


KEYS = ["problem", "dim", "grid", "boundary", "data", "degree", "star", "cells"]
MIXED = [("essential", "natural"), ("natural", "essential"), ("essential", "natural")]


def mesh(case: dict) -> dict:
    n = case["dim"]
    m = {"dim": n, "cells": [case["cells"]] * n, "stencil_width": 6, "grid_mapping": "straight-on-primal", **grid(case["grid"])}
    if case["grid"] == "ring":  # as many cells around as make them square on the inner circle
        m["cells"], m["periodic"], m["boundaries"] = [case["cells"], 6 * case["cells"]], [False, True], {"default": case["boundary"]}
    elif case["boundary"] == "periodic":
        m["periodic"] = True
    elif case["boundary"] == "mixed":
        m["periodic"] = False
        m["boundaries"] = {f"{x}-{end}": t for x, ends in zip("xyz"[:n], MIXED) for end, t in zip(("low", "high"), ends)}
    else:
        m["periodic"] = False
        m["boundaries"] = {"default": case["boundary"]}
    return m


def config(case: dict, out: str) -> dict:
    model = {"type": "hodge-laplacian", "hodge_star": STARS[case["star"]], "variables": {"u": {"degree": case["degree"]}},
             "measures": {}}
    if case["degree"] > 0:
        model["formulation"] = "mixed"
    params = {"family": "trig", "boundary_data": case["data"]}
    if case["problem"] == "eigen" and case["grid"] in MAPS:
        del params["boundary_data"]  # it has no effect on eigenvalues, and curved walls refuse `homogeneous`
    cfg = {"mesh": mesh(case), "model": model, "output": {"directory": out},
           "initial-conditions": {"name": "hodge-manufactured", "params": params}}
    if case["problem"] == "source":
        model["source"] = "manufactured"
        if case["boundary"] != "periodic":
            model["measures"] = {"wall_layer": 0.125}
        cfg["steady"] = {"rtol": 1e-12}
    elif case["problem"] == "eigen":
        cfg["eigen"] = {"count": 12, "tol": 1e-12}
    else:
        cfg["eigen"] = {"count": "all"}
    return cfg


def values(case: dict, out: str) -> dict[str, float]:
    row = statistics_rows(out)[-1]
    if case["problem"] == "source":
        return {k: float(v) for k, v in row.items() if k.startswith("error_common_") or
                k in ("error_max_u", "error_wall_u", "error_interior_u")}
    s = {k: [float(x) for x in v] for k, v in read_statistics(out, "spectrum").items()}
    if case["problem"] == "eigen":
        return {f"{k}_{i}": s[k][i] for i in range(len(s["eigenvalue"])) for k in ("eigenvalue", "error", "angle")
                if (k != "angle" or case["grid"] == "ring") and k in s and math.isfinite(s[k][i])}
    # The whole spectrum: the computed and the exact eigenvalues in order, without the harmonic ones.
    pairs = [(v, e) for v, e in sorted(zip(s["eigenvalue"], s["exact"])) if e > 1e-8]
    h = 1 / case["cells"]
    err = [abs(v - e) / e for v, e in pairs]
    r = {"modes": len(pairs), "lambda_max_h2": pairs[-1][0] * h * h,
         "zeros": sum(1 for v in s["eigenvalue"] if abs(v) < 1e-6), "median_error": sorted(err)[len(err) // 2]}
    for t in (1e-2, 1e-1):  # the share of the spectrum up to the first eigenvalue off by more than t
        r[f"share_{t:g}"] = next((i for i, x in enumerate(err) if x > t), len(err)) / len(err)
    if case["dim"] == 1:
        for i, (v, e) in enumerate(pairs):
            r[f"eigenvalue_{i}"], r[f"exact_{i}"] = v, e
    return r


def cases(stage: str):
    def add(problem, dim, grids, boundaries, data, degrees, stars, cells):
        for g, b, d, k, s, n in itertools.product(grids, boundaries, data, degrees, stars, cells):
            if b == "periodic" and (d == "inhomogeneous" or g == "uniform-dual"):
                continue
            if g == "stretched" and s.startswith(("pam", "full")):
                continue  # these stars exist on rectilinear meshes only
            yield dict(zip(KEYS, (problem, dim, g, b, d, k, s, n)))

    four = ["periodic", "essential", "natural", "mixed"]
    both = ["homogeneous", "inhomogeneous"]
    if stage == "b1":
        yield from add("source", 1, GRIDS, four, both, [0, 1], BOX, [16, 24, 32, 64, 128])
        yield from add("source", 2, GRIDS, four, both, [0, 1, 2], BOX, [16, 24, 32, 48, 64])
    elif stage == "b2":
        yield from add("eigen", 1, GRIDS, four, both[:1], [1], BOX, [16, 24, 32, 64, 96])
        yield from add("eigen", 2, GRIDS, four, both[:1], [1], BOX, [16, 24, 32, 48, 64])
        yield from add("eigen", 2, ["uniform"], four, both[:1], [0, 2], BOX, [32])
    elif stage == "b3":
        for dim in (1, 2):
            yield from add("whole", dim, ["uniform", "stretched"], four[:3], both[:1], [1], BOX, [24])
    elif stage == "b4":
        for stars, cells in ((CORE, [8]), (CORE[:-1], [12])):  # MGD 6 on 12^3 cells does not fit in 16 GB beside other runs
            yield from add("source", 3, ["uniform", "stretched"], four[:3], both, [1], stars, cells)
            yield from add("eigen", 3, ["uniform", "stretched"], four[:3], both[:1], [1], stars, cells)
    elif stage == "c1":
        walls = four[1:]
        fine = [16, 24, 32, 48, 64]
        yield from add("source", 2, ["wavy-0.06", "bent"], four, both[1:], [0, 1, 2], MAPPED, fine)
        yield from add("source", 2, ["wavy-0.06", "sheared"], four[:1], both[:1], [0, 1, 2], MAPPED, fine)
        yield from add("source", 2, ["annulus"], walls, both[1:], [0, 1, 2], CORE, fine)
    elif stage == "c2":
        yield from add("eigen", 2, ["wavy-0.06"], four, both[:1], [1], MAPPED, [16, 24, 32, 48, 64])
        yield from add("eigen", 2, ["sheared"], four[:1], both[:1], [1], MAPPED, [16, 24, 32, 48, 64])
        yield from add("eigen", 2, ["annulus"], four[1:], both[:1], [1], CORE, [16, 24, 32, 48, 64])
    elif stage == "c3":
        yield from add("eigen", 2, ["ring"], four[1:3], both[:1], [1], CORE, [8, 12, 16, 24, 32])
    elif stage == "c4":
        skew = [f"wavy-{a}" for a in ("0.02", "0.04", "0.06", "0.08", "0.10", "0.12", "0.14", "0.15")]
        yield from add("eigen", 2, skew, four[:2], both[:1], [1], [*MAPPED, "split-4", "split-6"], [24, 48])
        yield from add("source", 2, skew, four[1:2], both[1:], [1], [*MAPPED, "split-4", "split-6"], [24, 48])
    elif stage == "c5":
        yield from add("eigen", 2, ["rough-0.1", "rough-0.2"], four[:2], both[:1], [1], [*MAPPED, "split-4"], [16, 32, 64])
        yield from add("source", 2, ["rough-0.1", "rough-0.2"], four[1:2], both[1:], [0, 1, 2], [*MAPPED, "split-4"], [16, 32, 64])
    elif stage == "c6":
        yield from add("source", 3, ["wavy-0.06"], four[:3], both[1:], [1], MAPPED[:-1], [8, 12])
        # without MGD 4: the kernels of this case take more than 15 minutes to compile
        yield from add("source", 3, ["wavy-0.06"], four[:1], both[:1], [1], MAPPED[:-2], [8, 12])
        yield from add("eigen", 3, ["wavy-0.06"], four[:3], both[:1], [1], MAPPED[:-1], [8, 12])
    else:
        raise SystemExit(f"unknown stage {stage}")


def run(case: dict, exe: str) -> dict:
    with tempfile.TemporaryDirectory(prefix="hodge-") as tmp:
        path = Path(tmp) / "run.yaml"
        path.write_text(yaml.safe_dump(config(case, tmp + "/out")))
        env = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false"}
        try:
            p = subprocess.run([exe, str(path)], capture_output=True, text=True, env=env, timeout=900)
        except subprocess.TimeoutExpired:
            return {"refused": "longer than 900 s"}
        if p.returncode:
            lines = [ln.strip() for ln in (p.stderr + p.stdout).splitlines() if ln.strip()]
            return {"refused": next((ln for ln in lines if "rror" in ln or "gemina-run:" in ln), (lines or ["?"])[-1])[:300]}
        return values(case, tmp + "/out")


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage")
    p.add_argument("--gemina-run", default="build/gemina-run")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--limit", type=float, default=math.inf, help="start no more runs after this many seconds")
    a = p.parse_args()
    out = HERE.parent / "data" / f"model-{a.stage}.csv"
    done = set()
    if out.exists():
        with out.open() as f:
            done = {tuple(r[k] for k in KEYS) for r in csv.DictReader(f)}
    todo = [c for c in cases(a.stage) if tuple(str(c[k]) for k in KEYS) not in done]
    todo.sort(key=lambda c: c["cells"] ** c["dim"])  # small ones first
    start = time.monotonic()

    def guarded(case):
        return None if time.monotonic() - start > a.limit else run(case, a.gemina_run)

    finished = 0
    with out.open("a", newline="") as f, ThreadPoolExecutor(a.jobs) as pool:
        w = csv.writer(f, lineterminator="\n")
        if not done and f.tell() == 0:
            w.writerow([*KEYS, "quantity", "value"])
        futures = {pool.submit(guarded, c): c for c in todo}
        for fut in as_completed(futures):
            r = fut.result()
            if r is None:
                continue
            finished += 1
            for q, v in r.items():
                w.writerow([*(futures[fut][k] for k in KEYS), q, v if isinstance(v, str) else f"{v:.10g}"])
            f.flush()
    print(f"{a.stage}: {finished} runs in {time.monotonic() - start:.0f} s, {len(todo) - finished} left")


if __name__ == "__main__":
    main()
