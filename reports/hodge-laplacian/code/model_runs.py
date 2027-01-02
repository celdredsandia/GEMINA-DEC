#!/usr/bin/env python3
"""Runs of GEMINA-DEC's hodge-laplacian model for the Hodge star study.

    model_runs.py STAGE [--gemina-run build/gemina-run] [--jobs 4] [--limit SECONDS]

Stages (sections of plans/hodge-laplacian-study.md): b1 source problems, b2 lowest eigenvalues, b3 whole spectra,
b4 three dimensions; on mapped grids: c1 source problems, c2 lowest eigenvalues, c3 harmonic forms of a full annulus,
c4 skewness, c5 rough grids, c6 three dimensions; with coefficients: d1 constant weights, d2 source problems with
smooth weights, d3 lowest eigenvalues with smooth weights, d4 contrast, d5 constant tensors, d6 the tensor on the box
that a sheared grid stands for (c2 has that grid); with coefficients that jump: e1 layers on grid planes, e2 layers
between grid planes, e3 checkerboard, e4 0-forms with the constant source 1; cost: f1 source problems with every
solver, f2 the same for 0-forms, f3 solvers against skewness, contrast and anisotropy, f4 three dimensions, f5 lowest
eigenvalues, f6 the auxiliary-space preconditioner in three dimensions with contrast and anisotropy (times need --jobs 1, and a first pass with --warm, which compiles the kernels); twisted forms, which live on
the dual complex: g1 source problems, g2 lowest eigenvalues. Writes ../data/model-STAGE.csv, one row per measured value. A stage can be stopped and started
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

import h5py
import numpy as np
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


def sine(background: float, amplitude: float, waves: list, phase: list) -> dict:
    return {"shape": "sine", "background": background, "amplitude": amplitude, "wavenumbers": waves, "phase": phase}


# A weight of its own in every slot. The three have no symmetry in common.
SMOOTH = {"mass": sine(1.5, 0.5, [1, 1], [0.3, 0.1]), "upper": sine(1.75, 0.5, [1, 2], [0.7, 0.2]), "lower": sine(1.6, 0.5, [2, 1], [0.4, 0.9])}
SLOTS = {0: ("diffusion", {"mass": "density", "upper": "conductivity"}),
         1: ("electromagnetics", {"mass": "permittivity", "upper": "permeability", "lower": "gauge"}),
         2: ("diffusion", {"mass": "density", "lower": "conductivity"})}


def coefficients(name: str, degree: int, dim: int = 2) -> dict:
    """The model's `coefficients` in 2D (layers also in 1D, contrast and tensor also in 3D): smooth, weights (constants), contrast-C (one weight between 1 and C),
    tensor-R-A (eigenvalues R and 1, the first at A degrees to the x axis), shear-S (that of a grid sheared by S).
    Those that jump, along x: layers-C (1, C, 1 between planes of all grids), mu-C (the same in the permeability), half-C
    (1 and C, on either side of the middle), off-C (1, C, 1, never on a grid plane), each with an optional average and, for
    off, the sampling in front of it; and checker-C (C and 1 in the quarters around the middle)."""
    physics, slots = SLOTS[degree]
    c = {"physics": physics}
    kind, *arg = name.split("-")
    if kind == "smooth":
        return c | {key: SMOOTH[slot] for slot, key in slots.items()}
    if kind == "weights":
        return c | {key: {"mass": 2.0, "upper": 0.5, "lower": 3.0}[slot] for slot, key in slots.items()}
    main = {0: "conductivity", 1: "permittivity", 2: "conductivity"}[degree]
    if kind in ("layers", "mu", "half", "off"):
        top = float(arg[0])
        cuts = {"half": [0.5], "off": [0.2871, 0.6437]}.get(kind, [0.25, 0.625])
        c |= {"permeability" if kind == "mu" else main: {"shape": "layers", "axis": "x", "interfaces": cuts, "values": [1, top, 1][:len(cuts) + 1]}}
        if kind == "off":
            c["sampling"] = arg.pop(1)
        if kind in ("half", "off"):  # the wavy map keeps the planes in the middle, but the model refuses all of its planes
            c["allow_misaligned"] = True
        return c | ({"average": arg[1]} if len(arg) > 1 else {})
    if kind == "checker":  # the small gauge weight moves the gradients out of the lowest eigenvalues
        return c | {main: {"shape": "checkerboard", "values": [float(arg[0]), 1]}, "allow_misaligned": True} | ({"gauge": 0.02} if degree == 1 else {})
    if kind == "contrast":
        top = float(arg[0])
        return c | {main: sine((top + 1) / 2, (top - 1) / 2, [1, 1, 1][:dim], [0.3, 0.1, 0.2][:dim])}
    if kind == "shear":  # J^-1 J^-T of x = xi + S eta
        t = float(arg[0])
        return c | {main: [1 + t * t, -t, 1.0]}
    ratio, angle = float(arg[0]), math.radians(float(arg[1]))
    cc, ss, cs = math.cos(angle) ** 2, math.sin(angle) ** 2, math.cos(angle) * math.sin(angle)
    if dim == 3:  # turned about the z axis
        return c | {main: [ratio * cc + ss, (ratio - 1) * cs, 0, ratio * ss + cc, 0, 1]}
    return c | {main: [ratio * cc + ss, ratio * ss + cc] if angle == 0 else [ratio * cc + ss, (ratio - 1) * cs, ratio * ss + cc]}


# How the Schur complement (for 0-forms the matrix) is preconditioned: with its own lumped complement or, `low`, with that
# of the metric-averaged star; factored by MUMPS (lu), or by multigrid: smoothed or plain aggregation (gamg), BoomerAMG (hypre).
SOLVERS = {"lu": "lu", "gamg": "gamg", "hypre": "hypre", "low-lu": "lu", "low-hypre": "hypre"}
# `spaces`: the inner products of the spaces, with AMS and ADS of hypre (`preconditioner: auxiliary-space`).


def limit(case: dict) -> int:
    """Seconds for one run of the stages f, with the start of the program and the error norms."""
    return 600 if case["dim"] == 3 and case["solver"].startswith(("low", "spaces")) else 60


def solver_options(case: dict) -> str:
    prefix = "steady_"
    if case["degree"] > 0:
        prefix += "fieldsplit_1_" if case["star"] == "diagonal" else "fieldsplit_u_"
    kind = SOLVERS[case["solver"]]
    o = f"-{prefix}pc_type {kind}"
    if kind == "lu":
        o += f" -{prefix}pc_factor_mat_solver_type mumps -{prefix}mat_mumps_icntl_14 200"
    if kind == "gamg" and case["degree"] > 0:
        o += f" -{prefix}pc_gamg_agg_nsmooths {int(case['star'] == 'diagonal')}"
    return o


def keys(stage: str) -> list[str]:
    if stage[0] == "g":
        return [*KEYS, "orientation"]
    return [*KEYS, "coefficient", "solver"] if stage[0] == "f" else [*KEYS, "coefficient"] if stage[0] in "de" else KEYS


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
    if case.get("orientation"):
        model["variables"]["u"]["orientation"] = case["orientation"]
    if case["degree"] > 0:
        model["formulation"] = "mixed"
    if case.get("coefficient", "unit") != "unit":
        model["coefficients"] = coefficients(case["coefficient"], case["degree"], case["dim"])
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
    elif case["problem"] == "constant-source":
        model["source"] = 1
        cfg["steady"] = {"rtol": 1e-12}
    elif case["problem"] == "eigen":
        cfg["eigen"] = {"count": 12, "tol": 1e-12}
    else:
        cfg["eigen"] = {"count": "all"}
    if "solver" in case:
        cfg["steady" if case["problem"] == "source" else "eigen"]["cost"] = True
        if case["problem"] == "source":
            cfg["steady"]["rtol"] = 1e-10
            if case["solver"] == "spaces":
                model["preconditioner"] = "auxiliary-space"
            else:
                cfg["petsc"] = {"options": solver_options(case)}
                if case["degree"] > 0 and case["star"] != "diagonal":
                    model["preconditioner"] = "schur-complement"
            if case["solver"].startswith("low"):
                model["preconditioner_star"] = {"scheme": "metric-averaged"}
    return cfg


def values(case: dict, out: str) -> dict[str, float]:
    if case["problem"] == "constant-source":  # u at the vertices of the coarsest grid
        with h5py.File(f"{out}/fields.h5") as f:
            u = f["forms/u/vertex"][-1]
        u = u[(slice(None, None, case["cells"] // 16),) * case["dim"]]
        return {"u_" + "_".join(map(str, i)): float(v) for i, v in np.ndenumerate(u) if all(0 < j < 16 for j in i)}
    row = statistics_rows(out)[-1]
    if "solver" in case:
        r = {k: float(v) for k, v in row.items() if k in ("error_common_u", "error_common_du", "linear_iterations", "max_eigenvalue_error",
                                                          "nonzeros", "setup_seconds", "solve_seconds", "size") or k.startswith("block_")}
        return r
    if case["problem"] == "source":
        return {k: float(v) for k, v in row.items() if k.startswith("error_common_") or
                k in ("error_max_u", "error_wall_u", "error_interior_u")}
    s = {k: [float(x) for x in v] for k, v in read_statistics(out, "spectrum").items()}
    if case["problem"] == "eigen":
        jumps = case.get("coefficient", "").startswith(("layers", "mu", "half", "off", "checker"))
        return {f"{k}_{i}": s[k][i] for i in range(len(s["eigenvalue"])) for k in ("eigenvalue", "error", "angle", *["kind"] * jumps)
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
    elif stage[0] in "def":
        yield from coefficient_cases(stage, add)
    elif stage[0] == "g":  # the runs on the primal complex are in b1, b2, c1 and c2
        def dual(*args):
            for c in add(*args):
                yield c | {"orientation": "twisted"}
        fine = [16, 24, 32, 48, 64]
        for grids, stars in ((["uniform", "stretched"], CORE), (["wavy-0.06"], MAPPED)):
            if stage == "g1":
                yield from dual("source", 2, grids, four[1:2], both[1:], [0, 1, 2], stars, fine)
                yield from dual("source", 2, grids[:1], four[:1], both[:1], [0, 1, 2], stars, fine)
            elif stage == "g2":
                yield from dual("eigen", 2, grids, four[:2], both[:1], [1], stars, fine)
    else:
        raise SystemExit(f"unknown stage {stage}")


AVERAGES = ["point", "arithmetic", "harmonic"]  # besides layered, the default


def coefficient_cases(stage: str, add):
    fine, walls = [16, 24, 32, 48, 64], ["essential", "natural"]

    def weighted(names, *args):
        for name, c in itertools.product(names, add(*args)):
            yield c | {"coefficient": name}

    if stage == "d1":
        for g, stars in (("uniform", CORE), ("wavy-0.06", MAPPED)):
            yield from weighted(["unit", "weights-1"], "eigen", 2, [g], ["periodic", "essential"], ["homogeneous"], [1], stars, [24])
    elif stage == "d2":
        for g, stars in (("uniform", CORE), ("stretched", CORE), ("wavy-0.06", MAPPED), ("annulus", CORE)):
            if g != "annulus":
                yield from weighted(["smooth"], "source", 2, [g], ["periodic"], ["homogeneous"], [0, 1, 2], stars, fine)
            yield from weighted(["smooth"], "source", 2, [g], walls, ["inhomogeneous"], [0, 1, 2], stars, fine)
    elif stage == "d3":  # the finest grid is the reference
        for g, stars in (("uniform", CORE), ("wavy-0.06", MAPPED)):
            yield from weighted(["smooth"], "eigen", 2, [g], ["periodic", *walls], ["homogeneous"], [1], stars, fine)
            yield from weighted(["smooth"], "eigen", 2, [g], ["periodic", *walls], ["homogeneous"], [1], ["collocation-6", "mgd-6"], [96])
    elif stage == "d4":
        names = ["contrast-1e1", "contrast-1e3", "contrast-1e5"]
        yield from weighted(names, "source", 2, ["uniform"], ["essential"], ["inhomogeneous"], [0, 1], CORE, fine)
        yield from weighted(names, "eigen", 2, ["uniform"], ["essential"], ["homogeneous"], [1], CORE, fine)
        yield from weighted(names, "eigen", 2, ["uniform"], ["essential"], ["homogeneous"], [1], ["collocation-6", "mgd-6"], [96])
    elif stage == "d5":
        for angle in (0, 15, 45):
            names = [f"tensor-{ratio}-{angle}" for ratio in (10, 100, 1000)]
            stars = MAPPED if angle else CORE  # the diagonal star takes tensors along the axes only
            yield from weighted(names, "eigen", 2, ["uniform"], ["periodic"], ["homogeneous"], [1], stars, fine)
            yield from weighted(names, "source", 2, ["uniform"], ["essential"], ["inhomogeneous"], [0, 1], stars, fine)
    elif stage == "d6":
        yield from weighted(["shear-0.25"], "eigen", 2, ["uniform"], ["periodic"], ["homogeneous"], [1], MAPPED, fine)
    elif stage == "e1":
        every, h = ["periodic", *walls], ["homogeneous"]
        yield from weighted(["layers-10"], "eigen", 1, ["uniform"], every, h, [1], CORE, [16, 24, 32, 64, 96])
        yield from weighted(["layers-2", "layers-10", "layers-100"], "eigen", 2, ["uniform"], every, h, [1], CORE, fine)
        yield from weighted(["mu-10"], "eigen", 2, ["uniform"], every[:2], h, [1], CORE, fine)
        for g, stars in (("uniform", CORE), ("stretched", CORE), ("wavy-0.06", MAPPED)):
            yield from weighted(["half-10"], "eigen", 2, [g], walls, h, [1], stars, fine)
        yield from weighted([f"layers-10-{a}" for a in AVERAGES], "eigen", 2, ["uniform"], walls[:1], h, [1], ["diagonal"], fine)
    elif stage == "e2":
        between = [16, 20, 24, 28, 32, 40, 48, 56, 64]
        for sampling in ("cells", "points"):
            yield from weighted([f"off-10-{sampling}"], "eigen", 2, ["uniform"], walls[:1], ["homogeneous"], [1], CORE, between)
            yield from weighted([f"off-10-{sampling}-{a}" for a in AVERAGES], "eigen", 2, ["uniform"], walls[:1], ["homogeneous"], [1], ["diagonal"], between)
    elif stage == "e3":
        for g, stars in (("uniform", CORE), ("stretched", CORE), ("wavy-0.06", MAPPED)):
            yield from weighted(["checker-0.5", "checker-0.1"], "eigen", 2, [g], walls[:1], ["homogeneous"], [1], stars, fine)
    elif stage == "e4":
        yield from weighted(["layers-10"], "constant-source", 1, ["uniform"], walls[:1], ["homogeneous"], [0], CORE, [16, 32, 64, 128])
        yield from weighted(["checker-0.1"], "constant-source", 2, ["uniform"], walls[:1], ["homogeneous"], [0], CORE, [16, 32, 64, 128])
    elif stage[0] == "f":
        yield from cost_cases(stage, add)
    else:
        raise SystemExit(f"unknown stage {stage}")


def cost_cases(stage: str, add):
    def solved(solvers, names, *args):
        for solver, name, c in itertools.product(solvers, names, add(*args)):
            if not (c["star"] == "diagonal" and solver.startswith("low")):
                yield c | {"coefficient": name, "solver": solver}

    unit, e, i, h = ["unit"], ["essential"], ["inhomogeneous"], ["homogeneous"]
    skew = [f"wavy-{a}" for a in ("0.02", "0.06", "0.10", "0.12", "0.14", "0.15")]
    some = ["whitney", "collocation-4", "mgd-4", "mgd-6"]
    if stage == "f1":
        for g, stars in (("uniform", CORE), ("wavy-0.06", MAPPED)):
            yield from solved(SOLVERS, unit, "source", 2, [g], e, i, [1], stars, [16, 32, 64, 128])
    elif stage == "f2":
        for g, stars in (("uniform", CORE), ("wavy-0.06", MAPPED)):
            yield from solved(["gamg", "hypre", "low-hypre"], unit, "source", 2, [g], e, i, [0], stars, [32, 64, 128])
    elif stage == "f3":
        three = ["lu", "hypre", "low-lu"]
        yield from solved(three, unit, "source", 2, skew, e, i, [1], some, [48])
        yield from solved(three, ["unit", "contrast-1e1", "contrast-1e2", "contrast-1e3", "contrast-1e5"], "source", 2, ["uniform"], e, i, [1], some, [48])
        yield from solved(three, [f"tensor-{r}-{a}" for r in (10, 100, 1000) for a in (0, 45)], "source", 2, ["uniform"], e, i, [1], some, [48])
    elif stage == "f4":
        yield from solved(["gamg", "hypre", "low-hypre"], unit, "source", 3, ["uniform"], e, i, [1], CORE[:-1], [8, 12, 16, 24])
    elif stage == "f5":
        for g, stars in (("uniform", CORE), ("wavy-0.06", MAPPED)):
            yield from solved(["lu"], unit, "eigen", 2, [g], e, h, [1], stars, [16, 32, 64])
    elif stage == "f6":
        hard = ["unit", "contrast-1e2", "contrast-1e4", "tensor-100-45"]
        for k, cells in ((1, [12, 24]), (2, [12, 16])):
            yield from solved(["spaces"], hard, "source", 3, ["uniform"], e, i, [k], ["collocation-4", "mgd-4"], cells)
    else:
        raise SystemExit(f"unknown stage {stage}")


# Runs its arguments and prints the largest memory of a process, in kB.
PEAK = "import resource, subprocess, sys; p = subprocess.run(sys.argv[1:]); print('peak_kb', resource.getrusage(resource.RUSAGE_CHILDREN).ru_maxrss); sys.exit(p.returncode)"


def run(case: dict, exe: str) -> dict:
    with tempfile.TemporaryDirectory(prefix="hodge-") as tmp:
        path = Path(tmp) / "run.yaml"
        path.write_text(yaml.safe_dump(config(case, tmp + "/out")))
        env = {**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false"}
        try:
            command = [exe, str(path)]
            if "solver" in case and not case.get("warm"):
                command = [sys.executable, "-c", PEAK, "timeout", str(limit(case)), *command]
            p = subprocess.run(command, capture_output=True, text=True, env=env, timeout=900)
        except subprocess.TimeoutExpired:
            return {"refused": "longer than 900 s"}
        if "solver" in case and p.returncode == 124:
            return {"refused": f"longer than {limit(case)} s"}
        if p.returncode:
            lines = [ln.strip() for ln in (p.stderr + p.stdout).splitlines() if ln.strip()]
            return {"refused": next((ln for ln in lines if "rror" in ln or "gemina-run:" in ln), (lines or ["?"])[-1])[:300]}
        extra = {"peak_mb": float(ln.split()[1]) / 1024 for ln in p.stdout.splitlines() if ln.startswith("peak_kb")}
        return values(case, tmp + "/out") | extra


def main() -> None:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("stage")
    p.add_argument("--gemina-run", default="build/gemina-run")
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--limit", type=float, default=math.inf, help="start no more runs after this many seconds")
    p.add_argument("--warm", action="store_true", help="run the smallest grid of every kind and keep nothing")
    a = p.parse_args()
    if a.warm:
        least = {}
        for c in cases(a.stage):
            key = tuple(v for k, v in c.items() if k not in ("cells", "coefficient"))
            if key not in least or c["cells"] < least[key]["cells"]:
                least[key] = c | {"warm": True}
        with ThreadPoolExecutor(a.jobs) as pool:
            print([r["refused"] for r in pool.map(lambda c: run(c, a.gemina_run), least.values()) if "refused" in r])
        return
    out = HERE.parent / "data" / f"model-{a.stage}.csv"
    names, done = keys(a.stage), set()
    if out.exists():
        with out.open() as f:
            done = {tuple(r[k] for k in names) for r in csv.DictReader(f)}
    todo = [c for c in cases(a.stage) if tuple(str(c[k]) for k in names) not in done]
    todo.sort(key=lambda c: c["cells"] ** c["dim"])  # small ones first
    start = time.monotonic()

    def guarded(case):
        return None if time.monotonic() - start > a.limit else run(case, a.gemina_run)

    finished = 0
    with out.open("a", newline="") as f, ThreadPoolExecutor(a.jobs) as pool:
        w = csv.writer(f, lineterminator="\n")
        if not done and f.tell() == 0:
            w.writerow([*names, "quantity", "value"])
        futures = {pool.submit(guarded, c): c for c in todo}
        for fut in as_completed(futures):
            r = fut.result()
            if r is None:
                continue
            finished += 1
            for q, v in r.items():
                w.writerow([*(futures[fut][k] for k in names), q, v if isinstance(v, str) else f"{v:.10g}"])
            f.flush()
    print(f"{a.stage}: {finished} runs in {time.monotonic() - start:.0f} s, {len(todo) - finished} left")


if __name__ == "__main__":
    main()
