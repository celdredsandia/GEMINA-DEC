#!/usr/bin/env python3
"""Runs of the thermal shallow water study (plans/thermal-shallow-water-study.md), stage 1: the exact properties.

    python runs.py <gemina-run> <data directory> [--stage properties integrators limiters ranks] [--jobs 4] [--only TEXT]

Every run is one YAML configuration of a few steps on a small grid. Its result is one line of `<data directory>/<stage>.csv`, a
refused or failed run included. Names that are in the file already are skipped, so an interrupted stage can be continued.
`--list` prints the names only.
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

L = 5.0e6      # side of the box
F = 6.147e-5   # Coriolis parameter
SPEED = 27.0   # of the double vortex and of the flows below, about


# Schemes --------------------------------------------------------------------------------------------------------------

def cf(depth="weno5", buoyancy="weno5", edge="weno5", energy=None, mapping="twisted-on-primal", **vorticity):
    """The curl form with TRiSK transport. The defaults are the study's baseline."""
    return dict(form="curl-form", mapping=mapping, bracket=dict(transport=dict(depth=depth, buoyancy=buoyancy), vorticity=dict(edge=edge, **vorticity)),
                hamiltonian=dict(kinetic_energy=energy) if energy else {})


def cf_lie(reconstruction, extra=None, **transport):
    """The curl form with the transport of the Lie-Poisson form."""
    s = cf()
    s["bracket"]["transport"] = dict(scheme="lie", reconstruction=reconstruction, **transport)
    s["bracket"].update(extra or {})
    return s


def lp(reconstruction="weno5", extra=None, **transport):
    """The Lie-Poisson form with the pointwise Coriolis force, unless @p extra has another one."""
    return dict(form="lie-poisson", mapping="twisted-on-primal", bracket=dict(coriolis_force="pointwise", transport=dict(reconstruction=reconstruction, **transport)) | (extra or {}),
                hamiltonian={})


MEANS = dict(face_means="gibbs-duhem")   # the face value mean(h) mean(u) of the momentum
S_RATIO = dict(mixing_ratios=dict(S=dict(carrier="h")))
LIE = ["centered", "centered4", "centered6", "weno3", "weno5", "weno5-z", "weno7-z", "teno6", "mp5", "mc", "koren", "ppm", "weno5-z-bvd"]

SCHEMES = {
    # Curl form: the baseline, then one factor at a time.
    "CF baseline": cf(),
    "CF centred": cf("centered", "ratio-of-means", "centered"),
    "CF centred, mean of ratios": cf("centered", "mean-of-ratios", "centered"),
    "CF depth and buoyancy upwind": cf("upwind", "upwind"),
    "CF depth and buoyancy weno3": cf("weno3", "weno3"),
    "CF centred transport, q weno5": cf("centered", "ratio-of-means", "weno5"),
    "CF centred transport, q weno5 combined": cf("centered", "ratio-of-means", "weno5", coriolis_edge="combined"),
    "CF weno5 transport, q centred": cf(edge="centered"),
    "CF q centered4": cf(edge="centered4"),
    "CF q centered4, f centered4": cf(edge="centered4", coriolis_edge="centered4"),
    "CF q apvm": cf(edge="apvm"),
    "CF q weno3": cf(edge="weno3"),
    "CF q weno5 sign": cf(edge="weno5", weno_upwind="sign"),
    "CF f centered4": cf(coriolis_edge="centered4"),
    "CF f combined": cf(coriolis_edge="combined"),
    "CF combinatorial weights": cf(weights="combinatorial"),
    "CF depth weno5, buoyancy centred": cf(buoyancy="ratio-of-means"),
    "CF depth centred, buoyancy weno5": cf("centered"),
    "CF K metric": cf(energy="metric"),
    "CF K blended 0.75": cf(energy=dict(scheme="blended", blend=0.75)),
    "CF K blended 0.625": cf(energy=dict(scheme="blended", blend=0.625)),
    "CF K hollingsworth 1/4": cf(energy=dict(scheme="hollingsworth", cross_weight=0.25)),
    "CF K hollingsworth 1/3": cf(energy=dict(scheme="hollingsworth", cross_weight=1 / 3)),
    "CF dual cells": cf(mapping="straight-on-primal"),
    "CF dual cells, centred": cf("centered", "ratio-of-means", "centered", mapping="straight-on-primal"),
    "CF interior product": dict(cf(), bracket=dict(transport=dict(depth="weno5", buoyancy="weno5"), vorticity=dict(
        scheme="interior-product", reconstruction="weno5", upwind_switch="algebraic", switch_width=1.0))),
    **{f"CF lie {r}": cf_lie(r) for r in LIE},
    "CF lie weno5, order 4 velocity": cf_lie("weno5", velocity_order=4),
    "CF lie weno5, positive": cf_lie("weno5", bound="positive"),
    "CF lie weno5, mixing ratios": cf_lie("weno5", S_RATIO),
    # Lie-Poisson form.
    "LP baseline": lp(),
    **{f"LP {r}": lp(r) for r in ["upwind", *LIE] if r != "weno5"},
    "LP order 4 velocity": lp(velocity_order=4),
    "LP velocity gradient": lp(extra=dict(momentum_advection="velocity-gradient")),
    "LP sharp switch": lp(upwind_switch="sign"),
    "LP m centred": lp(extra=dict(per_variable=dict(m=dict(reconstruction="centered")))),
    "LP h and S centred": lp("centered", dict(per_variable=dict(m=dict(reconstruction="weno5")))),
    "LP S weno3": lp(extra=dict(per_variable=dict(S=dict(reconstruction="weno3")))),
    "LP positive": lp(bound="positive"),
    "LP mixing ratios": lp(extra=S_RATIO),
    "LP centred, momentum of the means": lp("centered", MEANS),
    "LP centred, momentum of the means, order 4 velocity": lp("centered", MEANS, velocity_order=4),
}

# The schemes that also run on every other grid.
FEW = ["CF baseline", "CF centred", "CF centred, mean of ratios", "CF q apvm", "CF f combined", "CF K metric", "CF K blended 0.75",
       "CF K hollingsworth 1/4", "CF dual cells", "CF dual cells, centred", "CF lie weno5", "CF lie weno7-z", "CF lie weno5, mixing ratios",
       "LP baseline", "LP centered", "LP weno7-z", "LP teno6", "LP mp5", "LP velocity gradient", "LP sharp switch", "LP mixing ratios",
       "LP centred, momentum of the means"]

GRIDS = {
    "periodic": dict(periodic=True),
    "stretched": dict(periodic=True, geometry=dict(type="stretched", amplitude=0.053)),
    "channel": dict(periodic=[True, False]),
    "box": dict(periodic=False),
    "stretched box": dict(periodic=False, geometry=dict(type="stretched", amplitude=0.053)),
    "annulus": dict(periodic=[False, True], geometry=dict(type="annulus", radii=[2.0e6, 5.0e6], angles=[0, 360])),
}

SWEEPS = {"solver": "sweeps", "sweeps": "converged", "quadrature_points": 6, "rtol": 1e-13, "max_iterations": 200}
INTEGRATORS = {
    "ssprk3": ("ssprk3", None), "ssprk43": ("ssprk43", None), "ssprk104": ("ssprk104", None), "rk4": ("rk4", None),
    "ssprk3, closed": ("ssprk3", dict(close_energy="velocity")),
    "3 sweeps, closed": ("energy-conserving", dict(solver="sweeps", sweeps=3, quadrature_points=6)),
    "3 sweeps, not closed": ("energy-conserving", dict(solver="sweeps", sweeps=3, quadrature_points=6, close_energy="none")),
    "converged sweeps": ("energy-conserving", SWEEPS),
    "converged sweeps, anderson 5": ("energy-conserving", dict(SWEEPS, anderson=5)),
    "newton": ("energy-conserving", dict(solver="newton", quadrature_points=6)),
}


# Problems -------------------------------------------------------------------------------------------------------------
# Each gives (cells, steps, coriolis, topography, initial conditions) or None where it does not fit the grid.

MOUNTAIN = dict(shape="gaussian", amplitude=150.0, width=6.0e5)


def vortices(grid, uniform=False):
    if grid == "annulus":
        if uniform:
            # The surface of a lake over a hill that is not there: a dent in the depth, released from rest.
            hill = dict(MOUNTAIN, center=[2.5e6, 2.0e6])
            return 16, 20, F, None, dict(name="lake-at-rest", params=dict(variant="a", topography=hill))
        return 16, 20, F, None, dict(name="thermal-vortex", params=dict(profile="gaussian", U0=12.0, f=F, radius=1.5e6, perturbation=dict(amplitude=0.1, waves=3)))
    return 24, 20, F, None, dict(name="double-vortex", params=dict(f=F, **(dict(c=0.0) if uniform else {})))


def lake(variant):
    def problem(grid):
        if variant == "b" and grid not in ("periodic", "stretched", "channel"):   # its sine needs periodic axes
            return None
        b = None if variant == "b" else dict(MOUNTAIN, center=[3.0e6, 1.0e6] if grid == "annulus" else [2.0e6, 2.3e6])
        return 16, 20, F, b, dict(name="lake-at-rest", params=dict(variant=variant, **(dict(topography=b) if b else {})))
    return problem


def carried(grid):
    """A vortex carried by a uniform flow without rotation: the total momentum stays the same."""
    if grid not in ("periodic", "stretched"):
        return None
    return 24, 20, 0.0, None, dict(name="thermal-vortex", params=dict(U0=20.0, f=0.0, radius=1.6e6, power=2.0, velocity=[15.0, 8.0]))


def patch(grid):
    if grid not in ("periodic", "stretched"):
        return None
    return 32, 60, 0.0, None, dict(name="buoyancy-patch", params=dict(velocity=[30.0, 20.0], jump=0.2, width=0.0))


def uniform_flow(grid):
    """A uniform flow over a flat bottom without rotation, which every grid should leave alone."""
    if grid not in ("periodic", "stretched", "channel"):
        return None
    return 16, 20, 0.0, None, dict(name="zonal-flow", params=dict(profile="uniform", U0=SPEED, f0=0.0, H0=750.0))


PROBLEMS = {"vortices": vortices, "uniform buoyancy": lambda g: vortices(g, True), "lake a": lake("a"), "lake b": lake("b"), "lake c": lake("c"),
            "carried vortex": carried, "sharp patch": patch, "uniform flow": uniform_flow}


# One run --------------------------------------------------------------------------------------------------------------

def run(problem, scheme, grid="periodic", integrator="ssprk3", limiter=None, cfl=0.4, steps=None):
    s, made = SCHEMES[scheme], PROBLEMS[problem](grid)
    if made is None:
        return None
    n, count, f, b, ic = made
    mesh = dict(dim=2, cells=[n, 4 * n if grid == "annulus" else n], grid_mapping=s["mapping"], **GRIDS[grid])
    if grid != "annulus":
        mesh["lengths"] = [L, L]
    mesh["stencil_width"] = 4 if s["form"] == "lie-poisson" or s["bracket"]["transport"].get("scheme") == "lie" else 3
    bracket = dict(type=s["form"], coriolis=f, **s["bracket"])
    if limiter:
        bracket["step_limiter"] = limiter
    method, options = INTEGRATORS[integrator]
    config = dict(mesh=mesh, model=dict(poisson_brackets=[bracket], hamiltonian=dict(type="thermal-shallow-water", **s["hamiltonian"], **(dict(topography=b) if b else {}))),
                  timestepping=dict(method=method, cfl=cfl, num_steps=steps or count, **({method: options} if options else {})), output=dict(stats_every=1))
    config["initial-conditions"] = ic
    bounds = ("none" if not limiter else limiter["default"]["bounds"] + "/" + limiter.get("per_variable", {}).get("S", limiter["default"])["bounds"])
    info = dict(problem=problem, scheme=scheme, form=s["form"], grid=grid, integrator=integrator, limiter=bounds)
    return " | ".join(map(str, info.values())), config, info


def properties():
    """Every scheme on the periodic box, and some on every other grid. `converged` steps show the energy of the space
    discretization alone."""
    for grid in GRIDS:
        for scheme in SCHEMES if grid == "periodic" else FEW:
            for problem in PROBLEMS:
                yield run(problem, scheme, grid)
            yield run("vortices", scheme, grid, "converged sweeps", steps=6)


def integrators():
    for scheme in ("CF baseline", "CF centred", "LP baseline", "LP centered"):
        for integrator in INTEGRATORS:
            for grid in ("periodic", "box"):
                yield run("vortices", scheme, grid, integrator)
        for integrator in ("ssprk3", "ssprk104", "rk4"):   # the energy error against the step
            for cfl, steps in ((0.2, 40), (0.1, 80)):
                r = run("vortices", scheme, "periodic", integrator, cfl=cfl, steps=steps)
                yield f"{r[0]} | cfl {cfl}", r[1], dict(r[2], cfl=cfl)


def limiters():
    for scheme in ("CF baseline", "CF lie weno5", "LP baseline"):
        for name in ("positive", "local", "global"):
            limiter = dict(default=dict(bounds="positive"), per_variable=dict(S=dict(bounds=name)))
            for integrator in ("ssprk3", "ssprk43", "ssprk104", "ssprk3, closed", "3 sweeps, closed", "converged sweeps"):
                yield run("sharp patch", scheme, "periodic", integrator, limiter)
            for grid in GRIDS:
                yield run("vortices", scheme, grid, "3 sweeps, closed", limiter)


def ranks():
    """A few runs to repeat on several processes (`--ranks 4`), whose statistics must be the same."""
    for grid in GRIDS:
        for scheme in ("CF baseline", "CF lie weno7-z", "LP baseline", "LP mixing ratios"):
            yield run("vortices", scheme, grid)


STAGES = dict(properties=properties, integrators=integrators, limiters=limiters, ranks=ranks)
COLUMNS = ["name", "problem", "scheme", "form", "grid", "integrator", "limiter", "cfl", "ranks", "status", "steps", "seconds", "mass_h", "mass_S", "energy",
           "total_vorticity", "vorticity_change", "potential_enstrophy", "buoyancy_variance", "momentum", "kinetic_energy", "speed", "min_buoyancy", "max_buoyancy",
           "min_buoyancy_0", "max_buoyancy_0", "min_h", "error_h", "wall_circulation", "energy_closure", "iterations", "min_K"]


def measure(stats):
    """The quantities of one run. Changes are the largest over the run, relative to the start; `vorticity_change` is relative to
    the integral of |f| or, without rotation, to speed times length; `momentum` relative to mass times the largest speed."""
    d = {k: np.asarray(v, dtype=float) for k, v in stats.items() if v.ndim == 1}
    out = {}
    change = lambda k: float(np.max(np.abs(d[k] - d[k][0])))
    relative = lambda k: change(k) / abs(d[k][0])
    for k in ("mass_h", "mass_S", "energy", "potential_enstrophy", "buoyancy_variance"):
        if d[k][0] != 0:
            out[k] = relative(k)
    for k in ("potential_enstrophy", "buoyancy_variance"):   # with their sign, at the end
        out[k] = float(d[k][-1] / d[k][0] - 1) if d[k][0] else ""
    mass = d["mass_h"][0]
    out["speed"] = float(np.sqrt(2 * np.max(d["kinetic_energy"]) / mass))   # root of the mean square
    out["kinetic_energy"] = float(d["kinetic_energy"][-1])
    out["total_vorticity"] = float(d["total_vorticity"][0])
    out["vorticity_change"] = change("total_vorticity") / (SPEED * L)
    out["momentum"] = max(change("momentum_x"), change("momentum_y")) / (mass * SPEED)
    out["min_buoyancy"], out["max_buoyancy"] = float(d["min_buoyancy"].min()), float(d["max_buoyancy"].max())
    out["min_buoyancy_0"], out["max_buoyancy_0"] = float(d["min_buoyancy"][0]), float(d["max_buoyancy"][0])
    out["min_h"] = float(d["min_h"].min())
    if "error_h" in d:
        out["error_h"] = float(d["error_h"][-1])
    walls = [k for k in d if k.startswith("wall_circulation")]
    if walls:   # the change that the baroclinic source does not explain: trapezoidal rule
        gap = 0.0
        for k in walls:
            source = d[k.replace("wall_circulation", "baroclinic_wall_source")]
            work = np.concatenate([[0], np.cumsum(0.5 * (source[1:] + source[:-1]) * np.diff(d["time"]))])
            gap = max(gap, float(np.max(np.abs(d[k] - d[k][0] - work))))
        out["wall_circulation"] = gap / (SPEED * L)
    if "energy_closure" in d:
        out["energy_closure"] = float(np.max(np.abs(d["energy_closure"])))
    if "solver_iterations" in d:
        out["iterations"] = float(np.max(d["solver_iterations"]))
    if "min_specific_kinetic_energy" in d:
        out["min_K"] = float(d["min_specific_kinetic_energy"].min())
    out["steps"] = int(d["step"][-1])
    return out


def execute(gemina, name, config, info, ranks):
    row = dict(info, name=name, ranks=ranks)
    with tempfile.TemporaryDirectory() as tmp:
        config["output"]["directory"] = f"{tmp}/out"
        path = pathlib.Path(tmp, "run.yaml")
        path.write_text(yaml.safe_dump(config))
        command = [str(gemina), str(path), "-declib_kernels", "pernode"]
        if ranks > 1:
            command = ["mpiexec", "--allow-run-as-root", "--oversubscribe", "-n", str(ranks), *command]
        started = os.times().elapsed
        done = subprocess.run(command, capture_output=True, text=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        row["seconds"] = round(os.times().elapsed - started, 2)
        if done.returncode:
            lines = [x for x in (done.stderr + done.stdout).splitlines() if x.strip()]
            row["status"] = "failed: " + (next((x for x in lines if "rror" in x), lines[-1] if lines else "?"))[:200]
            return row
        with h5py.File(f"{tmp}/out/statistics.h5") as f:
            row.update(measure({k: v[()] for k, v in f["statistics"].items()}), status="ok")
    return row


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("gemina")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", default=["properties", "integrators", "limiters"], choices=STAGES)
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--ranks", type=int, default=1)
    p.add_argument("--only", default="", help="names with this text")
    p.add_argument("--limit", type=float, default=float("inf"), help="start no run after this many seconds")
    p.add_argument("--list", action="store_true")
    a = p.parse_args()
    start = os.times().elapsed
    for stage in a.stage:
        out = a.data / f"{stage}.csv"
        done = set()
        if out.exists():
            with open(out) as f:
                done = {(r["name"], r["ranks"]) for r in csv.DictReader(f)}
        todo = [r for r in STAGES[stage]() if r and a.only in r[0] and (r[0], str(a.ranks)) not in done]
        print(f"{stage}: {len(todo)} runs, {len(done)} done before", flush=True)
        if a.list:
            print("\n".join(r[0] for r in todo))
            continue
        new = not out.exists()
        with open(out, "a", newline="") as f, concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            w = csv.DictWriter(f, COLUMNS, restval="")
            if new:
                w.writeheader()

            lock = threading.Lock()

            def several(runs):
                for r in runs:
                    if os.times().elapsed - start > a.limit:
                        return
                    row = execute(a.gemina, *r, a.ranks)
                    with lock:
                        w.writerow(row)
                        f.flush()
                        if row["status"] != "ok":
                            print(row["name"], "->", row["status"], flush=True)

            # The runs of one scheme on one grid share their generated kernels, so they follow each other.
            groups = {}
            for r in todo:
                groups.setdefault((r[2]["scheme"], r[2]["grid"]), []).append(r)
            list(pool.map(several, groups.values()))


if __name__ == "__main__":
    main()
