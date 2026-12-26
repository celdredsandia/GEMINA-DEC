#!/usr/bin/env python3
"""Runs of GEMINA-DEC's prescribed-advection model for the advection study, stages 1 to 3 on periodic boxes and on boxes with
walls, inflow and outflow (the stages `walls_...`).

    python model_runs.py <gemina-run> <data directory> [--stage properties orders ...] [--jobs 4] [--only TEXT]

Every run is one YAML configuration. Its result is one line of `<data directory>/model-<stage>.csv`; runs whose name is
in the file already are skipped, so an interrupted stage can be continued. `--list` prints the names only.
"""
import argparse
import concurrent.futures
import csv
import itertools
import os
import pathlib
import re
import subprocess
import tempfile

import h5py
import numpy as np

SCHEMES = ["upwind", "centered", "weno3", "centered4", "centered6", "weno5", "weno5-z", "weno7-z", "teno6", "mc", "superbee",
           "mp5", "ppm", "weno5-z-bvd"]
BLOCK = ["weno5+block", "barth-jespersen+block"]
VELOCITY_ORDER = {"centered4": 4, "centered6": 6}
CASES = [(o, m) for m in ("twisted-on-primal", "straight-on-primal") for o in ("straight", "twisted")]

COLUMNS = ["name", "problem", "scheme", "bound", "dim", "degree", "orientation", "mapping", "representation", "velocity_order",
           "cells", "cfl", "method", "field", "steps", "seconds", "error_l1", "error_l2", "error_linf", "energy_ratio", "linf_ratio",
           "undershoot", "overshoot", "min_component", "max_component", "linf_d", "mass_change"]
WALL_COLUMNS = [*COLUMNS, "error_l1_interior", "error_linf_interior"]


def run(problem, scheme, dim, k, n, *, tracers, velocity, final, bound="", bound_keys="", orientation=None, mapping=None,
        representation="flux", velocity_order=None, cfl=0.4, method="ssprk3", lengths=None, steps=None, boundaries=None,
        width=4, wall_layer=0):
    """One run. `tracers`: {name: profile}; `n`: cells of a unit length; `boundaries`: of every face, default periodic."""
    lengths = lengths or [1] * dim
    orientation = orientation or ("twisted" if k == dim else "straight")
    mapping = mapping or "twisted-on-primal"
    base, _, stencil = scheme.partition("+")
    order = velocity_order or VELOCITY_ORDER.get(base, 4 if boundaries else 2)
    name = "/".join(str(s) for s in (problem, scheme, bound or "free", f"{dim}D", k, orientation, mapping, representation,
                                     f"u{order}", n, f"c{cfl}", method))
    transport = f"reconstruction: {base}, velocity_order: {order}"
    if stencil:
        transport += f", stencil: {stencil}"
    if bound_keys:
        transport += ", " + bound_keys
    walls = f"\n  boundaries: {{default: {boundaries}}}" if boundaries else ""
    layer = f", wall_layer: {wall_layer}" if wall_layer else ""
    until = f"num_steps: {steps}" if steps else f"final_time: {final!r}"
    variables = ", ".join(f"{{name: {t}, degree: {k}, orientation: {orientation}}}" for t in tracers)
    profiles = ", ".join(f"{t}: {p}" for t, p in tracers.items())
    text = f"""mesh:
  dim: {dim}
  cells: {[int(n * l) for l in lengths]}
  lengths: {[float(l) for l in lengths]}
  periodic: {'false' if boundaries else 'true'}{walls}
  grid_mapping: {mapping}
  stencil_width: {width}
model:
  type: prescribed-advection
  velocity: {{{velocity}, representation: {representation}}}
  transport: {{{transport}}}
  variables: {{tracers: [{variables}]}}
initial-conditions: {{name: form-fields, params: {{{profiles}}}}}
timestepping: {{method: {method}, cfl: {cfl}, {until}}}
output: {{stats_every: 5{layer}}}
"""
    info = dict(name=name, problem=problem, scheme=scheme, bound=bound or "free", dim=dim, degree=k, orientation=orientation,
                mapping=mapping, representation=representation, velocity_order=order, cells=n, cfl=cfl, method=method)
    return name, text, info, list(tracers)


# Profiles -------------------------------------------------------------------------------------------------------------

def smooth(dim):
    return "{shape: sine, wavenumbers: %s}" % ([1] * dim)


def critical(dim):
    return "{shape: critical-sine, wavenumbers: %s}" % ([1] * dim)


UNIFORM = {1: "type: uniform, value: [1.0]", 2: "type: uniform, value: [1.0, 0.5]", 3: "type: uniform, value: [1.0, 0.5, 0.25]"}
PLAIN = SCHEMES + BLOCK


def ranks():
    """Stage 1: a few runs to repeat on several processes (`--ranks 4`), whose errors must be the same."""
    for scheme in ("weno7-z", "mp5", "weno5-z-bvd", "weno5+block"):
        for k in (0, 1, 2):
            yield rotation(scheme, k, 32)
    yield rotation("weno5", 0, 32, bound="monotone", bound_keys=ZERO["monotone"])
    for bound in ("local-star", "flux-limiter"):
        yield rotation("weno5", 2, 32, bound=bound, bound_keys=DENSITY[bound])


def timing():
    """One period at 64 x 64 cells with every scheme, three times over, for times on a quiet machine (`--jobs 1`)."""
    for repeat, scheme, k in itertools.product((1, 2, 3), SCHEMES, (0, 1, 2)):
        yield run(f"timing-{repeat}", scheme, 2, k, 64, tracers={"q": smooth(2)}, velocity=UNIFORM[2], final=1.0)


def properties():
    """Stage 1: a constant form after one step, the four cases of every degree on a smooth form, closed forms."""
    for dim, scheme in itertools.product((1, 2, 3), PLAIN):
        if dim == 1 and "+" in scheme:
            continue
        for k, (o, m) in itertools.product(range(dim + 1), CASES):
            common = dict(orientation=o, mapping=m, velocity=UNIFORM[dim])
            yield run("constant", scheme, dim, k, 16, tracers={"q": "{shape: constant, value: 1}"}, final=0, steps=1, **common)
            if dim < 3:
                yield run("cases", scheme, dim, k, 32, tracers={"q": smooth(dim)}, final=0.25, **common)
            if 0 < k < dim:
                psi = "{potential: {shape: gaussian, width: 0.15}}"
                vortex = "type: vortex" if dim == 2 else "type: deformation, period: 1.0"
                yield run("closed", scheme, dim, k, 16, tracers={"q": psi}, final=0, steps=5, orientation=o, mapping=m,
                          velocity=vortex)


def orders():
    """Stage 2: smooth forms in translation, then in a flow with shear for the order of the velocity."""
    for scheme, dim in itertools.product(SCHEMES, (1, 2)):
        for k, n in itertools.product(range(dim + 1), (16, 32, 64, 128)):
            # Smaller steps on finer grids keep the fourth-order error in time below that in space.
            common = dict(velocity=UNIFORM[dim], final=1.0, method="ssprk104", cfl=round(0.8 * (16 / n) ** 0.5, 4))
            yield run("sine", scheme, dim, k, n, tracers={"q": smooth(dim)}, **common)
            yield run("critical", scheme, dim, k, n, tracers={"q": critical(dim)}, **common)
    for k, n in itertools.product((0, 1, 2), (64, 128)):
        # Half the step for the most accurate scheme, to see the error in time.
        yield run("sine-half-step", "weno7-z", 2, k, n, tracers={"q": smooth(2)}, velocity=UNIFORM[2], final=1.0, method="ssprk104",
                  cfl=round(0.4 * (16 / n) ** 0.5, 4))
    for scheme, order, rep, k, n in itertools.product(("centered6", "weno5", "weno5-z", "weno7-z", "mp5"), (2, 4, 6),
                                                      ("flux", "vector"), (0, 1, 2), (32, 64, 128)):
        yield shear(scheme, order, rep, k, n)
    for k in (0, 1, 2):
        yield shear("centered6", 6, "flux", k, 256)


def shear(scheme, order, representation, k, n):
    """A Gaussian in a steady vortex."""
    return run("shear", scheme, 2, k, n, tracers={"q": "{shape: gaussian, center: [0.5, 0.65], width: 0.12}"}, velocity="type: vortex",
               final=0.25, velocity_order=order, representation=representation, method="ssprk104", cfl=round(0.8 * (32 / n) ** 0.5, 4))


DENSITY = {
    "positive": "bound: positive",
    "local-axis": "density_bounds: {lower: 0, upper: 1, rule: local, neighbourhood: axis}",
    "local-star": "density_bounds: {lower: 0, upper: 1, rule: local, neighbourhood: star}",
    "local-block": "density_bounds: {lower: 0, upper: 1, rule: local, neighbourhood: block}",
    "relaxed": "density_bounds: {lower: 0, upper: 1, rule: relaxed, neighbourhood: star}",
    "smooth-extrema": "density_bounds: {lower: 0, upper: 1, rule: smooth-extrema, neighbourhood: star}",
    "global": "density_bounds: {lower: 0, upper: 1, rule: global}",
    "flux-limiter": "flux_limiter: {lower: 0, upper: 1, rule: local, neighbourhood: star}",
}
ZERO = {"monotone": "bound: monotone", "smooth-extrema": "bound: smooth-extrema"}

SLOTTED = "{shape: slotted-cylinder, center: [0.5, 0.75]}"
CONE = "{shape: cone, center: [0.5, 0.25], radius: 0.15}"
BELL = "{shape: cosine-bell, center: [0.25, 0.5], radius: 0.15}"


def rotation(scheme, k, n, cfl=0.4, **keys):
    if k == 1:
        tracers = {"cone": "{potential: %s}" % CONE, "bell": "{potential: %s}" % BELL}
    else:
        tracers = {"slotted": SLOTTED, "cone": CONE, "bell": BELL}
    return run("rotation", scheme, 2, k, n, tracers=tracers, velocity="type: solid-body", final=1.0, cfl=cfl, **keys)


def loop(scheme, n, cfl=0.4):
    """The field loop of magnetohydrodynamics: d of a cone, once across the box."""
    return run("loop", scheme, 2, 1, n, lengths=[2, 1], final=1.0, cfl=cfl, velocity="type: uniform, value: [2.0, 1.0]",
               tracers={"loop": "{potential: {shape: cone, radius: 0.3, amplitude: 0.3}}"})


def patch(scheme, n, cfl=0.4):
    """Discs of a constant 1-form, along the flow, across it and in between: jumps that are not closed."""
    disc = "{shape: disc, radius: 0.25, components: %s}"
    return run("patch", scheme, 2, 1, n, final=1.0, cfl=cfl, velocity="type: uniform, value: [1.0, 0.0]",
               tracers={"along": disc % [1, 0], "across": disc % [0, 1], "both": disc % [1, 1]})


def line(scheme, k, n, cfl=0.4, periods=10):
    return run("line", scheme, 1, k, n, final=float(periods), cfl=cfl, velocity=UNIFORM[1], tracers={"q": "{shape: jiang-shu}"})


def jumps():
    """Stage 3: forms with jumps, all schemes."""
    for scheme in SCHEMES:
        for k, n in itertools.product((0, 1), (200, 400)):
            yield line(scheme, k, n)
        for n in (64, 128):
            yield loop(scheme, n)
            yield patch(scheme, n)
            for k in (0, 1, 2):
                yield rotation(scheme, k, n)


def limiters():
    """Stage 3: the bounds of 0-forms and densities."""
    for scheme, n in itertools.product(("weno5", "weno5-z", "mp5", "weno5-z-bvd"), (64, 128)):
        for bound, keys in ZERO.items():
            yield rotation(scheme, 0, n, bound=bound, bound_keys=keys)
        for bound, keys in DENSITY.items():
            yield rotation(scheme, 2, n, bound=bound, bound_keys=keys)
        for bound in ("local-star", "flux-limiter"):
            yield rotation(scheme, 2, n, cfl=0.8, bound=bound, bound_keys=DENSITY[bound])
        yield rotation(scheme, 2, n, cfl=0.8)


INFLOW = "{type: inflow, moving: true}"
SLIP = "{type: slip-wall}"
HOSTS = ("twisted-on-primal", "straight-on-primal")
# Exterior values need one cell more than the widest stencil.
OPEN = dict(boundaries=INFLOW, width=5)
UNIT_FLOW = "type: uniform, value: [1.0, 1.0]"


def nothing(tracer):
    """Open faces through which nothing enters: a state of their own, which a form given by a potential needs."""
    return "{type: inflow, state: {name: form-fields, params: {%s: {shape: constant, value: 0}}}}" % tracer


def walls_properties():
    """Stage 1 with boundaries: constant forms with their own inflow data, closed forms that leave, and between slip walls."""
    for dim, scheme in itertools.product((1, 2, 3), SCHEMES):
        for k, (o, m) in itertools.product(range(dim + 1), CASES):
            common = dict(orientation=o, mapping=m)
            yield run("constant-open", scheme, dim, k, 16, tracers={"q": "{shape: constant, value: 1}"}, final=0, steps=1,
                      velocity=UNIFORM[dim], **common, **OPEN)
            if 0 < k < dim:
                yield run("closed-open", scheme, dim, k, 16, final=0, steps=5, velocity=UNIFORM[dim],
                          tracers={"q": "{potential: {shape: cone, center: %s, radius: 0.3}}" % ([0.75] * dim)}, boundaries=nothing("q"), width=5, **common)
                yield run("closed-slip", scheme, dim, k, 16, final=0, steps=5, boundaries=SLIP, width=5,
                          tracers={"q": "{potential: {shape: gaussian, center: %s, width: 0.15}}" % ([0.1] * dim)}, velocity="type: deformation, period: 1.0", **common)


def walls_orders():
    """Stage 2 with boundaries: a sine through an open box, errors everywhere and away from the boundary."""
    for scheme, m, k, n in itertools.product(SCHEMES, HOSTS, (0, 1, 2), (32, 64, 128)):
        dual = m == HOSTS[1 if k == 2 else 0]
        if dual and n == 128 and scheme not in ("weno5", "weno7-z"):
            continue  # these runs have no generated kernels and take many minutes
        yield run("sine-open", scheme, 2, k, n, tracers={"q": smooth(2)}, velocity=UNIFORM[2], final=1.0, method="ssprk104",
                  cfl=round(0.8 * (16 / n) ** 0.5, 4), mapping=m, wall_layer=0.125, **OPEN)


def through(scheme, k, n, final, data="exact", bound_keys="", **keys):
    """Discs that enter through a corner, are centred at t = 0.9 and have left at t = 1.8, with either rule for the data of the stages."""
    disc = "{shape: disc, center: [-0.4, -0.4], radius: 0.3%s}" % (", components: [1, 1]" if k == 1 else "")
    problem = f"through-{final}" if data == "exact" else f"through-{final}-{data}"
    return run(problem, scheme, 2, k, n, tracers={"disc": disc}, velocity=UNIT_FLOW, final=final,
               bound_keys=", ".join(filter(None, (f"stage_data: {data}", bound_keys))), **OPEN, **keys)


def walls_jumps():
    """Stage 3 with boundaries: forms that enter and leave, and a reversing swirl between slip walls."""
    for scheme, n in itertools.product(SCHEMES, (64, 128)):
        for m, k, final in itertools.product(HOSTS, (0, 1, 2), (0.9, 1.8)):
            # On the dual complex at 128 x 128 cells only the form at the centre: these runs have no generated kernels.
            if k < 2 and (m == HOSTS[1] or n == 64 or final == 0.9) or k == 2 and m == HOSTS[0]:
                yield through(scheme, k, n, final, mapping=m)
        for m in HOSTS:
            # d of a cone, centred at first, that has left at the end.
            yield run("loop-leaves", scheme, 2, 1, n, tracers={"loop": "{potential: {shape: cone, radius: 0.3, amplitude: 0.3}}"},
                      velocity=UNIT_FLOW, final=0.9, boundaries=nothing("loop"), width=5, mapping=m)
    for scheme, k, final in itertools.product(("upwind", "weno5", "weno7-z", "mp5"), (0, 1, 2), (0.9, 1.8)):
        yield through(scheme, k, 64, final, data="consistent")
    for scheme, k in itertools.product(SCHEMES, (0, 1, 2)):
        tracers = {"cone": "{potential: %s}" % CONE} if k == 1 else {"slotted": SLOTTED, "cone": CONE}
        yield run("swirl-slip", scheme, 2, k, 64, tracers=tracers, velocity="type: deformation, period: 1.0", final=1.0,
                  boundaries=SLIP, width=5)


def walls_limiters():
    """Stage 3 with boundaries: the bounds of 0-forms and densities that enter and leave."""
    for scheme, final in itertools.product(("weno5", "weno5-z", "mp5", "weno5-z-bvd"), (0.9, 1.8)):
        for (bound, keys), m in itertools.product(ZERO.items(), HOSTS):
            yield through(scheme, 0, 64, final, bound=bound, bound_keys=keys, mapping=m)
        for bound in ("positive", "global", "local-star", "flux-limiter"):
            yield through(scheme, 2, 64, final, bound=bound, bound_keys=DENSITY[bound])


def courant():
    """Stage 3: the size of the step alone (0.4 is in `jumps`)."""
    for scheme, cfl in itertools.product(SCHEMES, (0.1, 0.2, 0.6, 0.8, 0.95)):
        yield line(scheme, 1, 200, cfl)
        yield loop(scheme, 64, cfl)
        yield rotation(scheme, 0, 64, cfl)


STAGES = {f.__name__: f for f in (properties, ranks, orders, jumps, limiters, courant, timing,
                                  walls_properties, walls_orders, walls_jumps, walls_limiters)}


# Running --------------------------------------------------------------------------------------------------------------

def execute(program, item, kernels, ranks=1):
    name, text, info, tracers = item
    env = dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false")
    if kernels:
        env["PETSC_OPTIONS"] = "-declib_kernels " + kernels
    with tempfile.TemporaryDirectory() as tmp:
        config = pathlib.Path(tmp, "run.yaml")
        config.write_text(text)
        out = pathlib.Path(tmp, "out")
        launcher = ["mpiexec", "--oversubscribe", "-n", str(ranks)] if ranks > 1 else []
        p = subprocess.run([*launcher, program, str(config), "--output-dir", str(out)], env=env, capture_output=True, text=True)
        log = p.stdout + p.stderr
        found = re.search(r"finished (\d+) steps in ([0-9.e+-]+) s", log)
        if p.returncode != 0 or not found:
            errors = [line for line in log.splitlines() if "rror" in line] or log.splitlines()[-1:]
            return [], f"{name}: {(errors or [p.returncode])[0]}"
        with h5py.File(out / "statistics.h5") as f:
            s = {c: f["statistics"][c][()] for c in f["statistics"]}
    h = 1.0 / info["cells"]
    rows = []
    for t in tracers:
        def last(column):
            return s[f"{column}_{t}"][-1] if f"{column}_{t}" in s else ""

        def ratio(column):
            return last(column) / s[f"{column}_{t}"][0] if s[f"{column}_{t}"][0] else ""

        def extreme(column, f):
            return f(s[f"{column}_{t}"]) if f"{column}_{t}" in s else ""

        measure, start = h ** info["degree"], s[f"linf_{t}"][0]
        rows.append(dict(info, field=t, steps=found[1], seconds=found[2], error_l1=last("error_l1"), error_l2=last("error_l2"),
                         error_linf=last("error_linf"), energy_ratio=ratio("energy"),
                         linf_ratio=extreme("linf", np.max) / start if start else "",
                         undershoot=extreme("undershoot", np.max), overshoot=extreme("overshoot", np.max),
                         min_component=extreme("min", np.min) / measure, max_component=extreme("max", np.max) / measure,
                         linf_d=extreme("linf_d", np.max),
                         mass_change=np.max(np.abs(s[f"mass_{t}"] - s[f"mass_{t}"][0])) if f"mass_{t}" in s else "",
                         error_l1_interior=last("error_l1_interior"), error_linf_interior=last("error_linf_interior")))
    return rows, None


def main():
    p = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    p.add_argument("program")
    p.add_argument("data", type=pathlib.Path)
    p.add_argument("--stage", nargs="+", choices=list(STAGES), default=list(STAGES))
    p.add_argument("--jobs", type=int, default=4)
    p.add_argument("--only", default="", help="runs whose name has this text")
    p.add_argument("--kernels", default="", help="compiled (DecLib++'s default) or pernode")
    p.add_argument("--ranks", type=int, default=1, help="MPI processes of a run; the results go to files of their own")
    p.add_argument("--list", action="store_true")
    a = p.parse_args()
    a.data.mkdir(parents=True, exist_ok=True)
    for stage in a.stage:
        path = a.data / (f"model-{stage}.csv" if a.ranks == 1 else f"model-{stage}-np{a.ranks}.csv")
        done = set()
        if path.exists():
            with path.open() as f:
                done = {row["name"] for row in csv.DictReader(f)}
        items = {i[0]: i for i in STAGES[stage]() if a.only in i[0]}
        todo = [i for name, i in items.items() if name not in done]
        print(f"{stage}: {len(items)} runs, {len(todo)} to do", flush=True)
        if a.list:
            print("\n".join(i[0] for i in todo))
            continue
        new = not path.exists()
        with path.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(a.jobs) as pool:
            columns = WALL_COLUMNS if stage.startswith("walls") else COLUMNS
            w = csv.DictWriter(f, columns, extrasaction="ignore")
            if new:
                w.writeheader()
            for rows, error in pool.map(lambda i: execute(a.program, i, a.kernels, a.ranks), todo):
                if error:
                    print("FAILED", error, flush=True)
                for row in rows:
                    w.writerow({c: f"{v:.6g}" if isinstance(v, float) else v for c, v in row.items()})
                f.flush()


if __name__ == "__main__":
    main()
