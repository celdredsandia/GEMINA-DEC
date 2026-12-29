#!/usr/bin/env python3
"""Runs of GEMINA-DEC's prescribed-advection model for the advection study, stages 1 to 3 on periodic boxes, on boxes with
walls, inflow and outflow (the stages `walls_...`), and on mapped periodic grids (`grids_...`), of stage 4, the finalists in
long runs and harder flows (`finalists_...`), and of stage 5, three dimensions (`solids_...`).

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
GRID_COLUMNS = [COLUMNS[0], "grid", *COLUMNS[1:]]
FINALIST_COLUMNS = [*GRID_COLUMNS, "bundle"]


# The periodic grids of the plan: cells whose widths differ by a factor of 2 (G3), smooth maps that are not orthogonal
# (G4), and vertices moved at random by up to a quarter of a cell (G7).
GRIDS = {"stretched": "{type: stretched, amplitude: 0.053}", "wavy-0.05": "{type: wavy, amplitude: 0.05}",
         "wavy-0.1": "{type: wavy, amplitude: 0.1}", "wavy-transverse": "{type: wavy, shape: transverse, amplitude: 0.05}",
         "rough": "{type: rough, amplitude: 0.25}"}


def run(problem, scheme, dim, k, n, *, tracers, velocity, final, bound="", bound_keys="", orientation=None, mapping=None,
        representation="flux", velocity_order=None, cfl=0.4, method="ssprk3", lengths=None, steps=None, boundaries=None,
        width=4, wall_layer=0, grid="box", bundle=""):
    """One run. `tracers`: {name: profile}; `n`: cells of a unit length; `boundaries`: of every face, default periodic;
    `grid`: a name in GRIDS; `bundle`: of the fibers, default scalar."""
    lengths = lengths or [1] * dim
    orientation = orientation or ("twisted" if k == dim else "straight")
    mapping = mapping or "twisted-on-primal"
    base, _, stencil = scheme.partition("+")
    order = velocity_order or VELOCITY_ORDER.get(base, 4 if boundaries else 2)
    name = "/".join(str(s) for s in (*(() if grid == "box" else (grid,)), problem, scheme, bound or "free", f"{dim}D", k,
                                     orientation, mapping, representation,
                                     f"u{order}", n, f"c{cfl}", method, *((bundle,) if bundle else ())))
    transport = f"reconstruction: {base}, velocity_order: {order}"
    if stencil:
        transport += f", stencil: {stencil}"
    if bound_keys:
        transport += ", " + bound_keys
    walls = f"\n  boundaries: {{default: {boundaries}}}" if boundaries else ""
    # In three dimensions cells could fold beyond a sixth of a cell.
    shape = GRIDS.get(grid, "").replace("0.25", "0.16") if dim == 3 else GRIDS.get(grid)
    geometry = f"\n  geometry: {shape}" if grid != "box" else ""
    layer = f", wall_layer: {wall_layer}" if wall_layer else ""
    until = f"num_steps: {steps}" if steps else f"final_time: {final!r}"
    variables = ", ".join(f"{{name: {t}, degree: {k}, orientation: {orientation}{f', bundle: {bundle}' if bundle else ''}}}" for t in tracers)
    profiles = ", ".join(f"{t}: {p}" for t, p in tracers.items())
    text = f"""mesh:
  dim: {dim}
  cells: {[int(n * l) for l in lengths]}
  lengths: {[float(l) for l in lengths]}
  periodic: {'false' if boundaries else 'true'}{walls}{geometry}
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
    info = dict(name=name, grid=grid, problem=problem, scheme=scheme, bound=bound or "free", dim=dim, degree=k, orientation=orientation,
                mapping=mapping, representation=representation, velocity_order=order, cells=n, cfl=cfl, method=method, bundle=bundle or "scalar")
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


def loop(scheme, n, cfl=0.4, **keys):
    """The field loop of magnetohydrodynamics: d of a cone, once across the box."""
    return run("loop", scheme, 2, 1, n, lengths=[2, 1], final=1.0, cfl=cfl, velocity="type: uniform, value: [2.0, 1.0]",
               tracers={"loop": "{potential: {shape: cone, radius: 0.3, amplitude: 0.3}}"}, **keys)


def patch(scheme, n, cfl=0.4, **keys):
    """Discs of a constant 1-form, along the flow, across it and in between: jumps that are not closed."""
    disc = "{shape: disc, radius: 0.25, components: %s}"
    return run("patch", scheme, 2, 1, n, final=1.0, cfl=cfl, velocity="type: uniform, value: [1.0, 0.0]",
               tracers={"along": disc % [1, 0], "across": disc % [0, 1], "both": disc % [1, 1]}, **keys)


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
                          tracers={"q": "{potential: {shape: cone, center: %s, radius: 0.3}}" % ([0.75] * dim)},
                          boundaries=nothing("q"), width=5, **common)
                yield run("closed-slip", scheme, dim, k, 16, final=0, steps=5, boundaries=SLIP, width=5,
                          tracers={"q": "{potential: {shape: gaussian, center: %s, width: 0.15}}" % ([0.1] * dim)},
                          velocity="type: deformation, period: 1.0", **common)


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


FINALISTS = ["weno5", "weno5-z", "weno7-z", "teno6", "mp5", "weno5-z-bvd"]  # WENO5 as the reference
ROUGH_OR_MAPPED = ("stretched", "wavy-0.1", "rough")
VELOCITIES = ("vector", "flux")
CARRIER = "geometric_carrier: true"


def grids_properties():
    """Stage 1 on mapped grids: constant and closed forms, all four cases of every degree, both forms of the velocity."""
    one = {"q": "{shape: constant, value: 1}"}
    for scheme, grid, rep in itertools.product(SCHEMES, ROUGH_OR_MAPPED, VELOCITIES):
        for k, (o, m) in itertools.product((0, 1, 2), CASES):
            common = dict(orientation=o, mapping=m, representation=rep, velocity_order=VELOCITY_ORDER.get(scheme, 4), grid=grid)
            yield run("constant", scheme, 2, k, 16, tracers=one, final=0, steps=1, velocity=UNIFORM[2], **common)
            if k == 1:
                yield run("closed", scheme, 2, k, 16, tracers={"q": "{potential: {shape: gaussian, width: 0.15}}"}, final=0, steps=5,
                          velocity="type: vortex", **common)
    for scheme, grid, rep, k, n in itertools.product(("upwind", "weno5", "weno7-z"), GRIDS, VELOCITIES, (1, 2), (32, 64, 128)):
        common = dict(tracers=one, final=0.25, velocity=UNIFORM[2], representation=rep, velocity_order=4, grid=grid)
        yield run("constant-moving", scheme, 2, k, n, **common)
        if k == 2:
            yield run("constant-moving", scheme, 2, k, n, bound="carrier", bound_keys=CARRIER, **common)


def grids_orders():
    """Stage 2 on mapped grids: a sine after a quarter of a period, both forms of the velocity.

    Vector velocities have no generated kernels on maps, so the finest grid is for three schemes only.
    """
    for grid, scheme, rep, k, n in itertools.product(GRIDS, SCHEMES, VELOCITIES, (0, 1, 2), (32, 64, 128)):
        if scheme not in FINALISTS and grid not in ("stretched", "wavy-0.1") or n == 128 and scheme not in ("weno5", "weno7-z", "teno6"):
            continue
        yield run("sine", scheme, 2, k, n, tracers={"q": smooth(2)}, velocity=UNIFORM[2], final=0.25, method="ssprk104", representation=rep,
                  cfl=round(1.6 * (16 / n) ** 0.5, 4), velocity_order=VELOCITY_ORDER.get(scheme, 4), grid=grid)


def cross(scheme, k, n, **keys):
    """Slotted cylinder and cosine bell, once through the box along its diagonal."""
    return run("cross", scheme, 2, k, n, tracers={"slotted": SLOTTED, "bell": BELL}, velocity=UNIT_FLOW, final=1.0, **keys)


def grids_jumps():
    """Stage 3 on mapped grids: forms with jumps, both forms of the velocity; the finer grid for the finalists with a flux.

    The rough grid has no generated kernels: there the finer grid is for two schemes.
    """
    for grid, scheme, rep, n in itertools.product(("box", *ROUGH_OR_MAPPED), SCHEMES, VELOCITIES, (64, 128)):
        if n == 128 and (scheme not in FINALISTS or rep == "vector") or grid == "box" and rep == "vector":
            continue  # on the box both forms of a constant velocity are exact
        if n == 128 and grid == "rough" and scheme not in ("weno5", "mp5"):
            continue
        common = dict(representation=rep, velocity_order=VELOCITY_ORDER.get(scheme, 4), grid=grid)
        yield loop(scheme, n, **common)
        yield patch(scheme, n, **common)
        yield cross(scheme, 0, n, **common)
        yield cross(scheme, 2, n, **common)
        if rep == "flux" and grid != "box":
            yield cross(scheme, 2, n, bound="carrier", bound_keys=CARRIER, **common)


def grids_limiters():
    """Stage 3 on mapped grids: the bounds of 0-forms and densities, with the velocities that suit them."""
    for grid, scheme in itertools.product(("box", *ROUGH_OR_MAPPED), ("weno5", "weno5-z", "mp5", "weno5-z-bvd")):
        for bound, keys in ZERO.items():
            yield cross(scheme, 0, 64, bound=bound, bound_keys=keys, representation="vector", velocity_order=4, grid=grid)
        for bound in ("positive", "global", "local-star", "flux-limiter"):
            for cfl in (0.4, 0.8) if bound == "flux-limiter" else (0.4,):
                yield cross(scheme, 2, 64, bound=bound, bound_keys=DENSITY[bound], velocity_order=4, cfl=cfl, grid=grid)
        if grid != "box":
            yield cross(scheme, 2, 64, bound="flux-limiter+carrier", bound_keys=f"{DENSITY['flux-limiter']}, {CARRIER}", velocity_order=4,
                        grid=grid)


def grids_drift():
    """Constant and smooth densities for long times on the rough grid, with the geometric carrier: does round-off grow?"""
    common = dict(bound="carrier", bound_keys=CARRIER, velocity=UNIFORM[2], velocity_order=4, grid="rough")
    for scheme, final in itertools.product(FINALISTS, (0.5, 1, 2, 4)):
        for n, cfl in ((32, 0.4), (64, 0.4), (32, 0.2), (32, 0.1)):
            yield run(f"constant-t{final}", scheme, 2, 2, n, tracers={"q": "{shape: constant, value: 1}"}, final=final, cfl=cfl, **common)
        yield run(f"sine-t{final}", scheme, 2, 2, 64, tracers={"q": smooth(2)}, final=final, **common)
    for scheme, n in itertools.product(FINALISTS, (32, 64, 128)):
        yield run("sine-t0.25", scheme, 2, 2, n, tracers={"q": smooth(2)}, final=0.25, **common)


# Stage 4 ---------------------------------------------------------------------------------------------------------------

FINEST = ["weno5", "weno7-z", "mp5"]  # what is run at 256 x 256 cells


def suited(grid, k):
    """The velocity and the carrier that stage 3 found right on each grid: vectors for 0-forms and 1-forms, fluxes for densities."""
    if grid == "box":
        return dict(representation="flux", velocity_order=4)
    if k == 2:
        return dict(representation="flux", velocity_order=4, grid=grid, bound="carrier", bound_keys=CARRIER)
    return dict(representation="vector", velocity_order=4, grid=grid)


def swirl(scheme, k, n, period=2.0, **keys):
    """A flow that winds the form up into filaments and back."""
    tracers = {"cone": "{potential: %s}" % CONE, "bell": "{potential: %s}" % BELL} if k == 1 else {"slotted": SLOTTED, "cone": CONE, "bell": BELL}
    return run(f"swirl-{period:g}", scheme, 2, k, n, tracers=tracers, velocity=f"type: deformation, period: {period}", final=period, **keys)


def finalists_swirl():
    """Filaments: reversing deformation of two strengths, on the box to 256 x 256 cells and on mapped grids."""
    for scheme, k in itertools.product(FINALISTS, (0, 1, 2)):
        for period, n in itertools.product((1.0, 2.0, 4.0), (64, 128)):
            yield swirl(scheme, k, n, period, **suited("box", k))
        if scheme in FINEST:
            yield swirl(scheme, k, 256, 2.0, **suited("box", k))
        for grid in ROUGH_OR_MAPPED:
            yield swirl(scheme, k, 64, 2.0, **suited(grid, k))
    for scheme, bounds in itertools.product(("weno5", "weno5-z", "mp5", "weno5-z-bvd"), (ZERO, {b: DENSITY[b] for b in ("global", "flux-limiter")})):
        for bound, keys in bounds.items():
            yield swirl(scheme, 0 if bounds is ZERO else 2, 128, 2.0, bound=bound, bound_keys=keys, **suited("box", 0))


def finalists_long():
    """Ten crossings: loops, cylinders and a sine, which measures what a scheme loses in a long time."""
    for scheme, grid, n in itertools.product(FINALISTS, ("box", "wavy-0.1"), (64, 128)):
        if n == 128 and grid != "box":
            continue
        yield run("loop-long", scheme, 2, 1, n, lengths=[2, 1], final=10.0, velocity="type: uniform, value: [2.0, 1.0]",
                  tracers={"loop": "{potential: {shape: cone, radius: 0.3, amplitude: 0.3}}"}, **suited(grid, 1))
        for k in (0, 2):
            yield run("cross-long", scheme, 2, k, n, tracers={"slotted": SLOTTED, "bell": BELL}, velocity=UNIT_FLOW, final=10.0,
                      **suited(grid, k))
        if n == 64:
            for k in (0, 1, 2):
                yield run("sine-long", scheme, 2, k, n, tracers={"q": smooth(2)}, velocity=UNIT_FLOW, final=10.0, method="ssprk104",
                          cfl=0.8, **suited(grid, k))


def finalists_fine():
    """The jumps of stage 3 at 256 x 256 cells."""
    for scheme in FINEST:
        yield loop(scheme, 256)
        yield patch(scheme, 256)
        for k in (0, 1, 2):
            yield rotation(scheme, k, 256)


def finalists_compressible():
    """A flow that compresses to a third of the density and expands again, one and five times around."""
    for scheme, grid, k, turns, n in itertools.product(FINALISTS, ("box", "wavy-0.1"), (0, 1, 2), (1, 5), (64, 128)):
        if n == 128 and grid != "box":
            continue
        final = turns / 0.75 ** 0.5
        shapes = {"slotted": SLOTTED, "bell": BELL, "sine": smooth(2)} if k != 1 else {
            "disc": "{shape: disc, radius: 0.25, components: [1, 1]}", "cone": "{potential: %s}" % CONE, "sine": smooth(2)}
        common = dict(tracers=shapes, velocity="type: compressible, epsilon: 0.5", final=final)
        yield run(f"compressible-{turns}", scheme, 2, k, n, **common, **suited(grid, k))
        if k == 2 and grid == "box":
            common["tracers"] = {"slotted": SLOTTED, "bell": BELL}  # the sine has both signs
            yield run(f"compressible-{turns}", scheme, 2, k, n, bound="positive", bound_keys=DENSITY["positive"], **common, **suited(grid, k))


def finalists_walls():
    """Filaments between slip walls, with the velocity on the complex of the form."""
    for scheme, k in itertools.product(FINALISTS, (0, 1, 2)):
        yield swirl(scheme, k, 64, 2.0, boundaries=SLIP, width=5, representation="vector" if k == 1 else "flux")


def finalists_bundles():
    """Vector and covector fields and 1-forms with such values, whose fibers turn with the flow: orders, and a disc in rotation."""
    # The disc turns in the rigid part of a vortex: a solid-body velocity jumps where the box closes, which its gradient sees.
    fibers = "{fiber: [{shape: gaussian, center: [0.5, 0.7], width: 0.12}, {shape: gaussian, center: [0.52, 0.7], width: 0.11}]}"
    disc = "{fiber: [{shape: disc, center: [0.5, 0.7], radius: 0.15}, {shape: disc, center: [0.5, 0.7], radius: 0.15}]}"
    for scheme, bundle, k in itertools.product(FINALISTS, ("tangent", "cotangent"), (0, 1)):
        for n in (32, 64, 128):
            yield run("shear", scheme, 2, k, n, tracers={"q": fibers}, velocity="type: vortex, inner_radius: 0.1", final=0.25,
                      velocity_order=4, method="ssprk104", cfl=round(0.8 * (32 / n) ** 0.5, 4), bundle=bundle)
        for n in (64, 128):
            yield run("rotation", scheme, 2, k, n, tracers={"disc": disc}, final=1.0, bundle=bundle,
                      velocity="type: vortex, inner_radius: 0.4, outer_radius: 0.5")


def finalists_growth():
    """A smooth 1-form on the wavy grid in a long run: how fast the error grows without enough dissipation."""
    def sine(scheme, final, cfl=0.8, **keys):
        return run(f"sine-{final}", scheme, 2, 1, 32, tracers={"q": smooth(2)}, velocity=UNIT_FLOW, final=float(final), method="ssprk104",
                   cfl=cfl, **(suited("wavy-0.1", 1) | keys))
    for scheme, final in itertools.product(("centered6", "teno6", "weno7-z", "weno5"), (2, 5, 10)):
        yield sine(scheme, final)
    yield sine("teno6", 10, cfl=0.4)
    yield sine("teno6", 10, velocity_order=6)
    yield sine("teno6", 10, representation="flux")


# Stage 5: three dimensions ----------------------------------------------------------------------------------------------

SOLID = ["weno5", "weno7-z", "teno6", "mp5"]  # WENO5 as the reference
DIAGONAL = "type: uniform, value: [1.0, 1.0, 1.0]"


def solids(k, center, radius):
    """Forms of degree k with jumps: balls of a constant form, and d of a cone, whose 2-form is a ring of magnetic flux."""
    at = f"center: {center}, radius: {radius}"
    if k in (0, 3):
        return {"ball": "{shape: disc, %s}" % at, "bell": "{shape: cosine-bell, %s}" % at}
    potential = "{potential: {shape: cone, %s}}" if k == 1 else "{potential: {shape: cone, %s, components: [0, 0, 1]}}"
    return {"ball": "{shape: disc, %s, components: [1, 1, 1]}" % at, "closed": potential % at}


def solid_suited(grid, k):
    """As `suited`, in three dimensions: the density is the 3-form, and 0-, 1- and 2-forms have vectors on maps."""
    return suited(grid, 2 if k == 3 else min(k, 1))


def solid_swirl(scheme, k, n, period=1.5, **keys):
    """LeVeque's three-dimensional deformation, which winds a ball up into a thin sheet and back."""
    walls = "-slip" if "boundaries" in keys else ""
    return run(f"swirl-{period:g}{walls}", scheme, 3, k, n, tracers=solids(k, [0.35] * 3, 0.15), velocity=f"type: deformation, period: {period}",
               final=period, **keys)


def solids_properties():
    """Stage 1 in 3D on the wavy and rough grids (the box is in `properties`): constant and closed forms."""
    for scheme, grid, k in itertools.product(SOLID, ("wavy-0.1", "rough"), (0, 1, 2, 3)):
        yield run("constant", scheme, 3, k, 16, tracers={"q": "{shape: constant, value: 1}"}, final=0, steps=1, velocity=UNIFORM[3],
                  **solid_suited(grid, k))
        if 0 < k < 3:
            yield run("closed", scheme, 3, k, 16, tracers={"q": "{potential: {shape: gaussian, width: 0.15}}"}, final=0, steps=5,
                      velocity="type: deformation, period: 1.0", **solid_suited(grid, k))


def solids_orders():
    """Stage 2 in 3D: a sine in translation."""
    for scheme, grid, k, n in itertools.product(SOLID, ("box", "wavy-0.1"), (0, 1, 2, 3), (16, 32, 64)):
        if grid == "box" or n < 64:
            yield run("sine", scheme, 3, k, n, tracers={"q": smooth(3)}, velocity=UNIFORM[3], final=0.25, method="ssprk104",
                      cfl=round(0.8 * (16 / n) ** 0.5, 4), **solid_suited(grid, k))


def solids_jumps():
    """Stage 3 in 3D: forms with jumps, once along the diagonal."""
    for scheme, grid, k, n in itertools.product(SOLID, ("box", "wavy-0.1"), (0, 1, 2, 3), (32, 64)):
        if grid == "box" or n < 64:
            yield run("cross", scheme, 3, k, n, tracers=solids(k, [0.5] * 3, 0.25), velocity=DIAGONAL, final=1.0, **solid_suited(grid, k))


def solids_swirl():
    """Stage 4 in 3D: thin sheets, on the box, on the wavy grid and between slip walls; bounds; balls that enter and leave.

    Transport on the wavy grid and with walls has no generated kernels and is ten times slower, so two schemes do for these.
    """
    finest = {"weno5": 3, "weno7-z": 3, "teno6": 1, "mp5": 0}  # the highest degree at 64^3, where a run takes up to three hours
    for scheme, k in itertools.product(SOLID, (0, 1, 2, 3)):
        for period, n in ((1.5, 32), (1.5, 64), (3.0, 32)):
            if k <= finest[scheme] if n == 64 else period < 2 or k in (0, 3):
                yield solid_swirl(scheme, k, n, period, **solid_suited("box", k))
        if scheme == "weno7-z" or scheme == "teno6" and k != 2:
            yield solid_swirl(scheme, k, 32, **solid_suited("wavy-0.1", k))
        if scheme == "weno5" or scheme == "weno7-z" and k != 2:
            yield solid_swirl(scheme, k, 32, boundaries=SLIP, width=5, representation="flux" if k == 3 else "vector")
    for scheme in SOLID:
        for bound, keys in ZERO.items():
            yield solid_swirl(scheme, 0, 32, bound=bound, bound_keys=keys, velocity_order=4)
        for bound in ("global", "flux-limiter"):
            yield solid_swirl(scheme, 3, 32, bound=bound, bound_keys=DENSITY[bound], velocity_order=4)
    for (scheme, final), k in itertools.product((("weno5", 0.9), ("weno7-z", 1.8)), (0, 1, 2, 3)):
        ball = {"ball": solids(k, [-0.4] * 3, 0.3)["ball"]}
        yield run(f"through-{final}", scheme, 3, k, 32, tracers=ball, velocity=DIAGONAL, final=final, bound_keys="stage_data: exact", **OPEN)


def solids_growth():
    """Smooth 1-forms and 2-forms on the wavy grid for a long time: which schemes have enough dissipation (as `finalists_growth`)."""
    def sine(scheme, k, n, final):
        return run(f"sine-{final}", scheme, 3, k, n, tracers={"q": smooth(3)}, velocity=DIAGONAL, final=float(final), method="ssprk104",
                   cfl=0.8, **solid_suited("wavy-0.1", k))
    for scheme, k, final in itertools.product(("centered6", *SOLID), (1, 2), (2, 5, 10)):
        yield sine(scheme, k, 16, final)
    for scheme in ("weno7-z", "teno6"):
        yield sine(scheme, 1, 32, 5)


# Stage 6 ---------------------------------------------------------------------------------------------------------------

REPEATS = (1, 2, 3)  # the time of a run is the smallest of three; a repeat of all runs comes before the next, so that they are far apart


def cost_error():
    """Error against time, one field in a run: a sine in translation, and thin filaments and sheets."""
    for repeat, scheme, k in itertools.product(REPEATS, FINALISTS, (0, 1, 2)):
        for n in (32, 64, 128):
            yield run(f"sine-r{repeat}", scheme, 2, k, n, tracers={"q": smooth(2)}, velocity=UNIT_FLOW, final=1.0, method="ssprk104", cfl=0.8,
                      **suited("box", k))
            sheet = {"cone": "{potential: %s}" % CONE} if k == 1 else {"slotted": SLOTTED}
            yield run(f"swirl-2-r{repeat}", scheme, 2, k, n, tracers=sheet, velocity="type: deformation, period: 2.0", final=2.0, **suited("box", k))
    for repeat, scheme, k in itertools.product(REPEATS, (*SOLID, "weno5-z"), (0, 1, 2, 3)):
        for n in (16, 32, 48) if k in (0, 3) else (16, 24, 32):
            yield run(f"sine-r{repeat}", scheme, 3, k, n, tracers={"q": smooth(3)}, velocity=DIAGONAL, final=1.0, method="ssprk104", cfl=0.8,
                      **solid_suited("box", k))
            yield run(f"swirl-1.5-r{repeat}", scheme, 3, k, n, tracers={"ball": solids(k, [0.35] * 3, 0.15)["ball"]},
                      velocity="type: deformation, period: 1.5", final=1.5, **solid_suited("box", k))


def cost_options():
    """The time of a step with bounds, on mapped grids and between walls, over that on the box without a bound."""
    for repeat, scheme, k in itertools.product(REPEATS, ("weno5", "weno7-z"), (0, 1, 2)):
        sheet = {"cone": "{potential: %s}" % CONE} if k == 1 else {"slotted": SLOTTED}
        common = dict(tracers=sheet, velocity="type: deformation, period: 2.0", final=2.0, steps=500)
        yield run(f"step-r{repeat}", scheme, 2, k, 64, **common, **suited("box", k))
        for bound, keys in {0: ZERO, 1: {}, 2: DENSITY}[k].items():
            yield run(f"step-r{repeat}", scheme, 2, k, 64, bound=bound, bound_keys=keys, **common, **suited("box", k))
        for grid in ("wavy-0.1", "rough"):
            yield run(f"step-r{repeat}", scheme, 2, k, 64, **common, **suited(grid, k))
        yield run(f"step-slip-r{repeat}", scheme, 2, k, 64, boundaries=SLIP, width=5, representation="vector" if k == 1 else "flux", **common)


def courant():
    """Stage 3: the size of the step alone (0.4 is in `jumps`)."""
    for scheme, cfl in itertools.product(SCHEMES, (0.1, 0.2, 0.6, 0.8, 0.95)):
        yield line(scheme, 1, 200, cfl)
        yield loop(scheme, 64, cfl)
        yield rotation(scheme, 0, 64, cfl)


STAGES = {f.__name__: f for f in (properties, ranks, orders, jumps, limiters, courant, timing,
                                  walls_properties, walls_orders, walls_jumps, walls_limiters,
                                  grids_properties, grids_orders, grids_jumps, grids_limiters, grids_drift,
                                  finalists_swirl, finalists_long, finalists_fine, finalists_compressible, finalists_walls,
                                  finalists_bundles, finalists_growth,
                                  solids_properties, solids_orders, solids_jumps, solids_swirl, solids_growth,
                                  cost_error, cost_options)}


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
            columns = WALL_COLUMNS if stage.startswith("walls") else GRID_COLUMNS if stage.startswith("grids") else\
                FINALIST_COLUMNS if stage.startswith(("finalists", "solids", "cost")) else COLUMNS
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
