"""Compressible Euler runs: primitive fields, Riemann problem configs and errors, Lax-Liu references.

A run of the ``compressible-euler`` Hamiltonian stores the twisted top forms ``rho`` (mass) and ``s``
(entropy) and the momentum ``m`` (one component per axis, each the momentum density times the cell
volume). :func:`read_run` turns one output time into primitive cell values (density, velocity,
pressure, temperature) with the run's own equation of state (:mod:`gemina_workflows.eos`).

One-dimensional problems come from ``tools/riemann/problems.toml`` and
``tools/riemann/problems-general.toml`` through :mod:`gemina_workflows.riemann`;
:func:`riemann_config` writes a run config for one of them and :func:`riemann_errors` measures the L1
errors of a run against the reference cell averages.

Two-dimensional Riemann problems are the 19 configurations of Lax and Liu (SIAM J. Sci. Comput. 19,
1998), with the values used by Kurganov and Tadmor (Numer. Methods PDEs 18, 2002) on the unit square
with the quadrants meeting at its centre. There is no exact solution, so :func:`write_reference`
stores a fine run averaged down to a coarse mesh, and :func:`compare` measures a coarse run against it.

Command line::

    python -m gemina_workflows.euler configs -o configs/compressible-euler
    python -m gemina_workflows.euler error runs/riemann-sod      # or a smooth wave with an exact solution
    python -m gemina_workflows.euler reference runs/lax-liu-3-256 --cells 64 -o ref.npz
    python -m gemina_workflows.euler compare runs/lax-liu-3 --reference ref.npz --max rho=0.02
"""

from __future__ import annotations

import argparse
import copy
import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

from . import eos as eos_mod
from . import riemann
from .common import dump_yaml, load_yaml

#: Primitive fields compared by :func:`riemann_errors` and :func:`compare`.
PRIMITIVES = ("rho", "u", "v", "p")

DATA_DIR = Path(__file__).resolve().parent / "data" / "lax_liu"

#: The Lax-Liu configurations, each with its output time and the (rho, u, v, p) state of each quadrant.
#: Quadrant ne is x >= 1/2, y >= 1/2; nw is x < 1/2, y >= 1/2; sw is x < 1/2, y < 1/2; se is x >= 1/2,
#: y < 1/2.
LAX_LIU: dict[int, dict[str, Any]] = {
    1: dict(t=0.2, ne=(1.0, 0.0, 0.0, 1.0), nw=(0.5197, -0.7259, 0.0, 0.4),
            sw=(0.1072, -0.7259, -1.4045, 0.0439), se=(0.2579, 0.0, -1.4045, 0.15)),
    2: dict(t=0.2, ne=(1.0, 0.0, 0.0, 1.0), nw=(0.5197, -0.7259, 0.0, 0.4),
            sw=(1.0, -0.7259, -0.7259, 1.0), se=(0.5197, 0.0, -0.7259, 0.4)),
    3: dict(t=0.3, ne=(1.5, 0.0, 0.0, 1.5), nw=(0.5323, 1.206, 0.0, 0.3),
            sw=(0.138, 1.206, 1.206, 0.029), se=(0.5323, 0.0, 1.206, 0.3)),
    4: dict(t=0.25, ne=(1.1, 0.0, 0.0, 1.1), nw=(0.5065, 0.8939, 0.0, 0.35),
            sw=(1.1, 0.8939, 0.8939, 1.1), se=(0.5065, 0.0, 0.8939, 0.35)),
    5: dict(t=0.23, ne=(1.0, -0.75, -0.5, 1.0), nw=(2.0, -0.75, 0.5, 1.0),
            sw=(1.0, 0.75, 0.5, 1.0), se=(3.0, 0.75, -0.5, 1.0)),
    6: dict(t=0.3, ne=(1.0, 0.75, -0.5, 1.0), nw=(2.0, 0.75, 0.5, 1.0),
            sw=(1.0, -0.75, 0.5, 1.0), se=(3.0, -0.75, -0.5, 1.0)),
    7: dict(t=0.25, ne=(1.0, 0.1, 0.1, 1.0), nw=(0.5197, -0.6259, 0.1, 0.4),
            sw=(0.8, 0.1, 0.1, 0.4), se=(0.5197, 0.1, -0.6259, 0.4)),
    8: dict(t=0.25, ne=(0.5197, 0.1, 0.1, 0.4), nw=(1.0, -0.6259, 0.1, 1.0),
            sw=(0.8, 0.1, 0.1, 1.0), se=(1.0, 0.1, -0.6259, 1.0)),
    9: dict(t=0.3, ne=(1.0, 0.0, 0.3, 1.0), nw=(2.0, 0.0, -0.3, 1.0),
            sw=(1.039, 0.0, -0.8133, 0.4), se=(0.5197, 0.0, -0.4259, 0.4)),
    10: dict(t=0.15, ne=(1.0, 0.0, 0.4297, 1.0), nw=(0.5, 0.0, 0.6076, 1.0),
             sw=(0.2281, 0.0, -0.6076, 0.3333), se=(0.4562, 0.0, -0.4297, 0.3333)),
    11: dict(t=0.3, ne=(1.0, 0.1, 0.0, 1.0), nw=(0.5313, 0.8276, 0.0, 0.4),
             sw=(0.8, 0.1, 0.0, 0.4), se=(0.5313, 0.1, 0.7276, 0.4)),
    12: dict(t=0.25, ne=(0.5313, 0.0, 0.0, 0.4), nw=(1.0, 0.7276, 0.0, 1.0),
             sw=(0.8, 0.0, 0.0, 1.0), se=(1.0, 0.0, 0.7276, 1.0)),
    13: dict(t=0.3, ne=(1.0, 0.0, -0.3, 1.0), nw=(2.0, 0.0, 0.3, 1.0),
             sw=(1.0625, 0.0, 0.8145, 0.4), se=(0.5313, 0.0, 0.4276, 0.4)),
    14: dict(t=0.1, ne=(2.0, 0.0, -0.5606, 8.0), nw=(1.0, 0.0, -1.2172, 8.0),
             sw=(0.4736, 0.0, 1.2172, 2.6667), se=(0.9474, 0.0, 1.1606, 2.6667)),
    15: dict(t=0.2, ne=(1.0, 0.1, -0.3, 1.0), nw=(0.5197, -0.6259, -0.3, 0.4),
             sw=(0.8, 0.1, -0.3, 0.4), se=(0.5313, 0.1, 0.4276, 0.4)),
    16: dict(t=0.2, ne=(0.5313, 0.1, 0.1, 0.4), nw=(1.0222, -0.6179, 0.1, 1.0),
             sw=(0.8, 0.1, 0.1, 1.0), se=(1.0, 0.1, 0.8276, 1.0)),
    17: dict(t=0.3, ne=(1.0, 0.0, -0.4, 1.0), nw=(2.0, 0.0, -0.3, 1.0),
             sw=(1.0625, 0.0, 0.2145, 0.4), se=(0.5197, 0.0, -1.1259, 0.4)),
    18: dict(t=0.2, ne=(1.0, 0.0, 1.0, 1.0), nw=(2.0, 0.0, -0.3, 1.0),
             sw=(1.0625, 0.0, 0.2145, 0.4), se=(0.5197, 0.0, 0.2741, 0.4)),
    19: dict(t=0.3, ne=(1.0, 0.0, 0.3, 1.0), nw=(2.0, 0.0, -0.3, 1.0),
             sw=(1.0625, 0.0, 0.2145, 0.4), se=(0.5197, 0.0, -0.4259, 0.4)),
}


class EulerRunError(ValueError):
    """A run directory or reference file that cannot be read or compared."""


# --------------------------------------------------------------------------- configs


def _plain(x):
    """A deep copy with plain dicts and lists (for YAML)."""
    if isinstance(x, dict):
        return {k: _plain(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_plain(v) for v in x]
    return x


def hamiltonian_block(eos_block: dict | float) -> dict:
    """The ``compressible-euler`` Hamiltonian block of an equation of state (an eos block or an ideal
    gas's gamma); the ideal gas uses the shorthand ``gamma`` key."""
    if not isinstance(eos_block, dict):
        return {"type": "compressible-euler", "gamma": float(eos_block)}
    if eos_block.get("type") == "ideal-gas" and set(eos_block) <= {"type", "gamma"}:
        return {"type": "compressible-euler", "gamma": float(eos_block.get("gamma", 1.4))}
    return {"type": "compressible-euler", "eos": dict(eos_block)}


def _model(gamma: float | dict, coefficient: str, limiter: str | None = None) -> dict:
    coeff = {"type": coefficient} | ({"limiter": limiter} if limiter else {})
    return {
        "poisson_brackets": [{"type": "lie-poisson", "transport": {"reconstruction": "centered"},
                              "face_means": "gibbs-duhem"}],
        "metric_brackets": [{"type": "viscous-regularization", "coefficient": coeff}],
        "hamiltonian": hamiltonian_block(gamma),
        "entropy": {"type": "total-entropy"},
    }


def riemann_config(name: str, cells: int = 400, coefficient: str = "entropy-viscosity",
                   cfl: float = 0.3, limiter: str | None = None) -> dict:
    """Run config for the 1D problem ``name`` from ``tools/riemann/problems.toml`` or
    ``problems-general.toml`` (its equation of state, initial condition and boundaries).

    ``limiter`` (such as ``minbee``) sets ``coefficient.limiter`` of the viscous regularization.
    """
    sol = riemann.load(name)
    a, b = sol.domain
    bl, br = sol.boundaries
    bnd = {"default": bl} if bl == br else {"x-low": bl, "x-high": br}
    return {
        "mesh": {"dim": 1, "cells": [int(cells)], "lengths": [b - a], "origin": [a], "periodic": False,
                 "boundaries": bnd, "grid_mapping": "twisted-on-primal"},
        "model": _model(sol.eos_block, coefficient, limiter),
        "initial-conditions": _plain(sol.ic),
        "timestepping": {"method": "ssprk3", "cfl": float(cfl), "final_time": sol.t},
        "output": {"directory": f"runs/riemann-{name}" + (f"-{limiter}" if limiter else ""), "stats_every": 50},
    }


#: Entropy waves (uniform pressure and velocity, exact for any equation of state) for each non-ideal
#: equation of state: (eos block, rho0, p0, amplitude, velocity) on the periodic unit interval.
EOS_ENTROPY_WAVES: dict[str, tuple[dict, float, float, float, float]] = {
    "stiffened-gas": ({"type": "stiffened-gas", "gamma": 4.4, "p_inf": 6e8, "cv": 1816.0}, 1000.0, 1e5, 0.2, 100.0),
    "van-der-waals": ({"type": "van-der-waals", "a": 1.0, "b": 0.075, "gamma": 1.4}, 1.0, 5.0, 0.2, 1.0),
    "jwl": ({"type": "jwl", "A": 1.0, "B": -1.0, "R1": 2.0, "R2": 1.0, "omega": 1.0, "rho0": 1.0}, 1.0, 1.0, 0.2, 1.0),
    "mie-gruneisen": ({"type": "mie-gruneisen", "rho0": 2790.0, "c0": 5330.0, "s": 1.34, "Gamma0": 2.0, "cv": 900.0},
                      3500.0, 1e11, 0.1, 1e4),
}


def eos_entropy_wave_config(kind: str, cells: int = 64, cfl: float = 0.4) -> dict:
    """Run config for the entropy wave of :data:`EOS_ENTROPY_WAVES` ``kind`` (one period, no metric bracket)."""
    block, rho0, p0, amp, vel = EOS_ENTROPY_WAVES[kind]
    return {
        "mesh": {"dim": 1, "cells": [int(cells)], "lengths": [1.0], "periodic": True,
                 "grid_mapping": "twisted-on-primal"},
        "model": {"poisson_brackets": [{"type": "lie-poisson", "transport": {"reconstruction": "centered"}}],
                  "hamiltonian": hamiltonian_block(block), "entropy": {"type": "total-entropy"}},
        "initial-conditions": {"name": "entropy-wave",
                               "params": {"rho0": rho0, "p0": p0, "amplitude": amp, "velocity": [vel],
                                          "wavenumber": [1]}},
        "timestepping": {"method": "ssprk3", "cfl": float(cfl), "final_time": 1.0 / vel},
        "output": {"directory": f"runs/eos-entropy-wave-{kind}", "stats_every": 20},
    }


#: The verification study of the ideal-gas problems of ``problems-general.toml``.
EXTENDED_STUDY = "euler-riemann-extended"
#: The verification study of the problems of ``problems-general.toml`` with other equations of state.
EOS_STUDY = "euler-riemann-eos"


def riemann_sweep(names: Sequence[str], coefficients: Sequence[str] = ("wavespeed", "entropy-viscosity"),
                  cells: Sequence[int] = (20, 50, 100, 200, 400)) -> dict:
    """A verification sweep spec running each problem in ``names`` with the generated Riemann config
    (template ``riemann-sod.yaml``; each variant sets the problem's mesh, equation of state, initial
    condition and final time)."""
    variants = {}
    for name in names:
        cfg = riemann_config(name)
        variants[name] = {
            "mesh.lengths": cfg["mesh"]["lengths"], "mesh.origin": cfg["mesh"]["origin"],
            "mesh.boundaries": cfg["mesh"]["boundaries"], "model.hamiltonian": cfg["model"]["hamiltonian"],
            "initial-conditions": cfg["initial-conditions"],
            "timestepping.final_time": cfg["timestepping"]["final_time"],
        }
    return {
        "template": "../../configs/compressible-euler/riemann-sod.yaml",
        "run_name_template": "{variant}__{model.metric_brackets.0.coefficient.type}__n{mesh.cells.0}",
        "variants": variants,
        "parameters": {"model.metric_brackets.0.coefficient.type": list(coefficients)},
        "tied_parameter_sets": [{"mesh.cells": [int(n)]} for n in cells],
        "fixed": {"output.stats_every": 1000},
    }


#: The verification study of every 1D problem with Gibbs-Duhem face values on every face, the
#: Guermond-Popov target and the convex limiter.
CONSERVATIVE_STUDY = "euler-riemann-conservative"
#: The same study with upwinding inside the Lie-Poisson bracket on expanding faces.
EXPANDING_STUDY = "euler-riemann-expanding-faces"
#: The conservative study with the energy-conserving step (three limited sweeps) in place of SSPRK3.
ENERGY_CONSERVING_STUDY = "euler-riemann-energy-conserving"

#: The time integrator of the energy-conserving examples, which is the average vector field step with the
#: entropy from each cell's energy balance and the convex limiter inside the step, in three sweeps.
ENERGY_CONSERVING_SWEEPS = {"method": "energy-conserving",
                            "energy-conserving": {"solver": "sweeps", "sweeps": 3, "quadrature_points": 5}}


def limited_sweep(expanding_faces: bool, cells: Sequence[int] = (100, 200, 400), energy_conserving: bool = False) -> dict:
    """A verification sweep spec of every 1D problem (``problems.toml`` and ``problems-general.toml``)
    with the Guermond-Popov target and the convex limiter, the high-order factor from the
    second-difference sensor or from the entropy viscosity. Template ``riemann-sod-convex-limiter.yaml``,
    with ``expanding_faces`` ``riemann-toro-2-expanding-faces.yaml``, with ``energy_conserving``
    ``riemann-toro-3-energy-conserving.yaml`` (:data:`ENERGY_CONSERVING_SWEEPS` in place of SSPRK3)."""
    if expanding_faces and energy_conserving:
        raise EulerRunError("no template with expanding faces and the energy-conserving step")
    spec = riemann_sweep(riemann.available(), cells=cells)
    stem = "riemann-toro-2-expanding-faces" if expanding_faces else "riemann-sod-convex-limiter"
    if energy_conserving:
        stem = "riemann-toro-3-energy-conserving"
    spec["template"] = f"../../configs/compressible-euler/{stem}.yaml"
    spec["parameters"] = {"model.metric_brackets.0.coefficient": [
        {"type": "wavespeed", "limiter": "second-difference"}, {"type": "entropy-viscosity"}]}
    return spec


#: The shock problems with the fourth-order bracket next to a limited second-order one.
FOURTH_ORDER_STUDY = "euler-fourth-order"
#: Two problems with fine waves behind a shock, three with jumps only.
FOURTH_ORDER_PROBLEMS = ("shu-osher", "titarev-toro", "sod", "lax", "slow-shock")


#: The generated examples that also exist with these brackets, as ``<stem>-fourth-order``.
FOURTH_ORDER_EXAMPLES = ("riemann-shu-osher", "lax-liu-3")


def fourth_order_brackets(limiter: str = "jameson") -> list[dict]:
    """The local viscosity with ``limiter`` and the fourth-order bracket."""
    return [{"type": "viscous-regularization", "coefficient": {"type": "wavespeed", "limiter": limiter}},
            {"type": "fourth-order-regularization"}]


def fourth_order_sweep(cells: Sequence[int] = (100, 200, 400)) -> dict:
    """A verification sweep spec of :data:`FOURTH_ORDER_PROBLEMS` with the ``wavespeed`` viscosity limited by
    Jameson's switch or the second-difference sensor, each alone and with the fourth-order bracket."""
    spec = riemann_sweep(FOURTH_ORDER_PROBLEMS, cells=cells)
    spec["run_name_template"] = "{variant}__{index}"
    spec["parameters"] = {"model.metric_brackets": [
        fourth_order_brackets(limiter)[:n] for limiter in ("jameson", "second-difference") for n in (1, 2)]}
    return spec


def study_problems(study: str) -> list[str]:
    """The problems of :data:`EXTENDED_STUDY` (ideal gas, ``problems-general.toml``) or :data:`EOS_STUDY`
    (other equations of state)."""
    out = []
    for name in riemann.available("general"):
        ideal = riemann.load(name).eos.type == "ideal-gas"
        if (study == EXTENDED_STUDY) == ideal:
            out.append(name)
    return out


#: The convergence study of smooth solutions with general equations of state.
EOS_SMOOTH_STUDY = "euler-eos-smooth"


def eos_smooth_sweep(cells: Sequence[int] = (32, 64, 128, 256)) -> dict:
    """A convergence sweep of the smooth exact solutions with general equations of state: the entropy
    wave of each :data:`EOS_ENTROPY_WAVES` entry and the ideal-gas simple wave (``simple-wave.yaml``),
    with centered and WENO5 transport and no metric bracket (template ``entropy-wave.yaml``)."""
    variants = {}
    for kind in EOS_ENTROPY_WAVES:
        cfg = eos_entropy_wave_config(kind)
        variants[f"entropy-wave-{kind}"] = {
            "model.hamiltonian": cfg["model"]["hamiltonian"], "initial-conditions": cfg["initial-conditions"],
            "timestepping.final_time": cfg["timestepping"]["final_time"]}
    variants["simple-wave"] = {
        "initial-conditions": {"name": "simple-wave",
                               "params": {"rho0": 1.0, "p0": 1.0, "u0": 0.0, "gamma": 1.4, "amplitude": 0.1,
                                          "wavenumber": 1}},
        "timestepping.final_time": 0.6}
    return {
        "template": "../../configs/compressible-euler/entropy-wave.yaml",
        "run_name_template": "{variant}__{model.poisson_brackets.0.transport.reconstruction}__n{mesh.cells.0}",
        "variants": variants,
        "parameters": {"model.poisson_brackets.0.transport.reconstruction": ["centered", "weno5"]},
        "tied_parameter_sets": [{"mesh.cells": [int(n)]} for n in cells],
        "fixed": {"output.stats_every": 1000},
    }


def write_studies(directory: str | os.PathLike) -> list[Path]:
    """Write the generated sweep specs (:data:`EXTENDED_STUDY`, :data:`EOS_STUDY`, :data:`EOS_SMOOTH_STUDY`,
    :data:`CONSERVATIVE_STUDY`, :data:`EXPANDING_STUDY`, :data:`ENERGY_CONSERVING_STUDY`; regenerate rather than
    edit)."""
    tail = "# Generated by `python -m gemina_workflows.euler studies`; regenerate rather than edit.\n"
    heads = {
        EXTENDED_STUDY: ("# L1 errors against the reference solutions of the ideal-gas problems of\n"
                         "# tools/riemann/problems-general.toml, with both viscosity coefficients.\n",
                         riemann_sweep(study_problems(EXTENDED_STUDY))),
        EOS_STUDY: ("# L1 errors against the reference solutions of the problems of tools/riemann/problems-general.toml\n"
                    "# with non-ideal equations of state, with both viscosity coefficients.\n",
                    riemann_sweep(study_problems(EOS_STUDY))),
        EOS_SMOOTH_STUDY: ("# Convergence on smooth exact solutions with non-ideal equations of state (entropy waves)\n"
                           "# and on the ideal-gas simple wave, centered and WENO5 transport, no metric bracket.\n",
                           eos_smooth_sweep()),
        CONSERVATIVE_STUDY: ("# L1 errors against the reference solutions of every 1D problem with Gibbs-Duhem face\n"
                             "# values, the Guermond-Popov target and the convex limiter; high-order factor from the\n"
                             "# second-difference sensor or the entropy viscosity.\n",
                             limited_sweep(False)),
        EXPANDING_STUDY: ("# The problems and the scheme of euler-riemann-conservative with upwinding inside the\n"
                          "# Lie-Poisson bracket on expanding faces (expanding_faces, width 0.1).\n",
                          limited_sweep(True)),
        ENERGY_CONSERVING_STUDY: ("# The problems and the scheme of euler-riemann-conservative with the energy-conserving\n"
                                  "# step (solver: sweeps, three sweeps) in place of SSPRK3.\n",
                                  limited_sweep(False, energy_conserving=True)),
        FOURTH_ORDER_STUDY: ("# L1 errors on shock problems with a limited wavespeed viscosity, alone and with the\n"
                             "# fourth-order bracket next to it (centered transport).\n",
                             fourth_order_sweep()),
    }
    paths = []
    for study, (head, spec) in heads.items():
        path = Path(directory) / f"{study}.yaml"
        dump_yaml(spec, path)
        path.write_text(head + tail + path.read_text())
        paths.append(path)
    return paths


def lax_liu_config(number: int, cells: int = 64, coefficient: str = "entropy-viscosity",
                   cfl: float = 0.3) -> dict:
    """Run config for Lax-Liu configuration ``number`` (1 to 19) on the unit square."""
    if number not in LAX_LIU:
        raise EulerRunError(f"Lax-Liu configurations are numbered 1 to 19, not {number}")
    c = LAX_LIU[number]
    quad = lambda q: dict(zip(("rho", "u", "v", "p"), c[q]))  # noqa: E731
    return {
        "mesh": {"dim": 2, "cells": [int(cells), int(cells)], "lengths": [1.0, 1.0], "periodic": False,
                 "boundaries": {"default": "transmissive"}, "grid_mapping": "twisted-on-primal"},
        "model": _model(1.4, coefficient),
        "initial-conditions": {"name": "riemann-2d",
                               "params": {"center": [0.5, 0.5], **{q: quad(q) for q in ("ne", "nw", "sw", "se")}}},
        "timestepping": {"method": "ssprk3", "cfl": float(cfl), "final_time": c["t"]},
        "output": {"directory": f"runs/lax-liu-{number}", "stats_every": 50},
    }


def boundary_problem_configs(coefficient: str = "entropy-viscosity", cfl: float = 0.3) -> dict[str, tuple[str, dict]]:
    """Run configs of the 2D/3D problems that need boundary segments or moving inflow.

    - ``double-mach-reflection``: Woodward and Colella's Mach 10 shock at 60 degrees hitting a wall
      that starts at x = 1/6, on [0, 4] x [0, 1] to t = 0.2. The bottom face is post-shock inflow left
      of the wall and a slip wall after it; the top face follows the moving shock (cfl 0.15: at 0.3 the
      240 x 60 run fails in its second step).
    - ``mach-80-jet`` and ``mach-2000-jet``: Ha et al.'s and Zhang and Shu's astrophysical jets
      (gamma 5/3): a dense jet enters through ``|y| < 0.05`` of the left face into gas at rest (cfl 0.1:
      at 0.3 the Mach 80 jet fails in its first step).
    - ``noh-2d`` and ``noh-3d``: Noh's cylindrical and spherical implosions in the quadrant (octant),
      slip walls through the centre and the exact solution as moving inflow on the outer faces.
    """
    def run(stem, mesh, gamma, ic, t, stats=50, cfl=cfl):
        return {"mesh": {**mesh, "grid_mapping": "twisted-on-primal"}, "model": _model(gamma, coefficient),
                "initial-conditions": ic,
                "timestepping": {"method": "ssprk3", "cfl": float(cfl), "final_time": t},
                "output": {"directory": f"runs/{stem}", "stats_every": stats}}

    sixth = 1.0 / 6.0
    out = {}
    out["double-mach-reflection"] = (
        "Double Mach reflection (Woodward and Colella): a Mach 10 shock at 60 degrees hits a wall from x = 1/6",
        run("double-mach-reflection",
            {"dim": 2, "cells": [240, 60], "lengths": [4.0, 1.0], "periodic": False,
             "boundaries": {"x-low": "inflow", "x-high": "transmissive",
                            "y-low": [{"type": "inflow", "x": [0.0, sixth]}, {"type": "slip-wall"}],
                            "y-high": {"type": "inflow", "moving": True}}},
            1.4, {"name": "oblique-shock", "params": {"mach": 10.0, "angle": 60.0, "point": [sixth, 0.0]}}, 0.2,
            cfl=0.15))
    for mach, (L, H, cells, u, t) in {80: (2.0, 1.0, [160, 80], 30.0, 0.07),
                                      2000: (1.0, 0.5, [160, 80], 800.0, 0.001)}.items():
        out[f"mach-{mach}-jet"] = (
            f"Mach {mach} astrophysical jet (gamma 5/3) entering through part of the left face",
            run(f"mach-{mach}-jet",
                {"dim": 2, "cells": cells, "lengths": [L, H], "origin": [0.0, -H / 2], "periodic": False,
                 "boundaries": {"default": "transmissive",
                                "x-low": [{"type": "inflow", "y": [-0.05, 0.05],
                                           "state": {"name": "uniform", "params": {"rho": 5.0, "u": u, "p": 0.4127}}},
                                          {"type": "transmissive"}]}},
                5.0 / 3.0, {"name": "uniform", "params": {"rho": 0.5, "p": 0.4127}}, t, cfl=0.1))
    for dim, cells in ((2, 64), (3, 32)):
        faces = "xyz"[:dim]
        out[f"noh-{dim}d"] = (
            f"Noh's {'cylindrical' if dim == 2 else 'spherical'} implosion with the exact solution as moving inflow",
            run(f"noh-{dim}d",
                {"dim": dim, "cells": [cells] * dim, "lengths": [1.0] * dim, "periodic": False,
                 "boundaries": {**{f"{a}-low": "slip-wall" for a in faces},
                                **{f"{a}-high": {"type": "inflow", "moving": True} for a in faces}}},
                5.0 / 3.0, {"name": "noh", "params": {"gamma": 5.0 / 3.0, "p0": 1e-6}}, 0.6))
    return out


#: File stems of :func:`boundary_problem_configs`.
BOUNDARY_PROBLEMS = ("double-mach-reflection", "mach-80-jet", "mach-2000-jet", "noh-2d", "noh-3d")


#: The entropy-variable dissipation the mapped-mesh studies compare with the viscous regularization:
#: first-order (``jump``) Rusanov dissipation in entropy variables at full strength.
ENTROPY_DISSIPATION_JUMP = {"type": "entropy-dissipation", "reconstruction": "jump", "coefficient": 1.0}


def mapped_problem_configs(coefficient: str = "entropy-viscosity", cfl: float = 0.3) -> dict[str, tuple[str, dict]]:
    """Run configs of the 2D problems on mapped meshes (``mesh.geometry``), with the viscous
    regularization (``model.metric_brackets`` holds :data:`ENTROPY_DISSIPATION_JUMP` in the studies'
    other variant).

    - ``quirk-duct``: Quirk's odd-even decoupling test: a Mach 6 shock runs along a duct of 400 x 20
      unit cells whose centre grid line (y = 10) is perturbed by +-1e-3 in alternate vertices
      (``perturbed-line`` geometry), slip walls at the sides, to t = 40.
    - ``cylinder-bow-shock``: Mach 3 flow (rho 1.4, p 1, u = 3) past a cylinder of radius 0.5 on the
      half annulus 0.5 < r < 2 facing the flow, slip wall on the cylinder, inflow on the outer
      circle, transmissive on the outflow rays, to t = 4.
    - ``polar-noh``: Noh's cylindrical implosion on the quarter annulus 0.1 < r < 1, the exact
      solution as moving inflow on both circles, slip walls on the rays (p0 = 1e-2).
    - ``polar-sedov``: Sedov's cylindrical blast (energy 1 in r < 0.1, p0 = 1e-2) on the quarter
      annulus 0.05 < r < 1.25, slip walls everywhere, to t = 1 (shock radius about 1.0).
    """
    def run(stem, mesh, gamma, ic, t, stats=50, cfl=cfl):
        return {"mesh": {**mesh, "periodic": False, "grid_mapping": "twisted-on-primal"},
                "model": _model(gamma, coefficient), "initial-conditions": ic,
                "timestepping": {"method": "ssprk3", "cfl": float(cfl), "final_time": t},
                "output": {"directory": f"runs/{stem}", "stats_every": stats}}

    out = {}
    out["quirk-duct"] = (
        "Quirk's odd-even decoupling test: a Mach 6 shock along a duct with a perturbed centre grid line",
        run("quirk-duct",
            {"dim": 2, "cells": [400, 20], "lengths": [400.0, 20.0],
             "geometry": {"type": "perturbed-line", "axis": 1, "position": 10.0, "amplitude": 1.0e-3},
             "boundaries": {"x-low": "inflow", "x-high": "transmissive", "y-low": "slip-wall", "y-high": "slip-wall"}},
            1.4, {"name": "oblique-shock", "params": {"mach": 6.0, "angle": 90.0, "point": [5.0, 0.0]}}, 40.0))
    out["cylinder-bow-shock"] = (
        "Mach 3 bow shock in front of a cylinder (half annulus facing the flow)",
        run("cylinder-bow-shock",
            {"dim": 2, "cells": [40, 80],
             "geometry": {"type": "annulus", "radii": [0.5, 2.0], "angles": [90.0, 270.0]},
             "boundaries": {"x-low": "slip-wall", "x-high": "inflow", "y-low": "transmissive", "y-high": "transmissive"}},
            1.4, {"name": "uniform", "params": {"rho": 1.4, "u": 3.0, "v": 0.0, "p": 1.0}}, 4.0))
    out["polar-noh"] = (
        "Noh's cylindrical implosion on a polar grid with the exact solution as moving inflow",
        run("polar-noh",
            {"dim": 2, "cells": [32, 32],
             "geometry": {"type": "annulus", "radii": [0.1, 1.0], "angles": [0.0, 90.0]},
             "boundaries": {"x-low": {"type": "inflow", "moving": True}, "x-high": {"type": "inflow", "moving": True},
                            "y-low": "slip-wall", "y-high": "slip-wall"}},
            5.0 / 3.0, {"name": "noh", "params": {"gamma": 5.0 / 3.0, "p0": 1e-2}}, 0.6))
    out["polar-sedov"] = (
        "Sedov's cylindrical blast wave on a polar grid",
        run("polar-sedov",
            {"dim": 2, "cells": [48, 32],
             "geometry": {"type": "annulus", "radii": [0.05, 1.25], "angles": [0.0, 90.0]},
             "boundaries": {"default": "slip-wall"}},
            1.4, {"name": "sedov", "params": {"gamma": 1.4, "energy": 1.0, "radius": 0.1, "p0": 1e-2}}, 1.0))
    return out


#: File stems of :func:`mapped_problem_configs`.
MAPPED_PROBLEMS = ("quirk-duct", "cylinder-bow-shock", "polar-noh", "polar-sedov")


def example_configs() -> dict[str, dict]:
    """The generated example configs, by file stem.

    Every 1D problem of the reference data, every Lax-Liu configuration, an entropy wave for each
    non-ideal equation of state (``eos-entropy-wave-<type>``), Sod's problem with the minbee-limited
    wavespeed viscosity (``riemann-sod-minbee``), Sod's problem with the WENO3 entropy-variable
    dissipation at half strength next to the entropy-viscosity regularization
    (``riemann-sod-entropy-dissipation``), and Sod's problem with the Guermond-Popov target, the
    second-difference sensor and the convex limiter (``riemann-sod-convex-limiter``), Toro's
    double rarefaction with that scheme and upwinding inside the Lie-Poisson bracket on expanding faces
    (``riemann-toro-2-expanding-faces``), Toro's third problem with the scheme of
    ``riemann-sod-convex-limiter`` and the energy-conserving step (``riemann-toro-3-energy-conserving``),
    the same at a CFL number of 0.8 of the current state with a subcycled low-order update
    (``riemann-toro-3-energy-conserving-large-step``), the water shock tube with the implicit
    energy-conserving step in scaled variables (``riemann-water-shock-tube-scaled``), the Shu-Osher problem and
    Lax-Liu configuration 3 with Jameson's switch and the fourth-order bracket (``riemann-shu-osher-fourth-order``,
    ``lax-liu-3-fourth-order``),
    and the 2D/3D problems of :func:`boundary_problem_configs` and :func:`mapped_problem_configs`.
    """
    out = {f"riemann-{n}": riemann_config(n) for n in riemann.available()}
    out["riemann-sod-minbee"] = riemann_config("sod", coefficient="wavespeed", limiter="minbee")
    ed = riemann_config("sod")
    ed["model"]["metric_brackets"].insert(0, {"type": "entropy-dissipation", "reconstruction": "weno3",
                                              "coefficient": 0.5})
    ed["output"]["directory"] = "runs/riemann-sod-entropy-dissipation"
    out["riemann-sod-entropy-dissipation"] = ed
    cl = riemann_config("sod", coefficient="wavespeed", limiter="second-difference")
    cl["model"]["metric_brackets"][0].update({"stress": "full", "target": "guermond-popov", "convex_limiter": True})
    cl["output"]["directory"] = "runs/riemann-sod-convex-limiter"
    out["riemann-sod-convex-limiter"] = cl
    ef = riemann_config("toro-2", coefficient="wavespeed", limiter="second-difference")
    ef["model"]["poisson_brackets"][0]["expanding_faces"] = {"width": 0.1}
    ef["model"]["metric_brackets"][0].update({"stress": "full", "target": "guermond-popov", "convex_limiter": True})
    ef["output"]["directory"] = "runs/riemann-toro-2-expanding-faces"
    out["riemann-toro-2-expanding-faces"] = ef
    ec = riemann_config("toro-3", coefficient="wavespeed", limiter="second-difference")
    ec["model"]["metric_brackets"][0].update({"stress": "full", "target": "guermond-popov", "convex_limiter": True})
    ts = ec["timestepping"]
    ec["timestepping"] = {**copy.deepcopy(ENERGY_CONSERVING_SWEEPS),
                          **{k: v for k, v in ts.items() if k != "method"}}
    ec["output"]["directory"] = "runs/riemann-toro-3-energy-conserving"
    out["riemann-toro-3-energy-conserving"] = ec
    ls = copy.deepcopy(ec)
    ls["model"]["metric_brackets"][0]["low_order_substeps"] = 4
    ls["timestepping"].update({"cfl": 0.8, "adaptive": True})
    ls["output"]["directory"] = "runs/riemann-toro-3-energy-conserving-large-step"
    out["riemann-toro-3-energy-conserving-large-step"] = ls
    sc = riemann_config("water-shock-tube", cells=200, coefficient="wavespeed")
    sc["scales"] = {"length": 1.0, "density": 1000.0, "pressure": 1.0e9}
    sc["timestepping"].update({"method": "energy-conserving",
                               "energy-conserving": {"solver": "newton", "quadrature_points": 4, "rtol": 1.0e-9,
                                                     "atol": 1.0e-8}})
    sc["output"]["directory"] = "runs/riemann-water-shock-tube-scaled"
    out["riemann-water-shock-tube-scaled"] = sc
    out.update({f"lax-liu-{n}": lax_liu_config(n) for n in sorted(LAX_LIU)})
    for stem in FOURTH_ORDER_EXAMPLES:
        fo = copy.deepcopy(out[stem])
        fo["model"]["metric_brackets"] = fourth_order_brackets()
        fo["output"]["directory"] = f"runs/{stem}-fourth-order"
        out[f"{stem}-fourth-order"] = fo
    out.update({f"eos-entropy-wave-{k}": eos_entropy_wave_config(k) for k in EOS_ENTROPY_WAVES})
    out.update({stem: cfg for stem, (_, cfg) in boundary_problem_configs().items()})
    out.update({stem: cfg for stem, (_, cfg) in mapped_problem_configs().items()})
    return out


def write_configs(directory: str | os.PathLike) -> list[Path]:
    """Write :func:`example_configs` as ``<stem>.yaml`` files with a one-line header."""
    paths = []
    for stem, cfg in example_configs().items():
        path = Path(directory) / f"{stem}.yaml"
        dump_yaml(cfg, path)
        if stem == "riemann-sod-minbee":
            what = riemann.load("sod").description + ", minbee-limited wavespeed viscosity"
        elif stem == "riemann-sod-entropy-dissipation":
            what = riemann.load("sod").description + ", WENO3 entropy-variable dissipation"
        elif stem == "riemann-sod-convex-limiter":
            what = riemann.load("sod").description + ", Guermond-Popov target with the convex limiter"
        elif stem == "riemann-toro-2-expanding-faces":
            what = (riemann.load("toro-2").description + ", Guermond-Popov target with the convex limiter and "
                    "upwinding on expanding faces")
        elif stem == "riemann-toro-3-energy-conserving":
            what = (riemann.load("toro-3").description + ", Guermond-Popov target with the convex limiter "
                    "inside the energy-conserving step")
        elif stem == "riemann-toro-3-energy-conserving-large-step":
            what = (riemann.load("toro-3").description + ", the energy-conserving step at a CFL number of 0.8 "
                    "of the current state with a subcycled low-order update")
        elif stem == "riemann-water-shock-tube-scaled":
            what = (riemann.load("water-shock-tube").description + ", an implicit energy-conserving step in scaled "
                    "variables.\n# Newton takes 2 to 9 iterations a step, without scales it does not converge. "
                    "This file and the output keep SI units")
        elif stem == "riemann-shu-osher-fourth-order":
            what = riemann.load("shu-osher").description + ", Jameson's switch and the fourth-order bracket"
        elif stem == "lax-liu-3-fourth-order":
            what = "Lax-Liu configuration 3 (2D Riemann problem), Jameson's switch and the fourth-order bracket"
        elif stem.startswith("riemann-"):
            what = riemann.load(stem[len("riemann-"):]).description
        elif stem in BOUNDARY_PROBLEMS:
            what = boundary_problem_configs()[stem][0]
        elif stem in MAPPED_PROBLEMS:
            what = mapped_problem_configs()[stem][0]
        elif stem.startswith("eos-entropy-wave-"):
            what = (f"Entropy wave (exact solution) for the equation of state "
                    f"{eos_mod.create(EOS_ENTROPY_WAVES[stem[len('eos-entropy-wave-'):]][0]).describe()}")
        else:
            what = f"Lax-Liu configuration {stem.rsplit('-', 1)[1]} (2D Riemann problem)"
        header = (f"# {what}.\n# Generated by `python -m gemina_workflows.euler configs`; "
                  "regenerate rather than edit.\n")
        path.write_text(header + path.read_text())
        paths.append(path)
    return paths


# --------------------------------------------------------------------------- reading runs


@dataclass
class EulerRun:
    """Primitive cell values of one output time of a compressible-Euler run.

    Arrays have shape ``cells`` in C order with axis 0 first (``rho[i, j]`` is cell i along x and j
    along y). ``velocity`` holds one array per axis.
    """

    path: Path
    config: dict
    time: float
    cells: tuple[int, ...]
    lengths: tuple[float, ...]
    origin: tuple[float, ...]
    gamma: float
    gas_constant: float
    rho: Any
    velocity: list
    p: Any
    eos: Any = None
    eta: Any = None
    #: Mapped meshes (``mesh.geometry``): cell centres (one array per axis), cell volumes and the
    #: vertex coordinates (shape ``cells + 1`` per axis, then the component); None on rectilinear meshes.
    centres: Any = None
    volumes: Any = None
    vertices: Any = None

    def cell_centres(self) -> list:
        """Physical cell centres, one array of shape ``cells`` per axis."""
        np, _ = _numpy()
        if self.centres is not None:
            return self.centres
        c = [np.array([(e0 + e1) / 2 for e0, e1 in zip(self.edges(a), self.edges(a)[1:])]) for a in range(len(self.cells))]
        return np.meshgrid(*c, indexing="ij")

    def cell_volumes(self):
        """Cell volumes (an array of shape ``cells``, or a number on a rectilinear mesh)."""
        if self.volumes is not None:
            return self.volumes
        return math.prod(L / n for L, n in zip(self.lengths, self.cells))

    @property
    def T(self):
        return self.eos.temperature(self.rho, self.eta)

    @property
    def e(self):
        """Specific internal energy e(rho, eta)."""
        return self.eos.energy(self.rho, self.eta)

    @property
    def s(self):
        """Specific entropy (the model's entropy density over the density)."""
        return self.eta

    def field(self, name: str):
        """``rho``, ``p``, ``T``, ``e`` (specific internal energy), ``s`` (specific entropy) or a velocity
        component ``u``, ``v``, ``w``."""
        if name in ("u", "v", "w"):
            axis = "uvw".index(name)
            if axis >= len(self.velocity):
                raise EulerRunError(f"{self.path}: no velocity component '{name}' in {len(self.cells)}D")
            return self.velocity[axis]
        if name in ("rho", "p", "T", "e", "s"):
            return getattr(self, name)
        raise EulerRunError(f"unknown field '{name}' (rho, u, v, w, p, T, e, s)")

    def edges(self, axis: int = 0) -> list[float]:
        n, L, o = self.cells[axis], self.lengths[axis], self.origin[axis]
        return [o + L * i / n for i in range(n + 1)]


def _numpy():
    try:
        import h5py
        import numpy as np
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise EulerRunError(f"reading runs needs numpy and h5py ({exc})") from None
    return np, h5py


def read_run(run: str | os.PathLike, index: int = -1) -> EulerRun:
    """Primitive fields at output ``index`` (default the last) of the run directory ``run``."""
    np, h5py = _numpy()
    run = Path(run)
    cfg_path = run / "run.yaml"
    if not cfg_path.is_file() or not (run / "fields.h5").is_file():
        raise EulerRunError(f"{run}: needs run.yaml and fields.h5 (is output.fields_every set?)")
    cfg = load_yaml(cfg_path)
    ham = (cfg.get("model") or {}).get("hamiltonian") or {}
    if ham.get("type") != "compressible-euler":
        raise EulerRunError(f"{run}: model.hamiltonian.type is '{ham.get('type')}', not compressible-euler")
    gas_eos = eos_mod.from_hamiltonian(ham)
    gamma = float(getattr(gas_eos, "gamma", math.nan)) if gas_eos.type == "ideal-gas" else math.nan
    gas = float(getattr(gas_eos, "R", math.nan)) if gas_eos.type == "ideal-gas" else math.nan
    geometry = (cfg.get("mesh") or {}).get("geometry") or "rectilinear"
    gtype = geometry if isinstance(geometry, str) else geometry.get("type", "rectilinear")
    centres = vertices = None
    with h5py.File(run / "fields.h5", "r") as f:
        attrs = f["meshes/mesh"].attrs
        if gtype != "rectilinear":
            # Stored last axis first, then the component: put axis 0 first.
            el = np.asarray(f["meshes/mesh/coordinates/element"][()], dtype=float)
            vx = np.asarray(f["meshes/mesh/coordinates/vertex"][()], dtype=float)
            nd = el.ndim - 1
            perm = tuple(reversed(range(nd))) + (nd,)
            el, vertices = np.transpose(el, perm), np.transpose(vx, perm)
            centres = [el[..., a] for a in range(nd)]
        cells = tuple(int(c) for c in np.atleast_1d(attrs["cells"]))
        lengths = tuple(float(c) for c in np.atleast_1d(attrs["lengths"]))
        origin = tuple(float(c) for c in np.atleast_1d(attrs["origin"]))
        time = float(np.asarray(f["forms/rho/time"][()]).reshape(-1)[index])
        mass = np.asarray(f["forms/rho/element"][index], dtype=float)
        ent = np.asarray(f["forms/s/element"][index], dtype=float)
        mom = np.asarray(f["forms/m/element"][index], dtype=float)
    # The writer stores the last axis first (y, x); transpose to axis-0-first.
    dim = len(cells)
    mass, ent = mass.T, ent.T
    mom = np.moveaxis(mom, -1, 0) if dim > 1 else mom.reshape(1, -1)
    mom = [c.T for c in mom]
    if mass.shape != cells:
        raise EulerRunError(f"{run}: rho has shape {mass.shape}, mesh has {cells} cells")
    volume = math.prod(L / n for L, n in zip(lengths, cells))
    volumes = None
    if gtype != "rectilinear":
        volumes = mapped_volumes(geometry, cells, lengths, vertices)
        volume = volumes
    rho = mass / volume
    velocity = [m / mass for m in mom]
    eta = ent / mass
    p = gas_eos.pressure(rho, eta)
    return EulerRun(run, cfg, time, cells, lengths, origin, gamma, gas, rho, velocity, p, gas_eos, eta,
                    centres, volumes, vertices)


def mapped_volumes(geometry: dict, cells: Sequence[int], lengths: Sequence[float], vertices):
    """Cell volumes of a mapped mesh: exact for an annulus (r dr dtheta [dz]), the polygon areas of the
    vertex grid for a 2D perturbed-line mesh (straight edges), the reference volumes in 3D."""
    np, _ = _numpy()
    n = len(cells)
    gtype = geometry.get("type")
    if gtype == "annulus":
        r0, r1 = (float(v) for v in geometry["radii"])
        a0, a1 = (math.radians(float(v)) for v in geometry["angles"])
        r = np.linspace(r0, r1, cells[0] + 1)
        ring = 0.5 * (r[1:] ** 2 - r[:-1] ** 2) * (a1 - a0) / cells[1]
        shape = [cells[0]] + [1] * (n - 1)
        vol = np.broadcast_to(ring.reshape(shape), tuple(cells)).copy()
        if n == 3:
            vol *= lengths[2] / cells[2]
        return vol
    if n == 2:
        v = vertices
        a, b, c, d = v[:-1, :-1], v[1:, :-1], v[1:, 1:], v[:-1, 1:]

        def cross(p, q):
            return p[..., 0] * q[..., 1] - p[..., 1] * q[..., 0]
        return 0.5 * np.abs(cross(a, b) + cross(b, c) + cross(c, d) + cross(d, a))
    return np.full(tuple(cells), math.prod(L / k for L, k in zip(lengths, cells)))


# --------------------------------------------------------------------------- 1D Riemann errors


def _same(a, b, rtol: float) -> bool:
    """Recursive equality of config values, numbers to a relative tolerance."""
    if isinstance(a, dict) and isinstance(b, dict):
        return set(a) == set(b) and all(_same(a[k], b[k], rtol) for k in a)
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        return len(a) == len(b) and all(_same(x, y, rtol) for x, y in zip(a, b))
    if isinstance(a, (int, float)) and isinstance(b, (int, float)) and not isinstance(a, bool):
        return abs(float(a) - float(b)) <= rtol * max(1.0, abs(float(b)))
    return a == b


def _ic_key(ic: dict) -> dict:
    """An initial-conditions block with the defaults of the riemann states filled in."""
    ic = _plain(ic)
    params = ic.get("params") or {}
    if ic.get("name") == "riemann":
        params.pop("axis", None)
        for side in ("left", "right"):
            if side in params:
                params[side] = {"rho": params[side].get("rho"), "u": params[side].get("u", 0.0),
                                "p": params[side].get("p")}
    elif ic.get("name") == "piecewise":
        params.pop("axis", None)
        params["states"] = [{"u": 0.0, **st} for st in params.get("states", [])]
    return {"name": ic.get("name"), "params": params}


def match_riemann_problem(cfg: dict, rtol: float = 1e-12) -> str | None:
    """Name of the reference problem whose equation of state, initial condition (and final time, if
    set) the run config ``cfg`` uses."""
    ic = cfg.get("initial-conditions") or {}
    if ic.get("name") not in ("riemann", "piecewise") or int((ic.get("params") or {}).get("axis", 0)) != 0:
        return None
    try:
        run_eos = eos_mod.canonical(((cfg.get("model") or {}).get("hamiltonian") or {}))
    except eos_mod.EosError:
        return None
    final = (cfg.get("timestepping") or {}).get("final_time")
    key = _ic_key(ic)
    for name in riemann.available():
        sol = riemann.load(name)
        if final is not None and not _same(final, sol.t, rtol):
            continue
        if not _same(run_eos, eos_mod.canonical(sol.eos_block), rtol):
            continue
        if _same(key, _ic_key(sol.ic), rtol):
            return name
    return None


def riemann_errors(run: str | os.PathLike, problem: str | None = None,
                   fields: Sequence[str] = ("rho", "u", "p")) -> dict[str, float]:
    """L1 errors of the final output of a 1D run against the exact cell averages of ``problem``.

    ``problem`` defaults to the reference problem whose data the run's config uses. The run must end
    at the problem's output time and cover its domain.
    """
    r = read_run(run)
    if len(r.cells) != 1:
        raise EulerRunError(f"{r.path}: 1D Riemann errors need a 1D run, not {len(r.cells)}D")
    name = problem or match_riemann_problem(r.config)
    if name is None:
        raise EulerRunError(f"{r.path}: initial conditions match no problem in tools/riemann/problems.toml")
    sol = riemann.load(name)
    if abs(r.time - sol.t) > 1e-9 * max(1.0, sol.t):
        raise EulerRunError(f"{r.path}: run ends at t = {r.time}, problem '{name}' at t = {sol.t}")
    if not _same(eos_mod.canonical(r.eos.block), eos_mod.canonical(sol.eos_block), 1e-12):
        raise EulerRunError(f"{r.path}: equation of state {r.eos.describe()}, problem '{name}' has "
                            f"{sol.eos.describe()}")
    edges = r.edges()
    if abs(edges[0] - sol.domain[0]) > 1e-12 or abs(edges[-1] - sol.domain[1]) > 1e-12:
        raise EulerRunError(f"{r.path}: mesh covers [{edges[0]}, {edges[-1]}], problem '{name}' {list(sol.domain)}")
    exact = sol.cell_averages(edges)
    out = {}
    for k in fields:
        vals = r.field(k)
        out[k] = sum(abs(float(v) - e) * (b - a) for v, e, a, b in zip(vals, exact[k], edges, edges[1:]))
    return out


# --------------------------------------------------------------------------- smooth exact solutions


def _per_axis(params: dict, key: str, n: int, default: list[float]) -> list[float]:
    v = params.get(key, default)
    return [float(x) for x in (v if isinstance(v, list) else [v] * n)]


def exact_solution(run: EulerRun) -> dict | None:
    """Exact cell-centre values (rho, u, v, p) of the run's initial conditions at the run's time.

    Covers the ``entropy-wave`` (any equation of state), ``simple-wave``, ``isentropic-vortex``,
    ``uniform`` and ``noh`` initial conditions (the same formulas as the C++ ones); None for initial
    conditions without a closed-form solution.
    """
    np, _ = _numpy()
    ic = run.config.get("initial-conditions") or {}
    params, name, n, t = ic.get("params") or {}, ic.get("name"), len(run.cells), run.time
    X = run.cell_centres()
    o, L = run.origin, run.lengths
    if name == "entropy-wave":
        rho0, p0 = float(params.get("rho0", 1.0)), float(params.get("p0", 1.0))
        A = float(params.get("amplitude", 0.2))
        u = _per_axis(params, "velocity", n, [1.0] + [0.0] * (n - 1))
        k = _per_axis(params, "wavenumber", n, [1.0] + [0.0] * (n - 1))
        phase = 2 * math.pi * sum(k[a] * (X[a] - o[a] - u[a] * t) / L[a] for a in range(n))
        out = {"rho": rho0 * (1 + A * np.sin(phase)), "p": p0 + 0 * phase}
        for a in range(n):
            out["uvw"[a]] = u[a] + 0 * phase
        return out
    if name == "simple-wave":
        axis = int(params.get("axis", 0))
        rho0, p0, u0 = float(params.get("rho0", 1.0)), float(params.get("p0", 1.0)), float(params.get("u0", 0.0))
        gamma, A = float(params.get("gamma", 1.4)), float(params.get("amplitude", 0.1))
        kk = 2 * math.pi * int(params.get("wavenumber", 1)) / L[axis]
        c0 = math.sqrt(gamma * p0 / rho0)
        lam0, a = u0 + c0, 0.5 * (gamma + 1) * A
        x = X[axis]
        xi = x - lam0 * t
        for _ in range(100):
            th = kk * (xi - o[axis])
            step = (xi + (lam0 + a * np.sin(th)) * t - x) / (1 + a * kk * np.cos(th) * t)
            xi = xi - step
            if np.max(np.abs(step)) < 1e-15 * (np.max(np.abs(xi)) + L[axis]):
                break
        S = np.sin(kk * (xi - o[axis]))
        c = c0 + 0.5 * (gamma - 1) * A * S
        rho = rho0 * (c / c0) ** (2 / (gamma - 1))
        out = {"rho": rho, "p": p0 * (rho / rho0) ** gamma}
        for b in range(n):
            out["uvw"[b]] = u0 + A * S if b == axis else 0 * S
        return out
    if name == "isentropic-vortex":
        gamma, beta = float(params.get("gamma", 1.4)), float(params.get("beta", 5.0))
        c = _per_axis(params, "center", 2, [o[0] + 0.5 * L[0], o[1] + 0.5 * L[1]])
        u = _per_axis(params, "velocity", 2, [1.0, 1.0])
        d = []
        for a in range(2):
            r = X[a] - c[a] - u[a] * t
            d.append(r - L[a] * np.round(r / L[a]))
        r2 = d[0] ** 2 + d[1] ** 2
        rho = (1 - (gamma - 1) * beta ** 2 / (8 * gamma * math.pi ** 2) * np.exp(1 - r2)) ** (1 / (gamma - 1))
        e = beta / (2 * math.pi) * np.exp(0.5 * (1 - r2))
        return {"rho": rho, "u": u[0] - e * d[1], "v": u[1] + e * d[0], "p": rho ** gamma}
    if name == "uniform":
        out = {"rho": float(params["rho"]) + 0 * X[0], "p": float(params["p"]) + 0 * X[0]}
        for a in range(n):
            out["uvw"[a]] = float(params.get("uvw"[a], 0.0)) + 0 * X[0]
        return out
    if name == "noh":
        gamma = float(params.get("gamma", 5.0 / 3.0))
        rho0, p0, w = float(params.get("rho0", 1.0)), float(params.get("p0", 1e-6)), float(params.get("speed", 1.0))
        c = _per_axis(params, "center", n, [0.0] * n)
        d = [X[a] - c[a] for a in range(n)]
        r = np.sqrt(sum(x * x for x in d))
        inside = (r < 0.5 * (gamma - 1) * w * t) if t > 0 else np.zeros_like(r, dtype=bool)
        rho_in = rho0 * ((gamma + 1) / (gamma - 1)) ** n
        with np.errstate(divide="ignore", invalid="ignore"):
            rho_out = np.where(r > 0, rho0 * (1 + w * t / np.where(r > 0, r, 1)) ** (n - 1), rho0)
            out = {"rho": np.where(inside, rho_in, rho_out),
                   "p": np.where(inside, 0.5 * (gamma - 1) * rho_in * w * w, p0 * (rho_out / rho0) ** gamma)}
            for a in range(n):
                out["uvw"[a]] = np.where(inside | (r == 0), 0.0, -w * d[a] / np.where(r > 0, r, 1))
        return out
    return None


def exact_errors(run: str | os.PathLike) -> dict[str, float]:
    """L1 errors (the sum of ``abs(run - exact)`` times the cell volume) of the final output against :func:`exact_solution`."""
    np, _ = _numpy()
    r = read_run(run)
    ex = exact_solution(r)
    if ex is None:
        name = (r.config.get("initial-conditions") or {}).get("name")
        raise EulerRunError(f"{r.path}: no exact solution for initial conditions '{name}'")
    volume = r.cell_volumes()
    return {k: float((np.abs(r.field(k) - v) * volume).sum()) for k, v in ex.items()}


# --------------------------------------------------------------------------- references


def block_average(array, cells: Sequence[int]):
    """Average ``array`` over equal blocks so that it has shape ``cells``."""
    np, _ = _numpy()
    a = np.asarray(array, dtype=float)
    shape = []
    for n_fine, n in zip(a.shape, cells):
        if n_fine % n:
            raise EulerRunError(f"cannot average {n_fine} cells down to {n}")
        shape += [n, n_fine // n]
    a = a.reshape(shape)
    return a.mean(axis=tuple(range(1, 2 * len(cells), 2)))


def write_reference(run: str | os.PathLike, out: str | os.PathLike, cells: int | Sequence[int]) -> Path:
    """Store the final output of ``run`` averaged down to ``cells`` as a compressed ``.npz`` file.

    The file holds the fields of :data:`PRIMITIVES` that exist, the time, mesh and the source run's
    resolution. Density and momentum are averaged as conserved quantities; velocity is momentum over
    density on the coarse mesh; pressure is averaged directly.
    """
    np, _ = _numpy()
    r = read_run(run)
    cells = (int(cells),) * len(r.cells) if isinstance(cells, (int, float)) else tuple(int(c) for c in cells)
    rho = block_average(r.rho, cells)
    data = {"rho": rho, "p": block_average(r.p, cells)}
    for k, u in zip("uvw", r.velocity):
        data[k] = block_average(r.rho * u, cells) / rho
    out = Path(out)
    out.parent.mkdir(parents=True, exist_ok=True)
    np.savez_compressed(out, time=r.time, cells=np.array(cells), lengths=np.array(r.lengths),
                        origin=np.array(r.origin), source_cells=np.array(r.cells), **data)
    return out


def compare(run: str | os.PathLike, reference: str | os.PathLike,
            fields: Sequence[str] | None = None) -> dict[str, float]:
    """L1 differences (the sum of ``abs(run - ref)`` times the cell volume) between a run's final output and a reference."""
    np, _ = _numpy()
    r = read_run(run)
    with np.load(reference) as ref:
        if tuple(int(c) for c in ref["cells"]) != r.cells:
            raise EulerRunError(f"{r.path}: {r.cells} cells, reference {reference} has {tuple(ref['cells'])}")
        if abs(float(ref["time"]) - r.time) > 1e-9 * max(1.0, r.time):
            raise EulerRunError(f"{r.path}: run ends at t = {r.time}, reference at t = {float(ref['time'])}")
        names = [k for k in PRIMITIVES if k in ref.files] if fields is None else list(fields)
        volume = math.prod(L / n for L, n in zip(r.lengths, r.cells))
        return {k: float(np.abs(r.field(k) - ref[k]).sum() * volume) for k in names}


# --------------------------------------------------------------------------- command line


def _limits(specs: Sequence[str]) -> dict[str, float]:
    out = {}
    for s in specs:
        k, sep, v = s.partition("=")
        if not sep:
            raise EulerRunError(f"--max takes FIELD=VALUE, not '{s}'")
        out[k] = float(v)
    return out


def _report(errors: dict[str, float], limits: dict[str, float]) -> int:
    ok = True
    for k, e in errors.items():
        line = f"{k}: L1 {e:.6e}"
        if k in limits:
            good = math.isfinite(e) and e <= limits[k]
            line += f" (limit {limits[k]:.3e}) {'ok' if good else 'FAIL'}"
            ok &= good
        print(line)
    missing = set(limits) - set(errors)
    for k in sorted(missing):
        print(f"{k}: no such field", file=sys.stderr)
    return 0 if ok and not missing else 1


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m gemina_workflows.euler", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="command", required=True)
    c = sub.add_parser("configs", help="write the Riemann and Lax-Liu example configs")
    c.add_argument("-o", "--output", default="configs/compressible-euler", help="directory (default %(default)s)")
    e = sub.add_parser("error", help="L1 errors against the exact solution (1D Riemann problems, smooth waves)")
    e.add_argument("run", help="run directory (with run.yaml and fields.h5)")
    e.add_argument("--problem", help="problem name (default: matched from the run's config)")
    e.add_argument("--max", action="append", default=[], metavar="FIELD=VALUE", help="fail above this error")
    r = sub.add_parser("reference", help="average a fine run down to a coarse reference (.npz)")
    r.add_argument("run")
    r.add_argument("--cells", type=int, required=True, help="coarse cells per axis")
    r.add_argument("-o", "--output", required=True)
    m = sub.add_parser("compare", help="L1 differences between a run and a stored reference")
    m.add_argument("run")
    m.add_argument("--reference", required=True, help=".npz file written by 'reference'")
    m.add_argument("--max", action="append", default=[], metavar="FIELD=VALUE", help="fail above this difference")
    s = sub.add_parser("studies", help="write the generated verification sweeps of the 1D problems")
    s.add_argument("-o", "--output", default="workflows/verification", help="directory (default %(default)s)")
    args = p.parse_args(argv)
    try:
        if args.command == "studies":
            for path in write_studies(args.output):
                print(path)
            return 0
        if args.command == "configs":
            for path in write_configs(args.output):
                print(path)
            return 0
        if args.command == "error":
            ic = (load_yaml(Path(args.run) / "run.yaml").get("initial-conditions") or {}).get("name") \
                if (Path(args.run) / "run.yaml").is_file() else None
            if ic in ("entropy-wave", "isentropic-vortex") and not args.problem:
                return _report(exact_errors(args.run), _limits(args.max))
            return _report(riemann_errors(args.run, args.problem), _limits(args.max))
        if args.command == "reference":
            print(write_reference(args.run, args.output, args.cells))
            return 0
        return _report(compare(args.run, args.reference), _limits(args.max))
    except (EulerRunError, riemann.RiemannDataError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2


if __name__ == "__main__":
    sys.exit(main())
