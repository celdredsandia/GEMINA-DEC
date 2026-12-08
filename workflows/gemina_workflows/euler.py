"""Compressible Euler runs: primitive fields, Riemann problem configs and errors, Lax-Liu references.

A run of the ``compressible-euler`` Hamiltonian stores the twisted top forms ``rho`` (mass) and ``s``
(entropy) and the momentum ``m`` (one component per axis, each the momentum density times the cell
volume). :func:`read_run` turns one output time into primitive cell values (density, velocity,
pressure, temperature) with the run's own ``gamma`` and ``gas_constant``.

One-dimensional Riemann problems come from ``tools/riemann/problems.toml`` through
:mod:`gemina_workflows.riemann`; :func:`riemann_config` writes a run config for one of them and
:func:`riemann_errors` measures the L1 errors of a run against the exact cell averages.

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
import math
import os
import sys
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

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


def _model(gamma: float, coefficient: str, limiter: str | None = None) -> dict:
    coeff = {"type": coefficient} | ({"limiter": limiter} if limiter else {})
    return {
        "poisson_brackets": [{"type": "lie-poisson", "transport": {"reconstruction": "centered"},
                              "face_means": "gibbs-duhem"}],
        "metric_brackets": [{"type": "viscous-regularization", "coefficient": coeff}],
        "hamiltonian": {"type": "compressible-euler", "gamma": float(gamma)},
        "entropy": {"type": "total-entropy"},
    }


def riemann_config(name: str, cells: int = 400, coefficient: str = "entropy-viscosity",
                   cfl: float = 0.3, limiter: str | None = None) -> dict:
    """Run config for the 1D Riemann problem ``name`` from ``tools/riemann/problems.toml``.

    ``limiter`` (such as ``minbee``) sets ``coefficient.limiter`` of the viscous regularization.
    """
    sol = riemann.load(name)
    a, b = sol.domain
    state = lambda s: {"rho": s.rho, "u": s.u, "p": s.p}  # noqa: E731
    return {
        "mesh": {"dim": 1, "cells": [int(cells)], "lengths": [b - a], "origin": [a], "periodic": False,
                 "boundaries": {"default": "transmissive"}, "grid_mapping": "twisted-on-primal"},
        "model": _model(sol.gamma, coefficient, limiter),
        "initial-conditions": {"name": "riemann",
                               "params": {"x0": sol.x0, "left": state(sol.left), "right": state(sol.right)}},
        "timestepping": {"method": "ssprk3", "cfl": float(cfl), "final_time": sol.t},
        "output": {"directory": f"runs/riemann-{name}" + (f"-{limiter}" if limiter else ""), "stats_every": 50},
    }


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


def example_configs() -> dict[str, dict]:
    """The generated example configs, by file stem.

    Every 1D Riemann problem and Lax-Liu configuration, Sod's problem with the minbee-limited
    wavespeed viscosity (``riemann-sod-minbee``), Sod's problem with the WENO3 entropy-variable
    dissipation at half strength next to the entropy-viscosity regularization
    (``riemann-sod-entropy-dissipation``), and Sod's problem with the Guermond-Popov target, the
    second-difference sensor and the convex limiter (``riemann-sod-convex-limiter``).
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
    out.update({f"lax-liu-{n}": lax_liu_config(n) for n in sorted(LAX_LIU)})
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
        elif stem.startswith("riemann-"):
            what = riemann.load(stem[len("riemann-"):]).description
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

    @property
    def T(self):
        return self.p / (self.rho * self.gas_constant)

    @property
    def e(self):
        """Specific internal energy ``c_v T``."""
        return self.T * self.gas_constant / (self.gamma - 1.0)

    @property
    def s(self):
        """Specific entropy ``c_v ln(p / rho^gamma)`` (the model's entropy density over the density)."""
        np, _ = _numpy()
        return self.gas_constant / (self.gamma - 1.0) * np.log(self.p / self.rho ** self.gamma)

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
    gamma = float(ham.get("gamma", 1.4))
    gas = float(ham.get("gas_constant", 1.0))
    with h5py.File(run / "fields.h5", "r") as f:
        attrs = f["meshes/mesh"].attrs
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
    cv = gas / (gamma - 1.0)
    rho = mass / volume
    velocity = [m / mass for m in mom]
    p = rho ** gamma * np.exp(ent / (mass * cv))
    return EulerRun(run, cfg, time, cells, lengths, origin, gamma, gas, rho, velocity, p)


# --------------------------------------------------------------------------- 1D Riemann errors


def match_riemann_problem(cfg: dict, rtol: float = 1e-12) -> str | None:
    """Name of the reference problem whose data (and final time, if set) the run config ``cfg`` uses."""
    ic = cfg.get("initial-conditions") or {}
    if ic.get("name") != "riemann" or int((ic.get("params") or {}).get("axis", 0)) != 0:
        return None
    params = ic["params"]
    gamma = float(((cfg.get("model") or {}).get("hamiltonian") or {}).get("gamma", 1.4))
    final = (cfg.get("timestepping") or {}).get("final_time")
    close = lambda a, b: abs(float(a) - float(b)) <= rtol * max(1.0, abs(float(b)))  # noqa: E731
    for name in riemann.available():
        sol = riemann.load(name)
        if not (close(gamma, sol.gamma) and close(params.get("x0", math.nan), sol.x0)):
            continue
        if final is not None and not close(final, sol.t):
            continue
        ok = all(close(params[side].get(k, 0.0), getattr(getattr(sol, side), k))
                 for side in ("left", "right") for k in ("rho", "u", "p"))
        if ok:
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
    if abs(r.gamma - sol.gamma) > 1e-12:
        raise EulerRunError(f"{r.path}: gamma = {r.gamma}, problem '{name}' has {sol.gamma}")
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

    Covers the ``entropy-wave`` and ``isentropic-vortex`` initial conditions (the same formulas as
    the C++ ones); None for initial conditions without a closed-form solution.
    """
    np, _ = _numpy()
    ic = run.config.get("initial-conditions") or {}
    params, name, n, t = ic.get("params") or {}, ic.get("name"), len(run.cells), run.time
    centres = [np.array([(e0 + e1) / 2 for e0, e1 in zip(run.edges(a), run.edges(a)[1:])]) for a in range(n)]
    X = np.meshgrid(*centres, indexing="ij")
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
    return None


def exact_errors(run: str | os.PathLike) -> dict[str, float]:
    """L1 errors (the sum of ``abs(run - exact)`` times the cell volume) of the final output against :func:`exact_solution`."""
    np, _ = _numpy()
    r = read_run(run)
    ex = exact_solution(r)
    if ex is None:
        name = (r.config.get("initial-conditions") or {}).get("name")
        raise EulerRunError(f"{r.path}: no exact solution for initial conditions '{name}'")
    volume = math.prod(L / n for L, n in zip(r.lengths, r.cells))
    return {k: float(np.abs(r.field(k) - v).sum() * volume) for k, v in ex.items()}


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
    args = p.parse_args(argv)
    try:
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
