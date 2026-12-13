"""1D Euler problems with a general equation of state or without an exact solution.

The problems are listed in ``tools/riemann/problems-general.toml``; ``tools/riemann/generate_general.py``
writes one reference file per problem into ``data/riemann_1d_general/``. Each file starts with ``# key =
value`` lines (the equation of state and the initial condition as one-line JSON) and holds the solution
at the output time: point values at 1000 cell centres for an exact problem, cell averages of a
fine-grid run for a numerical one.

:func:`load_file` returns a :class:`GeneralSolution`, which evaluates exact problems anywhere (it
re-solves the Riemann problem with :mod:`gemina_workflows.riemann_exact`) and averages the stored
profile of numerical ones over arbitrary cells. Use it through :func:`gemina_workflows.riemann.load`.
"""

from __future__ import annotations

import csv
import json
import math
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

from . import eos as eos_mod
from .riemann_exact import ExactRiemann, Primitive

DATA_DIR = Path(__file__).resolve().parent / "data" / "riemann_1d_general"
REPO = Path(__file__).resolve().parents[2]
PROBLEMS = REPO / "tools" / "riemann" / "problems-general.toml"
FIELDS = ("rho", "u", "p", "e")


@dataclass
class GeneralSolution:
    """One problem and its reference solution (exact or tabulated)."""

    name: str
    description: str
    kind: str
    eos_block: dict
    domain: tuple[float, float]
    t: float
    boundaries: tuple[str, str]
    ic: dict
    meta: dict = field(default_factory=dict, repr=False)
    profile: dict[str, list[float]] = field(default_factory=dict, repr=False)

    def __post_init__(self):
        self.eos = eos_mod.create(self.eos_block)
        self._exact = None
        if self.kind == "exact":
            p = self.ic["params"]
            st = lambda s: (float(s["rho"]), float(s.get("u", 0.0)), float(s["p"]))  # noqa: E731
            self._exact = ExactRiemann(self.eos, st(p["left"]), st(p["right"]), float(p["x0"]))

    # ------------------------------------------------------------------ problem data
    @property
    def x0(self) -> float:
        return float(self.ic["params"].get("x0", math.nan)) if self.ic["name"] == "riemann" else math.nan

    @property
    def left(self) -> Primitive | None:
        return self._exact.left if self._exact else None

    @property
    def right(self) -> Primitive | None:
        return self._exact.right if self._exact else None

    @property
    def gamma(self) -> float:
        """The ratio of specific heats of an ideal gas (NaN for other equations of state)."""
        return float(self.eos.gamma) if self.eos.type == "ideal-gas" else math.nan

    @property
    def exact(self) -> ExactRiemann | None:
        return self._exact

    # ------------------------------------------------------------------ evaluation
    def _check_time(self, t: float | None) -> float:
        t = self.t if t is None else t
        if self._exact is None and abs(t - self.t) > 1e-12 * max(1.0, self.t):
            raise ValueError(f"{self.name}: the numerical reference exists at t = {self.t} only")
        return t

    def sample(self, x: Sequence[float], t: float | None = None) -> dict[str, list[float]]:
        """Point values (keys rho, u, p, e, m, E); a numerical reference gives the containing cell's average."""
        t = self._check_time(t)
        if self._exact is not None:
            return self._exact.sample(x, t)
        xs = self.profile["x"]
        a, b = self.domain
        n = len(xs)
        out: dict[str, list[float]] = {k: [] for k in ("rho", "u", "p", "e", "m", "E")}
        for xi in x:
            i = min(max(int((xi - a) / (b - a) * n), 0), n - 1)
            rho, u, p, e = (self.profile[k][i] for k in FIELDS)
            for k, v in zip(("rho", "u", "p", "e", "m", "E"), (rho, u, p, e, rho * u, rho * e + 0.5 * rho * u * u)):
                out[k].append(v)
        return out

    def cell_averages(self, edges: Sequence[float], t: float | None = None) -> dict[str, list[float]]:
        """Averages over the cells between consecutive ``edges`` (keys rho, u, p, e, m, E)."""
        t = self._check_time(t)
        if self._exact is not None:
            # Errors of several fields on one grid ask for the same averages: keep the last few.
            key = (tuple(float(e) for e in edges), float(t))
            cache = self.__dict__.setdefault("_averages", {})
            if key not in cache:
                if len(cache) >= 8:
                    cache.pop(next(iter(cache)))
                cache[key] = self._exact.cell_averages(edges, t)
            return {k: list(v) for k, v in cache[key].items()}
        a, b = self.domain
        n = len(self.profile["x"])
        h = (b - a) / n
        vals = {k: self.profile[k] for k in FIELDS}
        vals["m"] = [r * u for r, u in zip(vals["rho"], vals["u"])]
        vals["E"] = [r * e + 0.5 * r * u * u for r, u, e in zip(vals["rho"], vals["u"], vals["e"])]
        out: dict[str, list[float]] = {k: [] for k in vals}
        for lo, hi in zip(edges, edges[1:]):
            i0 = max(int(math.floor((lo - a) / h)), 0)
            i1 = min(int(math.ceil((hi - a) / h)), n)
            tot = dict.fromkeys(vals, 0.0)
            for i in range(i0, i1):
                w = min(hi, a + (i + 1) * h) - max(lo, a + i * h)
                if w > 0:
                    for k in vals:
                        tot[k] += w * vals[k][i]
            for k in vals:
                out[k].append(tot[k] / (hi - lo))
        return out

    def l1_error(self, name: str, values: Sequence[float], edges: Sequence[float], t: float | None = None,
                 average: bool = True) -> float:
        if len(values) != len(edges) - 1:
            raise ValueError(f"{len(values)} values for {len(edges) - 1} cells")
        if average:
            ex = self.cell_averages(edges, t)[name]
        else:
            ex = self.sample([0.5 * (a + b) for a, b in zip(edges, edges[1:])], t)[name]
        return sum(abs(v - e) * (b - a) for v, e, a, b in zip(values, ex, edges, edges[1:]))

    def uniform_edges(self, cells: int) -> list[float]:
        a, b = self.domain
        return [a + (b - a) * i / cells for i in range(cells + 1)]

    def wave_positions(self, t: float | None = None) -> list[float]:
        if self._exact is None:
            return []
        return self._exact.wave_positions(self.t if t is None else t)


# --------------------------------------------------------------------------------------------- files


def _fmt(x: float) -> str:
    return repr(float(x))


def problem_ic(name: str, prob: dict) -> dict:
    """The initial-conditions block of a catalogue entry."""
    if "ic" in prob:
        return prob["ic"]
    st = lambda s: {"rho": float(s["rho"]), "u": float(s.get("u", 0.0)), "p": float(s["p"])}  # noqa: E731
    return {"name": "riemann", "params": {"x0": float(prob["x0"]), "left": st(prob["left"]),
                                          "right": st(prob["right"])}}


def solve_problem(name: str, prob: dict, progress: bool = False) -> GeneralSolution:
    """Solve a catalogue entry: exactly, or with the fine-grid reference solver."""
    for key in ("description", "kind", "eos", "domain", "t"):
        if key not in prob:
            raise ValueError(f"{name}: missing '{key}'")
    bnd = tuple(prob.get("boundaries", ("transmissive", "transmissive")))
    ic = problem_ic(name, prob)
    sol = GeneralSolution(name=name, description=prob["description"], kind=prob["kind"], eos_block=dict(prob["eos"]),
                          domain=(float(prob["domain"][0]), float(prob["domain"][1])), t=float(prob["t"]),
                          boundaries=bnd, ic=ic)
    if sol.kind == "exact":
        a, b = sol.domain
        n = int(prob.get("cells", 1000))
        x = [a + (i + 0.5) * (b - a) / n for i in range(n)]
        vals = sol.sample(x)
        sol.profile = {"x": x, **{k: vals[k] for k in FIELDS}}
        ex = sol.exact
        for side in ("left", "right"):
            hd, pk = getattr(ex, f"head_speed_{side}"), getattr(ex, side).p
            weak = not ex.vacuum and abs(ex.p_star - pk) <= 1e-9 * (abs(pk) + abs(ex.p_star))
            if not weak and not (a <= sol.x0 + hd * sol.t <= b):
                raise ValueError(f"{name}: the {side} wave leaves the domain by t = {sol.t}")
    elif sol.kind == "numerical":
        from . import reference_fv
        import numpy as np

        cells, out = int(prob.get("reference_cells", 12800)), int(prob.get("output_cells", 3200))
        run = reference_fv.solve(sol.eos, sol.domain, cells, sol.t, ic, bnd, cfl=float(prob.get("cfl", 0.4)),
                                 progress=progress)
        prim = run.primitives()
        a, b = sol.domain
        sol.profile = {"x": [a + (i + 0.5) * (b - a) / out for i in range(out)]}
        for k in FIELDS:
            sol.profile[k] = [float(v) for v in reference_fv.block_average(np.asarray(prim[k]), out)]
        sol.meta.update({"reference_cells": str(cells), "output_cells": str(out),
                         "solver": f"MUSCL (MC limiter), HLLC, SSPRK3, cfl {prob.get('cfl', 0.4)}"})
    else:
        raise ValueError(f"{name}: kind must be 'exact' or 'numerical'")
    return sol


def write_file(sol: GeneralSolution, out_dir: str | Path) -> Path:
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    path = out_dir / f"{sol.name}.csv"
    lines = [
        f"# {'Exact' if sol.kind == 'exact' else 'Numerical reference'} solution of the 1D Euler problem '{sol.name}'.",
        "# Generated by tools/riemann/generate_general.py from tools/riemann/problems-general.toml.",
        f"# name = {sol.name}",
        f"# description = {sol.description}",
        f"# kind = {sol.kind}",
        f"# eos = {json.dumps(sol.eos_block, sort_keys=True)}",
        f"# domain = {_fmt(sol.domain[0])} {_fmt(sol.domain[1])}",
        f"# t = {_fmt(sol.t)}",
        f"# boundaries = {sol.boundaries[0]} {sol.boundaries[1]}",
        f"# ic = {json.dumps(sol.ic, sort_keys=True)}",
    ]
    if sol.kind == "exact":
        ex = sol.exact
        lines += [f"# vacuum = {str(ex.vacuum).lower()}", f"# p_star = {_fmt(ex.p_star)}",
                  f"# u_star = {_fmt(ex.u_star)}", f"# rho_star_left = {_fmt(ex.rho_star_left)}",
                  f"# rho_star_right = {_fmt(ex.rho_star_right)}", f"# wave_left = {ex.wave_left}",
                  f"# wave_right = {ex.wave_right}"]
        for k in ("head_speed_left", "tail_speed_left", "tail_speed_right", "head_speed_right"):
            lines.append(f"# {k} = {_fmt(getattr(ex, k))}")
        lines.append("# profile = point values at cell centres")
    else:
        for k, v in sol.meta.items():
            lines.append(f"# {k} = {v}")
        lines.append("# profile = cell averages")
    lines.append("x,rho,u,p,e")
    for row in zip(*(sol.profile[k] for k in ("x", *FIELDS))):
        lines.append(",".join(_fmt(v) for v in row))
    path.write_text("\n".join(lines) + "\n")
    return path


def load_file(path: str | Path) -> GeneralSolution:
    path = Path(path)
    meta: dict[str, str] = {}
    body = []
    for line in path.read_text().splitlines():
        if line.startswith("#"):
            key, sep, value = line[1:].partition("=")
            if sep:
                meta[key.strip()] = value.strip()
        elif line.strip():
            body.append(line)
    rows = list(csv.reader(body))
    header, data = rows[0], rows[1:]
    profile = {k: [float(r[i]) for r in data] for i, k in enumerate(header)}
    known = {"name", "description", "kind", "eos", "domain", "t", "boundaries", "ic"}
    sol = GeneralSolution(name=meta["name"], description=meta["description"], kind=meta["kind"],
                          eos_block=json.loads(meta["eos"]),
                          domain=tuple(float(v) for v in meta["domain"].split()), t=float(meta["t"]),
                          boundaries=tuple(meta["boundaries"].split()), ic=json.loads(meta["ic"]),
                          meta={k: v for k, v in meta.items() if k not in known}, profile=profile)
    return sol


def catalogue(path: str | Path = PROBLEMS) -> dict[str, Any]:
    import tomllib

    with open(path, "rb") as f:
        return tomllib.load(f)
