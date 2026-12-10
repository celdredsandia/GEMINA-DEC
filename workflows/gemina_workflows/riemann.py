"""Exact solutions of 1D Riemann problems for the Euler equations, for comparison with runs.

The ideal-gas reference data in ``data/riemann_1d/`` comes from the exact Riemann solver in
``third_party/ExactRiemannProblemSolver`` (run by ``tools/riemann/generate_reference.jl`` on
``tools/riemann/problems.toml``). Each file holds the problem, its star state and wave speeds, and the
solution sampled at 1000 cell centres. :class:`RiemannSolution` evaluates the exact solution from the
stored wave structure at any points or time, and averages it over arbitrary cells, so runs at any
resolution can be compared. The problems of ``tools/riemann/problems-general.toml`` (general equations
of state, vacuum, problems with numerical references) live in ``data/riemann_1d_general/`` and load as
:class:`gemina_workflows.riemann_general.GeneralSolution`, with the same interface::

    from gemina_workflows import riemann
    sod = riemann.load("sod")
    exact = sod.cell_averages(edges)          # dict of lists: rho, u, p, e, m, E
    err = sod.l1_error("rho", rho_run, edges)

Command line::

    python -m gemina_workflows.riemann list
    python -m gemina_workflows.riemann show sod
    python -m gemina_workflows.riemann sample sod --cells 400 --average -o sod-400.csv
"""

from __future__ import annotations

import argparse
import csv
import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Sequence

DATA_DIR = Path(__file__).resolve().parent / "data" / "riemann_1d"
GENERAL_DIR = Path(__file__).resolve().parent / "data" / "riemann_1d_general"

FIELDS = ("rho", "u", "p", "e")
"""Primitive fields of a profile (density, velocity, pressure, specific internal energy)."""

CONSERVED = ("rho", "m", "E")
"""Conserved fields (density, momentum density, total energy density)."""

# Gauss-Legendre nodes and weights on [-1, 1], 5 points: exact for polynomials of degree 9, which
# covers every field inside a rarefaction fan when 2 / (gamma - 1) is an integer up to 5 (gamma = 1.4).
_GAUSS = (
    (-0.906179845938664, 0.23692688505618908),
    (-0.5384693101056831, 0.47862867049936647),
    (0.0, 0.5688888888888889),
    (0.5384693101056831, 0.47862867049936647),
    (0.906179845938664, 0.23692688505618908),
)


class RiemannDataError(ValueError):
    """A missing or malformed reference file."""


@dataclass(frozen=True)
class State:
    rho: float
    u: float
    p: float


@dataclass
class RiemannSolution:
    """One Riemann problem and its exact solution, read from a reference file."""

    name: str
    description: str
    gamma: float
    domain: tuple[float, float]
    x0: float
    t: float
    left: State
    right: State
    p_star: float
    u_star: float
    rho_star_left: float
    rho_star_right: float
    wave_left: str
    wave_right: str
    head_speed_left: float
    tail_speed_left: float
    tail_speed_right: float
    head_speed_right: float
    profile: dict[str, list[float]] = field(default_factory=dict, repr=False)
    """The stored samples, ``x`` and :data:`FIELDS` at time ``t``."""

    kind = "exact"
    boundaries = ("transmissive", "transmissive")

    @property
    def eos_block(self) -> dict:
        return {"type": "ideal-gas", "gamma": self.gamma}

    @property
    def eos(self):
        from . import eos

        return eos.create(self.eos_block)

    @property
    def ic(self) -> dict:
        st = lambda s: {"rho": s.rho, "u": s.u, "p": s.p}  # noqa: E731
        return {"name": "riemann", "params": {"x0": self.x0, "left": st(self.left), "right": st(self.right)}}

    # ------------------------------------------------------------------ pointwise solution

    def wave_positions(self, t: float | None = None) -> list[float]:
        """Positions at time ``t`` of the left head and tail, contact, right tail and head."""
        t = self.t if t is None else t
        speeds = (self.head_speed_left, self.tail_speed_left, self.u_star, self.tail_speed_right,
                  self.head_speed_right)
        return [self.x0 + s * t for s in speeds]

    def _fan(self, s: float, state: State, sign: float) -> State:
        # Toro (4.56) and (4.63); sign = -1 on the left, +1 on the right.
        g = self.gamma
        c = math.sqrt(g * state.p / state.rho)
        factor = (2.0 / (g + 1.0) - sign * (g - 1.0) / (g + 1.0) / c * (state.u - s)) ** (2.0 / (g - 1.0))
        u = 2.0 / (g + 1.0) * (-sign * c + 0.5 * (g - 1.0) * state.u + s)
        return State(state.rho * factor, u, state.p * factor ** g)

    def state_at(self, x: float, t: float | None = None) -> State:
        """The exact (rho, u, p) at one point. At ``t = 0`` this is the initial condition."""
        t = self.t if t is None else t
        if t <= 0.0:
            return self.left if x < self.x0 else self.right
        s = (x - self.x0) / t
        if s < self.u_star:
            if s < self.head_speed_left:
                return self.left
            if s < self.tail_speed_left:
                return self._fan(s, self.left, -1.0)
            return State(self.rho_star_left, self.u_star, self.p_star)
        if s >= self.head_speed_right:
            return self.right
        if s >= self.tail_speed_right:
            return self._fan(s, self.right, 1.0)
        return State(self.rho_star_right, self.u_star, self.p_star)

    def _values(self, st: State) -> dict[str, float]:
        e = st.p / ((self.gamma - 1.0) * st.rho) if st.rho > 0.0 else 0.0
        return {"rho": st.rho, "u": st.u, "p": st.p, "e": e, "m": st.rho * st.u,
                "E": st.p / (self.gamma - 1.0) + 0.5 * st.rho * st.u * st.u}

    def sample(self, x: Sequence[float], t: float | None = None) -> dict[str, list[float]]:
        """Point values at ``x``: :data:`FIELDS` and :data:`CONSERVED` (keys rho, u, p, e, m, E)."""
        out: dict[str, list[float]] = {k: [] for k in ("rho", "u", "p", "e", "m", "E")}
        for xi in x:
            for k, v in self._values(self.state_at(xi, t)).items():
                out[k].append(v)
        return out

    # ------------------------------------------------------------------ cell averages

    def cell_averages(self, edges: Sequence[float], t: float | None = None) -> dict[str, list[float]]:
        """Averages over the cells between consecutive ``edges`` (keys rho, u, p, e, m, E).

        Each cell is split at the wave fronts and integrated with 5-point Gauss quadrature on each
        piece, so piecewise-constant regions are exact and fans are exact to round-off for
        gamma = 1.4 and 5/3. Averages of m and E are those of the conserved variables; averages of
        u, p and e are averages of the point values.
        """
        if len(edges) < 2 or any(b <= a for a, b in zip(edges, edges[1:])):
            raise ValueError("edges must be increasing with at least two entries")
        t = self.t if t is None else t
        fronts = sorted(self.wave_positions(t)) if t > 0.0 else [self.x0]
        out: dict[str, list[float]] = {k: [] for k in ("rho", "u", "p", "e", "m", "E")}
        for a, b in zip(edges, edges[1:]):
            cuts = [a] + [f for f in fronts if a < f < b] + [b]
            total = dict.fromkeys(out, 0.0)
            for lo, hi in zip(cuts, cuts[1:]):
                mid, half = 0.5 * (lo + hi), 0.5 * (hi - lo)
                for node, weight in _GAUSS:
                    for k, v in self._values(self.state_at(mid + half * node, t)).items():
                        total[k] += weight * half * v
            for k in out:
                out[k].append(total[k] / (b - a))
        return out

    # ------------------------------------------------------------------ errors

    def l1_error(self, name: str, values: Sequence[float], edges: Sequence[float], t: float | None = None,
                 average: bool = True) -> float:
        """Discrete L1 error ``sum |values - exact| dx`` of field ``name`` over the cells in ``edges``.

        ``average`` compares with cell averages; otherwise with point values at cell centres.
        """
        if len(values) != len(edges) - 1:
            raise ValueError(f"{len(values)} values for {len(edges) - 1} cells")
        if average:
            exact = self.cell_averages(edges, t)[name]
        else:
            exact = self.sample([0.5 * (a + b) for a, b in zip(edges, edges[1:])], t)[name]
        return sum(abs(v - ex) * (b - a) for v, ex, a, b in zip(values, exact, edges, edges[1:]))

    def uniform_edges(self, cells: int) -> list[float]:
        """Edges of ``cells`` equal cells covering the domain."""
        a, b = self.domain
        return [a + (b - a) * i / cells for i in range(cells + 1)]


# ---------------------------------------------------------------------- reading reference files


def available(kind: str | None = None) -> list[str]:
    """Names of the problems in the reference data (both directories); ``kind`` ``ideal`` keeps the
    problems of ``problems.toml``, ``general`` those of ``problems-general.toml``."""
    ideal = [p.stem for p in DATA_DIR.glob("*.csv")]
    general = [p.stem for p in GENERAL_DIR.glob("*.csv")]
    if kind == "ideal":
        return sorted(ideal)
    if kind == "general":
        return sorted(general)
    return sorted(ideal + general)


def _floats(text: str, n: int, key: str, path: Path) -> list[float]:
    parts = text.split()
    if len(parts) != n:
        raise RiemannDataError(f"{path}: '{key}' needs {n} numbers")
    return [float(v) for v in parts]


def load(name_or_path: str | os.PathLike):
    """Read a reference file by problem name (see :func:`available`) or path: a :class:`RiemannSolution`
    for the ideal-gas problems of ``problems.toml``, a :class:`~gemina_workflows.riemann_general.GeneralSolution`
    for those of ``problems-general.toml``."""
    path = Path(name_or_path)
    if path.suffix != ".csv":
        path = DATA_DIR / f"{name_or_path}.csv"
        if not path.is_file() and (GENERAL_DIR / f"{name_or_path}.csv").is_file():
            path = GENERAL_DIR / f"{name_or_path}.csv"
    if path.is_file() and path.read_text().find("generate_general.py") >= 0:
        from . import riemann_general

        try:
            return riemann_general.load_file(path)
        except (KeyError, IndexError, ValueError) as exc:
            raise RiemannDataError(f"{path}: malformed reference file ({exc})") from None
    if not path.is_file():
        raise RiemannDataError(f"no reference data '{name_or_path}' (available: {', '.join(available())})")
    meta: dict[str, str] = {}
    with open(path, newline="") as f:
        lines = f.read().splitlines()
    body = []
    for line in lines:
        if line.startswith("#"):
            key, sep, value = line[1:].partition("=")
            if sep:
                meta[key.strip()] = value.strip()
        elif line.strip():
            body.append(line)
    try:
        rows = list(csv.reader(body))
        header, data = rows[0], rows[1:]
        profile = {k: [float(r[i]) for r in data] for i, k in enumerate(header)}
        g = float
        sol = RiemannSolution(
            name=meta["name"], description=meta["description"], gamma=g(meta["gamma"]),
            domain=tuple(_floats(meta["domain"], 2, "domain", path)), x0=g(meta["x0"]), t=g(meta["t"]),
            left=State(*_floats(meta["left"], 3, "left", path)),
            right=State(*_floats(meta["right"], 3, "right", path)),
            p_star=g(meta["p_star"]), u_star=g(meta["u_star"]),
            rho_star_left=g(meta["rho_star_left"]), rho_star_right=g(meta["rho_star_right"]),
            wave_left=meta["wave_left"], wave_right=meta["wave_right"],
            head_speed_left=g(meta["head_speed_left"]), tail_speed_left=g(meta["tail_speed_left"]),
            tail_speed_right=g(meta["tail_speed_right"]), head_speed_right=g(meta["head_speed_right"]),
            profile=profile,
        )
    except (KeyError, IndexError, ValueError) as exc:
        raise RiemannDataError(f"{path}: malformed reference file ({exc})") from None
    missing = {"x", *FIELDS} - set(sol.profile)
    if missing:
        raise RiemannDataError(f"{path}: missing columns {sorted(missing)}")
    return sol


# ---------------------------------------------------------------------- command line


def _write_csv(path, columns: dict[str, list[float]], out=None) -> None:
    keys = list(columns)
    f = open(path, "w", newline="") if path else out
    try:
        w = csv.writer(f)
        w.writerow(keys)
        for row in zip(*(columns[k] for k in keys)):
            w.writerow([repr(v) for v in row])
    finally:
        if path:
            f.close()


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m gemina_workflows.riemann", description=__doc__.split("\n")[0])
    sub = p.add_subparsers(dest="command", required=True)
    sub.add_parser("list", help="list the problems")
    show = sub.add_parser("show", help="print a problem and its wave structure")
    show.add_argument("name")
    smp = sub.add_parser("sample", help="write the exact solution on a uniform grid as CSV")
    smp.add_argument("name")
    smp.add_argument("--cells", type=int, default=1000, help="number of equal cells (default 1000)")
    smp.add_argument("--domain", type=float, nargs=2, metavar=("A", "B"), help="default: the problem's domain")
    smp.add_argument("--t", type=float, help="time (default: the problem's output time)")
    smp.add_argument("--average", action="store_true", help="cell averages instead of point values at centres")
    smp.add_argument("-o", "--output", help="output CSV (default: stdout)")
    args = p.parse_args(argv)

    try:
        if args.command == "list":
            for name in available():
                print(f"{name:20s} {load(name).description}")
            return 0
        sol = load(args.name)
        if args.command == "show":
            for k, v in vars(sol).items():
                if k not in ("profile", "_exact"):
                    print(f"{k:18s} {v}")
            return 0
        if args.cells < 1:
            p.error("--cells must be positive")
        a, b = args.domain or sol.domain
        edges = [a + (b - a) * i / args.cells for i in range(args.cells + 1)]
        centres = [0.5 * (x + y) for x, y in zip(edges, edges[1:])]
        values = sol.cell_averages(edges, args.t) if args.average else sol.sample(centres, args.t)
        _write_csv(args.output, {"x": centres, **values}, out=sys.stdout)
        return 0
    except RiemannDataError as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 1


if __name__ == "__main__":
    sys.exit(main())
