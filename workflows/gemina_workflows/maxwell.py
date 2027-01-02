"""Exact solutions of Maxwell problems that the C++ initial conditions don't know, and the errors of a run.

- :func:`dipole_fields`: the fields of a current along one axis with a Gaussian shape in space (``current`` forcing,
  ``profile.shape: gaussian``) and a pulse in time, in a uniform medium at rest at the start. The box is periodic or has
  conducting walls, which are a sum over the image sources within reach.
- :func:`thermoelectric_fields`: the relaxation of a small sine wave of the temperature in a periodic conductor (heat
  conduction, conduction and the thermoelectric effect of ``dissipative-em``), linearized about the background.
- :func:`conduction_temperature`: heat conduction from a small Gaussian hot spot in a box with adiabatic walls,
  linearized about the background.

:func:`exact_errors` picks the one that fits a run directory (``run.yaml`` and ``fields.h5``) and returns relative L2
errors of its last output. The numbers of a run are integrals over faces and edges, and so are the exact ones: no
error of a quadrature or of an interpolation is added.

Command line::

    python -m gemina_workflows.maxwell error RUN [--max B=1e-2]
"""

from __future__ import annotations

import argparse
import math
import os
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from .common import load_yaml
from .statistics import final_statistics


class MaxwellRunError(RuntimeError):
    """A run without an exact solution here, or a run directory that can't be read."""


def _numpy():
    try:
        import h5py
        import numpy as np
    except ImportError as exc:  # pragma: no cover - depends on the environment
        raise MaxwellRunError(f"reading runs needs numpy and h5py ({exc})") from None
    return np, h5py


# --------------------------------------------------------------------------- reading runs


@dataclass
class MaxwellRun:
    """One output of a Maxwell run on a rectilinear 3D mesh. Arrays have axis 0 first. ``D`` holds the fluxes
    through the dual faces (one per edge) and ``B`` those through the faces, one array per axis."""

    path: Path
    config: dict
    time: float
    cells: tuple[int, ...]
    lengths: tuple[float, ...]
    origin: tuple[float, ...]
    periodic: tuple[bool, ...]
    D: list = field(default_factory=list)
    B: list = field(default_factory=list)
    s: Any = None

    def nodes(self, axis: int):
        np, _ = _numpy()
        return self.origin[axis] + self.lengths[axis] * np.arange(self.cells[axis] + 1) / self.cells[axis]


def read_run(run: str | os.PathLike, index: int = -1) -> MaxwellRun:
    """The fields at output ``index`` (default the last) of the run directory ``run``."""
    np, h5py = _numpy()
    run = Path(run)
    if not (run / "run.yaml").is_file() or not (run / "fields.h5").is_file():
        raise MaxwellRunError(f"{run}: needs run.yaml and fields.h5 (is output.fields_every set?)")
    cfg = load_yaml(run / "run.yaml")
    ham = (cfg.get("model") or {}).get("hamiltonian") or {}
    if ham.get("type") != "maxwell":
        raise MaxwellRunError(f"{run}: model.hamiltonian.type is '{ham.get('type')}', not maxwell")
    with h5py.File(run / "fields.h5", "r") as f:
        attrs = f["meshes/mesh"].attrs
        text = {k: attrs[k].decode() if isinstance(attrs[k], bytes) else str(attrs[k]) for k in ("geometry", "boundary")}
        cells = tuple(int(c) for c in np.atleast_1d(attrs["cells"]))
        if len(cells) != 3 or text["geometry"] != "rectilinear":
            raise MaxwellRunError(f"{run}: the exact solutions are for rectilinear 3D meshes")
        lengths, origin = (tuple(float(c) for c in np.atleast_1d(attrs[k])) for k in ("lengths", "origin"))

        def read(name):
            return np.asarray(f[f"forms/{name}"][index], dtype=float).transpose(2, 1, 0)

        out = MaxwellRun(run, cfg, float(np.asarray(f["forms/B/time"][()]).reshape(-1)[index]), cells, lengths, origin,
                         tuple(b == "periodic" for b in text["boundary"].split(",")))
        # Both are 2-forms, whose xz component is the flux along -y.
        out.D = [read("D/edge_x"), -read("D/edge_y"), read("D/edge_z")]
        out.B = [read("B/face_yz"), -read("B/face_xz"), read("B/face_xy")]
        if "s" in f["forms"]:
            out.s = read("s/vertex")
    return out


def _uniform(block: dict, key: str) -> float:
    v = block.get(key, 1.0)
    if isinstance(v, dict):
        raise MaxwellRunError(f"the exact solutions need a uniform {key}")
    return float(v)


# --------------------------------------------------------------------------- radiation of a Gaussian current


@dataclass(frozen=True)
class Pulse:
    """The time factor of a current, ``gaussian-pulse`` (g) or ``ricker`` (width * g'), and its integral from 0."""

    shape: str
    center: float
    width: float

    def __post_init__(self):
        if self.shape not in ("gaussian-pulse", "ricker"):
            raise MaxwellRunError(f"no exact dipole fields for the time shape '{self.shape}'")

    def _gauss(self, t):
        np, _ = _numpy()
        return np.exp(-((np.asarray(t, dtype=float) - self.center) / self.width) ** 2)

    def value(self, t):
        g = self._gauss(t)
        return g if self.shape == "gaussian-pulse" else -2 * (t - self.center) / self.width * g

    def integral(self, t):
        np, _ = _numpy()
        if self.shape == "ricker":
            return self.width * (self._gauss(t) - self._gauss(0.0))
        erf = np.vectorize(math.erf, otypes=[float])
        return 0.5 * math.sqrt(math.pi) * self.width * (erf((t - self.center) / self.width)
                                                        + math.erf(self.center / self.width))


def _gauss_rule(a: float, b: float, panels: int, order: int = 8):
    """Nodes and weights of composite Gauss quadrature on [a, b]."""
    np, _ = _numpy()
    x, w = np.polynomial.legendre.leggauss(order)
    h = (b - a) / panels
    left = a + h * np.arange(panels)
    return (left[:, None] + h * (x + 1) / 2).ravel(), np.tile(w * h / 2, panels)


class DipolePotential:
    """The vector potential A(r, t) of a current ``amplitude exp(-r^2 / width^2) g(t)`` along one axis in free space (the
    potential has that direction too), or with ``accumulated`` its integral over time. Both are zero at t = 0.

    r A solves the wave equation in one dimension, so Duhamel's formula leaves one integral over the time of emission:
    A = mu c w^2 / (4 r) int_0^t g(s) [f(r - c(t - s)) - f(r + c(t - s))] ds with f(x) = exp(-x^2 / w^2). A and A'(r)/r are
    tabulated in r and read with cubic Hermite interpolation.
    """

    def __init__(self, amplitude: float, width: float, pulse: Pulse, time: float, c: float = 1.0, mu: float = 1.0,
                 accumulated: bool = False, reach: float | None = None):
        np, _ = _numpy()
        self.reach = c * time + 6.5 * width if reach is None else reach
        scale = min(width / c, pulse.width)
        s, ws = _gauss_rule(0.0, time, max(4, math.ceil(2 * time / scale)))
        g = ws * (pulse.integral(s) if accumulated else pulse.value(s))
        q = c * (time - s)
        self.h = width / 40
        r = self.h * np.arange(math.ceil(self.reach / self.h) + 3)
        k = amplitude * mu * c * width**2 / 4

        def waves(x):  # f, f' and f'' at r - q and r + q
            z = x / width
            e = np.exp(-z * z)
            return e, -2 * z / width * e, (4 * z * z - 2) / width**2 * e

        u = np.zeros((3, r.size))
        for a in range(0, r.size, 512):
            m, p = waves(r[a:a + 512, None] - q), waves(r[a:a + 512, None] + q)
            for d in range(3):
                u[d, a:a + 512] = k * ((m[d] - p[d]) @ g)
        rr = np.where(r > 0, r, 1.0)
        A = u[0] / rr
        A1 = (u[1] - A) / rr
        P = A1 / rr
        A2 = (u[2] - 2 * A1) / rr
        P1 = (A2 - P) / rr
        # Even in r, so the values at the centre are the even extrapolation (through r = h, 2h, 3h).
        for f in (A, P):
            f[0] = 1.5 * f[1] - 0.6 * f[2] + 0.1 * f[3]
        A1[0] = P1[0] = 0.0
        self._tables = {"A": (A, A1), "P": (P, P1)}

    def _read(self, name: str, r2):
        np, _ = _numpy()
        f, d = self._tables[name]
        x = np.sqrt(r2) / self.h
        inside = x < f.size - 1
        i = np.where(inside, x, 0).astype(int)
        t = np.where(inside, x - i, 0)
        a, b, da, db = f[i], f[i + 1], self.h * d[i], self.h * d[i + 1]
        out = a + t * (da + t * (3 * (b - a) - 2 * da - db + t * (2 * (a - b) + da + db)))
        return np.where(inside, out, 0.0)

    def value(self, r2):
        """A at squared distance ``r2``."""
        return self._read("A", r2)

    def slope(self, r2):
        """A'(r) / r, so that the gradient of A is this times the position."""
        return self._read("P", r2)


def _images(center: float, origin: float, length: float, periodic: bool, odd: bool, reach: float) -> list[tuple[float, int]]:
    """Positions and signs of the images of a source along one axis that can reach the box."""
    out = []
    period = length if periodic else 2 * length
    n = math.ceil((reach + length) / period) + 1
    for k in range(-n, n + 1):
        out.append((center + k * period, 1))
        if not periodic:
            out.append((2 * origin - center + k * period, -1 if odd else 1))
    return [(x, s) for x, s in out if origin - reach < x < origin + length + reach]


def dipole_fields(nodes, periodic, *, amplitude: float, axis: int, center, width: float, pulse: Pulse, time: float,
                  eps: float = 1.0, mu: float = 1.0, quadrature: int = 4) -> tuple[list, list]:
    """Fluxes (D through the dual faces, B through the faces) at ``time`` of a Gaussian current along ``axis``, on the grid
    with the vertices ``nodes`` (one array per axis). Axes that are not periodic end at conducting walls."""
    np, _ = _numpy()
    c = 1 / math.sqrt(eps * mu)
    d, a, b = axis, (axis + 1) % 3, (axis + 2) % 3
    origin = [x[0] for x in nodes]
    lengths = [x[-1] - x[0] for x in nodes]
    now = DipolePotential(amplitude, width, pulse, time, c, mu)
    past = DipolePotential(amplitude, width, pulse, time, c, mu, accumulated=True)
    # The tangential E is zero at a wall: the images of the current change sign across the walls along it.
    images = [_images(center[k], origin[k], lengths[k], periodic[k], k != d, now.reach) for k in range(3)]
    x01, w01 = np.polynomial.legendre.leggauss(quadrature)
    x01, w01 = (x01 + 1) / 2, w01 / 2
    mid, dual = [], []
    for k in range(3):
        m = (nodes[k][1:] + nodes[k][:-1]) / 2
        mid.append(m)
        # Ends of the dual cells, which stop at a wall and go on past a periodic end.
        h = np.diff(nodes[k])
        lo, hi = (nodes[k][0] - h[-1] / 2, nodes[k][-1] + h[0] / 2) if periodic[k] else (nodes[k][0], nodes[k][-1])
        dual.append(np.concatenate([[lo], m, [hi]]))

    def along(ends):  # quadrature points and weights on the intervals between ends
        return ends[:-1, None] + np.diff(ends)[:, None] * x01, np.diff(ends)[:, None] * w01

    def total(read, points, factor=None):
        """Sum over the images of read(r^2) * factor at the tensor product of points (dict axis -> 1D array)."""
        shape = [points[k].size for k in range(3)]
        out = np.zeros(shape)
        for x0, s0 in images[0]:
            for x1, s1 in images[1]:
                for x2, s2 in images[2]:
                    r = [points[0] - x0, points[1] - x1, points[2] - x2]
                    near = [np.abs(x).min() for x in r]
                    if sum(x * x for x in near) >= now.reach**2:
                        continue
                    r2 = r[0][:, None, None]**2 + r[1][None, :, None]**2 + r[2][None, None, :]**2
                    v = s0 * s1 * s2 * read(r2)
                    if factor is not None:
                        v *= r[factor].reshape([-1 if k == factor else 1 for k in range(3)])
                    out += v
        return out

    def integrate(values, k, weights):
        """Quadrature along axis k, whose points are interval by interval."""
        v = np.moveaxis(values, k, -1)
        v = v.reshape(v.shape[:-1] + weights.shape)
        return np.moveaxis((v * weights).sum(-1), -1, k)

    # B = curl A: the flux through a face is the circulation of A, which has the direction of the current.
    pd, wd = along(nodes[d])
    Z = integrate(total(now.value, {d: pd.ravel(), a: nodes[a], b: nodes[b]}), d, wd)
    B: list = [None] * 3
    B[a], B[b] = np.diff(Z, axis=b), -np.diff(Z, axis=a)
    B[d] = np.zeros([nodes[k].size if k == d else mid[k].size for k in range(3)])

    # D = int (curl H - J) dt: the flux through a dual face is the circulation of the integral of H = curl A / mu.
    D: list = [None] * 3
    pa, wa = along(dual[a])
    pb, wb = along(dual[b])
    # D_a lives on edges along a: take it at the edge midpoints, between dual ends along d
    Hb_mid = -integrate(total(past.slope, {b: pb.ravel(), a: mid[a], d: dual[d]}, factor=a), b, wb) / mu
    Ha_mid = integrate(total(past.slope, {a: pa.ravel(), b: mid[b], d: dual[d]}, factor=b), a, wa) / mu
    D[a], D[b] = -np.diff(Hb_mid, axis=d), np.diff(Ha_mid, axis=d)
    Ha_d = integrate(total(past.slope, {a: pa.ravel(), b: dual[b], d: mid[d]}, factor=b), a, wa) / mu
    Hb_d = -integrate(total(past.slope, {b: pb.ravel(), a: dual[a], d: mid[d]}, factor=a), b, wb) / mu
    charge = amplitude * float(pulse.integral(np.array([time]))[0])
    profile = []
    for k in range(3):
        p, w = (mid[k][:, None], np.ones((1, 1))) if k == d else along(dual[k])
        profile.append(sum((s * np.exp(-((p - x) / width) ** 2) * w).sum(-1) for x, s in images[k]))
    D[d] = np.diff(Hb_d, axis=a) - np.diff(Ha_d, axis=b) \
        - charge * profile[0][:, None, None] * profile[1][None, :, None] * profile[2][None, None, :]
    # The edges in a wall carry no flux: E is zero there.
    for k in range(3):
        for j in range(3):
            if j != k and not periodic[j]:
                edge = [slice(None)] * 3
                edge[j] = [0, -1]
                D[k][tuple(edge)] = 0.0
    return D, B


# --------------------------------------------------------------------------- relaxation of a small temperature wave


def thermoelectric_mode(k: float, time: float, *, heat: float = 0.0, conductivity: float = 0.0, thermoelectric: float = 0.0,
                        capacity: float = 1.0, background: float = 1.0, eps: float = 1.0) -> tuple[float, float]:
    """Amplitudes (theta, e) at ``time`` of T = background + theta f, E = (e / k) grad f, with laplace(f) = -k^2 f, from
    (1, 0), for

        c theta' = -T0 k (C_qq k theta + C_qj e),    eps e' = -(C_jj e + C_qj k theta)."""
    p, q = -background * k * k * heat / capacity, -background * k * thermoelectric / capacity
    r, s = -thermoelectric * k / eps, -conductivity / eps
    # exp(M t) (1, 0) for M = [[p, q], [r, s]]; the eigenvalues are real because q r >= 0.
    mean, root = (p + s) / 2, math.sqrt(((p - s) / 2) ** 2 + q * r)
    lo, hi = math.exp((mean - root) * time), math.exp((mean + root) * time)
    sinh = (hi - lo) / (2 * root) if root > 0 else time * hi
    return (hi + lo) / 2 + (p - mean) * sinh, r * sinh


def thermoelectric_fields(nodes, *, wavenumbers, amplitude: float, time: float, background: float = 1.0, eps: float = 1.0,
                          **coefficients) -> tuple[Any, list]:
    """Mean T - ``background`` over the dual cells, and the fluxes of D, of the linearized relaxation of
    T = background + amplitude prod_a sin(2 pi m_a (x_a - origin_a) / L_a) in a periodic box (a factor is 1 for m_a = 0),
    the ``sine`` profile."""
    np, _ = _numpy()
    L = [x[-1] - x[0] for x in nodes]
    h = [x[1] - x[0] for x in nodes]
    k = [2 * math.pi * m / n for m, n in zip(wavenumbers, L)]
    size = math.sqrt(sum(x * x for x in k))
    theta, e = thermoelectric_mode(size, time, background=background, eps=eps, **coefficients)
    # Means over the dual cells of each factor, and values of its derivative at the edge midpoints.
    mean, slope = [], []
    for kk, hh, x in zip(k, h, nodes):
        phase = kk * (x - x[0])
        mean.append(np.sin(phase) * math.sin(kk * hh / 2) / (kk * hh / 2) if kk else np.ones(x.size))
        slope.append(kk * np.cos(phase[:-1] + kk * hh / 2))

    def product(f):
        return f[0][:, None, None] * f[1][None, :, None] * f[2][None, None, :]

    T = amplitude * theta * product(mean)
    D = [amplitude * eps * e / size * h[(i + 1) % 3] * h[(i + 2) % 3] * product([slope[j] if j == i else mean[j] for j in range(3)])
         for i in range(3)]
    return T, D


def conduction_temperature(nodes, *, center, width: float, amplitude: float, time: float, diffusivity: float):
    """Mean T - T0 over the dual cells at ``time`` for T_t = diffusivity * laplace(T) from
    T0 + amplitude exp(-r^2 / width^2), r the distance from center, in a box with adiabatic walls. The solution is a product of cosine
    series, one per axis."""
    np, _ = _numpy()
    parts = []
    for x, x0 in zip(nodes, center):
        L = x[-1] - x[0]
        y, w = _gauss_rule(0.0, L, max(8, math.ceil(4 * L / width)))
        start = np.exp(-((y + x[0] - x0) / width) ** 2)
        n = np.arange(math.ceil(14 * L / width / math.pi) + 8)
        kn = math.pi * n / L
        coeff = np.cos(kn[:, None] * y) @ (w * start) * np.where(n == 0, 1, 2) / L * np.exp(-diffusivity * kn**2 * time)
        ends = np.concatenate([[0.0], (x[1:] + x[:-1]) / 2 - x[0], [L]])
        integral = np.concatenate([[ends], np.sin(kn[1:, None] * ends) / kn[1:, None]])
        parts.append(coeff @ np.diff(integral, axis=1) / np.diff(ends))
    return amplitude * parts[0][:, None, None] * parts[1][None, :, None] * parts[2][None, None, :]


# --------------------------------------------------------------------------- errors of a run


def _dipole_of(r: MaxwellRun) -> dict | None:
    forcings = (r.config.get("model") or {}).get("forcings") or []
    if len(forcings) != 1 or forcings[0].get("type") != "current":
        return None
    f = forcings[0]
    profile, time = f.get("profile") or {}, f.get("time") or {}
    direction = [float(x) for x in f.get("direction") or [0, 0, 1]]
    along = [k for k in range(3) if direction[k] != 0]
    if profile.get("shape") != "gaussian" or len(along) != 1 or float(profile.get("background", 0.0)) != 0:
        return None
    center = profile.get("center") or [o + n / 2 for o, n in zip(r.origin, r.lengths)]
    sign = math.copysign(1.0, direction[along[0]])
    return {"amplitude": sign * float(f.get("amplitude", 1.0)) * float(profile.get("amplitude", 1.0)), "axis": along[0],
            "center": [float(c) for c in center], "width": float(profile["width"]),
            "pulse": Pulse(time.get("shape", "constant"), float(time.get("center", 0.0)), float(time.get("width", 1.0)))}


def _offsets(r: MaxwellRun) -> dict[str, float]:
    """Times of D and B ahead of the run's: the ``yee`` method stores its half-step group (default B) half a step later."""
    stepping = r.config.get("timestepping") or {}
    ahead = {"D": 0.0, "B": 0.0}
    if stepping.get("method") == "yee":
        ahead[(stepping.get("yee") or {}).get("half_steps", "B")] = final_statistics(r.path)["dt"] / 2
    return ahead


def _relative(np, run, exact, size=None) -> float:
    size = math.sqrt(sum(float((e * e).sum()) for e in exact)) if size is None else size
    return math.sqrt(sum(float(((a - e) ** 2).sum()) for a, e in zip(run, exact))) / size if size > 0 else math.nan


def exact_errors(run: str | os.PathLike) -> dict[str, float]:
    """Relative L2 errors of the last output of ``run`` against its exact solution: of ``D`` and ``B`` for a current, of
    ``D`` and ``T`` (relative to T - T0) for a temperature."""
    np, _ = _numpy()
    r = read_run(run)
    cfg, nodes = r.config, [r.nodes(a) for a in range(3)]
    model = cfg.get("model") or {}
    ham = model["hamiltonian"]
    ic = cfg.get("initial-conditions") or {}
    params = ic.get("params") or {}
    if ic.get("name") != "electrostatic" or float(params.get("amplitude", 1.0)) != 0:
        raise MaxwellRunError(f"{r.path}: no exact solution for these initial conditions (electrostatic, amplitude 0)")
    boundaries = (cfg.get("mesh") or {}).get("boundaries") or {}
    if "transmissive" in str(boundaries) or "inflow" in str(boundaries):
        raise MaxwellRunError(f"{r.path}: no exact solution with open boundaries")
    eps, mu = _uniform(ham, "permittivity"), _uniform(ham, "permeability")
    brackets = model.get("metric_brackets") or []
    dipole = _dipole_of(r)
    if dipole and not brackets:
        ahead = _offsets(r)
        D, B = (dipole_fields(nodes, r.periodic, time=r.time + ahead[name], eps=eps, mu=mu, **dipole)[i]
                for i, name in enumerate("DB"))
        return {"D": _relative(np, r.D, D), "B": _relative(np, r.B, B)}

    energy, T = ham.get("internal_energy"), params.get("temperature") or {}
    known = {"type", "coefficients", "conductivity", "heat_conduction", "thermoelectric"}
    if model.get("forcings") or r.s is None or len(brackets) != 1 or set(brackets[0]) - known \
            or brackets[0].get("type") != "dissipative-em" or brackets[0].get("coefficients", "hat") != "hat":
        raise MaxwellRunError(f"{r.path}: no exact solution for this model")
    br = brackets[0]
    heat, sigma, cross = (_uniform({k: br.get(k, 0.0)}, k) for k in ("heat_conduction", "conductivity", "thermoelectric"))
    energy = energy if isinstance(energy, dict) else {}
    capacity, reference = (float(energy.get(k, 1.0)) for k in ("heat_capacity", "reference_temperature"))
    T0, amplitude = float(T.get("background", 0.0)), float(T.get("amplitude", 1.0))
    if T.get("shape") == "sine" and all(r.periodic) and not float(T.get("phase", 0.0)):
        theta, D = thermoelectric_fields(nodes, wavenumbers=T["wavenumbers"], amplitude=amplitude, time=r.time,
                                         background=T0, eps=eps, heat=heat, conductivity=sigma, thermoelectric=cross,
                                         capacity=capacity)
    elif T.get("shape") == "gaussian" and not any(r.periodic) and cross == 0:
        center = T.get("center") or [o + n / 2 for o, n in zip(r.origin, r.lengths)]
        theta = conduction_temperature(nodes, center=center, width=float(T["width"]), amplitude=amplitude, time=r.time,
                                       diffusivity=T0 * heat / capacity)
        D = None
    else:
        raise MaxwellRunError(f"{r.path}: no exact solution for this temperature")
    widths = []
    for k in range(3):
        h = r.lengths[k] / r.cells[k]
        w = np.full(r.cells[k] + 1, h)
        if not r.periodic[k]:
            w[[0, -1]] = h / 2
        widths.append(w)
    volume = widths[0][:, None, None] * widths[1][None, :, None] * widths[2][None, None, :]
    measured = reference * np.exp(r.s / volume / capacity) - T0
    root = np.sqrt(volume)
    errors = {"T": _relative(np, [root * measured], [root * theta])}
    if D is not None and cross != 0:
        errors["D"] = _relative(np, r.D, D)
    return errors


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(prog="python -m gemina_workflows.maxwell", description=(__doc__ or "").split("\n\n")[0])
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("error", help="relative L2 errors of a run's last output against its exact solution")
    p.add_argument("run")
    p.add_argument("--max", action="append", default=[], metavar="FIELD=TOL", help="fail when the error is above TOL")
    args = parser.parse_args(argv)
    try:
        errors = exact_errors(args.run)
        limits = {k: float(v) for k, _, v in (m.partition("=") for m in args.max)}
    except (MaxwellRunError, OSError, KeyError, ValueError) as exc:
        print(f"error: {exc}", file=sys.stderr)
        return 2
    for name, e in errors.items():
        print(f"{name}: {e:.6e}")
    bad = [k for k, v in limits.items() if not errors.get(k, math.nan) <= v]
    for k in bad:
        print(f"error: {k} is above {limits[k]:g}", file=sys.stderr)
    return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
