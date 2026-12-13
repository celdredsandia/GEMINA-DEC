"""A fine-grid finite-volume solver for 1D Euler problems without an exact solution.

Second-order MUSCL reconstruction of (rho, u, p) with the monotonized-central limiter (first order in
any cell whose reconstructed states leave the equation of state's domain), the HLLC flux of Toro, Spruce
and Speares with Davis wave-speed estimates, and the three-stage SSP Runge-Kutta method, in the
conservative variables (rho, m, E) of any :class:`gemina_workflows.eos.EquationOfState`. It produces the
reference solutions of the problems in ``tools/riemann/problems-general.toml`` marked ``kind =
"numerical"`` (Shu-Osher, Titarev-Toro, interacting blast waves, non-classical van der Waals waves),
which are stored as block averages of a run on many more cells than any GEMINA run of the problem.

    from gemina_workflows import eos, reference_fv
    gas = eos.create({"type": "ideal-gas", "gamma": 1.4})
    run = reference_fv.solve(gas, domain=(0, 1), cells=4000, t=0.038, ic=ic_params, boundaries=("slip-wall",) * 2)
"""

from __future__ import annotations

import math
from typing import Sequence

import numpy as np

from .eos import EquationOfState

_X8 = np.array([-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
                0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363])
_W8 = np.array([0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
                0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763])


def pieces(ic: dict) -> tuple[list[float], list[dict]]:
    """The interfaces and states of a ``riemann`` or ``piecewise`` initial condition (params block)."""
    name, p = ic["name"], ic["params"]
    if name == "riemann":
        return [float(p["x0"])], [dict(p["left"]), dict(p["right"])]
    if name == "piecewise":
        return [float(x) for x in p["interfaces"]], [dict(s) for s in p["states"]]
    raise ValueError(f"no piecewise initial condition '{name}'")


def initial_averages(gas: EquationOfState, edges: np.ndarray, ic: dict) -> np.ndarray:
    """Cell averages of (rho, m, E) of a piecewise initial condition (8-point Gauss on each piece of a cell)."""
    xs, states = pieces(ic)
    n = len(edges) - 1
    U = np.zeros((3, n))
    bounds = [-math.inf] + xs + [math.inf]
    for k, st in enumerate(states):
        lo = np.maximum(edges[:-1], bounds[k])
        hi = np.minimum(edges[1:], bounds[k + 1])
        ok = hi > lo
        if not ok.any():
            continue
        a, b = lo[ok], hi[ok]
        wave = st.get("density_wave") or {}
        A, kk = float(wave.get("amplitude", 0.0)), float(wave.get("wavenumber", 0.0))
        u, p = float(st.get("u", 0.0)), float(st.get("p"))
        acc = np.zeros((3, a.size))
        for x, w in zip(_X8, _W8):
            xq = 0.5 * (a + b) + 0.5 * (b - a) * x
            rho = float(st["rho"]) + A * np.sin(kk * xq)
            e = gas.energy_from_pressure(rho, p + 0 * rho)
            acc += 0.5 * (b - a) * w * np.array([rho, rho * u, rho * e + 0.5 * rho * u * u])
        U[:, ok] += acc
    return U / np.diff(edges)


def _primitive(gas: EquationOfState, U: np.ndarray):
    rho = U[0]
    u = U[1] / rho
    e = U[2] / rho - 0.5 * u * u
    p = gas.pressure_from_energy(rho, e)
    return rho, u, p, e


def _mc(dl, dr):
    s = np.sign(dl) + np.sign(dr)
    return 0.5 * s * np.minimum(np.minimum(np.abs(dl), np.abs(dr)), 0.25 * np.abs(dl + dr))


def _admissible(gas: EquationOfState, rho, p):
    with np.errstate(all="ignore"):
        ok = (rho > gas.min_density) & (rho < gas.max_density)
        ec, pc, G = gas.cold(np.where(ok, rho, 1.0 if not math.isfinite(gas.max_density) else 0.5 * gas.max_density))
        return ok & (p - pc > 0)


class Solver:
    """The scheme on a uniform grid with two ghost cells per side.

    ``boundaries`` is (left, right), each ``transmissive``, ``slip-wall`` or ``inflow`` (ghosts fixed at
    the initial state of the boundary cell).
    """

    def __init__(self, gas: EquationOfState, domain: Sequence[float], cells: int, ic: dict,
                 boundaries: Sequence[str] = ("transmissive", "transmissive"), cfl: float = 0.4):
        self.gas, self.n, self.cfl = gas, cells, cfl
        self.edges = np.linspace(domain[0], domain[1], cells + 1)
        self.dx = (domain[1] - domain[0]) / cells
        self.U = initial_averages(gas, self.edges, ic)
        self.bc = tuple(boundaries)
        self.inflow = (self.U[:, :1].copy(), self.U[:, -1:].copy())
        self.t = 0.0

    def _ghosts(self, U):
        G = np.empty((3, self.n + 4))
        G[:, 2:-2] = U
        for side, sl in enumerate((slice(0, 2), slice(-2, None))):
            kind = self.bc[side]
            if kind == "inflow":
                G[:, sl] = self.inflow[side]
            else:
                mirror = U[:, [1, 0]] if side == 0 else U[:, [-1, -2]]
                if kind == "transmissive":
                    G[:, sl] = U[:, :1] if side == 0 else U[:, -1:]
                elif kind == "slip-wall":
                    G[:, sl] = mirror
                    G[1, sl] *= -1
                else:
                    raise ValueError(f"unknown boundary '{kind}'")
        return G

    def rhs(self, U):
        gas = self.gas
        G = self._ghosts(U)
        rho, u, p, _ = _primitive(gas, G)
        W = np.array([rho, u, p])
        d = _mc(W[:, 1:-1] - W[:, :-2], W[:, 2:] - W[:, 1:-1])  # slopes in cells 1..n+2
        WL = W[:, 1:-1] - 0.5 * d  # left face value of cells 1..n+2
        WR = W[:, 1:-1] + 0.5 * d
        bad = ~(_admissible(gas, WL[0], WL[2]) & _admissible(gas, WR[0], WR[2]))
        if bad.any():
            WL[:, bad] = W[:, 1:-1][:, bad]
            WR[:, bad] = W[:, 1:-1][:, bad]
        # Faces between cells k and k+1 for k = 1..n+1 (ghost index); the interior faces are 1..n+1.
        l = WR[:, :-1]
        r = WL[:, 1:]
        F = self._hllc(l, r)
        return -(F[:, 1:] - F[:, :-1]) / self.dx

    def _hllc(self, l, r):
        gas = self.gas
        rl, ul, pl = l
        rr, ur, pr = r
        el, er = gas.energy_from_pressure(rl, pl), gas.energy_from_pressure(rr, pr)
        cl = np.sqrt(np.maximum(gas.sound_speed2_from_energy(rl, el), 0))
        cr = np.sqrt(np.maximum(gas.sound_speed2_from_energy(rr, er), 0))
        El, Er = rl * el + 0.5 * rl * ul * ul, rr * er + 0.5 * rr * ur * ur
        SL = np.minimum(ul - cl, ur - cr)
        SR = np.maximum(ul + cl, ur + cr)
        Ss = (pr - pl + rl * ul * (SL - ul) - rr * ur * (SR - ur)) / (rl * (SL - ul) - rr * (SR - ur))
        Fl = np.array([rl * ul, rl * ul * ul + pl, (El + pl) * ul])
        Fr = np.array([rr * ur, rr * ur * ur + pr, (Er + pr) * ur])
        Ul = np.array([rl, rl * ul, El])
        Ur = np.array([rr, rr * ur, Er])

        def star(rk, uk, pk, Ek, Sk):
            f = rk * (Sk - uk) / (Sk - Ss)
            return np.array([f, f * Ss, f * (Ek / rk + (Ss - uk) * (Ss + pk / (rk * (Sk - uk))))])

        Fsl = Fl + SL * (star(rl, ul, pl, El, SL) - Ul)
        Fsr = Fr + SR * (star(rr, ur, pr, Er, SR) - Ur)
        return np.where(SL >= 0, Fl, np.where(Ss >= 0, Fsl, np.where(SR > 0, Fsr, Fr)))

    def max_speed(self, U):
        rho, u, p, e = _primitive(self.gas, U)
        c2 = self.gas.sound_speed2_from_energy(rho, e)
        return float(np.max(np.abs(u) + np.sqrt(np.maximum(c2, 0))))

    def run(self, t_end: float, progress: bool = False) -> None:
        step = 0
        while self.t < t_end * (1 - 1e-14):
            dt = min(self.cfl * self.dx / self.max_speed(self.U), t_end - self.t)
            U0 = self.U
            U1 = U0 + dt * self.rhs(U0)
            U2 = 0.75 * U0 + 0.25 * (U1 + dt * self.rhs(U1))
            self.U = U0 / 3 + 2 / 3 * (U2 + dt * self.rhs(U2))
            if not np.all(np.isfinite(self.U)):
                raise FloatingPointError(f"reference solver blew up at t = {self.t}")
            self.t += dt
            step += 1
            if progress and step % 2000 == 0:
                print(f"  t = {self.t:.6g} / {t_end} ({step} steps)", flush=True)

    def primitives(self):
        rho, u, p, e = _primitive(self.gas, self.U)
        return {"rho": rho, "u": u, "p": p, "e": e}


def solve(gas: EquationOfState, domain, cells: int, t: float, ic: dict, boundaries=("transmissive",) * 2,
          cfl: float = 0.4, progress: bool = False) -> Solver:
    s = Solver(gas, domain, cells, ic, boundaries, cfl)
    s.run(t, progress)
    return s


def block_average(values: np.ndarray, cells: int) -> np.ndarray:
    n = values.size
    if n % cells:
        raise ValueError(f"cannot average {n} cells down to {cells}")
    return values.reshape(cells, n // cells).mean(axis=1)
