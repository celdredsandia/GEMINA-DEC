"""Exact solution of the 1D Euler Riemann problem for a general convex equation of state.

The equation of state is any :class:`gemina_workflows.eos.EquationOfState` (the Gruneisen family of the
``compressible-euler`` Hamiltonian). The solver follows Colella and Glaz (J. Comput. Phys. 59, 1985) and
Kamm (LA-UR-15-21616, 2015): each nonlinear wave is a shock (the Hugoniot, explicit in rho for the
Gruneisen family) or a rarefaction (the isentrope, with the Riemann invariant integrated by composite
Gauss-Legendre quadrature in ln rho), and the star pressure solves f_L(p) + f_R(p) + u_R - u_L = 0. When
the two rarefactions cannot meet, a vacuum forms between them.

The waves must be classical: the fundamental derivative G = 1 + rho/(2 c^2) dc^2/drho must stay
positive along them (checked; :class:`NonConvexError` otherwise). Non-classical (BZT) problems need a
numerical reference instead (:mod:`gemina_workflows.reference_fv`).

    from gemina_workflows import eos, riemann_exact
    gas = eos.create({"type": "stiffened-gas", "gamma": 4.4, "p_inf": 6e8})
    sol = riemann_exact.ExactRiemann(gas, (1000, 0, 1e9), (1000, 0, 1e5), x0=0.5)
    sol.p_star, sol.state_at(0.6, 1e-4)
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Callable, Sequence

from .eos import EquationOfState, Nasg

# Gauss-Legendre nodes and weights on [-1, 1].
_X8 = (-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
       0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
_W8 = (0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
       0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)


class RiemannSolverError(ValueError):
    """The solver failed (no bracket, a state outside the equation of state's domain)."""


class NonConvexError(RiemannSolverError):
    """A wave crosses a region with a negative fundamental derivative (non-classical waves)."""


def brent(f: Callable[[float], float], a: float, b: float, fa: float | None = None, fb: float | None = None,
          rtol: float = 4e-16, maxiter: int = 300) -> float:
    """A root of f in [a, b] (f(a) and f(b) of opposite signs), by Brent's method."""
    fa = f(a) if fa is None else fa
    fb = f(b) if fb is None else fb
    if fa == 0:
        return a
    if fb == 0:
        return b
    if (fa > 0) == (fb > 0):
        raise RiemannSolverError(f"no sign change on [{a}, {b}] ({fa}, {fb})")
    c, fc = a, fa
    d = e = b - a
    for _ in range(maxiter):
        if (fb > 0) == (fc > 0):
            c, fc = a, fa
            d = e = b - a
        if abs(fc) < abs(fb):
            a, b, c = b, c, b
            fa, fb, fc = fb, fc, fb
        tol = 2 * rtol * abs(b) + 1e-300
        m = 0.5 * (c - b)
        if abs(m) <= tol or fb == 0:
            return b
        if abs(e) >= tol and abs(fa) > abs(fb):
            s = fb / fa
            if a == c:
                p, q = 2 * m * s, 1 - s
            else:
                q, r = fa / fc, fb / fc
                p = s * (2 * m * q * (q - r) - (b - a) * (r - 1))
                q = (q - 1) * (r - 1) * (s - 1)
            if p > 0:
                q = -q
            p = abs(p)
            if 2 * p < min(3 * m * q - abs(tol * q), abs(e * q)):
                e, d = d, p / q
            else:
                d = e = m
        else:
            d = e = m
        a, fa = b, fb
        b += d if abs(d) > tol else (tol if m > 0 else -tol)
        fb = f(b)
    return b


@dataclass(frozen=True)
class Primitive:
    rho: float
    u: float
    p: float


class _Side:
    """One side of the problem: its state, isentrope, Hugoniot and (if a rarefaction) fan table."""

    def __init__(self, gas: EquationOfState, s: Primitive, sign: float):
        self.gas, self.s, self.sign = gas, s, sign  # sign -1 on the left, +1 on the right
        self.eta = gas.entropy(s.rho, s.p)
        if not math.isfinite(self.eta):
            raise RiemannSolverError(f"no state with rho = {s.rho}, p = {s.p} for {gas.describe()}")
        self.e = gas.energy_from_pressure(s.rho, s.p)
        self.c = self.sound(s.rho)
        self.rho_min = max(gas.min_density, 0.0)
        self._p_vac = None

    # ----------------------------------------------------------------- isentrope
    def sound(self, rho: float) -> float:
        c2 = self.gas.sound_speed2(rho, self.eta)
        if not c2 > 0:
            raise RiemannSolverError(f"loss of hyperbolicity (c^2 = {c2}) at rho = {rho}")
        return math.sqrt(c2)

    def invariant(self, ra: float, rb: float) -> float:
        """integral_ra^rb c / rho drho along the isentrope."""
        if ra == rb:
            return 0.0
        la, lb = math.log(ra), math.log(rb)
        pieces = max(1, int(math.ceil(abs(lb - la) / 0.02)))
        h = (lb - la) / pieces
        total = 0.0
        for k in range(pieces):
            mid = la + (k + 0.5) * h
            for x, w in zip(_X8, _W8):
                total += 0.5 * h * w * self.sound(math.exp(mid + 0.5 * h * x))
        return total

    def p_isentrope(self, rho: float) -> float:
        return self.gas.pressure(rho, self.eta)

    def rho_isentrope(self, p: float) -> float:
        lo = self.s.rho
        f = lambda lr: self.p_isentrope(math.exp(lr)) - p  # noqa: E731
        if p == self.s.p:
            return self.s.rho
        if p < self.s.p:
            hi, lo = math.log(self.s.rho), math.log(self.s.rho)
            for _ in range(400):
                lo -= 1.0
                if self.rho_min > 0 and math.exp(lo) <= self.rho_min:
                    lo = math.log(self.rho_min * (1 + 1e-12))
                    break
                if f(lo) < 0:
                    break
            return math.exp(brent(f, lo, hi))
        lo, hi = math.log(self.s.rho), math.log(self.s.rho)
        rmax = self.gas.max_density
        for _ in range(400):
            nxt = hi + 0.5
            if math.isfinite(rmax) and math.exp(nxt) >= rmax:
                nxt = math.log(rmax) + math.log1p(-1e-14)
            hi = nxt
            if f(hi) > 0:
                break
        return math.exp(brent(f, lo, hi))

    def p_vacuum(self) -> float:
        """The pressure the isentrope reaches as rho -> its lower limit."""
        if self._p_vac is None:
            r = self.rho_min * (1 + 1e-12) if self.rho_min > 0 else self.s.rho * 1e-14
            self._p_vac = self.p_isentrope(r)
        return self._p_vac

    def vacuum_invariant(self) -> float:
        """integral_0^rho_K c / rho drho (power-law tail added below rho_K 1e-14)."""
        if self.rho_min > 0:
            raise RiemannSolverError("vacuum: the equation of state is tabulated above a positive density")
        r1 = self.s.rho * 1e-14
        I = self.invariant(r1, self.s.rho)
        c1, c2 = self.sound(r1), self.sound(r1 * 1.0001)
        alpha = math.log(c2 / c1) / math.log(1.0001)
        if not alpha > 0:
            raise RiemannSolverError("vacuum: the sound speed does not vanish with the density")
        return I + c1 / alpha

    # ----------------------------------------------------------------- Hugoniot
    def hugoniot(self, rho: float) -> float:
        """Pressure on the Hugoniot through the side's state at density rho (inf beyond the limit)."""
        ec, pc, G = self.gas.cold(rho)
        dv = 1 / self.s.rho - 1 / rho
        D = 1 - 0.5 * G * rho * dv
        if not D > 0:
            return math.inf
        cvT = (self.e - ec + 0.5 * (pc + self.s.p) * dv) / D
        return pc + G * rho * cvT

    def rho_shock(self, p: float) -> float:
        f = lambda r: self.hugoniot(r) - p  # noqa: E731
        lo, hi = self.s.rho, self.s.rho
        rmax = self.gas.max_density
        for _ in range(2000):
            nxt = hi * 1.05
            if math.isfinite(rmax) and nxt >= rmax:
                nxt = 0.5 * (hi + rmax)
            if f(nxt) > 0:
                lo, hi = hi, nxt
                break
            hi = nxt
        else:
            raise RiemannSolverError(f"no shock reaches p = {p}")
        # Tighten: f may be +inf past the compression limit; bisect until finite.
        a, b = lo, hi
        while not math.isfinite(f(b)):
            b = 0.5 * (a + b)
            if f(b) < 0:
                a, b = b, hi
                hi = 0.5 * (b + hi)
                b = hi
        return brent(f, a, b)

    # ----------------------------------------------------------------- wave function
    def f(self, p: float) -> float:
        """Velocity change across the wave to the star pressure p (Toro's f_K)."""
        if p > self.s.p:
            r = self.rho_shock(p)
            return math.sqrt((p - self.s.p) * (1 / self.s.rho - 1 / r))
        return -self.invariant(self.rho_isentrope(p), self.s.rho)

    def check_convex(self, r_star: float) -> None:
        lo, hi = sorted((r_star, self.s.rho))
        if hi <= lo:
            return
        for k in range(33):
            r = lo * (hi / lo) ** (k / 32)
            if self.gas.fundamental_derivative(r, self.eta) <= 0:
                raise NonConvexError(f"negative fundamental derivative at rho = {r} on the {self.name} wave")

    @property
    def name(self) -> str:
        return "left" if self.sign < 0 else "right"


class _Fan:
    """A rarefaction fan: rho(xi) from a table of the isentrope refined by Brent's method."""

    def __init__(self, side: _Side, r_tail: float, nodes: int = 400):
        self.side = side
        rK = side.s.rho
        # A stiffened (or ideal) gas without covolume is an ideal gas in p + p_inf: closed-form fans.
        g = side.gas
        self.gamma = g.gamma if isinstance(g, Nasg) and g.b == 0 else None
        if self.gamma is not None:
            return
        self.r = [rK * (r_tail / rK) ** (k / nodes) for k in range(nodes + 1)]
        self.I = [0.0]  # integral from r[k] to rK
        for k in range(nodes):
            self.I.append(self.I[-1] + side.invariant(self.r[k + 1], self.r[k]))
        self.xi = [self._xi(r, I) for r, I in zip(self.r, self.I)]

    def _xi(self, r: float, I: float) -> float:
        s = self.side
        u = s.s.u - s.sign * I
        return u + s.sign * s.sound(r)

    def state(self, xi: float) -> Primitive:
        s = self.side
        if self.gamma is not None:
            g, K = self.gamma, s.s
            c = 2 / (g + 1) * (s.c - s.sign * 0.5 * (g - 1) * (K.u - xi))
            u = 2 / (g + 1) * (-s.sign * s.c + 0.5 * (g - 1) * K.u + xi)
            ratio = max(c, 0.0) / s.c
            r = K.rho * ratio ** (2 / (g - 1))
            return Primitive(r, u, (K.p + s.gas.p_inf) * ratio ** (2 * g / (g - 1)) - s.gas.p_inf)
        xs = self.xi
        # xs is monotone (increasing on the left, decreasing on the right) for a classical fan.
        inc = xs[-1] > xs[0]
        lo, hi = 0, len(xs) - 1
        while hi - lo > 1:
            mid = (lo + hi) // 2
            if (xs[mid] <= xi) == inc:
                lo = mid
            else:
                hi = mid
        rk, Ik = self.r[lo], self.I[lo]

        def g(lr: float) -> float:
            r = math.exp(lr)
            return self._xi(r, Ik + s.invariant(r, rk)) - xi

        a, b = math.log(self.r[lo]), math.log(self.r[hi])
        ga, gb = g(a), g(b)
        if ga == 0 or gb == 0 or (ga > 0) != (gb > 0):
            lr = brent(g, a, b, ga, gb) if (ga > 0) != (gb > 0) else (a if ga == 0 else b)
        else:
            lr = a if abs(ga) < abs(gb) else b
        r = math.exp(lr)
        u = s.s.u - s.sign * (Ik + s.invariant(r, rk))
        return Primitive(r, u, s.p_isentrope(r))


class ExactRiemann:
    """The exact solution of one Riemann problem. ``left`` and ``right`` are (rho, u, p)."""

    def __init__(self, gas: EquationOfState, left: Sequence[float], right: Sequence[float], x0: float = 0.0):
        self.gas, self.x0 = gas, x0
        self.left, self.right = Primitive(*map(float, left)), Primitive(*map(float, right))
        L, R = _Side(gas, self.left, -1.0), _Side(gas, self.right, 1.0)
        self._L, self._R = L, R
        du = self.right.u - self.left.u
        p_low = max(L.p_vacuum(), R.p_vacuum())
        F = lambda p: L.f(p) + R.f(p) + du  # noqa: E731
        self.vacuum = False
        span = abs(self.left.p) + abs(self.right.p) + abs(p_low)
        p_floor = p_low + 1e-13 * span
        if F(p_floor) >= 0:
            self.vacuum = True
            if L.p_vacuum() != R.p_vacuum() and abs(L.p_vacuum() - R.p_vacuum()) > 1e-12 * span:
                raise RiemannSolverError("vacuum between isentropes with different limiting pressures")
            I_L, I_R = L.vacuum_invariant(), R.vacuum_invariant()
            if du < I_L + I_R:
                raise RiemannSolverError("inconsistent vacuum test")
            self.p_star, self.u_star = p_low, math.nan
            self.rho_star_left = self.rho_star_right = 0.0
            self.wave_left = self.wave_right = "rarefaction"
            self.head_speed_left, self.tail_speed_left = self.left.u - L.c, self.left.u + I_L
            self.tail_speed_right, self.head_speed_right = self.right.u - I_R, self.right.u + R.c
            L.check_convex(self.left.rho * 1e-6)
            R.check_convex(self.right.rho * 1e-6)
            self._fan_L = _Fan(L, self.left.rho * 1e-14)
            self._fan_R = _Fan(R, self.right.rho * 1e-14)
            return
        hi = max(self.left.p, self.right.p, p_floor + span)
        for _ in range(200):
            if F(hi) > 0:
                break
            hi = p_floor + 2 * (hi - p_floor)
        lo = p_floor
        if self.left.p > lo and F(min(self.left.p, self.right.p)) < 0:
            lo = min(self.left.p, self.right.p)
        p = brent(F, lo, hi, rtol=1e-15)
        self.p_star = p
        self.u_star = 0.5 * (self.left.u + self.right.u) + 0.5 * (R.f(p) - L.f(p))
        self._fan_L = self._fan_R = None
        for side, nm in ((L, "left"), (R, "right")):
            if p > side.s.p:
                r = side.rho_shock(p)
                side.check_convex(r)
                j = math.sqrt((p - side.s.p) / (1 / side.s.rho - 1 / r))
                S = side.s.u + side.sign * j / side.s.rho
                setattr(self, f"rho_star_{nm}", r)
                setattr(self, f"wave_{nm}", "shock")
                head = tail = S
            else:
                r = side.rho_isentrope(p)
                side.check_convex(r)
                setattr(self, f"rho_star_{nm}", r)
                setattr(self, f"wave_{nm}", "rarefaction")
                head = side.s.u + side.sign * side.c
                tail = self.u_star + side.sign * side.sound(r)
                if r != side.s.rho:
                    setattr(self, f"_fan_{nm[0].upper()}", _Fan(side, r))
            setattr(self, f"head_speed_{nm}", head)
            setattr(self, f"tail_speed_{nm}", tail)

    # ----------------------------------------------------------------------------- evaluation

    def wave_positions(self, t: float) -> list[float]:
        c = self.u_star if not self.vacuum else 0.5 * (self.tail_speed_left + self.tail_speed_right)
        speeds = [self.head_speed_left, self.tail_speed_left, c, self.tail_speed_right, self.head_speed_right]
        return [self.x0 + s * t for s in speeds]

    def state_at(self, x: float, t: float) -> Primitive:
        if t <= 0:
            return self.left if x < self.x0 else self.right
        xi = (x - self.x0) / t
        if xi < self.head_speed_left:
            return self.left
        if xi >= self.head_speed_right:
            return self.right
        if self.vacuum:
            if xi < self.tail_speed_left:
                return self._fan_L.state(xi)
            if xi >= self.tail_speed_right:
                return self._fan_R.state(xi)
            return Primitive(0.0, xi, self.p_star)
        if xi < self.u_star:
            if xi < self.tail_speed_left and self._fan_L is not None:
                return self._fan_L.state(xi)
            return Primitive(self.rho_star_left, self.u_star, self.p_star)
        if xi >= self.tail_speed_right and self._fan_R is not None:
            return self._fan_R.state(xi)
        return Primitive(self.rho_star_right, self.u_star, self.p_star)

    def values(self, st: Primitive) -> dict[str, float]:
        if st.rho > 0:
            e = self.gas.energy_from_pressure(st.rho, st.p)
        else:
            e = 0.0
        return {"rho": st.rho, "u": st.u, "p": st.p, "e": e, "m": st.rho * st.u,
                "E": st.rho * e + 0.5 * st.rho * st.u * st.u}

    def sample(self, x: Sequence[float], t: float) -> dict[str, list[float]]:
        out: dict[str, list[float]] = {k: [] for k in ("rho", "u", "p", "e", "m", "E")}
        for xi in x:
            for k, v in self.values(self.state_at(xi, t)).items():
                out[k].append(v)
        return out

    def cell_averages(self, edges: Sequence[float], t: float) -> dict[str, list[float]]:
        """Averages over the cells between consecutive ``edges``, split at the wave fronts, with 8-point
        Gauss-Legendre quadrature on each piece (four sub-pieces inside fans)."""
        fronts = sorted(self.wave_positions(t)) if t > 0 else [self.x0]
        fans = []
        if t > 0:
            fans.append((self.x0 + self.head_speed_left * t, self.x0 + self.tail_speed_left * t))
            fans.append((self.x0 + self.tail_speed_right * t, self.x0 + self.head_speed_right * t))
        out: dict[str, list[float]] = {k: [] for k in ("rho", "u", "p", "e", "m", "E")}
        for a, b in zip(edges, edges[1:]):
            cuts = [a] + [f for f in fronts if a < f < b] + [b]
            total = dict.fromkeys(out, 0.0)
            for lo, hi in zip(cuts, cuts[1:]):
                mid0 = 0.5 * (lo + hi)
                sub = 4 if any(f0 < mid0 < f1 for f0, f1 in fans) else 1
                h = (hi - lo) / sub
                for k in range(sub):
                    mid, half = lo + (k + 0.5) * h, 0.5 * h
                    for node, weight in zip(_X8, _W8):
                        for key, v in self.values(self.state_at(mid + half * node, t)).items():
                            total[key] += weight * half * v
            for key in out:
                out[key].append(total[key] / (b - a))
        return out
