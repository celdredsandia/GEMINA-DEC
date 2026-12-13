"""Equations of state of the ``compressible-euler`` Hamiltonian, mirroring ``equation_of_state.hpp``.

Every equation of state is a fundamental relation e(rho, eta) (specific internal energy as a function of
density and specific entropy) of the Gruneisen family

    e = e_c(rho) + c_v T,   T = exp(L(rho) + eta / c_v),   p = p_c(rho) + Gamma(rho) rho c_v T,

with p_c = rho^2 e_c' and Gamma = rho L'. :func:`from_hamiltonian` builds one from a run config's
``model.hamiltonian`` block (``eos: {...}`` or the ideal-gas keys ``gamma`` and ``gas_constant``)::

    from gemina_workflows import eos
    gas = eos.from_hamiltonian({"type": "compressible-euler", "eos": {"type": "stiffened-gas", "gamma": 4.4,
                                                                         "p_inf": 6e8}})
    eta = gas.entropy(rho, p)          # specific entropy of (rho, p)
    p, T, e = gas.pressure(rho, eta), gas.temperature(rho, eta), gas.energy(rho, eta)

Functions accept floats or numpy arrays.
"""

from __future__ import annotations

import math
from dataclasses import dataclass
from typing import Any

try:  # numpy is optional for scalar use
    import numpy as _np
except ImportError:  # pragma: no cover
    _np = None


def _exp(x):
    return _np.exp(x) if _np is not None and not isinstance(x, float) else math.exp(x)


def _log(x):
    return _np.log(x) if _np is not None and not isinstance(x, float) else math.log(x)


class EosError(ValueError):
    """An invalid equation-of-state block or a state outside the equation of state's domain."""


@dataclass
class Curves:
    ec: Any
    ec1: Any
    ec2: Any
    L: Any
    L1: Any
    L2: Any


class EquationOfState:
    """Base of the Gruneisen family (see the module docstring). Subclasses define :meth:`curves`."""

    type: str = ""
    cv: float = 1.0
    max_density: float = math.inf
    min_density: float = 0.0

    def __init__(self, block: dict):
        self.block = dict(block)

    def curves(self, rho) -> Curves:  # pragma: no cover - abstract
        raise NotImplementedError

    # ------------------------------------------------------------------ fundamental relation

    def temperature(self, rho, eta):
        c = self.curves(rho)
        return _exp(c.L + eta / self.cv)

    def energy(self, rho, eta):
        """Specific internal energy e(rho, eta)."""
        c = self.curves(rho)
        return c.ec + self.cv * _exp(c.L + eta / self.cv)

    def pressure(self, rho, eta):
        c = self.curves(rho)
        T = _exp(c.L + eta / self.cv)
        return rho * rho * (c.ec1 + self.cv * T * c.L1)

    def sound_speed2(self, rho, eta):
        """Adiabatic sound speed squared (dp/drho) at constant eta."""
        c = self.curves(rho)
        T = _exp(c.L + eta / self.cv)
        r2 = rho * rho
        return 2 * rho * c.ec1 + r2 * c.ec2 + self.cv * T * (2 * rho * c.L1 + r2 * c.L2 + r2 * c.L1 * c.L1)

    def chemical_potential(self, rho, eta):
        return self.energy(rho, eta) + self.pressure(rho, eta) / rho - self.temperature(rho, eta) * eta

    # ------------------------------------------------------------------ inversions

    def entropy(self, rho, p):
        """Specific entropy of the state (rho, p); NaN where no state with T > 0 exists."""
        c = self.curves(rho)
        T = (p - rho * rho * c.ec1) / (rho * rho * self.cv * c.L1)
        if _np is not None and not isinstance(T, float):
            T = _np.where(T > 0, T, _np.nan)
            return self.cv * (_np.log(T) - c.L)
        if not T > 0:
            return math.nan
        return self.cv * (math.log(T) - c.L)

    def temperature_from_energy(self, rho, e):
        return (e - self.curves(rho).ec) / self.cv

    def pressure_from_energy(self, rho, e):
        """p(rho, e), the incomplete form of the equation of state."""
        c = self.curves(rho)
        T = (e - c.ec) / self.cv
        return rho * rho * (c.ec1 + self.cv * T * c.L1)

    def energy_from_pressure(self, rho, p):
        c = self.curves(rho)
        T = (p - rho * rho * c.ec1) / (rho * rho * self.cv * c.L1)
        return c.ec + self.cv * T

    def cold(self, rho):
        """(e_c, p_c, Gamma) at rho: e = e_c + c_v T and p = p_c + Gamma rho c_v T."""
        c = self.curves(rho)
        return c.ec, rho * rho * c.ec1, rho * c.L1

    def sound_speed2_from_energy(self, rho, e):
        c = self.curves(rho)
        T = (e - c.ec) / self.cv
        r2 = rho * rho
        return 2 * rho * c.ec1 + r2 * c.ec2 + self.cv * T * (2 * rho * c.L1 + r2 * c.L2 + r2 * c.L1 * c.L1)

    def fundamental_derivative(self, rho, eta, h: float = 1e-4):
        """G = 1 + rho/(2 c^2) (dc^2/drho)_eta (by a central difference): G < 0 is the BZT region."""
        c2 = self.sound_speed2(rho, eta)
        d = (self.sound_speed2(rho * (1 + h), eta) - self.sound_speed2(rho * (1 - h), eta)) / (2 * h * rho)
        return 1 + rho * d / (2 * c2)

    def describe(self) -> str:
        keys = ", ".join(f"{k}: {v}" for k, v in self.block.items() if k != "type")
        return f"{self.type} ({keys})" if keys else self.type


class Nasg(EquationOfState):
    """Noble-Abel stiffened gas: p = (gamma - 1) rho c_v T / (1 - b rho) - p_inf, e = c_v T + p_inf (1/rho - b) + q."""

    def __init__(self, block: dict, gamma: float, cv: float, p_inf: float = 0.0, b: float = 0.0, q: float = 0.0):
        super().__init__(block)
        self.type = block.get("type", "noble-abel-stiffened-gas")
        self.gamma, self.cv, self.p_inf, self.b, self.q = gamma, cv, p_inf, b, q
        self.L0 = -math.log((gamma - 1) * cv)
        self.max_density = 1 / b if b > 0 else math.inf

    def curves(self, rho):
        g, b, pinf = self.gamma, self.b, self.p_inf
        w = 1 - b * rho
        return Curves(pinf * (1 / rho - b) + self.q, -pinf / (rho * rho), 2 * pinf / (rho * rho * rho),
                      (g - 1) * _log(rho / w) + self.L0, (g - 1) / (rho * w),
                      -(g - 1) * (1 - 2 * b * rho) / (rho * rho * w * w))


class IdealGas(Nasg):
    """p = rho^gamma exp(eta / c_v) = rho R T, e = c_v T, c_v = R / (gamma - 1)."""

    def __init__(self, block: dict, gamma: float, R: float):
        super().__init__(block, gamma, R / (gamma - 1))
        self.type = "ideal-gas"
        self.R = R

    def pressure(self, rho, eta):
        return rho ** self.gamma * _exp(eta / self.cv)

    def entropy(self, rho, p):
        if _np is not None and not isinstance(p, float):
            p = _np.where(p > 0, p, _np.nan)
            return self.cv * _np.log(p / rho ** self.gamma)
        return self.cv * math.log(p / rho ** self.gamma) if p > 0 else math.nan


class VanDerWaals(EquationOfState):
    """p = rho R T / (1 - b rho) - a rho^2, e = c_v T - a rho, c_v = R / (gamma - 1)."""

    type = "van-der-waals"

    def __init__(self, block: dict, a: float, b: float, gamma: float, R: float):
        super().__init__(block)
        self.a, self.b, self.d, self.cv = a, b, gamma - 1, R / (gamma - 1)
        self.L0 = -math.log(R)
        self.max_density = 1 / b if b > 0 else math.inf

    def curves(self, rho):
        a, b, d = self.a, self.b, self.d
        w = 1 - b * rho
        return Curves(-a * rho, -a + 0 * rho, 0 * rho, d * _log(rho / w) + self.L0, d / (rho * w),
                      -d * (1 - 2 * b * rho) / (rho * rho * w * w))


class Jwl(EquationOfState):
    """Jones-Wilkins-Lee with a constant c_v (see equation_of_state.cpp)."""

    type = "jwl"

    def __init__(self, block: dict, A, B, R1, R2, omega, rho0, cv, q):
        super().__init__(block)
        self.A, self.B, self.R1, self.R2, self.w, self.r0, self.cv, self.q = A, B, R1, R2, omega, rho0, cv, q
        self.L0 = -math.log(omega * cv)

    def curves(self, rho):
        A, B, R1, R2, r0, w = self.A, self.B, self.R1, self.R2, self.r0, self.w
        V = r0 / rho
        x1, x2 = _exp(-R1 * V), _exp(-R2 * V)
        return Curves(A / (R1 * r0) * x1 + B / (R2 * r0) * x2 + self.q, (A * x1 + B * x2) / (rho * rho),
                      (A * x1 * (R1 * V - 2) + B * x2 * (R2 * V - 2)) / (rho * rho * rho),
                      w * _log(rho) + self.L0, w / rho, -w / (rho * rho))


class MieGruneisen(EquationOfState):
    """Mie-Gruneisen with the linear U_s-u_p Hugoniot reference and Gamma rho = Gamma0 rho0 (see the C++)."""

    type = "mie-gruneisen"

    _XQ = (-0.9602898564975363, -0.7966664774136267, -0.5255324099163290, -0.1834346424956498,
           0.1834346424956498, 0.5255324099163290, 0.7966664774136267, 0.9602898564975363)
    _WQ = (0.1012285362903763, 0.2223810344533745, 0.3137066458778873, 0.3626837833783620,
           0.3626837833783620, 0.3137066458778873, 0.2223810344533745, 0.1012285362903763)

    def __init__(self, block: dict, rho0, c0, s, Gamma0, cv, chi_lo, chi_hi, cells):
        super().__init__(block)
        self.r0, self.c0, self.s, self.G0, self.cv = rho0, c0, s, Gamma0, cv
        self.lo, self.hi, self.n = chi_lo, chi_hi, cells
        self.L0 = -math.log(Gamma0 * cv)
        self.h = (chi_hi - chi_lo) / cells
        self.max_density = rho0 / (1 - chi_hi)
        self.min_density = rho0 / (1 - chi_lo)
        n, h, G0 = cells, self.h, Gamma0
        node = lambda i: chi_lo + i * h  # noqa: E731

        def step(a, b, ea):
            total = 0.0
            for x, wq in zip(self._XQ, self._WQ):
                xx = 0.5 * (a + b) + 0.5 * (b - a) * x
                total += 0.5 * (b - a) * wq * math.exp(G0 * (b - xx)) * self._g(xx)
            return math.exp(G0 * (b - a)) * ea + total

        e = [0.0] * (n + 1)
        i0 = min(max(int(round(-chi_lo / h)), 0), n)
        e[i0] = step(0.0, node(i0), 0.0)
        for i in range(i0, n):
            e[i + 1] = step(node(i), node(i + 1), e[i])
        for i in range(i0, 0, -1):
            e[i - 1] = step(node(i), node(i - 1), e[i])
        d = [G0 * e[i] + self._g(node(i)) for i in range(n + 1)]
        if _np is not None:
            self._e, self._d = _np.array(e), _np.array(d)
        else:  # pragma: no cover
            self._e, self._d = e, d

    def _g(self, x):
        w = 1 - self.s * x
        return self.c0 * self.c0 * x * (1 - 0.5 * self.G0 * x) / (w * w)

    def curves(self, rho):
        r0, h = self.r0, self.h
        chi = 1 - r0 / rho
        scalar = isinstance(chi, float)
        x = _np.atleast_1d(_np.asarray(chi, dtype=float))
        if _np.any(~((x >= self.lo) & (x <= self.hi))):
            raise EosError(f"mie-gruneisen: density outside the tabulated range "
                           f"[{r0 / (1 - self.lo)}, {r0 / (1 - self.hi)}] (widen chi_range)")
        i = _np.minimum(((x - self.lo) / h).astype(int), self.n - 1)
        t = (x - (self.lo + i * h)) / h
        e0, e1, m0, m1 = self._e[i], self._e[i + 1], self._d[i] * h, self._d[i + 1] * h
        t2, t3 = t * t, t * t * t
        ech = (2 * t3 - 3 * t2 + 1) * e0 + (t3 - 2 * t2 + t) * m0 + (-2 * t3 + 3 * t2) * e1 + (t3 - t2) * m1
        d1 = ((6 * t2 - 6 * t) * e0 + (3 * t2 - 4 * t + 1) * m0 + (-6 * t2 + 6 * t) * e1 + (3 * t2 - 2 * t) * m1) / h
        d2 = ((12 * t - 6) * e0 + (6 * t - 4) * m0 + (-12 * t + 6) * e1 + (6 * t - 2) * m1) / (h * h)
        r = _np.atleast_1d(_np.asarray(rho, dtype=float))
        r2 = r * r
        out = Curves(ech, d1 * r0 / r2, d2 * r0 * r0 / (r2 * r2) - 2 * d1 * r0 / (r2 * r),
                     self.G0 * x + self.L0, self.G0 * r0 / r2, -2 * self.G0 * r0 / (r2 * r))
        if scalar:
            out = Curves(*(float(v[0]) for v in (out.ec, out.ec1, out.ec2, out.L, out.L1, out.L2)))
        return out


TYPES = ("ideal-gas", "stiffened-gas", "noble-abel", "noble-abel-stiffened-gas", "van-der-waals", "jwl",
         "mie-gruneisen")


#: The keys of each type, and those that must be given.
KEYS = {
    "ideal-gas": (("gamma", "gas_constant"), ()),
    "stiffened-gas": (("gamma", "p_inf", "cv", "q"), ()),
    "noble-abel": (("gamma", "b", "cv", "q"), ()),
    "noble-abel-stiffened-gas": (("gamma", "p_inf", "b", "cv", "q"), ()),
    "van-der-waals": (("a", "b", "gamma", "gas_constant"), ()),
    "jwl": (("A", "B", "R1", "R2", "omega", "rho0", "cv", "q"), ("A", "B", "R1", "R2", "omega", "rho0")),
    "mie-gruneisen": (("rho0", "c0", "s", "Gamma0", "cv", "chi_range", "table_cells"), ("rho0", "c0", "s", "Gamma0")),
}
_POSITIVE = {"gas_constant", "cv", "R1", "R2", "omega", "rho0", "c0", "Gamma0"}
_NONNEGATIVE = {"p_inf", "b", "a", "s"}


def _check(block: dict) -> None:
    """The checks of EquationOfState::create in C++: known keys, required keys and their signs."""
    t = block["type"]
    if t not in KEYS:
        raise EosError(f"unknown equation of state '{t}' (one of {', '.join(TYPES)})")
    allowed, required = KEYS[t]
    extra = set(block) - set(allowed) - {"type"}
    if extra:
        raise EosError(f"{t}: unknown keys {', '.join(sorted(extra))}")
    missing = [k for k in required if k not in block]
    if missing:
        raise EosError(f"{t} needs {', '.join(missing)}")
    for k, v in block.items():
        if k in ("type", "chi_range", "table_cells"):
            continue
        v = float(v)
        if not math.isfinite(v) or (k in _POSITIVE and not v > 0) or (k in _NONNEGATIVE and not v >= 0):
            raise EosError(f"{t}: bad value {k} = {v}")
    if "gamma" in allowed and not float(block.get("gamma", 1.4)) > 1:
        raise EosError(f"{t}: gamma must be greater than 1")


def create(block: dict) -> EquationOfState:
    """An equation of state from an ``eos`` block (the keys of EquationOfState::create in C++)."""
    if not isinstance(block, dict) or "type" not in block:
        raise EosError("an eos block needs a 'type'")
    _check(block)
    t = block["type"]
    f = lambda k, d=None: float(block[k]) if k in block else d  # noqa: E731
    if t == "ideal-gas":
        return IdealGas(block, f("gamma", 1.4), f("gas_constant", 1.0))
    if t in ("stiffened-gas", "noble-abel", "noble-abel-stiffened-gas"):
        g = f("gamma", 1.4)
        return Nasg(block, g, f("cv", 1 / (g - 1)), f("p_inf", 0.0), f("b", 0.0), f("q", 0.0))
    if t == "van-der-waals":
        return VanDerWaals(block, f("a", 0.0), f("b", 0.0), f("gamma", 1.4), f("gas_constant", 1.0))
    if t == "jwl":
        return Jwl(block, f("A"), f("B"), f("R1"), f("R2"), f("omega"), f("rho0"), f("cv", 1.0), f("q", 0.0))
    if t == "mie-gruneisen":
        s = f("s", 0.0)
        lo, hi = block.get("chi_range", (-1.0, 0.9 / s if s > 0 else 0.9))
        return MieGruneisen(block, f("rho0"), f("c0"), s, f("Gamma0"), f("cv", 1.0), float(lo), float(hi),
                            int(block.get("table_cells", 4096)))
    raise EosError(f"unknown equation of state '{t}' (one of {', '.join(TYPES)})")


def from_hamiltonian(ham: dict | None) -> EquationOfState:
    """The equation of state of a ``compressible-euler`` Hamiltonian block."""
    ham = ham or {}
    if "eos" in ham:
        return create(ham["eos"])
    gamma, R = float(ham.get("gamma", 1.4)), float(ham.get("gas_constant", 1.0))
    return IdealGas({"type": "ideal-gas", "gamma": gamma, "gas_constant": R}, gamma, R)


def canonical(block: dict | None) -> dict:
    """An eos block with defaults filled in, for comparing equations of state. ``block`` is an eos block
    or a ``compressible-euler`` Hamiltonian block."""
    block = block or {}
    e = create(block) if block.get("type") in TYPES else from_hamiltonian(block)
    out = {"type": e.type}
    for k, v in sorted(e.block.items()):
        if k != "type":
            out[k] = v
    if e.type == "ideal-gas":
        out = {"type": "ideal-gas", "gamma": float(e.gamma), "gas_constant": float(e.R)}
    return out
