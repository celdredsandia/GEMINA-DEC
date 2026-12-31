"""Fourier symbols of the stars on a uniform periodic grid.

On that grid every star is a tensor product of circulant matrices, and for a wave along one axis the discrete
eigenvalue of the Hodge Laplacian is lambda_h h^2 = 4 sin^2(xi/2) a(xi) / b(xi), with xi = k h, a the symbol of
the one-dimensional 1-form mass matrix and b that of the 0-form mass matrix, both divided by their grid measure.
In 2D and 3D the eigenvalue of a wave is the sum of those of its components, for both families of k-forms. The discrete
geometric star is no tensor product; its two families in 2D are in discrete_geometric().
"""

import numpy as np
from numpy.polynomial import Polynomial

GAUSS = np.polynomial.legendre.leggauss(12)


def cosine_series(center, *sides):
    return lambda xi: center + sum(2 * c * np.cos((j + 1) * xi) for j, c in enumerate(sides))


D4 = cosine_series(26 / 24, -1 / 24)  # cell average -> value at the centre
D6 = cosine_series(2134 / 1920, -116 / 1920, 9 / 1920)
C4 = cosine_series(22 / 24, 1 / 24)  # values at points -> cell average
C6 = cosine_series(5178 / 5760, 308 / 5760, -17 / 5760)


def galerkin_difference(p):
    """Mass and stiffness symbols (h = 1) of the Galerkin difference functions of odd degree p."""
    nodes = np.arange(-(p - 1) // 2, (p + 1) // 2 + 1)  # nodes of the interpolant on the cell [0, 1]
    basis = []
    for j in nodes:
        others = [m for m in nodes if m != j]
        basis.append(Polynomial.fromroots(others) / np.prod([float(j - m) for m in others]))
    x, w = (GAUSS[0] + 1) / 2, GAUSS[1] / 2
    v = np.array([b(x) for b in basis])
    d = np.array([b.deriv()(x) for b in basis])

    def symbol(f):
        gram = (f * w) @ f.T
        return lambda xi: sum(gram[i, j] * np.cos((nodes[j] - nodes[i]) * xi) for i in range(p + 1) for j in range(p + 1))

    return symbol(v), symbol(d)


def eigenvalue(star, xi):
    """lambda_h h^2 of the star for the wavenumber xi = k h in (0, pi]."""
    xi = np.asarray(xi, dtype=float)
    s = 4 * np.sin(xi / 2) ** 2
    if star in ("diagonal", "metric-averaged", "discrete-geometric"):
        return s
    if star == "whitney":
        return s / ((2 + np.cos(xi)) / 3)
    family, order = star.rsplit("-", 1)
    D, C = (D4, C4) if order == "4" else (D6, C6)
    if family == "pam":
        return s * D(xi)
    if family == "full":
        return s * D(xi) / C(xi)
    if family in ("collocation", "sbp"):
        return s * D(xi) ** 2
    if family == "mgd":
        mass, stiffness = galerkin_difference(int(order) - 1)
        return stiffness(xi) / mass(xi)
    raise KeyError(star)


def discrete_geometric(family, xi, eta):
    """lambda_h h^2 of the discrete geometric star in 2D for the wavenumbers xi, eta: family 0 (gradients) or 1 (coexact).

    Its mass matrix of 1-forms averages with [1, 6, 1] / 8 across the edges."""
    s, t = 4 * np.sin(np.asarray(xi) / 2) ** 2, 4 * np.sin(np.asarray(eta) / 2) ** 2
    return s + t - s * t / 4 if family == 0 else s / (1 - s / 8) + t / (1 - t / 8)
