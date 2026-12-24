"""Ohmic conduction bracket with a non-diagonal star: which weight keeps what?

1D periodic model: E on n edges, T and s at n vertices, mass matrix M = R^T W R (R: 4th-order deconvolution to edge
midpoints on a stretched grid, W the diagonal quadrature/metric weights). The force on an edge is
Lambda(a) = P0 a_s * E - (P0 T) * a_D with P0 the edge mean, except 'quadrature': Lambda_q(a) = R0 a_s * R E - R0 T * R a_D.
Exact property wanted on dS: D_t = -M E whatever T is (the discrete fields do not see T, as in the continuum).
"""
import numpy as np
rng = np.random.default_rng(1)
n = 32
xi = (np.arange(n) + .5) / n
J = 1 + .5 * np.sin(2 * np.pi * xi)
I = np.eye(n)
sh = lambda k: np.roll(I, k, axis=1)
P0 = (sh(0) + sh(1)) / 2
R = (26 * sh(0) - sh(1) - sh(-1)) / 24 * n
W = np.diag(1 / J / n)
M = R.T @ W @ R
E = np.cos(2 * np.pi * xi) + .3 * rng.normal(size=n)
for amp in (.1, .5, .9, .99):
    T = 1 + amp * np.where(np.arange(n) % 2, 1, -1) * rng.uniform(.5, 1, n)     # rough, positive
    Tb = P0 @ T
    def full(L, K):
        return L.T @ K @ L                                                        # on (a_D, a_s)
    L = np.hstack([-np.diag(Tb), np.diag(E) @ P0])
    s = np.sqrt(Tb)
    opts = {}
    opts['T^-1/2 M T^-1/2'] = full(L, np.diag(1 / s) @ M @ np.diag(1 / s))
    opts['sym(T^-1 M)'] = full(L, (np.diag(1 / Tb) @ M + M @ np.diag(1 / Tb)) / 2)
    Tq = P0 @ T
    Lq = np.hstack([-np.diag(Tq) @ R, np.diag(R @ E) @ P0])
    opts['quadrature'] = full(Lq, W @ np.diag(1 / Tq))
    opts['material star R^T W/T R'] = full(L, R.T @ W @ np.diag(1 / Tq) @ R)
    for name, G in opts.items():
        dH, dS = np.r_[E, T], np.r_[0 * E, 0 * T + 1]
        sc = np.abs(G).max()
        print(f"T amp {amp:4}  {name:25s} sym {abs(G-G.T).max()/sc:.0e}  M dH {abs(G@dH).max()/sc:.0e}  "
              f"min eig {np.linalg.eigvalsh((G+G.T)/2).min()/sc:9.1e}  |D_t + M E|/|M E| {np.linalg.norm((G@dS)[:n]+M@E)/np.linalg.norm(M@E):.1e}")
