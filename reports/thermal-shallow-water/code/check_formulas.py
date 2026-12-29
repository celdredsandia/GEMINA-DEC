#!/usr/bin/env python3
"""The formulas of the report for the centred schemes, written out with NumPy on a uniform periodic grid and compared with the
tendency of GEMINA-DEC.

    python check_formulas.py <gemina-run> [output .tex]

GEMINA-DEC takes one Euler step from the double vortex over a mountain. The change over the step size is its tendency.
"""
import os
import pathlib
import subprocess
import sys
import tempfile

import h5py
import numpy as np
import yaml

N, L, F, DT = 16, 5.0e6, 6.147e-5, 1.0
MOUNTAIN = dict(shape="gaussian", amplitude=150.0, width=6.0e5, center=[2.0e6, 2.3e6])
dx = L / N
east = lambda a: np.roll(a, -1, 0)    # a at i + 1
west = lambda a: np.roll(a, 1, 0)
north = lambda a: np.roll(a, -1, 1)
south = lambda a: np.roll(a, 1, 1)


def curl_form(u, v, h, S, b):
    """u[i, j] on the face x_{i+1/2}, v on y_{j+1/2}, the vorticity at (i+1/2, j+1/2), h, S and b in the cells."""
    hu, hv = (h + east(h)) / 2, (h + north(h)) / 2
    U, V = hu * u, hv * v
    corner = (h + east(h) + north(h) + east(north(h))) / 4
    q = ((east(v) - v) / dx - (north(u) - u) / dx + F) / corner
    qu, qv = (q + south(q)) / 2, (q + west(q)) / 2
    K = (u**2 + west(u)**2 + v**2 + south(v)**2) / 4
    Bh, BS = K + S / 2, h / 2 + b
    su, sv = (S + east(S)) / 2 / hu, (S + north(S)) / 2 / hv
    coriolis = lambda own, e: (own + e[0]) / 2 * e[1]
    ut = sum(coriolis(qu, e) for e in ((qv, V), (east(qv), east(V)), (south(qv), south(V)), (east(south(qv)), east(south(V))))) / 4
    vt = -sum(coriolis(qv, e) for e in ((qu, U), (west(qu), west(U)), (north(qu), north(U)), (north(west(qu)), north(west(U))))) / 4
    ut = ut - (east(Bh) - Bh) / dx - su * (east(BS) - BS) / dx
    vt = vt - (north(Bh) - Bh) / dx - sv * (north(BS) - BS) / dx
    div = lambda X, Y: (X - west(X) + Y - south(Y)) / dx
    return ut, vt, -div(U, V), -div(su * U, sv * V)


def lie_poisson(mx, my, h, S, b):
    """Everything in the cells, the Coriolis force too."""
    u, m = (mx / h, my / h), (mx, my)
    shift, back = (east, north), (west, south)
    mean = lambda a, k: (a + shift[k](a)) / 2       # on the face between a cell and its neighbour along axis k
    jump = lambda a, k: (shift[k](a) - a) / dx
    faces = lambda g, k: (g + back[k](g)) / 2       # the mean over the two faces of a cell
    div = lambda g, k: (g - back[k](g)) / dx
    Bh, BS = -(u[0]**2 + u[1]**2) / 2 + S / 2, h / 2 + b
    advect = lambda a: -sum(div(mean(u[k], k) * mean(a, k), k) for k in (0, 1))
    mt = []
    for k in (0, 1):
        fiber = sum(mean(m[c], k) * jump(u[c], k) for c in (0, 1))
        force = mean(h, k) * jump(Bh, k) + mean(S, k) * jump(BS, k)
        mt.append(advect(m[k]) - faces(fiber + force, k) + (F * my if k == 0 else -F * mx))
    return *mt, advect(h), advect(S)


def gemina(program, bracket, initial):
    """The fields of the run at the start and after one step."""
    config = dict(mesh=dict(dim=2, cells=[N, N], lengths=[L, L], periodic=True, grid_mapping="twisted-on-primal"),
                  model=dict(poisson_brackets=[dict(bracket, coriolis=F)], hamiltonian=dict(type="thermal-shallow-water", topography=MOUNTAIN)),
                  timestepping=dict(method="euler", dt=DT, num_steps=1), output=dict(fields_every=1))
    config["initial-conditions"] = initial
    with tempfile.TemporaryDirectory() as tmp:
        config["output"]["directory"] = f"{tmp}/out"
        pathlib.Path(tmp, "run.yaml").write_text(yaml.safe_dump(config))
        subprocess.run([program, f"{tmp}/run.yaml"], check=True, capture_output=True, env=dict(os.environ, OMP_NUM_THREADS="1", OMP_PROC_BIND="false"))
        with h5py.File(f"{tmp}/out/fields.h5") as f:
            forms = f["forms"]
            values = lambda name, cells: np.swapaxes(forms[name][cells][()], 1, 2)   # stored with y first
            state = {a: values(a, "element") / dx**2 for a in ("h", "S")}
            if "v" in forms:   # circulations along the dual edges, over their length
                state["u"], state["v"] = values("v", "edge_y")[:, 1:, :] / dx, values("v", "edge_x")[:, :, 1:] / dx
            else:
                m = values("m", "element") / dx**2
                state["mx"], state["my"] = m[..., 0], m[..., 1]
    return state


def main(program, out=None):
    # The mountain's cell means, from the lake at rest over it.
    b = 750.0 - gemina(program, dict(type="curl-form"), dict(name="lake-at-rest", params=dict(h0=750.0, topography=MOUNTAIN)))["h"][0]
    flow = dict(name="double-vortex", params=dict(f=F, dh=200.0, c=0.2))
    rows = []
    for bracket, formulas, names in ((dict(type="curl-form"), curl_form, "u v h S".split()),
                                     (dict(type="lie-poisson", coriolis_force="pointwise", transport=dict(reconstruction="centered")), lie_poisson, "mx my h S".split())):
        x = gemina(program, bracket, flow)
        for name, mine in zip(names, formulas(*(x[k][0] for k in names), b)):
            theirs = (x[name][1] - x[name][0]) / DT
            rows.append((bracket["type"], name, np.abs(theirs).max(), np.abs(mine - theirs).max() / np.abs(theirs).max()))
            print("%-12s %-3s largest %.3e, relative difference %.1e" % rows[-1])
    if max(r[-1] for r in rows) > 1e-9:
        sys.exit("the formulas and GEMINA-DEC disagree")
    if out:
        pathlib.Path(out).write_text(r"$%s\cdot10^{%d}$" % (lambda m, e: (m, int(e)))(*("%.0e" % max(r[-1] for r in rows)).split("e")))


if __name__ == "__main__":
    main(*sys.argv[1:])
