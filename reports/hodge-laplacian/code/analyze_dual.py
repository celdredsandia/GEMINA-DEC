#!/usr/bin/env python3
"""Figures and tables of the report for forms on the dual complex, from the stages g1 and g2 of model_runs.py, the stages
b1, b2, c1 and c2 of the same problems on the primal complex, and data/dual.csv of run.sh.

Usage: python analyze_dual.py   (writes ../figures/dual-*.pdf and ../tables/dual-*.tex)
"""
import csv
from collections import defaultdict

from analyze import number
from analyze_model import SMOOTH, error_curves, on_grid, order_map, shown, tabular
from model_data import ROOT, order, read

H, I = "homogeneous", "inhomogeneous"
CELLS = 64
WAVY = "wavy-0.06"


def read_routes():
    """{(problem, grid, degree, star): {cells: {quantity: value}}} of data/dual.csv."""
    d = defaultdict(dict)
    with (ROOT / "data" / "dual.csv").open() as f:
        for r in csv.DictReader(f):
            d[r["problem"], r["grid"], int(r["degree"]), r["star"]].setdefault(int(r["cells"]), {})[r["quantity"]] = float(r["value"])
    return d


def merged(primal, dual):
    """One dictionary with the host in the place of the data: `primal` or `dual`."""
    out = {}
    for host, runs in (("primal", primal), ("dual", dual)):
        for k, v in runs.items():
            if k[4] == I or k[3] == "periodic" or k[0] == "eigen":
                out[*k[:4], host, *k[5:]] = v
    return out


def pair(levels, quantity, cells=CELLS):
    return [number(levels.get(cells, {}).get(quantity)), shown(order(levels, quantity))]


def main():
    source = merged(read("b1") | read("c1"), read("g1"))
    eigen = merged(read("b2") | read("c2"), read("g2"))

    def wall(grid, host, degree=1):
        return ("source", 2, grid, "essential", host, degree)

    names = {k: ("diagonal" if k[-1] == "metric-averaged" else k[-1]) for k in source}
    curves = {(*k[:-1], names[k]): v for k, v in source.items()}
    error_curves("dual-source", curves, [(f"{name}, on the {host} grid", wall(grid, host), "error_common_u")
                                         for name, grid in (("uniform", "uniform"), ("wavy", WAVY)) for host in ("primal", "dual")],
                 SMOOTH, "error of $u$", [16, 24, 32, 48, 64])
    grids = [("uniform", "uniform"), ("stretched", "stretched"), ("wavy", WAVY)]
    order_map("dual-orders", source, [(f"{g}, $k={k}$", ("source", 2, grid, k), "error_common_u") for g, grid in (grids[0], grids[2]) for k in (0, 1, 2)],
              [("primal", "essential", "primal"), ("dual", "essential", "dual")], 7.6, SMOOTH)
    tabular("dual-source", [(f"{g}, {h}", ["error", "order"]) for g, _ in (grids[0], grids[2]) for h in ("primal", "dual")],
            [(s, [x for _, grid in (grids[0], grids[2]) for h in ("primal", "dual") for x in pair(source.get((*wall(grid, h), on_grid(s, grid)), {}), "error_common_u")])
             for s in SMOOTH])
    # Essential walls on the dual complex have the spectrum of essential walls on the primal one.
    tabular("dual-eigen", [(f"{g}, {h}", ["error", "order"]) for g, _ in (grids[0], grids[2]) for h in ("primal", "dual")],
            [(s, [x for _, grid in (grids[0], grids[2]) for h in ("primal", "dual") for x in pair(eigen.get(("eigen", 2, grid, "essential", h, 1, on_grid(s, grid)), {}), "eigen", 32)])
             for s in SMOOTH])
    routes = read_routes()
    stars = [s for s in SMOOTH if s != "discrete-geometric"]
    for k in (0, 1):
        tabular(f"dual-routes-{k}", [(f"{g}, {t}", ["error", "order"]) for g in ("uniform", "wavy") for t in ("direct", r"by $\star u$")],
                [(s, [x for g in ("uniform", "wavy") for p in ("dual-side", "dual-star") for x in pair(routes.get((p, g, k, on_grid(s, g)), {}), "error_u")]) for s in stars])

    # How the errors on the two complexes compare.
    for q in ("error_common_u", "error_common_du", "error_common_delta_u", "error_max_u"):
        for g, grid in grids:
            for k in (0, 1, 2):
                line = []
                for s in SMOOTH:
                    a, b = (source.get((*wall(grid, h, k), on_grid(s, grid)), {}) for h in ("primal", "dual"))
                    if a.get(CELLS, {}).get(q) and b.get(CELLS, {}).get(q):
                        line.append(f"{s} {b[CELLS][q] / a[CELLS][q]:.2f} ({order(a, q)[0]:.1f} {order(b, q)[0]:.1f})")
                if line:
                    print(f"{q[6:]:15} {g:9} k={k} dual/primal (orders): " + ", ".join(line))
    for g, grid in grids:
        for k in (0, 1, 2):
            print(f"periodic {g} k={k}: " + ", ".join(f"{s} {b[CELLS]['error_common_u'] / a[CELLS]['error_common_u']:.3f} ({order(b, 'error_common_u')[0]:.1f})" for s in SMOOTH
                  for a, b in [[source.get(("source", 2, grid, "periodic", h, k, on_grid(s, grid)), {}) for h in ("primal", "dual")]] if CELLS in a and CELLS in b))
    for quantity in ("error_u", "error_du", "error_sigma", "max_u"):
        for g in ("uniform", "wavy"):
            for k in (0, 1):
                pairs = [(s, routes[("dual-side", g, k, on_grid(s, g))], routes[("dual-star", g, k, on_grid(s, g))]) for s in stars]
                print(f"routes {quantity:11} {g:8} k={k} by star/direct (orders): " + ", ".join(
                    f"{s} {b[CELLS][quantity] / a[CELLS][quantity]:.2f} ({order(a, quantity)[0]:.1f} {order(b, quantity)[0]:.1f})" for s, a, b in pairs
                    if quantity in a.get(CELLS, {}) and quantity in b.get(CELLS, {})))


if __name__ == "__main__":
    main()
