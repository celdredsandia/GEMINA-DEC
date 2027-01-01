"""Reading ../data/model-*.csv (the runs of model_runs.py), and measured orders."""
import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
# Errors below are at the tolerance of the solvers, or at the ten digits of the reference; 1e-10 for the other quantities.
FLOOR = {"eigen": 3e-11, "eigen_finest": 1e-9}


def read(stage, coefficient=None, solver=None):
    """{(problem, dim, grid, boundary, data, degree, star): {cells: {quantity: value}}}; refusals are left out.

    coefficient, solver: the runs with that one, for the stages that have several.
    """
    d = defaultdict(dict)
    with (ROOT / "data" / f"model-{stage}.csv").open() as f:
        for r in csv.DictReader(f):
            if r["quantity"] == "refused" or r.get("coefficient") != coefficient or r.get("solver") != solver:
                continue
            key = (r["problem"], int(r["dim"]), r["grid"], r["boundary"], r["data"], int(r["degree"]), r["star"])
            d[key].setdefault(int(r["cells"]), {})[r["quantity"]] = float(r["value"])
    for levels in d.values():
        for v in levels.values():
            errors = [v[f"error_{i}"] for i in range(8) if f"error_{i}" in v]
            if errors:
                v["eigen"] = max(errors)
    return d


def compare_with_finest(data, reference="mgd-6", check="collocation-6"):
    """Set the errors `eigen_finest` of eigenvalue runs without an exact spectrum: those of the eight lowest eigenvalues
    against the finest run of `reference`. The finest runs are dropped. Returns {key without star: how far the finest run of
    `check` is from the reference}."""
    agree = {}
    for key in {k[:-1] for k in data if k[0] == "eigen"}:
        n = max(data[*key, reference])
        exact = [data[*key, reference][n][f"eigenvalue_{i}"] for i in range(8)]
        for star in {k[-1] for k in data if k[:-1] == key}:
            for v in data[*key, star].values():
                v["eigen_finest"] = max(abs(v[f"eigenvalue_{i}"] - e) / e for i, e in enumerate(exact) if e > 1e-6)
            if star == check:
                agree[key] = data[*key, star][n]["eigen_finest"]
            data[*key, star].pop(n, None)
    return agree


def series(levels, quantity):
    """Cells and errors above round-off, coarse to fine."""
    floor = FLOOR.get(quantity, 1e-10)
    return [(n, levels[n][quantity]) for n in sorted(levels) if levels[n].get(quantity, 0) > floor]


def order(levels, quantity):
    """(order of the two finest levels above round-off, whether the pair before agrees to 0.5), or None.

    The second value is None if there is no pair before.
    """
    s = series(levels, quantity)
    if len(s) < 2:
        return None
    p = [math.log(s[i][1] / s[i + 1][1]) / math.log(s[i + 1][0] / s[i][0]) for i in range(len(s) - 1)]
    return p[-1], abs(p[-1] - p[-2]) <= 0.5 if len(p) > 1 else None
