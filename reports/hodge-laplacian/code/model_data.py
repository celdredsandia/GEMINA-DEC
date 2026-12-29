"""Reading ../data/model-*.csv (the runs of model_runs.py), and measured orders."""
import csv
import math
from collections import defaultdict
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
FLOOR = {"source": 1e-10, "eigen": 3e-11}  # errors below are at the tolerance of the solvers


def read(stage):
    """{(problem, dim, grid, boundary, data, degree, star): {cells: {quantity: value}}}; refusals are left out."""
    d = defaultdict(dict)
    with (ROOT / "data" / f"model-{stage}.csv").open() as f:
        for r in csv.DictReader(f):
            if r["quantity"] == "refused":
                continue
            key = (r["problem"], int(r["dim"]), r["grid"], r["boundary"], r["data"], int(r["degree"]), r["star"])
            d[key].setdefault(int(r["cells"]), {})[r["quantity"]] = float(r["value"])
    for levels in d.values():
        for v in levels.values():
            errors = [v[f"error_{i}"] for i in range(8) if f"error_{i}" in v]
            if errors:
                v["eigen"] = max(errors)
    return d


def series(levels, quantity):
    """Cells and errors above round-off, coarse to fine."""
    floor = FLOOR["eigen" if quantity == "eigen" else "source"]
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
