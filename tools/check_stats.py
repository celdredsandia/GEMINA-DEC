#!/usr/bin/env python3
"""Check the statistics of a gemina-run run: conserved columns and bounds on others.

The run is its output directory or its statistics.h5 (needs numpy and h5py).

Examples:
    check_stats.py runs/tracer-2d --conserved mass_q --rtol 1e-13
    check_stats.py runs/tracer-2d/statistics.h5 --max error_q=0.08
    check_stats.py runs/riemann-sod --nondecreasing entropy
"""
import argparse
import math
import sys
from pathlib import Path

# The reader of gemina_workflows, from this checkout (it need not be installed).
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflows"))
from gemina_workflows.statistics import statistics_path, statistics_rows  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("run", help="output directory of a gemina-run run, or its statistics.h5")
    p.add_argument("--conserved", action="append", default=[], metavar="COLUMN",
                   help="column whose relative drift from the first row must stay below --rtol")
    p.add_argument("--rtol", type=float, default=1e-13, help="relative drift tolerance (default 1e-13)")
    p.add_argument("--max", action="append", default=[], metavar="COLUMN=VALUE",
                   help="the final value of COLUMN must not exceed VALUE")
    p.add_argument("--nondecreasing", action="append", default=[], metavar="COLUMN",
                   help="column that must never decrease by more than --rtol times its size between rows")
    args = p.parse_args(argv)

    if not statistics_path(args.run).is_file():
        print(f"{statistics_path(args.run)}: no such file", file=sys.stderr)
        return 1
    rows = statistics_rows(args.run)
    if not rows:
        print(f"{statistics_path(args.run)}: no rows", file=sys.stderr)
        return 1

    ok = True
    for name in args.conserved:
        if name not in rows[0]:
            print(f"missing column {name}", file=sys.stderr)
            ok = False
            continue
        v0 = float(rows[0][name])
        scale = abs(v0) if v0 != 0 else 1.0
        drift = max(abs(float(r[name]) - v0) / scale for r in rows)
        status = "ok" if drift <= args.rtol else "FAIL"
        print(f"{name}: max relative drift {drift:.3e} (tolerance {args.rtol:.1e}) {status}")
        ok &= drift <= args.rtol

    for name in args.nondecreasing:
        if name not in rows[0]:
            print(f"missing column {name}", file=sys.stderr)
            ok = False
            continue
        vals = [float(r[name]) for r in rows]
        worst = 0.0
        for a, b in zip(vals, vals[1:]):
            worst = max(worst, (a - b) / max(abs(a), abs(b), 1e-300))
        good = all(math.isfinite(v) for v in vals) and worst <= args.rtol
        print(f"{name}: largest relative decrease {worst:.3e} over {len(vals)} rows (tolerance {args.rtol:.1e}) "
              f"{'ok' if good else 'FAIL'}")
        ok &= good

    for spec in args.max:
        name, _, limit = spec.partition("=")
        if name not in rows[-1]:
            print(f"missing column {name}", file=sys.stderr)
            ok = False
            continue
        value = float(rows[-1][name])
        good = math.isfinite(value) and value <= float(limit)
        print(f"{name}: final {value:.6e} (limit {float(limit):.3e}) {'ok' if good else 'FAIL'}")
        ok &= good

    return 0 if ok else 1


if __name__ == "__main__":
    sys.exit(main())
