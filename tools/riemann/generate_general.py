#!/usr/bin/env python3
"""Reference solutions of the problems in problems-general.toml.

    generate_general.py                       # the exact problems, into the default directory
    generate_general.py --numerical           # also the numerical references (minutes each)
    generate_general.py --out DIR noh-planar  # selected problems into DIR

Exact problems are two-state Riemann problems for any convex equation of state
(gemina_workflows.riemann_exact); numerical problems are run with the fine-grid finite-volume
solver of gemina_workflows.reference_fv. See gemina_workflows.riemann_general for the file format.
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "workflows"))

from gemina_workflows import riemann_general  # noqa: E402


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("names", nargs="*", help="problems (default: all exact ones, and numerical ones with --numerical)")
    p.add_argument("--problems", type=Path, default=riemann_general.PROBLEMS)
    p.add_argument("--out", type=Path, default=riemann_general.DATA_DIR)
    p.add_argument("--numerical", action="store_true", help="also generate the numerical references")
    args = p.parse_args(argv)
    problems = riemann_general.catalogue(args.problems)
    names = args.names or sorted(n for n, pr in problems.items() if pr["kind"] == "exact" or args.numerical)
    for name in names:
        if name not in problems:
            p.error(f"no problem '{name}' in {args.problems}")
        sol = riemann_general.solve_problem(name, problems[name], progress=True)
        print(riemann_general.write_file(sol, args.out), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
