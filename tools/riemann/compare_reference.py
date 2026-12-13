#!/usr/bin/env python3
"""Compare freshly generated Riemann reference files with the committed ones.

    compare_reference.py NEW_DIR [--reference DIR] [--rtol 1e-12] [--subset]

With --subset, committed files that were not generated (the numerical references of
problems-general.toml, which take minutes each) are not reported.

Every `# key = value` line and every number must agree (numbers to a relative tolerance, so Julia
versions that round the last bit differently still pass). Exit status 1 lists the differences.
"""
import argparse
import math
import sys
from pathlib import Path

DEFAULT = Path(__file__).resolve().parents[2] / "workflows" / "gemina_workflows" / "data" / "riemann_1d"


def tokens(line):
    return line.replace(",", " ").replace("=", " = ").split()


def same(a, b, rtol):
    try:
        x, y = float(a), float(b)
    except ValueError:
        return a == b
    return x == y or abs(x - y) <= rtol * max(abs(x), abs(y)) or (math.isnan(x) and math.isnan(y))


def compare(new, ref, rtol):
    problems = []
    a, b = new.read_text().splitlines(), ref.read_text().splitlines()
    if len(a) != len(b):
        return [f"{ref.name}: {len(a)} lines generated, {len(b)} committed"]
    for i, (la, lb) in enumerate(zip(a, b), 1):
        ta, tb = tokens(la), tokens(lb)
        if len(ta) != len(tb) or not all(same(x, y, rtol) for x, y in zip(ta, tb)):
            problems.append(f"{ref.name}:{i}: generated '{la}' committed '{lb}'")
            if len(problems) > 20:
                break
    return problems


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("new", type=Path, help="directory written by generate_reference.jl or generate_general.py --out")
    p.add_argument("--reference", type=Path, default=DEFAULT, help="committed reference directory")
    p.add_argument("--rtol", type=float, default=1e-12)
    p.add_argument("--subset", action="store_true", help="ignore committed files that were not generated")
    args = p.parse_args(argv)

    new = {f.name: f for f in args.new.glob("*.csv")}
    ref = {f.name: f for f in args.reference.glob("*.csv")}
    problems = [f"{n}: generated but not committed" for n in sorted(set(new) - set(ref))]
    if not args.subset:
        problems += [f"{n}: committed but not generated" for n in sorted(set(ref) - set(new))]
    for n in sorted(set(new) & set(ref)):
        problems += compare(new[n], ref[n], args.rtol)
    for line in problems:
        print(line)
    print(f"{len(ref)} committed files, {len(new)} generated, {len(problems)} differences")
    return 1 if problems else 0


if __name__ == "__main__":
    sys.exit(main())
