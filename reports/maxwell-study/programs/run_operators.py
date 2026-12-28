#!/usr/bin/env python3
"""Stage 1 of the Maxwell study: every star on every grid that it is made for, without time stepping.

    python run_operators.py <star_spectrum> <data directory> [--jobs 4] [--only TEXT] [--ranks 1]

Each run is one line of `<data directory>/operators.csv` (or `operators-ranks.csv` with several ranks); runs that are in
the file are skipped, so the script can be interrupted. The errors compare with the exact eigenvalues of the curl curl
operator, in increasing order and with their multiplicities.
"""
import argparse
import concurrent.futures
import csv
import json
import math
import os
import pathlib
import subprocess
import tempfile

from scipy.special import jv, jvp, yv, yvp

from cases import GRIDS, RING, STARS, config, exists

COLUMNS = ["star", "grid", "cells", "ranks", "frequency", "spacing", "limit", "energy_rate", "symmetry", "error", "error_first",
           "residual", "apply_seconds", "eigenvalues", "message"]
# The grids with a second size, for the order; one size gives the step limit and the symmetry on the others.
TWO_SIZES = ("box periodic", "box walls", "stretched walls", "wavy periodic", "wavy walls", "sector")
HEIGHT = 0.5  # of the annulus: the lowest modes do not depend on z


def box_eigenvalues(periodic, count):
    """The lowest eigenvalues in the unit box with conducting walls on the axes that are not periodic."""
    out = []
    waves = [range(-3, 4) if p else range(7) for p in periodic]
    for m in ((a, b, c) for a in waves[0] for b in waves[1] for c in waves[2]):
        k = [(2 if p else 1) * math.pi * i for p, i in zip(periodic, m)]
        # E_a is a cosine along a and a sine along the other axes with walls.
        allowed = [a for a in range(3) if all(periodic[b] or m[b] > 0 for b in range(3) if b != a)]
        modes = len(allowed) - any(k[a] != 0 for a in allowed)
        k2 = sum(x * x for x in k)
        if k2 > 0:
            out += [k2] * modes
    return sorted(out)[:count]


def roots(f, start, end, step=0.01):
    """The roots of f in an interval, by a scan and bisection."""
    out, a, fa = [], start, f(start)
    while a < end:
        b = a + step
        fb = f(b)
        if fa * fb < 0:
            lo, hi = a, b
            for _ in range(60):
                mid = (lo + hi) / 2
                lo, hi = (mid, hi) if f(mid) * fa > 0 else (lo, mid)
            out.append(lo)
        a, fa = b, fb
    return out


def annulus_eigenvalues(ring, count, largest=14.0):
    """The lowest eigenvalues between cylinders of radii 1 and 2: a quarter with walls all round, or a ring periodic in z."""
    out = []
    step = 2 * math.pi / HEIGHT if ring else math.pi / HEIGHT
    for m in range(16):
        nu = m if ring else 2 * m
        copies = 2 if ring and m > 0 else 1
        tm = roots(lambda k: jv(nu, k) * yv(nu, 2 * k) - yv(nu, k) * jv(nu, 2 * k), max(nu / 2, 0.05), largest)
        te = roots(lambda k: jvp(nu, k) * yvp(nu, 2 * k) - yvp(nu, k) * jvp(nu, 2 * k), max(nu / 2, 0.05) * 0.9, largest)
        for p in range(-3, 4) if ring else range(4):
            if ring or m > 0:
                out += [k * k + (p * step) ** 2 for k in tm] * copies
            if ring or p > 0:
                out += [k * k + (p * step) ** 2 for k in te] * copies
            if ring and m == 0 and p != 0:
                out.append((p * step) ** 2)  # the coaxial wave
    return sorted(out)[:count]


def cells(star, grid, n):
    if "annulus" not in (GRIDS[grid][1] or ""):
        return (n, n, n), (1, 1, 1)
    height = {8: 10, 12: 14}.get(STARS[star][1], 7)
    return (n, 6 * n if GRIDS[grid][1] == RING else 2 * n, height), (1, 1, HEIGHT)


def cases():
    for grid in GRIDS:
        for star in STARS:
            if not exists(star, grid):
                continue
            # 14 cells for every star; collocation needs 10 cells between walls at order 4 and 14 at order 6.
            sizes = (14, 18) if STARS[star][1] == 12 else (10, 12) if star == "mgd6" else (10, 14)
            if star == "mgd6" and GRIDS[grid][2] != "uniform":
                continue  # stopped after 7 minutes at 10^3 to 12^3 cells: its matrices have thousands of entries per row
            if grid == "ring" and star.startswith(("mgd", "collocation4 ", "averaged +", "diagonal +")):
                continue  # the sector has them
            for n in sizes if grid in TWO_SIZES else sizes[:1]:
                yield star, grid, n


def compare(grid, low):
    """The largest relative error of the two lowest distinct eigenvalues, and of the first."""
    periodic = GRIDS[grid][0]
    exact = (annulus_eigenvalues(GRIDS[grid][1] == RING, 30) if "annulus" in (GRIDS[grid][1] or "")
             else box_eigenvalues(periodic, 30))
    # The iteration may miss copies of a multiple eigenvalue, so compare with the two lowest values without counting.
    distinct = sorted({round(e, 9) for e in exact})[:3]
    errors = [[abs(x / e - 1) for x in low if min(distinct, key=lambda d: abs(x - d)) == e] for e in distinct]
    return max(errors[0] + errors[1]), max(errors[0])


def run(program, star, grid, n, ranks):
    shape, lengths = cells(star, grid, n)
    periodic = GRIDS[grid][0]
    initial = "{name: plane-wave}" if all(periodic) else "{name: electrostatic, params: {amplitude: 0}}"
    row = dict(star=star, grid=grid, cells=n, ranks=ranks, spacing=1 / n)
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp) / "case.yaml"
        path.write_text(config(star, grid, shape, lengths, initial, "{method: stormer-verlet, dt: 1.0e-3, num_steps: 1}")
                        + f"output: {{directory: {tmp}/out}}\n")
        launch = ["mpiexec", "--oversubscribe", "-n", str(ranks)] if ranks > 1 else []
        try:
            p = subprocess.run([*launch, program, str(path), "-declib_kernels", "pernode"], capture_output=True, text=True,
                               timeout=1500, env={**os.environ, "OMP_NUM_THREADS": "1", "OMP_PROC_BIND": "false"})
        except subprocess.TimeoutExpired:
            return {**row, "message": "more than 25 minutes"}
    lines = [x for x in p.stdout.splitlines() if x.startswith('{"config"')]
    if not lines:
        return {**row, "message": (p.stderr.strip().splitlines() or ["no output"])[-1][:200]}
    r = json.loads(lines[-1])
    if "error" in r:
        return {**row, "message": r["error"].replace(str(path), "").strip()[:300]}
    low = r["eigenvalues"]
    both, first = compare(grid, low)
    return {**row, "frequency": r["frequency"], "limit": 2 / r["frequency"] * n, "energy_rate": r["energy_rate"],
            "symmetry": r["symmetry"], "error": both, "error_first": first,
            "residual": r["residual"], "apply_seconds": r["apply_seconds"], "eigenvalues": " ".join(f"{x:.10g}" for x in low)}


def redo(file):
    """Compute the errors of all rows again from their eigenvalues."""
    with file.open() as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        if r["eigenvalues"]:
            r["error"], r["error_first"] = compare(r["grid"], [float(x) for x in r["eigenvalues"].split()])
    with file.open("w", newline="") as f:
        w = csv.DictWriter(f, COLUMNS)
        w.writeheader()
        w.writerows(rows)


def main():
    a = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    a.add_argument("program")
    a.add_argument("data", type=pathlib.Path)
    a.add_argument("--jobs", type=int, default=4)
    a.add_argument("--only", default="", help="cases whose 'star/grid/cells' contains this text")
    a.add_argument("--ranks", type=int, default=1)
    args = a.parse_args()
    file = args.data / ("operators.csv" if args.ranks == 1 else "operators-ranks.csv")
    done = set()
    if file.exists():
        with file.open() as f:
            done = {(r["star"], r["grid"], int(r["cells"]), int(r["ranks"])) for r in csv.DictReader(f)}
    todo = [c for c in cases() if args.only in "/".join(map(str, c)) and (*c, args.ranks) not in done]
    if args.ranks > 1:
        todo = [c for c in todo if c[2] == 14]
    todo.sort(key=lambda c: c[2])
    args.data.mkdir(parents=True, exist_ok=True)
    with file.open("a", newline="") as f, concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        w = csv.DictWriter(f, COLUMNS)
        if not done:
            w.writeheader()
        for i, job in enumerate(concurrent.futures.as_completed(
                [pool.submit(run, args.program, *c, args.ranks) for c in todo])):
            r = job.result()
            w.writerow(r)
            f.flush()
            print(f"[{i + 1}/{len(todo)}]", r["star"], "|", r["grid"], r["cells"],
                  r.get("message") or f"error {r['error']:.2e} limit {r['limit']:.3f} apply {r['apply_seconds']:.2g} s", flush=True)


if __name__ == "__main__":
    main()
