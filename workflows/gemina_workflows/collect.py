"""Gather the final statistics and metadata of every run in a manifest into one CSV.

    collect.py runs/tracer-weno-refinement/manifest.yaml -o results.csv

Columns: ``name``, ``variant``, ``status``, the overrides of each run (dotted keys),
``wall_seconds``, ``mpi_ranks``, then the last row of each run's ``statistics.csv``.
"""

from __future__ import annotations

import argparse
import csv
import sys
from pathlib import Path

from .common import SweepError, format_value, load_yaml


def collect(manifest_path: str | Path) -> list[dict]:
    manifest_path = Path(manifest_path)
    m = load_yaml(manifest_path)
    if not isinstance(m, dict) or "runs" not in m:
        raise SweepError(f"{manifest_path} is not a manifest")
    base = manifest_path.parent
    rows = []
    for r in m["runs"]:
        out = base / r["output_dir"]
        row: dict = {"name": r["name"], "variant": r.get("variant", "")}
        meta_path = out / "run-metadata.yaml"
        meta = load_yaml(meta_path) if meta_path.is_file() else {}
        row["status"] = (meta or {}).get("status", "missing")
        for k, v in (r.get("overrides") or {}).items():
            row[k] = format_value(v)
        row["wall_seconds"] = (meta or {}).get("wall_seconds", "")
        row["mpi_ranks"] = (meta or {}).get("mpi_ranks", "")
        stats = out / "statistics.csv"
        if stats.is_file():
            with open(stats, newline="") as f:
                last = None
                for last in csv.DictReader(f):
                    pass
            if last:
                row.update(last)
        rows.append(row)
    return rows


def write_csv(rows: list[dict], path) -> None:
    columns: list[str] = []
    for row in rows:
        for k in row:
            if k not in columns:
                columns.append(k)
    out = open(path, "w", newline="") if path != "-" else sys.stdout
    try:
        w = csv.DictWriter(out, fieldnames=columns, restval="")
        w.writeheader()
        w.writerows(rows)
    finally:
        if out is not sys.stdout:
            out.close()


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("manifest")
    p.add_argument("-o", "--output", default="-", help="CSV file (default: standard output)")
    args = p.parse_args(argv)
    try:
        write_csv(collect(args.manifest), args.output)
    except SweepError as e:
        print(f"collect: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
