"""Gather the final statistics and metadata of every run in a manifest into one table.

    collect.py runs/tracer-weno-refinement/manifest.yaml               # writes summary.h5 beside the manifest
    collect.py runs/tracer-weno-refinement/manifest.yaml --csv -       # and a CSV copy on standard output

One entry per run, in the order of the manifest. ``summary.h5`` holds:

- ``name``, ``variant``, ``status`` (from ``run-metadata.yaml``: ``completed``, ``failed: ...``,
  ``missing``) and ``output_dir`` (relative to the manifest): strings;
- ``wall_seconds`` (NaN where unknown) and ``mpi_ranks`` (-1 where unknown);
- ``params/<dotted key>``: the overrides of the runs, numbers where every value is a number,
  otherwise their text;
- ``final/<column>``: the last row of each run's ``statistics.h5``, NaN where a run lacks the column.

The CSV copy has the columns ``name``, ``variant``, ``status``, the overrides (dotted keys),
``wall_seconds``, ``mpi_ranks``, then the final statistics.
"""

from __future__ import annotations

import argparse
import csv
import math
import sys
from pathlib import Path

from .common import SweepError, format_value, load_yaml
from .statistics import final_statistics

SUMMARY_FILE = "summary.h5"
FORMAT = "gemina-summary"
VERSION = 1


def collect(manifest_path: str | Path) -> list[dict]:
    """One dict per run of the manifest: name, variant, status, overrides (as text), metadata, final statistics."""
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
        row.update(final_statistics(out))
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


def _number(v) -> float | None:
    if isinstance(v, bool):
        return None
    if isinstance(v, (int, float)):
        return float(v)
    try:
        return float(v)
    except (TypeError, ValueError):
        return None


def write_summary(manifest_path: str | Path, path: str | Path | None = None, rows: list[dict] | None = None) -> Path:
    """Write the summary of a manifest's runs to ``path`` (default: ``summary.h5`` beside the manifest)."""
    import h5py
    import numpy as np

    manifest_path = Path(manifest_path)
    m = load_yaml(manifest_path)
    rows = collect(manifest_path) if rows is None else rows
    path = Path(path) if path is not None else manifest_path.parent / SUMMARY_FILE
    runs = m["runs"]
    n = len(rows)
    keys: list[str] = []
    for r in runs:
        for k in r.get("overrides") or {}:
            if k not in keys:
                keys.append(k)
    final: dict[str, np.ndarray] = {}
    fixed = {"name", "variant", "status", "wall_seconds", "mpi_ranks", *keys}
    for i, row in enumerate(rows):
        for k, v in row.items():
            if k in fixed:
                continue
            final.setdefault(k, np.full(n, np.nan))[i] = v
    text = h5py.string_dtype()
    path.parent.mkdir(parents=True, exist_ok=True)
    with h5py.File(path, "w") as f:
        f.attrs["format"] = FORMAT
        f.attrs["version"] = VERSION
        f.attrs["manifest"] = str(manifest_path.name)
        for k in ("name", "variant", "status"):
            f.create_dataset(k, data=[str(row.get(k, "")) for row in rows], dtype=text)
        f.create_dataset("output_dir", data=[str(r["output_dir"]) for r in runs], dtype=text)
        wall = [_number(row.get("wall_seconds")) for row in rows]
        f.create_dataset("wall_seconds", data=np.array([math.nan if w is None else w for w in wall]))
        ranks = [_number(row.get("mpi_ranks")) for row in rows]
        f.create_dataset("mpi_ranks", data=np.array([-1 if r is None else int(r) for r in ranks], dtype=np.int64))
        g = f.create_group("params", track_order=True)
        for k in keys:
            raw = [(r.get("overrides") or {}).get(k) for r in runs]
            nums = [_number(v) for v in raw]
            if all(x is not None for x in nums):
                g.create_dataset(k, data=np.array(nums, dtype=float))
            else:
                g.create_dataset(k, data=["" if v is None else format_value(v) for v in raw], dtype=text)
        g = f.create_group("final", track_order=True)
        for k, v in final.items():
            g.create_dataset(k, data=v)
    return path


def read_summary(path: str | Path) -> dict:
    """Read a ``summary.h5``: a dict with the top-level arrays and the dicts ``params`` and ``final``."""
    import h5py
    import numpy as np

    def text(ds):
        return [x.decode() if isinstance(x, bytes) else str(x) for x in ds[()]]

    with h5py.File(path, "r") as f:
        out: dict = {k: text(f[k]) for k in ("name", "variant", "status", "output_dir")}
        out["wall_seconds"] = np.asarray(f["wall_seconds"][()])
        out["mpi_ranks"] = np.asarray(f["mpi_ranks"][()])
        out["params"] = {k: (text(d) if d.dtype.kind in "OS" else np.asarray(d[()])) for k, d in f["params"].items()}
        out["final"] = {k: np.asarray(d[()]) for k, d in f["final"].items()}
        out["attrs"] = dict(f.attrs)
    return out


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("manifest")
    p.add_argument("-o", "--output", default=None, help=f"summary file (default: {SUMMARY_FILE} beside the manifest)")
    p.add_argument("--csv", default=None, metavar="FILE", help="also write the table as CSV ('-': standard output)")
    args = p.parse_args(argv)
    try:
        rows = collect(args.manifest)
        path = write_summary(args.manifest, args.output, rows)
        if args.csv:
            write_csv(rows, args.csv)
        if args.csv != "-":
            print(f"collect: wrote {path} ({len(rows)} runs)")
    except SweepError as e:
        print(f"collect: {e}", file=sys.stderr)
        return 2
    return 0


if __name__ == "__main__":
    sys.exit(main())
