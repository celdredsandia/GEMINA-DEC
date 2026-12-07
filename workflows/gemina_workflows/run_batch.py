"""Run a sweep manifest, or a list of config files, through gemina-run.

Usage::

    run_batch.py runs/tracer-weno-refinement/manifest.yaml --ranks 4
    run_batch.py configs/tracer-advection/*.yaml --backend local-parallel --jobs 2 --ranks 2

Backends: ``local`` runs one ``mpiexec -n RANKS gemina-run`` at a time; ``local-parallel``
runs up to ``--jobs`` of them at once. Each run writes ``run.yaml`` and
``run-metadata.yaml`` (git hashes, host, ranks, timings, status) into its output
directory; ``--skip-existing`` skips runs whose metadata says ``completed``, and ``--skip-failed``
runs whose metadata records a failure. The batch
writes ``batch-<time>.yaml`` beside the manifest with every command, exit code and time.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as _dt
import shlex
import subprocess
import sys
import time
from dataclasses import dataclass, field
from pathlib import Path

from .common import SweepError, dump_yaml, find_gemina_run, load_yaml


@dataclass
class Run:
    name: str
    config: Path       # absolute
    output_dir: Path   # absolute
    cwd: Path
    returncode: int | None = None
    seconds: float = 0.0
    status: str = "pending"
    command: list[str] = field(default_factory=list)


def runs_from_manifest(path: Path, only: list[str] | None = None) -> list[Run]:
    m = load_yaml(path)
    if not isinstance(m, dict) or "runs" not in m:
        raise SweepError(f"{path} is not a manifest (no 'runs')")
    base = path.parent.resolve()
    runs = [Run(r["name"], base / r["config"], base / r["output_dir"], base) for r in m["runs"]]
    if only:
        missing = set(only) - {r.name for r in runs}
        if missing:
            raise SweepError(f"--only names not in the manifest: {sorted(missing)}")
        runs = [r for r in runs if r.name in only]
    return runs


def runs_from_configs(paths: list[Path]) -> list[Run]:
    runs = []
    for p in paths:
        cfg = load_yaml(p) or {}
        out = (cfg.get("output") or {}).get("directory") or f"runs/{p.stem}"
        cwd = Path.cwd()
        runs.append(Run(p.stem, p.resolve(), (cwd / out).resolve(), cwd))
    return runs


def _status(run: Run) -> str:
    meta = run.output_dir / "run-metadata.yaml"
    if not meta.is_file():
        return ""
    try:
        return str((load_yaml(meta) or {}).get("status", ""))
    except Exception:
        return ""


def is_completed(run: Run) -> bool:
    return _status(run) == "completed"


def has_failed(run: Run) -> bool:
    """True if the run's metadata records a failure (``failed: <reason>``)."""
    return _status(run).startswith("failed")


def build_command(run: Run, exe: str, ranks: int, mpiexec: str, mpiexec_args: list[str], sets: list[str],
                  petsc_args: list[str]) -> list[str]:
    cmd = [exe, str(run.config), "--output-dir", str(run.output_dir)]
    for s in sets:
        cmd += ["--set", s]
    cmd += petsc_args
    if ranks > 1 or mpiexec_args:
        cmd = shlex.split(mpiexec) + ["-n", str(ranks)] + mpiexec_args + cmd
    return cmd


def execute(run: Run, quiet: bool) -> Run:
    run.output_dir.mkdir(parents=True, exist_ok=True)
    start = time.monotonic()
    with open(run.output_dir / "gemina-run.log", "w") as log:
        proc = subprocess.run(run.command, cwd=run.cwd, stdout=log, stderr=subprocess.STDOUT)
    run.seconds = time.monotonic() - start
    run.returncode = proc.returncode
    run.status = "completed" if proc.returncode == 0 else "failed"
    if not quiet:
        print(f"[{run.status}] {run.name} ({run.seconds:.1f} s)", flush=True)
    return run


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("inputs", nargs="+", help="a manifest.yaml, or one or more gemina-run config files")
    p.add_argument("--gemina-run", help="gemina-run executable (default: $GEMINA_RUN, build/gemina-run, PATH)")
    p.add_argument("--ranks", type=int, default=1, help="MPI ranks per run (default 1)")
    p.add_argument("--mpiexec", default="mpiexec", help="MPI launcher (default mpiexec)")
    p.add_argument("--mpiexec-args", default="", help="extra launcher flags, e.g. '--oversubscribe'")
    p.add_argument("--backend", choices=["local", "local-parallel"], default="local")
    p.add_argument("--jobs", type=int, default=2, help="concurrent runs for local-parallel (default 2)")
    p.add_argument("--only", action="append", help="run only this manifest entry (repeatable)")
    p.add_argument("--set", action="append", default=[], dest="sets", metavar="KEY=VALUE",
                   help="passed to every gemina-run as --set")
    p.add_argument("--petsc", default="", help="PETSc options passed to every run, e.g. '-log_view'")
    p.add_argument("--dry-run", action="store_true", help="print the commands without running them")
    p.add_argument("--skip-existing", action="store_true", help="skip runs whose metadata says completed")
    p.add_argument("--skip-failed", action="store_true", help="also skip runs whose metadata records a failure")
    p.add_argument("--fail-fast", action="store_true", help="stop launching runs after the first failure")
    p.add_argument("--quiet", action="store_true")
    args = p.parse_args(argv)

    try:
        inputs = [Path(i) for i in args.inputs]
        first = load_yaml(inputs[0]) if len(inputs) == 1 else None
        is_manifest = isinstance(first, dict) and "runs" in first
        runs = runs_from_manifest(inputs[0], args.only) if is_manifest else runs_from_configs(inputs)
        if args.only and not is_manifest:
            raise SweepError("--only needs a manifest")
        exe = find_gemina_run(args.gemina_run)
        if exe is None and not args.dry_run:
            raise SweepError("gemina-run not found; pass --gemina-run or set GEMINA_RUN")
        exe = exe or "gemina-run"
    except SweepError as e:
        print(f"run_batch: {e}", file=sys.stderr)
        return 2

    mpiexec_args = shlex.split(args.mpiexec_args)
    petsc_args = shlex.split(args.petsc)
    todo = []
    for r in runs:
        r.command = build_command(r, exe, args.ranks, args.mpiexec, mpiexec_args, args.sets, petsc_args)
        if (args.skip_existing and is_completed(r)) or (args.skip_failed and has_failed(r)):
            r.status = "skipped"
            continue
        todo.append(r)

    if args.dry_run:
        for r in runs:
            prefix = "# skipped (completed): " if r.status == "skipped" else ""
            print(f"{prefix}(cd {shlex.quote(str(r.cwd))} && {shlex.join(r.command)})")
        return 0

    started = _dt.datetime.now(_dt.timezone.utc)
    failed = False
    if args.backend == "local":
        for r in todo:
            if failed and args.fail_fast:
                r.status = "not-run"
                continue
            execute(r, args.quiet)
            failed |= r.returncode != 0
    else:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.jobs)) as pool:
            pending = {}
            queue = list(todo)
            while queue or pending:
                while queue and len(pending) < max(1, args.jobs) and not (failed and args.fail_fast):
                    r = queue.pop(0)
                    pending[pool.submit(execute, r, args.quiet)] = r
                if failed and args.fail_fast:
                    for r in queue:
                        r.status = "not-run"
                    queue = []
                if not pending:
                    break
                done, _ = concurrent.futures.wait(pending, return_when=concurrent.futures.FIRST_COMPLETED)
                for f in done:
                    r = pending.pop(f)
                    failed |= r.returncode != 0

    log_dir = inputs[0].parent if is_manifest else Path.cwd()
    stamp = started.strftime("%Y%m%dT%H%M%SZ")
    dump_yaml({
        "started": started.strftime("%Y-%m-%dT%H:%M:%SZ"),
        "backend": args.backend,
        "ranks": args.ranks,
        "gemina_run": exe,
        "runs": [{"name": r.name, "status": r.status, "returncode": r.returncode, "seconds": round(r.seconds, 3),
                  "command": shlex.join(r.command), "output_dir": str(r.output_dir)} for r in runs],
    }, log_dir / f"batch-{stamp}.yaml")

    counts = {s: sum(r.status == s for r in runs) for s in ("completed", "failed", "skipped", "not-run")}
    if not args.quiet:
        print(", ".join(f"{v} {k}" for k, v in counts.items() if v))
    for r in runs:
        if r.status == "failed":
            print(f"run_batch: {r.name} failed (exit {r.returncode}); see {r.output_dir / 'gemina-run.log'}",
                  file=sys.stderr)
    return 1 if counts["failed"] else 0


if __name__ == "__main__":
    sys.exit(main())
