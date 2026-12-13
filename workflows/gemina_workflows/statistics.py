"""Read the statistics a gemina-run run wrote: ``statistics.h5`` in its output directory.

The file holds a group ``/statistics`` with one dataset per column (``step``,
``time``, ``dt``, then the model's, the integrator's and the error columns),
one entry per statistics row, and an attribute ``columns`` with their order.
gemina-run flushes it after every row, so a run that failed or was killed
leaves the rows it wrote; a row cut short by a kill is dropped here.

    from gemina_workflows.statistics import read_statistics, final_statistics
    cols = read_statistics("runs/tracer-2d")        # {"step": array([...]), "time": ..., ...}
    last = final_statistics("runs/tracer-2d")       # {"step": 200.0, "mass_q": 1.0, ...}
"""

from __future__ import annotations

from pathlib import Path

STATISTICS_FILE = "statistics.h5"

__all__ = ["STATISTICS_FILE", "statistics_path", "read_statistics", "statistics_rows", "final_statistics"]


def statistics_path(run: str | Path) -> Path:
    """The statistics file of ``run``: a run directory, or the file itself."""
    p = Path(run)
    return p / STATISTICS_FILE if p.is_dir() else p


def read_statistics(run: str | Path, group: str = "statistics") -> dict:
    """Every column of a run's statistics, in the order gemina-run wrote them, as float arrays.

    ``group`` names another table of the file, such as ``"spectrum"`` (the eigenpairs of an eigen
    run). Returns an empty dict when the run has no statistics file or no such group. Columns are
    cut to the number of rows that every column has.
    """
    import h5py
    import numpy as np

    path = statistics_path(run)
    if not path.is_file():
        return {}
    # The writer does not lock the file; do not ask for a lock either, so a running run can be read.
    with h5py.File(path, "r", locking=False) as f:
        if group not in f:
            return {}
        g = f[group]
        names = [n.decode() if isinstance(n, bytes) else str(n) for n in g.attrs.get("columns", sorted(g))]
        cols = {n: np.asarray(g[n][()], dtype=float) for n in names}
    rows = min((len(v) for v in cols.values()), default=0)
    return {n: v[:rows] for n, v in cols.items()}


def statistics_rows(run: str | Path) -> list[dict]:
    """The statistics of a run as one dict of floats per row (empty when the run has none)."""
    cols = read_statistics(run)
    rows = len(next(iter(cols.values()))) if cols else 0
    return [{n: float(v[i]) for n, v in cols.items()} for i in range(rows)]


def final_statistics(run: str | Path) -> dict:
    """The last row of a run's statistics (empty when the run has none)."""
    cols = read_statistics(run)
    if not cols or not len(next(iter(cols.values()))):
        return {}
    return {n: float(v[-1]) for n, v in cols.items()}
