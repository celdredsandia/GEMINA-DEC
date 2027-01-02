"""Verification report: run a suite of sweep studies and write Markdown pages with tables and plots.

A suite file lists studies; each names a sweep spec (the format of :mod:`~gemina_workflows.generate_cfgs`), how to
analyse its runs, and the text of its section::

    title: GEMINA-DEC verification report
    sections:
      - title: Maxwell
        studies:
          - name: maxwell-spatial
            title: Spatial convergence
            sweep: maxwell-spatial.yaml          # relative to the suite file
            text: |
              Markdown shown above the results.
            levels:                              # replace top-level keys of the sweep spec per level
              full: {tied_parameter_sets: [...]} # (or 'skip': not run at that level, its pages kept)
            analysis:
              type: convergence                  # convergence | self-convergence | table | comparison
              resolution: mesh.cells.0           # dotted key of the config (or 'timestepping.dt')
              values: [error_D, error_B]         # see below
              min_order: 1.8                     # or a map {group label: order}; optional
                                                 # (an order may be a map {value: order}: values it
                                                 # leaves out are not checked)

Values are statistics columns of the final row (``error_D``), the largest relative drift of a column
over the run (``drift:energy``), the largest relative decrease between rows (``decrease:entropy``),
its smallest or largest value over the run (``min:min_ratio_q``, ``max:max_ratio_q``),
L1 errors of compressible-Euler fields against an exact Riemann solution (``riemann:rho``) or a
smooth exact solution (``exact:rho``), relative L2 errors of Maxwell fields (``exact:B``, see :mod:`~gemina_workflows.maxwell`), or entry ``i`` of a column of an eigen run's spectrum
(``spectrum:error:0``, the relative error of the lowest eigenvalue). ``self-convergence`` compares the final fields of every run with
the finest run of its group (relative L2 per form, of the forms in ``values`` if given), for studies without an exact solution.
Its ``values`` may also be columns of an eigen run's spectrum: ``spectrum:eigenvalue:0`` is the relative difference of the
lowest eigenvalue from the finest run's, and ``spectrum:eigenvalue`` the largest one over all entries. A finest run is a
reference only as far as it can be trusted, so ``agree: {across: model.hodge_star, tolerance: 1.0e-4}`` compares the
references of groups that differ in nothing but the swept key ``across`` and checks their largest difference.

``comparison`` sets ``resolution`` and ``tables``, a list of ``{value, at}`` (``at``: a resolution, or
``max``): one table per entry, with a row per combination of the swept keys other than the variant and
the resolution, a column per variant, and a score per row, the geometric mean over the variants
where every row ran of the value divided by the column's best value (rows sorted by score).

A study whose ``levels`` entry for the requested level is ``skip`` is not run at that level; its
pages and its row of the index stay as an earlier report wrote them (for studies too long for CI).

Runs are grouped by every swept key other than the resolution. Each study writes a page with the
results table, observed orders between successive resolutions, pass/fail marks where expectations
are set, a log-log plot (with matplotlib), and the collected CSV. The index page summarises every
study and records the commit, date and machine.

Command line::

    python -m gemina_workflows.report workflows/verification/suite.yaml -o docs/verification/generated \\
        --level ci --jobs 4 --gemina-run build/gemina-run
"""

from __future__ import annotations

import argparse
import copy
import csv
import datetime as _dt
import math
import os
import platform
import subprocess
import sys
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any

from . import collect as _collect
from . import figures as _figures
from . import generate_cfgs, run_batch
from .common import SweepError, deep_get, dump_yaml, format_value, load_yaml
from .statistics import read_statistics, statistics_rows

ANALYSES = ("convergence", "self-convergence", "table", "comparison")


class ReportError(ValueError):
    """A mistake in a suite file or a study that cannot be analysed."""


@dataclass
class Study:
    name: str
    title: str
    sweep: Path
    analysis: dict
    text: str = ""
    levels: dict = field(default_factory=dict)
    section: str = ""
    solutions: list = field(default_factory=list)


# --------------------------------------------------------------------------- suite


def load_suite(path: str | os.PathLike) -> tuple[str, list[Study]]:
    path = Path(path).resolve()
    suite = load_yaml(path)
    if not isinstance(suite, dict) or "sections" not in suite:
        raise ReportError(f"{path}: a suite needs 'sections'")
    studies = []
    names = set()
    for sec in suite["sections"]:
        for s in sec.get("studies") or []:
            for key in ("name", "sweep", "analysis"):
                if key not in s:
                    raise ReportError(f"{path}: study {s.get('name', '?')} needs '{key}'")
            if s["name"] in names:
                raise ReportError(f"{path}: duplicate study name '{s['name']}'")
            names.add(s["name"])
            a = s["analysis"]
            if a.get("type") not in ANALYSES:
                raise ReportError(f"{path}: study {s['name']}: analysis.type must be one of {ANALYSES}")
            unknown = set(s) - {"name", "title", "sweep", "analysis", "text", "levels", "solutions"}
            if unknown:
                raise ReportError(f"{path}: study {s['name']}: unknown keys {sorted(unknown)}")
            sols = s.get("solutions") or []
            for spec in sols:
                if not isinstance(spec, dict) or spec.get("type") not in _figures.TYPES:
                    raise ReportError(f"{path}: study {s['name']}: each solution needs a type in {_figures.TYPES}")
            studies.append(Study(s["name"], s.get("title", s["name"]), path.parent / s["sweep"], a,
                                 s.get("text", ""), s.get("levels") or {}, sec.get("title", ""), sols))
    return suite.get("title", "Verification report"), studies


def skipped(study: Study, level: str) -> bool:
    """Whether ``study`` is not run at ``level`` (its ``levels`` entry is ``skip``)."""
    return study.levels.get(level) == "skip"


def effective_spec(study: Study, level: str) -> dict:
    """The study's sweep spec with the level's replacements and an absolute template path."""
    if skipped(study, level):
        raise ReportError(f"study {study.name} is skipped at level {level}")
    spec = load_yaml(study.sweep)
    if not isinstance(spec, dict):
        raise ReportError(f"{study.sweep} is not a YAML map")
    spec = copy.deepcopy(spec)
    for k, v in (study.levels.get(level) or {}).items():
        if k == "variants" and isinstance(v, list):  # a subset of the spec's variants, by name
            missing = set(v) - set(spec.get("variants") or {})
            if missing:
                raise ReportError(f"study {study.name}: level {level} names unknown variants {sorted(missing)}")
            spec["variants"] = {name: spec["variants"][name] for name in v}
        else:
            spec[k] = copy.deepcopy(v)
    spec["template"] = str((study.sweep.parent / spec["template"]).resolve())
    for ov in (spec.get("variants") or {}).values():
        if isinstance(ov, dict) and "template" in ov:
            ov["template"] = str((study.sweep.parent / ov["template"]).resolve())
    spec["sweep_name"] = study.name
    spec.pop("output_root", None)
    return spec


# --------------------------------------------------------------------------- values


def _stats_rows(run_dir: Path) -> list[dict]:
    return statistics_rows(run_dir)


def _float(v) -> float:
    try:
        return float(v)
    except (TypeError, ValueError):
        return math.nan


def value(spec: str, row: dict, run_dir: Path) -> float:
    """One value of a run: see the module docstring for the forms of ``spec``."""
    kind, sep, arg = spec.partition(":")
    if not sep:
        return _float(row.get(spec))
    if kind in ("drift", "decrease"):
        rows = _stats_rows(run_dir)
        vals = [_float(r.get(arg)) for r in rows]
        if not vals or any(math.isnan(v) for v in vals):
            return math.nan
        if kind == "drift":
            scale = abs(vals[0]) if vals[0] != 0 else 1.0
            return max(abs(v - vals[0]) for v in vals) / scale
        return max([0.0] + [(a - b) / max(abs(a), abs(b), 1e-300) for a, b in zip(vals, vals[1:])])
    if kind in ("min", "max"):
        vals = [_float(r.get(arg)) for r in _stats_rows(run_dir)]
        if not vals or any(math.isnan(v) for v in vals):
            return math.nan
        return min(vals) if kind == "min" else max(vals)
    if kind in ("riemann", "exact"):
        from . import euler, maxwell

        try:
            if kind == "riemann":
                errs = euler.riemann_errors(run_dir)
            elif deep_get(load_yaml(run_dir / "run.yaml"), "model.hamiltonian.type") == "maxwell":
                errs = maxwell.exact_errors(run_dir)
            else:
                errs = euler.exact_errors(run_dir)
        except (euler.EulerRunError, maxwell.MaxwellRunError, OSError, KeyError, ValueError):
            return math.nan
        return errs.get(arg, math.nan)
    if kind == "spectrum":
        column, _, index = arg.partition(":")
        try:
            return float(read_statistics(run_dir, "spectrum")[column][int(index)])
        except (KeyError, IndexError, ValueError):
            return math.nan
    raise ReportError(f"unknown value '{spec}' (column, drift:, decrease:, min:, max:, riemann:, exact:, spectrum:)")


def spectrum_difference(spec: str, run_dir: Path, reference: Path) -> float:
    """The largest relative difference between the spectra of two runs, for the entries of ``spectrum:<column>`` (all of
    them) or ``spectrum:<column>:<i>`` (one). Absolute for an eigenvalue that is zero up to round-off."""
    column, _, index = spec.partition(":")[2].partition(":")
    try:
        vals, ref = ([float(v) for v in read_statistics(d, "spectrum")[column]] for d in (run_dir, reference))
        pairs = [(vals[int(index)], ref[int(index)])] if index else list(zip(vals, ref))
    except (KeyError, IndexError, ValueError):
        return math.nan
    if len(vals) != len(ref) or not ref:
        return math.nan
    zero = 1e-9 * max(abs(r) for r in ref)
    return max(abs(v - r) / (abs(r) if abs(r) > zero else 1.0) for v, r in pairs)


def final_fields(run_dir: Path) -> dict:
    """The last output of every form in ``fields.h5``, as flat arrays."""
    import h5py
    import numpy as np

    out = {}
    with h5py.File(run_dir / "fields.h5", "r") as f:
        for name in f["forms"]:
            parts = [np.asarray(f[f"forms/{name}/{k}"][-1], dtype=float).ravel()
                     for k in sorted(f[f"forms/{name}"]) if k != "time"]
            out[name] = np.concatenate(parts)
    return out


# --------------------------------------------------------------------------- analysis


def _value_text(v) -> str:
    """A map of options reads as its values ("wavespeed mean"), a list as "a+b"."""
    if isinstance(v, dict):
        return " ".join(_value_text(x) for x in v.values())
    return "+".join(_value_text(x) for x in v) if isinstance(v, list) else format_value(v)


def _label_value(v) -> str:
    """The value of a parameter in a label; lists of maps (brackets) and empty lists would be unreadable as in run names."""
    if v == []:
        return "none"
    return _value_text(v) if isinstance(v, list) and any(isinstance(x, dict) for x in v) else format_value(v)


def _label(run: dict, keys: list[str]) -> str:
    parts = []
    if run.get("variant"):
        parts.append(str(run["variant"]))
    for k in keys:
        parts.append(f"{_short(k)}={_label_value(run['overrides'].get(k))}")
    return ", ".join(parts) or "all"


def _resolution(run: dict, key: str) -> float:
    try:
        v = deep_get(run["config"], key)
    except KeyError:
        v = run["overrides"].get(key)
    if isinstance(v, list):
        v = v[0]
    return _float(v)


def _group_keys(runs: list[dict], resolution: str | None) -> list[str]:
    keys: list[str] = []
    for r in runs:
        for k in r["overrides"]:
            if k not in keys:
                keys.append(k)
    varying = []
    for k in keys:
        if resolution and (k == resolution or resolution.startswith(k + ".") or k.startswith(resolution)):
            continue
        if k in ("timestepping.dt", "timestepping.num_steps", "timestepping.final_time"):
            continue  # set by refinement scaling or tied to the resolution
        if k.startswith("output.") or k.endswith("_every"):
            continue
        vals = {format_value(r["overrides"].get(k)) for r in runs}
        if len(vals) <= 1:
            continue
        variants = {r.get("variant") for r in runs}
        if len(variants) > 1:
            per_variant: dict = {}
            for r in runs:
                per_variant.setdefault(r.get("variant"), set()).add(format_value(r["overrides"].get(k)))
            if all(len(v) == 1 for v in per_variant.values()):
                continue  # set by the variant, whose name already labels the run
        varying.append(k)
    return varying


def _short(key: str) -> str:
    """A readable name for a dotted key: its last part, or the one before a list index."""
    parts = key.split(".")
    return parts[-2] if parts[-1].isdigit() and len(parts) > 1 else parts[-1]


def _expected(min_order, label: str):
    if isinstance(min_order, dict):
        for key, v in min_order.items():
            if key == label or key in label.split(", "):
                return v
        return min_order.get("default")
    return min_order


def _fmt(v: float) -> str:
    if isinstance(v, str):
        return v
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    if v == 0:
        return "0"
    return f"{v:.3e}"


@dataclass
class Result:
    study: Study
    markdown: str
    checks: int = 0
    failures: int = 0
    runs: int = 0
    failed_runs: int = 0
    csv_rows: list = field(default_factory=list)
    options: str = ""
    solutions: list = field(default_factory=list)
    declib: set = field(default_factory=set)  # DecLib++ commits the runs were built against


def analyse(study: Study, runs: list[dict], sweep_dir: Path, out_dir: Path) -> Result:
    a = study.analysis
    rows = {r["name"]: r for r in _collect.collect(sweep_dir / "manifest.yaml")}
    for r in runs:
        r["row"] = rows.get(r["name"], {})
        r["dir"] = sweep_dir / r["output_dir"]
        r["ok"] = r["row"].get("status") == "completed"
    res = Result(study, "", runs=len(runs), failed_runs=sum(not r["ok"] for r in runs))
    res.declib = _declib_commits(runs)
    if a["type"] == "table":
        _table(a, runs, res, out_dir)
    elif a["type"] == "comparison":
        _comparison(a, runs, res)
    elif a["type"] == "convergence":
        _convergence(a, runs, res, out_dir, self_conv=False)
    else:
        _convergence(a, runs, res, out_dir, self_conv=True)
    res.options = options_markdown(runs)
    ctx = _figures.Context(study.name, out_dir, a.get("resolution"), _label, _group_keys, _resolution)
    for spec in study.solutions:
        try:
            res.solutions += _figures.draw(spec, runs, ctx)
        except ImportError:  # matplotlib, numpy or h5py missing: pages without figures
            break
        except (ValueError, KeyError, OSError) as exc:  # a figure that cannot be drawn is reported, not fatal
            res.solutions.append(("", f"Solution figure `{spec.get('type')}` could not be drawn: {exc}"))
    return res


# --------------------------------------------------------------------------- solver options

#: Options left out of the solver-options table: output settings and the problem data, which the
#: study text describes.
_OPTION_SKIP = ("output.", "initial-conditions.params", "mesh.stencil_width", "model.type")


def _flatten(obj, prefix: str = "") -> dict[str, Any]:
    """Dotted keys of a config, with list entries that are maps as ``[i]`` (the paths gemina-run reports)."""
    out: dict[str, Any] = {}
    if isinstance(obj, dict):
        for k, v in obj.items():
            out.update(_flatten(v, f"{prefix}.{k}" if prefix else str(k)))
    elif isinstance(obj, list) and obj and all(isinstance(v, dict) for v in obj):
        for i, v in enumerate(obj):
            out.update(_flatten(v, f"{prefix}[{i}]"))
    else:
        out[prefix] = obj
    return out


def run_options(run: dict) -> dict[str, tuple[Any, bool]]:
    """Every option of a run: dotted key -> (value, True if gemina-run applied it as a default).

    Reads the run's ``run.yaml`` and the ``defaults`` gemina-run recorded in ``run-metadata.yaml``;
    falls back to the generated config for a run that never started.
    """
    d = Path(run["dir"])
    cfg = load_yaml(d / "run.yaml") if (d / "run.yaml").is_file() else run["config"]
    opts = {k: (v, False) for k, v in _flatten(cfg).items()}
    meta = d / "run-metadata.yaml"
    if meta.is_file():
        for k, v in ((load_yaml(meta) or {}).get("defaults") or {}).items():
            opts.setdefault(k, (v, True))
    return {k: v for k, v in opts.items() if not any(k.startswith(p) for p in _OPTION_SKIP)}


def _declib_commits(runs: list[dict]) -> set[str]:
    """The DecLib++ commits recorded in the runs' ``run-metadata.yaml`` (one, unless builds were mixed).

    CI builds DecLib++ ``main``, so the numbers of a report depend on that commit as well as on
    GEMINA-DEC's.
    """
    commits = set()
    for r in runs:
        meta = Path(r["dir"]) / "run-metadata.yaml"
        if meta.is_file():
            h = (load_yaml(meta) or {}).get("declib_git_hash")
            if h and h != "unknown":
                commits.add(str(h)[:7])
    return commits


def _option_text(v) -> str:
    if v is None:
        return "–"
    if isinstance(v, bool):
        return "true" if v else "false"
    if isinstance(v, float):
        return f"{v:g}"
    if isinstance(v, list):
        return "[" + ", ".join(_option_text(x) for x in v) + "]"
    if v == "":
        return '""'
    return str(v)


def _parent(key: str) -> str:
    return key.rsplit(".", 1)[0] if "." in key else ""


def options_markdown(runs: list[dict]) -> str:
    """The solver options of a study: one value where every run agrees, the swept values otherwise."""
    per_run = [run_options(r) for r in runs]
    keys: list[str] = []
    for o in per_run:
        for k in o:
            if k not in keys:
                keys.append(k)
    if not keys:
        return ""
    # Keep each block together: a default goes after the keys of its own block.
    first: dict[str, int] = {}
    for i, k in enumerate(keys):
        first.setdefault(_parent(k), i)
    order = {k: i for i, k in enumerate(keys)}
    keys.sort(key=lambda k: (first[_parent(k)], order[k]))
    lines = ["| Option | Value |", "|---|---|"]
    for k in keys:
        vals: list[str] = []
        default = False
        partial = False
        for o in per_run:
            if k not in o:
                partial = True
                continue
            v, dflt = o[k]
            default = default or dflt
            t = _option_text(v)
            if t not in vals:
                vals.append(t)
        if len(vals) == 1:
            note = ", ".join(n for n, on in (("default", default), ("only where it applies", partial)) if on)
            text = f"`{vals[0]}`" + (f" ({note})" if note else "")
        else:
            shown = vals if len(vals) <= 8 else vals[:8] + ["…"]
            text = "swept: " + ", ".join(f"`{v}`" if v != "…" else v for v in shown)
        lines.append(f"| `{k}` | {text} |")
    return "\n".join(lines)


def _table(a: dict, runs: list[dict], res: Result, out_dir: Path) -> None:
    cols = list(a.get("values") or [])
    limits, floors = a.get("max") or {}, a.get("min") or {}
    keys = _group_keys(runs, None)
    lines = ["| Run | " + " | ".join(f"`{c}`" for c in cols) + " |", "|---" * (len(cols) + 1) + "|"]
    for r in runs:
        cells = []
        rec = {"run": _label(r, keys), "status": r["row"].get("status", "missing")}
        for c in cols:
            v = value(c, r["row"], r["dir"]) if r["ok"] else math.nan
            rec[c] = v
            text = _fmt(v) if r["ok"] else "failed"
            for lim, sign in ((_limit_for(limits, c, rec["run"]), ">"), (_limit_for(floors, c, rec["run"]), "<")):
                if lim is None:
                    continue
                # A run that failed cannot meet its limits: it counts as one failed check per limited value.
                good = r["ok"] and math.isfinite(v) and (v <= lim if sign == ">" else v >= lim)
                res.checks += 1
                res.failures += not good
                if r["ok"]:
                    text += " ✓" if good else f" ✗ ({sign} {lim:g})"
                else:
                    text += " ✗"
            cells.append(text)
        res.csv_rows.append(rec)
        lines.append(f"| {rec['run']} | " + " | ".join(cells) + " |")
    if limits or floors:
        lines.append("")
        lines.append("Limits: " + "; ".join([f"`{k}` ≤ {_limits_text(v)}" for k, v in limits.items()] +
                                            [f"`{k}` ≥ {_limits_text(v)}" for k, v in floors.items()]) + ".")
    if a.get("figure"):
        png = _field_grid(res.study, runs, a["figure"], out_dir)
        if png:
            lines = [f"![{res.study.title}]({png})", ""] + lines
    res.markdown = "\n".join(lines)


def _field_grid(study: Study, runs: list[dict], name: str, out_dir: Path) -> str | None:
    """Final 2D field ``name`` (a compressible-Euler primitive) of every completed run, as a grid of panels."""
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    from . import euler

    done = [r for r in runs if r["ok"]]
    if not done:
        return None
    ncol = min(5, len(done))
    nrow = (len(done) + ncol - 1) // ncol
    fig, axes = plt.subplots(nrow, ncol, figsize=(2.3 * ncol, 2.4 * nrow), dpi=110, squeeze=False)
    for ax in axes.ravel():
        ax.set_axis_off()
    for ax, r in zip(axes.ravel(), done):
        run = euler.read_run(r["dir"])
        f = run.field(name)
        if f.ndim != 2:
            return None
        ext = [run.origin[0], run.origin[0] + run.lengths[0], run.origin[1], run.origin[1] + run.lengths[1]]
        ax.imshow(f.T, origin="lower", extent=ext, cmap="viridis", interpolation="nearest")
        ax.contour(f.T, levels=20, colors="k", linewidths=0.3, extent=ext, origin="lower")
        ax.set_title(r.get("variant") or r["name"], fontsize=8)
    fig.tight_layout()
    png = f"{study.name}.png"
    fig.savefig(out_dir / png)
    plt.close(fig)
    return png


def _limits_text(v) -> str:
    if isinstance(v, dict):
        return ", ".join(f"{g:g} ({k})" if isinstance(g, (int, float)) else str(g) for k, g in v.items())
    return f"{v:g}"


def _limit_for(limits: dict, col: str, label: str):
    lim = limits.get(col)
    if isinstance(lim, dict):
        return _expected(lim, label)
    return lim


def _agreement(a: dict, groups: list[list[dict]], keys: list[str], res: Result) -> list[str]:
    """Compare the finest runs (last in each group) of groups that differ in the key ``across`` only."""
    across, tolerance = a["agree"].get("across"), a["agree"].get("tolerance")
    spectra = [c for c in a.get("values") or [] if c.startswith("spectrum:")]
    if across not in keys or tolerance is None or not spectra:
        raise ReportError(f"study {res.study.name}: agree needs 'across' (a swept key with several values), 'tolerance' and "
                          "values of a spectrum")
    others = [k for k in keys if k != across]
    alike: dict[str, list[dict]] = {}
    for g in groups:
        alike.setdefault(_label(g[-1], others), []).append(g[-1])
    lines = ["", f"**Agreement of the references** across {_short(across)}: the largest relative difference between the finest runs, "
             f"at most {_fmt(float(tolerance))}", "", "| group | " + " | ".join(f"`{c}`" for c in spectra) + " |",
             "|---" * (len(spectra) + 1) + "|"]
    for label, finest in alike.items():
        cells = []
        for c in spectra:
            worst = math.nan
            if len(finest) > 1 and all(r["ok"] for r in finest):
                diffs = [spectrum_difference(c, r["dir"], q["dir"]) for i, q in enumerate(finest) for r in finest[i + 1:]]
                worst = math.nan if any(math.isnan(d) for d in diffs) else max(diffs)
            good = worst <= float(tolerance)
            res.checks += 1
            res.failures += not good
            cells.append(f"{_fmt(worst)} {'✓' if good else '✗'}")
        lines.append(f"| {label} | " + " | ".join(cells) + " |")
    return lines


def _convergence(a: dict, runs: list[dict], res: Result, out_dir: Path, self_conv: bool) -> None:
    key = a.get("resolution")
    if not key:
        raise ReportError(f"study {res.study.name}: convergence needs 'resolution'")
    keys = _group_keys(runs, key)
    groups: dict[str, list[dict]] = {}
    for r in runs:
        groups.setdefault(_label(r, keys), []).append(r)
    decreasing = bool(a.get("decreasing", key.endswith("dt")))  # dt shrinks as accuracy grows
    cols = list(a.get("values") or [])
    lines = []
    plots = []
    for label, members in groups.items():
        members.sort(key=lambda r: _resolution(r, key), reverse=decreasing)
        if self_conv:
            finest = members[-1]
            members = members[:-1]
            spectra = [c for c in cols if c.startswith("spectrum:")]
            forms = not spectra or len(spectra) < len(cols)
            ref = final_fields(finest["dir"]) if finest["ok"] and forms else None
            cols = list(a.get("values") or sorted(ref)) if ref else cols
            names = [c for c in cols if c not in spectra]
            if ref and set(names) - set(ref):
                raise ReportError(f"{res.study.name}: no output field(s) {sorted(set(names) - set(ref))}")
            for r in members:
                r["vals"] = {}
                if r["ok"] and finest["ok"]:
                    for c in spectra:
                        r["vals"][c] = spectrum_difference(c, r["dir"], finest["dir"])
                if r["ok"] and ref:
                    f = final_fields(r["dir"])
                    for name in names:
                        import numpy as np

                        d = np.linalg.norm(f[name] - ref[name])
                        n = np.linalg.norm(ref[name])
                        r["vals"][name] = float(d / n) if n > 0 else float(d)
        else:
            for r in members:
                r["vals"] = {c: value(c, r["row"], r["dir"]) if r["ok"] else math.nan for c in cols}
        want = _expected(a.get("min_order"), label)
        head = f"**{label}**" + (f" (reference: the finest run, {_short(key)} = "
                                 f"{_fmt_res(_resolution(finest, key))})" if self_conv else "")
        lines += ["", head, "", f"| {_short(key)} | " +
                  " | ".join(f"`{c}` | order" for c in cols) + " |",
                  "|---" * (2 * len(cols) + 1) + "|"]
        prev = None
        orders_seen: dict[str, list[float]] = {c: [] for c in cols}
        for r in members:
            n = _resolution(r, key)
            cells = []
            for c in cols:
                v = r["vals"].get(c, math.nan) if r["ok"] else math.nan
                order = math.nan
                if prev is not None:
                    pv = prev["vals"].get(c, math.nan)
                    pn = _resolution(prev, key)
                    if v > 0 and pv > 0 and math.isfinite(v) and math.isfinite(pv) and pn != n:
                        order = math.log(pv / v) / math.log(abs(n / pn) if not decreasing else abs(pn / n))
                        orders_seen[c].append(order)
                cells += [_fmt(v) if r["ok"] else "failed", f"{order:.2f}" if math.isfinite(order) else "–"]
            res.csv_rows.append({"group": label, key: n, "status": r["row"].get("status", "missing"),
                                 **{c: r["vals"].get(c, math.nan) for c in cols}})
            lines.append(f"| {_fmt_res(n)} | " + " | ".join(cells) + " |")
            prev = r
        if want is not None:
            for c in cols:
                want_c = want.get(c) if isinstance(want, dict) else want
                if want_c is None:
                    continue
                obs = orders_seen[c]
                res.checks += 1
                good = bool(obs) and obs[-1] >= want_c
                res.failures += not good
                lines.append("")
                lines.append(f"`{c}`: last observed order {obs[-1]:.2f} (expected ≥ {want_c:g}) "
                             f"{'✓' if good else '✗'}" if obs else f"`{c}`: no order (failed runs) ✗")
        plots.append((label, members, cols, want))
    if self_conv and a.get("agree"):
        lines += _agreement(a, list(groups.values()), keys, res)
    png = _plot(res.study, plots, key, out_dir, decreasing)
    if png:
        lines.insert(0, f"\n![{res.study.title}]({png})\n")
    res.markdown = "\n".join(lines).strip()


def _comparison(a: dict, runs: list[dict], res: Result) -> None:
    key = a.get("resolution")
    tables = a.get("tables") or []
    if not key or not tables:
        raise ReportError(f"study {res.study.name}: comparison needs 'resolution' and 'tables'")
    keys = _group_keys(runs, key)
    variants = list(dict.fromkeys(r.get("variant") for r in runs))
    combos: dict[tuple, dict] = {}
    for r in runs:
        combo = tuple(_value_text(r["overrides"].get(k)) for k in keys)
        combos.setdefault(combo, {}).setdefault(r.get("variant"), []).append(r)
    values = list(dict.fromkeys(t["value"] for t in tables))
    for r in runs:
        rec = {k: _value_text(r["overrides"].get(k)) for k in keys}
        rec.update({"variant": r.get("variant"), key: _resolution(r, key), "status": r["row"].get("status", "missing")})
        rec.update({c: value(c, r["row"], r["dir"]) if r["ok"] else math.nan for c in values})
        res.csv_rows.append(rec)
        r["cmp"] = rec
    lines = []
    for t in tables:
        col, at = t["value"], t.get("at", "max")
        cells: dict[tuple, dict] = {}
        for combo, per_variant in combos.items():
            for v, members in per_variant.items():
                ns = [_resolution(m, key) for m in members]
                want = max(ns) if at == "max" else float(at)
                pick = [m for m in members if _resolution(m, key) == want]
                if pick:
                    m = pick[0]
                    val = m["cmp"][col] if m["ok"] else math.nan
                    cells.setdefault(combo, {})[v] = (m["ok"], val)
        ran = [v for v in variants
               if all(cells.get(c, {}).get(v, (False, 0))[0] and math.isfinite(cells[c][v][1]) for c in combos)]
        best = {v: min(cells[c][v][1] for c in combos) for v in ran}
        scores = {}
        for c in combos:
            ratios = [cells[c][v][1] / best[v] for v in ran if best[v] > 0]
            scores[c] = math.exp(sum(math.log(x) for x in ratios) / len(ratios)) if ratios else math.nan
        order = sorted(combos, key=lambda c: (not math.isfinite(scores[c]), scores[c]))
        res_text = "the finest resolution" if at == "max" else f"{_short(key)} = {_fmt_res(float(at))}"
        lines += ["", f"**`{col}` at {res_text}** (score: geometric mean of the error over the best error of each "
                  f"column, over {', '.join(str(v) for v in ran) or 'no variants'}; bold: the best of a column)", "",
                  "| " + " | ".join(_short(k) for k in keys) + " | score | " + " | ".join(str(v) for v in variants)
                  + " |", "|---" * (len(keys) + 1 + len(variants)) + "|"]
        for c in order:
            row = []
            for v in variants:
                ok, val = cells.get(c, {}).get(v, (None, math.nan))
                if ok is None:
                    row.append("–")
                elif not ok:
                    row.append("failed")
                else:
                    text = _fmt(val)
                    row.append(f"**{text}**" if v in best and val == best[v] else text)
            sc = f"{scores[c]:.2f}" if math.isfinite(scores[c]) else "–"
            lines.append("| " + " | ".join(c) + f" | {sc} | " + " | ".join(row) + " |")
    res.markdown = "\n".join(lines).strip()


def _fmt_res(n: float) -> str:
    return f"{int(n)}" if float(n).is_integer() else f"{n:g}"


def _plot(study: Study, plots, key: str, out_dir: Path, decreasing: bool) -> str | None:
    """Log-log error plots: one panel per value (at most three), one line per group.

    With more than ten groups, only the groups that carry an expected order are drawn (all of them if
    none does), so a plot stays readable; the tables list every group.
    """
    try:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        return None
    if len(plots) > 10 and any(p[3] is not None for p in plots):
        plots = [p for p in plots if p[3] is not None]
    cols = list(plots[0][2])[:3] if plots else []
    if not cols:
        return None
    fig, axes = plt.subplots(1, len(cols), figsize=(3.1 * len(cols) + 2.4, 3.2), dpi=110, squeeze=False)
    cmap = plt.get_cmap("tab10" if len(plots) <= 10 else "tab20")
    handles = {}
    for ax, c in zip(axes[0], cols):
        for i, (label, members, _, _) in enumerate(plots):
            xs = [_resolution(r, key) for r in members if r["ok"] and r["vals"].get(c, 0) > 0]
            ys = [r["vals"][c] for r in members if r["ok"] and r["vals"].get(c, 0) > 0]
            if len(xs) >= 2:
                (line,) = ax.loglog(xs, ys, marker="o", ms=3, lw=1.2, color=cmap(i % cmap.N))
                handles.setdefault(label, line)
        ax.set_title(c, fontsize=8)
        ax.set_xlabel(_short(key), fontsize=8)
        ax.tick_params(labelsize=7)
        if decreasing:
            ax.invert_xaxis()
        ax.grid(True, which="major", lw=0.4, alpha=0.6)
        ax.spines[["top", "right"]].set_visible(False)
    if not handles:
        plt.close(fig)
        return None
    axes[0][0].set_ylabel("error", fontsize=8)
    fig.legend(list(handles.values()), list(handles), loc="center left", bbox_to_anchor=(1.0, 0.5),
               fontsize=6.5, frameon=False)
    fig.tight_layout()
    name = f"{study.name}.png"
    fig.savefig(out_dir / name, bbox_inches="tight")
    plt.close(fig)
    return name


# --------------------------------------------------------------------------- driver


def _git(*args: str) -> str:
    try:
        return subprocess.run(["git", *args], capture_output=True, text=True, check=True,
                              cwd=Path(__file__).resolve().parent).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def run_study(study: Study, level: str, work: Path, out_dir: Path, gemina_run: str, jobs: int, ranks: int,
              mpiexec_args: str, retry_failed: bool = False) -> Result:
    spec = effective_spec(study, level)
    spec_path = work / "specs" / f"{study.name}.yaml"
    dump_yaml(spec, spec_path)
    manifest = generate_cfgs.generate(spec_path, output_root=work / "runs", gemina_run=gemina_run, force=True,
                                      jobs=jobs)
    argv = [str(manifest), "--gemina-run", gemina_run, "--backend", "local-parallel", "--jobs", str(jobs),
            "--quiet", "--skip-existing", "--ranks", str(ranks)]
    if not retry_failed:
        argv.append("--skip-failed")
    if mpiexec_args:
        argv += ["--mpiexec-args", mpiexec_args]
    run_batch.main(argv)
    m = load_yaml(manifest)
    _, runs = generate_cfgs.expand(spec, spec_path.parent)
    by_name = {r["name"]: r for r in runs}
    entries = []
    for e in m["runs"]:
        r = by_name[e["name"]]
        r["output_dir"] = e["output_dir"]
        entries.append(r)
    return analyse(study, entries, manifest.parent, out_dir)


def write_pages(title: str, results: list[Result], out_dir: Path, level: str, seconds: float,
                suite: list[Study] | None = None) -> None:
    """Write a page per study and the index.

    The index covers every study of ``suite`` (default: the studies of ``results``) that has results in
    ``out_dir``: the counts of each study are kept in ``summary.yaml`` there, so a report of a few
    studies (``--only``) updates their rows and keeps the others.
    """
    out_dir.mkdir(parents=True, exist_ok=True)
    summary_path = out_dir / "summary.yaml"
    summary = (load_yaml(summary_path) or {}) if summary_path.is_file() else {}
    for r in results:
        summary[r.study.name] = {"runs": r.runs, "failed_runs": r.failed_runs, "checks": r.checks,
                                 "failures": r.failures}
    order = suite or [r.study for r in results]
    shown = [s for s in order if s.name in summary]
    dump_yaml({s.name: summary[s.name] for s in shown}, summary_path)
    stamp = _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%d %H:%M UTC")
    declib = ", ".join(sorted(set().union(*(r.declib for r in results)))) or "unknown"
    lines = [f"# {title}", "",
             f"Generated by `python -m gemina_workflows.report` at level `{level}`; last updated on {stamp} "
             f"(GEMINA-DEC {_git('rev-parse', '--short', 'HEAD')}, DecLib++ {declib}, {platform.machine()}, "
             f"{os.cpu_count()} cores, {seconds / 60:.1f} minutes for "
             f"{len(results)} of {len(shown)} studies).", "",
             "| Study | Runs | Failed runs | Checks passed |", "|---|---|---|---|"]
    for st in shown:
        c = summary[st.name]
        checks = f"{c['checks'] - c['failures']} of {c['checks']}" if c["checks"] else "–"
        lines.append(f"| [{st.section}: {st.title}]({st.name}.md) | {c['runs']} | {c['failed_runs']} | {checks} |")
    lines += ["", "```{toctree}", ":hidden:", ""] + [st.name for st in shown] + ["```", ""]
    (out_dir / "index.md").write_text("\n".join(lines))
    for r in results:
        page = [f"# {r.study.section}: {r.study.title}", "", r.study.text.strip(), ""]
        if r.options:
            page += ["## Solver options", "",
                     "Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in "
                     "`run-metadata.yaml` (marked *default*); swept options list their values. The problem data "
                     "(`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization "
                     "(Hodge stars, grid placement) are described on the [report's front page](../index.md).", "",
                     r.options, ""]
        if r.solutions:
            page += ["## Solutions", ""]
            for png, caption in r.solutions:
                page += ([f"![{r.study.title}]({png})", ""] if png else []) + [caption, ""]
        page += ["## Results", "", r.markdown, "",
                 f"Data: [{r.study.name}.csv]({r.study.name}.csv); sweep spec "
                 f"`workflows/verification/{r.study.sweep.name}`.", ""]
        (out_dir / f"{r.study.name}.md").write_text("\n".join(page))
        _write_csv(r.csv_rows, out_dir / f"{r.study.name}.csv")


def _write_csv(rows: list[dict], path: Path) -> None:
    cols: list[str] = []
    for row in rows:
        for k in row:
            if k not in cols:
                cols.append(k)
    with open(path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=cols, restval="")
        w.writeheader()
        for row in rows:
            w.writerow({k: (repr(v) if isinstance(v, float) else v) for k, v in row.items()})


def main(argv=None) -> int:
    p = argparse.ArgumentParser(prog="python -m gemina_workflows.report", description=__doc__.split("\n")[0])
    p.add_argument("suite", help="suite YAML file")
    p.add_argument("-o", "--output", required=True, help="directory for the Markdown pages, plots and CSV files")
    p.add_argument("--work", help="directory for configs and runs (default: <output>/../verification-runs)")
    p.add_argument("--level", default="ci", help="level of the studies (default ci; the specs' own sizes)")
    p.add_argument("--only", action="append", help="run only this study (repeatable)")
    p.add_argument("--gemina-run", help="gemina-run executable (default: $GEMINA_RUN, build/gemina-run, PATH)")
    p.add_argument("--jobs", type=int, default=2, help="concurrent runs (default 2)")
    p.add_argument("--ranks", type=int, default=1, help="MPI ranks per run (default 1)")
    p.add_argument("--mpiexec-args", default="", help="extra launcher flags, e.g. '--oversubscribe'")
    p.add_argument("--strict", action="store_true", help="exit 1 if any check fails")
    p.add_argument("--retry-failed", action="store_true",
                   help="run again the runs of an earlier report that failed (they are reused by default)")
    args = p.parse_args(argv)
    from .common import find_gemina_run

    try:
        title, studies = load_suite(args.suite)
        suite = list(studies)
        if args.only:
            missing = set(args.only) - {s.name for s in studies}
            if missing:
                raise ReportError(f"no studies {sorted(missing)}")
            studies = [s for s in studies if s.name in args.only]
            named = [s.name for s in studies if skipped(s, args.level)]
            if named:
                raise ReportError(f"studies {named} are skipped at level {args.level}; pass another --level")
        else:
            studies = [s for s in studies if not skipped(s, args.level)]
        exe = find_gemina_run(args.gemina_run)
        if exe is None:
            raise ReportError("gemina-run not found; pass --gemina-run or set GEMINA_RUN")
        out = Path(args.output).resolve()
        work = Path(args.work).resolve() if args.work else out.parent / "verification-runs"
        out.mkdir(parents=True, exist_ok=True)
        start = _dt.datetime.now()
        results = []
        for s in studies:
            print(f"report: {s.name}", flush=True)
            results.append(run_study(s, args.level, work, out, exe, args.jobs, args.ranks, args.mpiexec_args,
                                     args.retry_failed))
        write_pages(title, results, out, args.level, (_dt.datetime.now() - start).total_seconds(), suite)
    except (ReportError, SweepError) as exc:
        print(f"report: {exc}", file=sys.stderr)
        return 2
    failures = sum(r.failures for r in results)
    print(f"report: {len(results)} studies, {sum(r.checks for r in results) - failures} of "
          f"{sum(r.checks for r in results)} checks passed; pages in {out}")
    return 1 if (args.strict and failures) else 0


if __name__ == "__main__":
    sys.exit(main())
