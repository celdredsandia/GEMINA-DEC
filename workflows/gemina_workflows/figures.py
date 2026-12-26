"""Solution figures for the verification report: profiles, maps, slices and histories of the runs.

Each figure type takes a spec from a study's ``solutions`` list in the suite file, the study's runs
(as the report has collected them) and writes PNG files. Every spec may carry ``select`` to choose
runs::

    select:
      variants: [sod, lax]              # only these variants
      where: {timestepping.method: rk4} # config values (dotted keys)
      resolution: max                   # max | min | a value | a list of values (per group)

Types:

``profiles`` (1D)
    ``fields`` (default rho, u, p) of the final output against x, every selected resolution as a
    line, with the exact solution in black where one is known (a reference Riemann problem, or
    the smooth solutions of :func:`gemina_workflows.euler.exact_solution`). ``figure_by: variant``
    draws one figure per variant; rows are the remaining groups.
``maps`` (2D, or a plane of a 3D run)
    ``fields`` of the final output of each selected run as images; with an exact solution (a
    compressible-Euler one, or the run's ``exact.h5``), the exact field and the error of the first
    field follow. On a 3D mesh the images show the cells of one z layer,
    ``plane: low | mid | high`` (default mid). One row per run; with a single image per run,
    ``columns`` runs share a row.
``lines`` (quasi-1D 3D)
    For each of ``forms`` (default D, B), the component with the largest values along x on the
    line through the middle of the other axes, as a density (the cochain value divided by its
    edge length or face area), every selected resolution as a line, with the exact solution of
    the finest run in black when it wrote ``exact.h5``.
``slices`` (3D)
    For each of ``forms`` (default D, B), the component with the largest values on the
    mid-plane of the last axis, with the exact solution and the difference when the run wrote
    ``exact.h5`` (``output.exact_fields: true``). Values are the cochain values (edge or face
    integrals) the run stores.
``history``
    The relative change ``|v(t) - v(0)| / |v(0)|`` of statistics ``values`` over the run, one line
    per selected run, on a log scale.
``spectrum`` (eigen runs)
    The eigenvalues of each selected run in increasing order, with the exact ones where the model
    knows them, coloured by ``kind`` (harmonic, exact, coexact) if the run wrote it
    (``model.measures`` of ``hodge-laplacian``), and below them the relative errors on a log
    scale. ``columns`` (default 4) runs share a row.
``modes`` (eigen runs in 2D)
    ``modes`` (a list of indices, default the first six) of each selected run, one row per run:
    a 0-form or 2-form as an image of its values, a 1-form as arrows on its magnitude. Each is divided by
    its largest value. The form must be hosted on the primal complex.

Fields are, for compressible Euler, the density ``rho``, velocity ``u``, ``v``, temperature ``T``,
pressure ``p``, specific internal energy ``e`` and specific entropy ``s`` (from the run's equation of state), and
otherwise top-level densities (``h``, ``S``, ``Qv``...) divided by the cell volume, a
ratio of two of them (``S/h``), or a 0-form as it is, on the cells or, on a periodic mesh, on the
vertices (``relative_vorticity``).
"""

from __future__ import annotations

import dataclasses
import math
import textwrap
from pathlib import Path
from typing import Any, Callable

from .common import deep_get, load_yaml
from .statistics import read_statistics

TYPES = ("profiles", "maps", "lines", "slices", "history", "radial", "spectrum", "modes")

#: Density, velocity components, temperature, pressure, specific internal energy and specific
#: entropy, the fields of a compressible-Euler run.
EULER_FIELDS = ("rho", "u", "v", "w", "T", "p", "e", "s")

#: Axis labels of the Euler fields.
LABELS = {"rho": "density ρ", "u": "velocity u", "v": "velocity v", "w": "velocity w", "T": "temperature T",
          "p": "pressure p", "e": "internal energy e", "s": "specific entropy s",
          "relative_vorticity": "relative vorticity"}


class FigureError(ValueError):
    """A solution spec that cannot be drawn."""


@dataclasses.dataclass
class Context:
    """What the figure functions need from the report."""

    study: str
    out_dir: Path
    resolution: str | None              # the study's resolution key, if any
    label: Callable[[dict, list[str]], str]
    group_keys: Callable[[list[dict], str | None], list[str]]
    res_value: Callable[[dict, str], float]
    counter: int = 0

    def png(self) -> str:
        self.counter += 1
        return f"{self.study}-solution-{self.counter}.png"


def _mpl():
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    return plt


def _np():
    import numpy as np

    return np


# --------------------------------------------------------------------------- selecting runs


def select(runs: list[dict], sel: dict | None, ctx: Context) -> list[dict]:
    """The runs that ``sel`` keeps (see the module docstring)."""
    sel = sel or {}
    out = list(runs)
    if "variants" in sel:
        names = set(sel["variants"])
        out = [r for r in out if r.get("variant") in names]
    for key, want in (sel.get("where") or {}).items():
        kept = []
        for r in out:
            try:
                if deep_get(r["config"], key) == want:
                    kept.append(r)
            except KeyError:
                pass
        out = kept
    res = sel.get("resolution")
    if res is not None:
        if not ctx.resolution:
            raise FigureError(f"study {ctx.study}: select.resolution needs the analysis resolution key")
        keys = ctx.group_keys(out, ctx.resolution)
        groups: dict[str, list[dict]] = {}
        for r in out:
            groups.setdefault(ctx.label(r, keys), []).append(r)
        out = []
        for members in groups.values():
            values = [ctx.res_value(r, ctx.resolution) for r in members]
            if res == "max":
                want = {max(values)}
            elif res == "min":
                want = {min(values)}
            elif isinstance(res, list):
                want = {float(v) for v in res}
            else:
                want = {float(res)}
            out += [r for r, v in zip(members, values) if v in want]
    return out


# --------------------------------------------------------------------------- reading fields


def _config(run: dict) -> dict:
    p = Path(run["dir"]) / "run.yaml"
    return load_yaml(p) if p.is_file() else run["config"]


def _is_euler(cfg: dict) -> bool:
    return ((cfg.get("model") or {}).get("hamiltonian") or {}).get("type") == "compressible-euler"


def _text(v) -> str:
    return v.decode() if isinstance(v, bytes) else str(v)


def _mesh(f) -> tuple[tuple[int, ...], tuple[float, ...], tuple[float, ...]]:
    np = _np()
    a = f["meshes/mesh"].attrs
    return (tuple(int(c) for c in np.atleast_1d(a["cells"])), tuple(float(c) for c in np.atleast_1d(a["lengths"])),
            tuple(float(c) for c in np.atleast_1d(a["origin"])))


def cell_field(run_dir: Path, name: str, filename: str = "fields.h5"):
    """A field of the last output of a run, axis 0 first: (array, time, cells, lengths, origin).

    One value per cell. A form on the vertices of a periodic mesh (a 0-form, or a density of the dual
    cells) is returned on the cells around them, with the origin half a cell lower.
    """
    import h5py

    np = _np()
    run_dir = Path(run_dir)
    cfg = load_yaml(run_dir / "run.yaml")
    if _is_euler(cfg) and name in EULER_FIELDS and filename == "fields.h5":
        from . import euler

        run = euler.read_run(run_dir)
        return run.field(name), run.time, run.cells, run.lengths, run.origin
    if "/" in name:
        num, den = name.split("/", 1)
        a, t, cells, lengths, origin = cell_field(run_dir, num, filename)
        b = cell_field(run_dir, den, filename)[0]
        return a / b, t, cells, lengths, origin
    with h5py.File(run_dir / filename, "r") as f:
        cells, lengths, origin = _mesh(f)
        vertex = f"forms/{name}/element" not in f and f"forms/{name}/vertex" in f
        if vertex and set(_text(f["meshes/mesh"].attrs.get("boundary", "")).split(",")) != {"periodic"}:
            raise FigureError(f"{run_dir}: '{name}' lives on the vertices of a mesh with walls")
        if not vertex and f"forms/{name}/element" not in f:
            raise FigureError(f"{run_dir}: no cell form '{name}' in {filename}")
        data = np.asarray(f[f"forms/{name}/{'vertex' if vertex else 'element'}"][-1], dtype=float)
        # On the vertices: 0-forms of the primal cells, or densities of the dual cells (`straight-on-primal`).
        point_values = int(f[f"forms/{name}"].attrs.get("degree", 0 if vertex else len(cells))) == 0
        t = float(np.asarray(f[f"forms/{name}/time"][()]).reshape(-1)[-1])
    data = data.T  # stored last axis first
    if vertex:
        data = data[tuple(slice(n) for n in cells)]  # the last vertex of an axis repeats the first
        origin = tuple(o - 0.5 * L / n for o, L, n in zip(origin, lengths, cells))
    if data.shape != cells:
        raise FigureError(f"{run_dir}: form '{name}' has shape {data.shape}, not one value per cell {cells}")
    volume = 1.0 if point_values else math.prod(L / n for L, n in zip(lengths, cells))
    return data / volume, t, cells, lengths, origin


def _centres(cells, lengths, origin, axis=0):
    np = _np()
    n, L, o = cells[axis], lengths[axis], origin[axis]
    return o + (np.arange(n) + 0.5) * L / n


def _exact_profiles(run_dir: Path, fields: list[str]):
    """Exact 1D profiles on a fine grid: (x, {field: values}) or None."""
    from . import euler, riemann

    np = _np()
    run = euler.read_run(run_dir)
    name = euler.match_riemann_problem(run.config)
    o, L = run.origin[0], run.lengths[0]
    if name:
        x = np.linspace(o, o + L, 2001)
        ex = {k: np.asarray(v) for k, v in riemann.load(name).sample(list(x), run.time).items()}
    else:
        fine = dataclasses.replace(run, cells=(2000,))
        ex = euler.exact_solution(fine)
        if ex is None:
            return None
        x = _centres(fine.cells, fine.lengths, fine.origin)
    gas = run.eos
    with np.errstate(divide="ignore", invalid="ignore"):
        rho, p = np.asarray(ex["rho"], dtype=float), np.asarray(ex["p"], dtype=float)
        pos = rho > 0
        safe = np.where(pos, rho, 1.0)
        eta = np.where(pos, gas.entropy(safe, np.where(pos, p, gas.cold(safe)[1] + 1.0)), np.nan)
        ex["s"] = eta
        ex["T"] = np.where(pos, gas.temperature(safe, np.where(pos, eta, 0.0)), np.nan)
        ex["e"] = np.where(pos, gas.energy_from_pressure(safe, p), np.nan)
    return x, {k: ex[k] for k in fields if k in ex}


def _exact_map(run_dir: Path, name: str):
    from . import euler

    if not _is_euler(load_yaml(Path(run_dir) / "run.yaml")):
        if (Path(run_dir) / "exact.h5").is_file():
            try:
                return cell_field(run_dir, name, "exact.h5")[0]
            except (FigureError, KeyError, OSError):
                return None
        return None
    run = euler.read_run(run_dir)
    ex = euler.exact_solution(run)
    return None if ex is None or name not in ex else ex[name]


# --------------------------------------------------------------------------- figure types


def draw(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    """Draw one solution spec; returns (png name, caption) pairs."""
    kind = spec.get("type")
    if kind not in TYPES:
        raise FigureError(f"study {ctx.study}: solution type must be one of {TYPES}, not {kind!r}")
    chosen = select(runs, spec.get("select"), ctx)
    return {"profiles": _profiles, "maps": _maps, "lines": _lines, "slices": _slices,
            "history": _history, "radial": _radial, "spectrum": _spectrum, "modes": _modes}[kind](spec, chosen, ctx)


def _failed_note(runs: list[dict], keys: list[str], ctx: Context) -> str:
    bad = [ctx.label(r, keys) + (f", {_res_text(ctx, r)}" if ctx.resolution else "") for r in runs if not r["ok"]]
    return f" Failed runs (not shown): {'; '.join(bad)}." if bad else ""


def _res_text(ctx: Context, r: dict) -> str:
    v = ctx.res_value(r, ctx.resolution)
    short = ctx.resolution.split(".")[-1] if not ctx.resolution.split(".")[-1].isdigit() else ctx.resolution.split(".")[-2]
    return f"{short} = {int(v) if float(v).is_integer() else v:g}"


def _profiles(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    np = _np()
    fields = list(spec.get("fields") or ["rho", "u", "p"])
    by_variant = spec.get("figure_by") == "variant"
    figures: dict[str, list[dict]] = {}
    for r in runs:
        figures.setdefault(r.get("variant") or "" if by_variant else "", []).append(r)
    out = []
    skipped = []
    for fig_name, members in figures.items():
        keys = [k for k in ctx.group_keys(members, ctx.resolution)]
        rows: dict[str, list[dict]] = {}
        for r in members:
            label = ctx.label(dict(r, variant=None) if by_variant else r, keys)
            rows.setdefault(label, []).append(r)
        if not any(r["ok"] for r in members):
            skipped.append(fig_name or "all runs")
            continue
        fig, axes = plt.subplots(len(rows), len(fields), figsize=(3.0 * len(fields) + 1.6, 2.3 * len(rows)),
                                 dpi=110, squeeze=False)
        time = None
        for i, (row_label, rr) in enumerate(rows.items()):
            if ctx.resolution:
                rr.sort(key=lambda r: ctx.res_value(r, ctx.resolution))
            done = [r for r in rr if r["ok"]]
            cmap = plt.get_cmap("viridis")
            exact = _exact_profiles(done[0]["dir"], fields) if done else None
            for j, name in enumerate(fields):
                ax = axes[i][j]
                for k, r in enumerate(done):
                    a, t, cells, lengths, origin = cell_field(r["dir"], name)
                    time = t
                    x = _centres(cells, lengths, origin)
                    colour = cmap(0.9 * k / max(1, len(done) - 1))
                    lab = _res_text(ctx, r) if ctx.resolution else ctx.label(r, keys)
                    ax.plot(x, a, color=colour, lw=1.0, marker="o" if len(x) <= 60 else None, ms=2.2, label=lab)
                if exact and name in exact[1]:
                    ax.plot(exact[0], exact[1][name], color="k", lw=0.8, label="exact")
                ax.tick_params(labelsize=7)
                ax.grid(True, lw=0.3, alpha=0.5)
                ax.spines[["top", "right"]].set_visible(False)
                if i == 0:
                    ax.set_title(LABELS.get(name, name), fontsize=8)
                if i == len(rows) - 1:
                    ax.set_xlabel("x", fontsize=8)
            if row_label and row_label != "all":
                axes[i][0].set_ylabel(textwrap.fill(row_label, 36), fontsize=7)
            axes[i][-1].legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
        fig.tight_layout()
        png = ctx.png()
        fig.savefig(ctx.out_dir / png, bbox_inches="tight")
        plt.close(fig)
        what = f"**{fig_name}**: " if fig_name else ""
        has_exact = any(_exact_known(r) for r in members if r["ok"])
        cap = (f"{what}final {', '.join(fields)}" + (f" (t = {time:g})" if time is not None else "") +
               (", every resolution" if ctx.resolution else "") + ("; black: exact or reference solution." if has_exact else ".") +
               _failed_note(members, keys, ctx))
        out.append((png, cap))
    if skipped:
        out.append(("", f"No solution figure for {', '.join(skipped)}: every run failed."))
    return out


def _exact_known(r: dict) -> bool:
    from . import euler

    cfg = _config(r)
    if not _is_euler(cfg):
        return False
    if euler.match_riemann_problem(cfg):
        return True
    return ((cfg.get("initial-conditions") or {}).get("name")) in ("entropy-wave", "isentropic-vortex", "simple-wave")


def _image(ax, a, cells, lengths, origin, title, cmap="viridis", symmetric=False, vertices=None):
    plt = _mpl()
    if vertices is not None:
        # A mapped mesh: the cells as quadrilaterals between their vertices.
        kw = {}
        if symmetric:
            m = float(abs(a).max()) or 1.0
            kw = {"vmin": -m, "vmax": m}
        im = ax.pcolormesh(vertices[..., 0], vertices[..., 1], a, cmap=cmap, shading="flat", **kw)
        ax.set_aspect("equal")
        ax.set_title(title, fontsize=7)
        ax.tick_params(labelsize=6)
        cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
        cb.ax.tick_params(labelsize=6)
        cb.ax.yaxis.get_offset_text().set_fontsize(6)
        cb.formatter.set_powerlimits((-2, 3))
        cb.update_ticks()
        return
    scale = 1e-3 if max(lengths[:2]) >= 1e4 else 1.0  # planetary domains in km
    ext = [scale * v for v in (origin[0], origin[0] + lengths[0], origin[1], origin[1] + lengths[1])]
    if scale != 1.0:
        ax.set_xlabel("x (km)", fontsize=6)
        ax.set_ylabel("y (km)", fontsize=6)
    kw = {}
    if symmetric:
        m = float(abs(a).max()) or 1.0
        kw = {"vmin": -m, "vmax": m}
    im = ax.imshow(a.T, origin="lower", extent=ext, cmap=cmap, interpolation="nearest", aspect="equal", **kw)
    ax.set_title(title, fontsize=7)
    ax.tick_params(labelsize=6)
    cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
    cb.ax.tick_params(labelsize=6)
    cb.ax.yaxis.get_offset_text().set_fontsize(6)
    cb.formatter.set_powerlimits((-2, 3))
    cb.update_ticks()


def _maps(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    fields = list(spec.get("fields") or ["rho"])
    keys = ctx.group_keys(runs, ctx.resolution)
    done = [r for r in runs if r["ok"]]
    if not done:
        return []
    with_exact = spec.get("exact", True) and _exact_map(done[0]["dir"], fields[0]) is not None
    ncol = len(fields) + (2 if with_exact else 0)
    plane = spec.get("plane", "mid")
    if plane not in ("low", "mid", "high"):
        raise FigureError(f"maps: plane must be low, mid or high, not {plane!r}")

    def layer(a):
        if a is None or a.ndim < 3:
            return a
        return a[..., {"low": 0, "mid": a.shape[2] // 2, "high": a.shape[2] - 1}[plane]]

    def verts(run_dir):
        # Vertex coordinates (x, y) of a mapped mesh, or None.
        v = _vertices(run_dir)
        if v is None:
            return None
        if v.ndim == 4:
            v = v[:, :, {"low": 0, "mid": (v.shape[2] - 1) // 2, "high": v.shape[2] - 1}[plane], :2]
        return v
    columns = int(spec.get("columns", 1))
    if columns < 1 or (columns > 1 and ncol > 1):
        raise FigureError("maps: columns must be a positive number, and needs a single image per run")
    nrow = -(-len(done) // columns)
    fig, axes = plt.subplots(nrow, ncol * columns, figsize=(2.5 * ncol * columns, 2.3 * nrow), dpi=110, squeeze=False)
    if columns > 1:
        axes = axes.reshape(-1, 1)
        for ax in axes[len(done):, 0]:
            ax.set_axis_off()
    time = None
    for i, r in enumerate(done):
        label = ctx.label(r, keys) + (f", {_res_text(ctx, r)}" if ctx.resolution else "")
        v = verts(r["dir"])
        for j, name in enumerate(fields):
            a, time, cells, lengths, origin = cell_field(r["dir"], name)
            a = layer(a)
            title = LABELS.get(name, name)
            signed = name.endswith("vorticity")
            _image(axes[i][j], a, cells, lengths, origin, f"{label}\n{title}" if j == 0 else title,
                   "RdBu_r" if signed else "viridis", signed, vertices=v)
        if with_exact:
            a, time, cells, lengths, origin = cell_field(r["dir"], fields[0])
            a, ex = layer(a), layer(_exact_map(r["dir"], fields[0]))
            _image(axes[i][len(fields)], ex, cells, lengths, origin, f"exact {fields[0]}", vertices=v)
            _image(axes[i][len(fields) + 1], a - ex, cells, lengths, origin, f"error in {fields[0]}", "RdBu_r", True,
                   vertices=v)
    fig.tight_layout()
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    cap = (f"Final {', '.join(fields)} (t = {time:g})" + (f"; the exact {fields[0]} and the error (run minus exact)."
                                                           if with_exact else ".") + _failed_note(runs, keys, ctx))
    return [(png, cap)]


def _vertices(run_dir: Path):
    """Vertex coordinates of a compressible-Euler run on a mapped mesh (axis 0 first), else None."""
    from . import euler

    run_dir = Path(run_dir)
    if not _is_euler(load_yaml(run_dir / "run.yaml")):
        return None
    return euler.read_run(run_dir).vertices


def _radial(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    """Every cell's value against its distance from `center` (default the origin), coloured by run,
    with the exact solution at the cell centres where it is known: the symmetry of a cylindrical or
    spherical solution at a glance (the spread at one radius is the error in the symmetry)."""
    from . import euler

    plt = _mpl()
    np = _np()
    fields = list(spec.get("fields") or ["rho", "p"])
    keys = ctx.group_keys(runs, ctx.resolution)
    done = [r for r in runs if r["ok"]]
    if not done:
        return []
    if ctx.resolution:
        done.sort(key=lambda r: ctx.res_value(r, ctx.resolution))
    fig, axes = plt.subplots(1, len(fields), figsize=(3.2 * len(fields) + 1.6, 2.6), dpi=110, squeeze=False)
    cmap = plt.get_cmap("viridis")
    time = None
    for k, r in enumerate(done):
        run = euler.read_run(r["dir"])
        time = run.time
        X = run.cell_centres()
        c = [float(v) for v in (spec.get("center") or [0.0] * len(X))]
        rad = np.sqrt(sum((X[a] - c[a]) ** 2 for a in range(len(X)))).ravel()
        ex = euler.exact_solution(run) if k == len(done) - 1 and spec.get("exact", True) else None
        lab = ", ".join(v for v in (ctx.label(r, keys), _res_text(ctx, r) if ctx.resolution else "") if v and v != "all")
        for j, name in enumerate(fields):
            ax = axes[0][j]
            ax.scatter(rad, np.asarray(run.field(name)).ravel(), s=2, color=cmap(0.9 * k / max(1, len(done) - 1)),
                       label=lab, rasterized=True)
            if ex is not None and name in ex:
                order = np.argsort(rad)
                ax.plot(rad[order], np.asarray(ex[name]).ravel()[order], color="k", lw=0.8, label="exact")
            if k == 0:
                ax.set_title(LABELS.get(name, name), fontsize=8)
                ax.set_xlabel("r", fontsize=8)
                ax.tick_params(labelsize=7)
                ax.grid(True, lw=0.3, alpha=0.5)
    axes[0][-1].legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5), markerscale=3)
    fig.tight_layout()
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    cap = (f"Final {', '.join(fields)} (t = {time:g}) of every cell against the distance from the centre"
           + (", every resolution" if ctx.resolution else "") + "; black: exact solution where known."
           + _failed_note(runs, keys, ctx))
    return [(png, cap)]


def _component(run_dir: Path, form: str, filename: str):
    import h5py

    np = _np()
    with h5py.File(Path(run_dir) / filename, "r") as f:
        g = f[f"forms/{form}"]
        comps = {k: np.asarray(g[k][-1], dtype=float) for k in g if k != "time"}
        t = float(np.asarray(g["time"][()]).reshape(-1)[-1])
    return comps, t


def _slices(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    np = _np()
    forms = list(spec.get("forms") or ["D", "B"])
    keys = ctx.group_keys(runs, ctx.resolution)
    done = [r for r in runs if r["ok"]]
    if not done:
        return []
    with_exact = all((Path(r["dir"]) / "exact.h5").is_file() for r in done)
    per_form = 3 if with_exact else 1
    ncol = per_form * len(forms)
    fig, axes = plt.subplots(len(done), ncol, figsize=(2.6 * ncol, 2.4 * len(done)), dpi=110, squeeze=False)
    time = None
    for i, r in enumerate(done):
        label = ctx.label(r, keys) + (f", {_res_text(ctx, r)}" if ctx.resolution else "")
        cfg = _config(r)
        lengths = (deep_get(cfg, "mesh.lengths") if "lengths" in cfg.get("mesh", {}) else [1.0, 1.0, 1.0])
        for j, form in enumerate(forms):
            comps, time = _component(r["dir"], form, "fields.h5")
            exact = _component(r["dir"], form, "exact.h5")[0] if with_exact else None
            ref = exact or comps
            name = max(ref, key=lambda k: float(np.abs(ref[k]).max()))
            mid = comps[name].shape[0] // 2  # stored last axis first: index 0 is the last mesh axis
            num = comps[name][mid]
            ext = [0, lengths[0], 0, lengths[1]]
            panels = [(num, f"{form} {name}")]
            if exact is not None:
                ex = exact[name][mid]
                panels += [(ex, f"exact {form} {name}"), (num - ex, "difference")]
            for k, (a, title) in enumerate(panels):
                ax = axes[i][j * per_form + k]
                m = float(np.abs(a).max()) or 1.0
                im = ax.imshow(a, origin="lower", extent=ext, cmap="RdBu_r", vmin=-m, vmax=m, interpolation="nearest")
                ax.set_title((f"{label}\n" if j == 0 and k == 0 else "") + title, fontsize=7)
                ax.tick_params(labelsize=6)
                cb = plt.colorbar(im, ax=ax, fraction=0.046, pad=0.03)
                cb.ax.tick_params(labelsize=6)
                cb.ax.yaxis.get_offset_text().set_fontsize(6)
                cb.formatter.set_powerlimits((-2, 3))
                cb.update_ticks()
    fig.tight_layout()
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    cap = (f"Final {', '.join(forms)} (t = {time:g}) on the mid-plane of the last axis: for each form the "
           "component with the largest values, as stored cochain values (edge or face integrals)" +
           ("; then the exact solution and the difference." if with_exact else ".") + _failed_note(runs, keys, ctx))
    return [(png, cap)]


def _line(run_dir: Path, form: str, filename: str, name: str | None = None):
    """(x, density, component name, time) of a form's component along x through the middle of y and z."""
    import h5py

    np = _np()
    with h5py.File(Path(run_dir) / filename, "r") as f:
        cells, lengths, origin = _mesh(f)
        g = f[f"forms/{form}"]
        comps = {k: np.asarray(g[k][-1], dtype=float) for k in g if k != "time"}
        t = float(np.asarray(g["time"][()]).reshape(-1)[-1])
    if name is None:
        name = max(comps, key=lambda k: float(np.abs(comps[k]).max()))
    a = comps[name]  # stored last axis first: (z, y, x)
    line = a[a.shape[0] // 2, a.shape[1] // 2, :]
    h = [L / n for L, n in zip(lengths, cells)]
    span = name.split("_", 1)[1] if "_" in name else ""
    axes = "xyz"
    if name.startswith("edge_"):  # a dual face of the primal edge along `span`: area = volume / h_span
        measure = math.prod(h) / h[axes.index(span)]
    else:  # a primal face spanned by the two axes in `span`
        measure = math.prod(h[axes.index(c)] for c in span)
    # Elements that extend along x sit at the cell centres in x, the others on the vertex planes.
    x = origin[0] + (np.arange(line.shape[0]) + (0.5 if "x" in span else 0.0)) * h[0]
    return x, line / measure, name, t


def _lines(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    forms = list(spec.get("forms") or ["D", "B"])
    keys = ctx.group_keys(runs, ctx.resolution)
    rows: dict[str, list[dict]] = {}
    for r in runs:
        rows.setdefault(ctx.label(r, keys), []).append(r)
    rows = {k: v for k, v in rows.items() if any(r["ok"] for r in v)}
    if not rows:
        return []
    fig, axes = plt.subplots(len(rows), len(forms), figsize=(3.6 * len(forms) + 1.6, 2.3 * len(rows)), dpi=110,
                             squeeze=False)
    cmap = plt.get_cmap("viridis")
    time = None
    any_exact = False
    for i, (row_label, rr) in enumerate(rows.items()):
        if ctx.resolution:
            rr.sort(key=lambda r: ctx.res_value(r, ctx.resolution))
        done = [r for r in rr if r["ok"]]
        finest = done[-1]
        for j, form in enumerate(forms):
            ax = axes[i][j]
            has_exact = (Path(finest["dir"]) / "exact.h5").is_file()
            name = _line(finest["dir"], form, "exact.h5" if has_exact else "fields.h5")[2]
            for k, r in enumerate(done):
                x, v, _, time = _line(r["dir"], form, "fields.h5", name)
                lab = _res_text(ctx, r) if ctx.resolution else ctx.label(r, keys)
                ax.plot(x, v, color=cmap(0.9 * k / max(1, len(done) - 1)), lw=1.0, label=lab)
            if has_exact:
                any_exact = True
                x, v, _, _ = _line(finest["dir"], form, "exact.h5", name)
                ax.plot(x, v, color="k", lw=0.7, ls="--", label="exact")
            ax.set_title(f"{form} {name}" if i == 0 else "", fontsize=8)
            ax.tick_params(labelsize=7)
            ax.grid(True, lw=0.3, alpha=0.5)
            ax.spines[["top", "right"]].set_visible(False)
            if i == len(rows) - 1:
                ax.set_xlabel("x", fontsize=8)
        if row_label and row_label != "all":
            axes[i][0].set_ylabel(textwrap.fill(row_label, 36), fontsize=7)
        axes[i][-1].legend(fontsize=6, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    fig.tight_layout()
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    cap = (f"Final {', '.join(forms)} (t = {time:g}) along x through the middle of the box: the component with "
           "the largest values, as a density (cochain value over its edge length or face area)" +
           (", every resolution" if ctx.resolution else "") +
           ("; dashed black: the exact solution of the finest run." if any_exact else ".") +
           _failed_note(runs, keys, ctx))
    return [(png, cap)]


#: Name, colour and marker of each `kind` of an eigenvalue.
KINDS = {0: ("harmonic", "#00b894", "D"), 1: ("exact form", "#257de0", "o"), 2: ("coexact form", "#f47230", "s")}


def _ordered_spectrum(run_dir: Path) -> dict[str, Any]:
    """The columns of a run's `/spectrum`, in increasing order of the eigenvalue."""
    np = _np()
    cols = {k: np.asarray(v, dtype=float) for k, v in read_statistics(run_dir, group="spectrum").items()}
    order = np.argsort(cols["eigenvalue"], kind="stable")
    return {k: v[order] for k, v in cols.items()}


def _spectrum(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    np = _np()
    keys = ctx.group_keys(runs, ctx.resolution)
    done = [r for r in runs if r["ok"]]
    if not done:
        return []
    columns = int(spec.get("columns", 4))
    if columns < 1:
        raise FigureError("spectrum: columns must be a positive number")
    ncol = min(columns, len(done))
    bands = -(-len(done) // ncol)
    fig, axes = plt.subplots(2 * bands, ncol, figsize=(2.5 * ncol + 1.2, 3.3 * bands), dpi=110, squeeze=False,
                             gridspec_kw={"height_ratios": [3, 2] * bands})
    handles: dict[str, Any] = {}
    any_exact = labelled = False
    for i in range(bands * ncol):
        top, bottom = axes[2 * (i // ncol)][i % ncol], axes[2 * (i // ncol) + 1][i % ncol]
        if i >= len(done):
            top.set_axis_off()
            bottom.set_axis_off()
            continue
        r = done[i]
        s = _ordered_spectrum(r["dir"])
        x = np.arange(len(s["eigenvalue"]))
        if "kind" in s:
            labelled = True
            groups = [(s["kind"] == k, *KINDS[k]) for k in KINDS]
        else:
            groups = [(np.ones(len(x), dtype=bool), "computed", "#257de0", "o")]
        if "exact" in s:
            any_exact = True
            handles.setdefault("exact eigenvalue", top.plot(x, s["exact"], ls="none", marker="_", ms=13, mew=1.2,
                                                           color="#191919", zorder=1)[0])
        for mask, name, colour, marker in groups:
            if not mask.any():
                continue
            style = {"ls": "none", "marker": marker, "ms": 5, "color": colour, "mec": "white", "mew": 0.5, "zorder": 2}
            handles.setdefault(name, top.plot(x[mask], s["eigenvalue"][mask], **style)[0])
            if "error" in s:
                # Errors at round-off are drawn at 1e-16.
                bottom.semilogy(x[mask], np.maximum(s["error"][mask], 1e-16), **style)
        label = ctx.label(r, keys) + (f", {_res_text(ctx, r)}" if ctx.resolution else "")
        top.set_title(textwrap.fill(label, 32), fontsize=7)
        if "error" in s:
            bottom.set_xlabel("index", fontsize=7)
        else:
            bottom.set_axis_off()
        if i % ncol == 0:
            top.set_ylabel("eigenvalue", fontsize=7)
            bottom.set_ylabel("relative error", fontsize=7)
        for ax in (top, bottom):
            ax.set_xlim(-0.6, len(x) - 0.4)
            ax.xaxis.set_major_locator(plt.MaxNLocator(integer=True, nbins=6))
            ax.tick_params(labelsize=6)
            ax.grid(True, lw=0.3, alpha=0.5)
            ax.spines[["top", "right"]].set_visible(False)
        if "error" in s:
            # Whole decades, so that the axis has labels when the errors are close together.
            lo, hi = np.floor(np.log10(np.array(bottom.get_ylim()))) + (0, 1)
            bottom.set_ylim(10.0**lo, 10.0**hi)
            bottom.yaxis.set_minor_formatter(plt.NullFormatter())
    fig.tight_layout()
    fig.legend(handles.values(), handles.keys(), fontsize=7, frameon=False, loc="center left", bbox_to_anchor=(1.0, 0.5))
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    cap = ("Computed eigenvalues in increasing order" + (", by the kind of their modes" if labelled else "") +
           ("; dashes: the exact ones. Below: the relative error (absolute for exact eigenvalues below 1), at least "
            "1e-16." if any_exact else ".") + _failed_note(runs, keys, ctx))
    return [(png, cap)]


def _mode(run_dir: Path, index: int):
    """Mode `index` of a 2D eigen run: (variable, degree, vertices, values), values on the vertices (0-form), per
    cell as a density (2-form) or as vectors at the cells' centres (1-form), axis 0 first."""
    import h5py

    np = _np()
    with h5py.File(Path(run_dir) / "fields.h5", "r") as f:
        cells, lengths, origin = _mesh(f)
        if len(cells) != 2:
            raise FigureError(f"{run_dir}: modes are drawn in 2D, not {len(cells)}D")
        names = [n for n in f["forms"] if n.endswith(f"_mode_{index}") and not n.startswith("sigma_")]
        if not names:
            raise FigureError(f"{run_dir}: no mode {index} in fields.h5")
        g = f[f"forms/{names[0]}"]
        if _text(g.attrs["complex"]) != "primal":
            raise FigureError(f"{run_dir}: '{names[0]}' is hosted on the dual complex")
        degree = int(g.attrs["degree"])
        if "coordinates" in f["meshes/mesh"]:
            v = np.asarray(f["meshes/mesh/coordinates/vertex"], dtype=float)
            v = np.transpose(v, (1, 0, 2))[: cells[0] + 1, : cells[1] + 1]
        else:
            v = np.stack(np.meshgrid(*(o + np.arange(n + 1) * L / n for o, L, n in zip(origin, lengths, cells)),
                                     indexing="ij"), axis=-1)
        # A form without a time has one value per element; the last axis of the mesh is stored first.
        data = {k: np.asarray(g[k], dtype=float).T for k in g if k != "time"}
    # A periodic mesh may store no copy of its first vertices behind the last ones.
    data = {k: np.pad(a, [(0, max(0, n + (k in ends) - a.shape[i])) for i, (n, ends) in enumerate(
                zip(cells, (("vertex", "edge_y"), ("vertex", "edge_x"))))], mode="wrap") for k, a in data.items()}
    along = [v[1:, :] - v[:-1, :], v[:, 1:] - v[:, :-1]]  # the edges as vectors
    if degree == 0:
        values = data["vertex"]
    elif degree == 2:
        a, b = v[1:, 1:] - v[:-1, :-1], v[:-1, 1:] - v[1:, :-1]
        values = data["element"] / (0.5 * (a[..., 0] * b[..., 1] - a[..., 1] * b[..., 0]))
    else:
        # The vector whose products with the cell's mean edges are the mean edge integrals.
        ex, ey = data["edge_x"], data["edge_y"]
        rhs = np.stack([0.5 * (ex[:, 1:] + ex[:, :-1]), 0.5 * (ey[1:, :] + ey[:-1, :])], axis=-1)
        edges = np.stack([0.5 * (along[0][:, 1:] + along[0][:, :-1]), 0.5 * (along[1][1:, :] + along[1][:-1, :])], axis=-2)
        values = np.linalg.solve(edges, rhs[..., None])[..., 0]
    return names[0].rsplit("_mode_", 1)[0], degree, v, values


def _modes(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    np = _np()
    keys = ctx.group_keys(runs, ctx.resolution)
    done = [r for r in runs if r["ok"]]
    if not done:
        return []
    spectra = [read_statistics(r["dir"], group="spectrum") for r in done]
    wanted = spec.get("modes")
    lists = [list(wanted) if wanted is not None else list(range(min(6, len(s["eigenvalue"])))) for s in spectra]
    if not all(lists):
        raise FigureError("modes: the list of modes is empty")
    ncol = max(len(m) for m in lists)
    fig, axes = plt.subplots(len(done), ncol, figsize=(2.0 * ncol, 2.3 * len(done)), dpi=110, squeeze=False)
    degrees = set()
    for i, (r, s, indices) in enumerate(zip(done, spectra, lists)):
        label = ctx.label(r, keys) + (f", {_res_text(ctx, r)}" if ctx.resolution else "")
        for j in range(ncol):
            ax = axes[i][j]
            if j >= len(indices):
                ax.set_axis_off()
                continue
            _, degree, v, a = _mode(r["dir"], indices[j])
            degrees.add(degree)
            if degree == 1:
                size = np.hypot(a[..., 0], a[..., 1])
                top = float(size.max()) or 1.0
                ax.pcolormesh(v[..., 0], v[..., 1], size / top, cmap="Blues", vmin=0, vmax=1.4, shading="flat")
                step = max(1, max(size.shape) // 12)
                at = tuple(slice(step // 2, None, step) for _ in range(2))
                centre = 0.25 * (v[1:, 1:] + v[1:, :-1] + v[:-1, 1:] + v[:-1, :-1])
                ax.quiver(centre[at][..., 0], centre[at][..., 1], a[at][..., 0] / top, a[at][..., 1] / top,
                          color="#191919", scale=14, width=0.008, pivot="mid")
            else:
                # A mode has no sign of its own: its largest value is drawn as +1.
                top = float(a.flat[np.abs(a).argmax()]) or 1.0
                ax.pcolormesh(v[..., 0], v[..., 1], a / top, cmap="RdBu_r", vmin=-1, vmax=1,
                              shading="gouraud" if degree == 0 else "flat")
            kind = f", {KINDS[int(s['kind'][indices[j]])][0]}" if "kind" in s else ""
            values = s["eigenvalue"]
            value = 0.0 if abs(values[indices[j]]) < 1e-9 * max(map(abs, values)) else values[indices[j]]
            ax.set_title((textwrap.fill(label, 38) + "\n" if j == 0 else "") + f"λ = {value:.4g}{kind}",
                         fontsize=6.5, loc="left")
            ax.set_aspect("equal")
            ax.set_xticks([])
            ax.set_yticks([])
    fig.tight_layout()
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    cap = ("Modes with their eigenvalues, each divided by its largest value" +
           ("; 1-forms as vectors on their magnitude (dark: large)" if 1 in degrees else "") +
           ("; 0- and 2-forms from -1 (blue) to 1 (red)" if degrees - {1} else "") +
           ". The modes of a repeated eigenvalue are one basis of many." + _failed_note(runs, keys, ctx))
    return [(png, cap)]


def _series(run_dir: Path, column: str) -> tuple[list[float], list[float]]:
    cols = read_statistics(run_dir)
    if "time" not in cols or column not in cols:
        return [], []
    return [float(t) for t in cols["time"]], [float(v) for v in cols[column]]


def _history(spec: dict, runs: list[dict], ctx: Context) -> list[tuple[str, str]]:
    plt = _mpl()
    values = list(spec.get("values") or [])
    if not values:
        raise FigureError(f"study {ctx.study}: a history needs 'values'")
    keys = ctx.group_keys(runs, ctx.resolution)
    fig, axes = plt.subplots(1, len(values), figsize=(3.4 * len(values) + 2.4, 2.8), dpi=110, squeeze=False)
    cmap = plt.get_cmap("tab10" if len(runs) <= 10 else "tab20")
    handles: dict[str, Any] = {}
    for ax, col in zip(axes[0], values):
        for i, r in enumerate(runs):
            ts, vs = _series(r["dir"], col)
            if len(ts) < 2:
                continue
            v0 = vs[0] if vs[0] != 0 else 1.0
            ys = [max(abs(v - vs[0]) / abs(v0), 1e-17) for v in vs]
            (line,) = ax.semilogy(ts[1:], ys[1:], lw=1.0, color=cmap(i % cmap.N),
                                  ls="-" if r["ok"] else ":")
            handles.setdefault(ctx.label(r, keys) + ("" if r["ok"] else " (failed)"), line)
        ax.set_title(f"relative change of {col}", fontsize=8)
        ax.set_xlabel("time", fontsize=8)
        ax.tick_params(labelsize=7)
        ax.grid(True, lw=0.3, alpha=0.5)
        ax.spines[["top", "right"]].set_visible(False)
    if not handles:
        plt.close(fig)
        return []
    fig.legend(list(handles.values()), list(handles), loc="center left", bbox_to_anchor=(1.0, 0.5), fontsize=6,
               frameon=False)
    fig.tight_layout()
    png = ctx.png()
    fig.savefig(ctx.out_dir / png, bbox_inches="tight")
    plt.close(fig)
    return [(png, f"|v(t) − v(0)| / |v(0)| over the run for {', '.join(values)} (floored at 1e-17).")]
