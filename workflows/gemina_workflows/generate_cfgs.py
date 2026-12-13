"""Expand a sweep spec into concrete gemina-run configs plus ``manifest.yaml``.

Spec keys (paths are relative to the spec file)::

    template: ../configs/tracer-advection/tracer-2d.yaml
    sweep_name: tracer-weno-refinement
    output_root: ../runs                       # default: next to the spec
    run_name_template: "{variant}__{model.transport.reconstruction}__nx-{mesh.cells.0}"
    variants:                                  # one axis of named override sets
      uniform: {}
      rotation: {model.velocity: {type: solid-body, angular_velocity: 6.283185307179586, center: [0.5, 0.5]}}
      other: {template: ../configs/other.yaml}  # a variant may start from its own template
    parameters:                                # Cartesian product; lists or value specs
      model.transport.reconstruction: [upwind, weno3, weno5]
      timestepping.cfl: {linspace: [0.2, 0.6, 3]}
    tied_parameter_sets:                       # one more axis, each entry set together
      - {mesh.cells: [32, 32]}
      - {mesh.cells: [64, 64]}
    refinement_scaling:                        # dt / r, num_steps * r, *_every * r
      refinement_keys: [mesh.cells]
      reference_overrides: {mesh.cells: [32, 32], timestepping.dt: 0.01, timestepping.num_steps: 100}
    fixed: {output.stats_every: 1}             # applied first, to every run
    links:                                     # values that follow other values (rules in order)
      - when: {model.variables.tracers.0.orientation: twisted}
        set: {mesh.grid_mapping: twisted-on-primal}
    exclude:                                   # drop combinations (``variant`` matches its name)
      - {variant: rotation, model.transport.reconstruction: upwind}

Overrides are applied in the order fixed, variant, parameters, tied set, links, refinement
scaling. A link sets its ``set`` keys in every run whose config (after the parameters and the
tied set; ``variant`` matches its name) has the ``when`` values: a parameter tied to another, such
as the grid mapping that hosts a form of either orientation on the primal complex. Every generated file is checked with ``gemina-run --validate`` before the
manifest is written, so a bad combination fails here and not hours into a batch.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import datetime as _dt
import itertools
import subprocess
import sys
from pathlib import Path
from typing import Any

from .common import (
    SweepError,
    apply_overrides,
    deep_get,
    deep_set,
    dump_yaml,
    expand_values,
    find_gemina_run,
    load_yaml,
    render_name,
)

SPEC_KEYS = {
    "template",
    "sweep_name",
    "output_root",
    "run_name_template",
    "variants",
    "parameters",
    "tied_parameter_sets",
    "refinement_scaling",
    "fixed",
    "links",
    "exclude",
}


def _leaf(key: str) -> str:
    parts = [p for p in key.split(".") if not p.isdigit()]
    return parts[-1] if parts else key


def _ratio(run_value: Any, ref_value: Any, key: str) -> float:
    rv = run_value if isinstance(run_value, list) else [run_value]
    fv = ref_value if isinstance(ref_value, list) else [ref_value]
    if len(rv) != len(fv):
        raise SweepError(f"refinement key '{key}': {run_value} and reference {ref_value} differ in length")
    ratios = {float(a) / float(b) for a, b in zip(rv, fv)}
    if len(ratios) != 1:
        raise SweepError(f"refinement key '{key}': {run_value} is not a uniform refinement of {ref_value}")
    r = ratios.pop()
    if not r > 0:
        raise SweepError(f"refinement key '{key}': ratio must be positive")
    return r


def refinement_overrides(config: dict, scaling: dict) -> dict:
    """Overrides that keep the reference Courant number and end time at this resolution.

    The refinement ratio ``r`` is the run's value of each refinement key divided by its
    reference value (all keys must agree). ``dt`` keys are divided by ``r``; ``num_steps``
    and ``*_every`` keys are multiplied by ``r`` (the result must be a whole number); any
    other reference override is copied unchanged.
    """
    unknown = set(scaling) - {"refinement_keys", "reference_overrides"}
    if unknown:
        raise SweepError(f"refinement_scaling: unknown keys {sorted(unknown)}")
    keys = scaling.get("refinement_keys") or []
    ref = scaling.get("reference_overrides") or {}
    if not keys:
        raise SweepError("refinement_scaling: refinement_keys is empty")
    ratios = set()
    for k in keys:
        if k not in ref:
            raise SweepError(f"refinement_scaling: reference_overrides has no reference value for '{k}'")
        try:
            ratios.add(round(_ratio(deep_get(config, k), ref[k], k), 12))
        except KeyError:
            raise SweepError(f"refinement key '{k}' is not set in the config") from None
    if len(ratios) != 1:
        raise SweepError(f"refinement keys {keys} give different ratios {sorted(ratios)}")
    r = ratios.pop()
    out: dict = {}
    for k, v in ref.items():
        if k in keys:
            continue
        leaf = _leaf(k)
        if leaf == "dt":
            out[k] = float(v) / r
        elif leaf == "num_steps" or leaf.endswith("_every"):
            scaled = float(v) * r
            if abs(scaled - round(scaled)) > 1e-9:
                raise SweepError(f"refinement_scaling: {k} = {v} times ratio {r:g} is not a whole number")
            out[k] = int(round(scaled))
        else:
            out[k] = v
    return out


def _matches(rule: dict, variant: str | None, config: dict) -> bool:
    for k, v in rule.items():
        if k == "variant":
            if variant != v:
                return False
            continue
        try:
            if deep_get(config, k) != v:
                return False
        except KeyError:
            return False
    return True


def expand(spec: dict, spec_dir: Path) -> tuple[dict, list[dict]]:
    """The template and the list of runs ``{name, variant, overrides, config}``, in order."""
    unknown = set(spec) - SPEC_KEYS
    if unknown:
        raise SweepError(f"unknown sweep keys {sorted(unknown)} (known: {sorted(SPEC_KEYS)})")
    if "template" not in spec:
        raise SweepError("the sweep spec needs a 'template'")
    template_path = (spec_dir / spec["template"]).resolve()
    template = load_yaml(template_path)
    if not isinstance(template, dict):
        raise SweepError(f"template {template_path} is not a YAML map")

    variants = spec.get("variants") or {None: {}}
    params = spec.get("parameters") or {}
    keys = list(params)
    value_lists = [expand_values(params[k], f"parameters.{k}") for k in keys]
    tied = spec.get("tied_parameter_sets") or [{}]
    fixed = spec.get("fixed") or {}
    exclude = spec.get("exclude") or []
    links = spec.get("links") or []
    for i, rule in enumerate(links):
        if not isinstance(rule, dict) or set(rule) != {"when", "set"} or not isinstance(rule["when"], dict) \
                or not isinstance(rule["set"], dict) or not rule["when"]:
            raise SweepError(f"links[{i}]: expected {{when: {{key: value, ...}}, set: {{key: value, ...}}}}")
    scaling = spec.get("refinement_scaling")

    default_name = "__".join(["{variant}"] * bool(spec.get("variants")) + [f"{{{k}}}" for k in keys] +
                             [f"{{{k}}}" for k in (tied[0] if tied != [{}] else {})]) or "{index}"
    name_template = spec.get("run_name_template", default_name)

    # A variant's `template` key replaces the spec's template for that variant.
    templates: dict = {}
    for variant, ov in variants.items():
        if isinstance(ov, dict) and "template" in ov:
            path = (spec_dir / ov["template"]).resolve()
            t = load_yaml(path)
            if not isinstance(t, dict):
                raise SweepError(f"variant {variant}: template {path} is not a YAML map")
            templates[variant] = t

    runs: list[dict] = []
    for variant, values, tied_set in itertools.product(variants, itertools.product(*value_lists), tied):
        overrides: dict = {}
        overrides.update(fixed)
        overrides.update({k: v for k, v in (variants[variant] or {}).items() if k != "template"})
        overrides.update(dict(zip(keys, values)))
        overrides.update(tied_set)
        config = apply_overrides(templates.get(variant, template), overrides)
        for rule in links:
            if _matches(rule["when"], variant, config):
                for k, v in rule["set"].items():
                    deep_set(config, k, v)
                overrides.update(rule["set"])
        if scaling:
            extra = refinement_overrides(config, scaling)
            for k, v in extra.items():
                deep_set(config, k, v)
            overrides.update(extra)
        if any(_matches(rule, variant, config) for rule in exclude):
            continue
        name = render_name(name_template, config, {"variant": variant or "", "index": len(runs)})
        runs.append({"name": name, "variant": variant, "overrides": overrides, "config": config})

    names = [r["name"] for r in runs]
    dupes = sorted({n for n in names if names.count(n) > 1})
    if dupes:
        raise SweepError(f"run_name_template gives duplicate names {dupes}; add the swept keys to it")
    return template, runs


def validate_configs(gemina_run: str, paths: list[Path], jobs: int = 4) -> list[tuple[Path, str]]:
    """``gemina-run --validate`` on each file; returns ``(path, message)`` for the failures."""

    def check(p: Path):
        proc = subprocess.run([gemina_run, str(p), "--validate"], capture_output=True, text=True)
        if proc.returncode != 0:
            return p, (proc.stderr.strip() or proc.stdout.strip() or f"exit code {proc.returncode}")
        return None

    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, jobs)) as pool:
        return [r for r in pool.map(check, paths) if r is not None]


def generate(spec_path: str | Path, output_root: str | Path | None = None, gemina_run: str | None = None,
             validate: bool = True, force: bool = False, jobs: int = 4) -> Path:
    """Write the configs and ``manifest.yaml``; returns the manifest path."""
    spec_path = Path(spec_path).resolve()
    spec = load_yaml(spec_path)
    if not isinstance(spec, dict):
        raise SweepError(f"{spec_path} is not a YAML map")
    template, runs = expand(spec, spec_path.parent)
    sweep_name = spec.get("sweep_name", spec_path.stem)
    root = Path(output_root) if output_root else spec_path.parent / spec.get("output_root", ".")
    sweep_dir = (root / sweep_name).resolve()
    manifest_path = sweep_dir / "manifest.yaml"
    if manifest_path.exists() and not force:
        raise SweepError(f"{manifest_path} exists; pass --force to regenerate it")

    paths = []
    entries = []
    for run in runs:
        cfg = run["config"]
        out_dir = f"runs/{run['name']}"
        deep_set(cfg, "output.directory", out_dir)
        rel = Path("configs") / f"{run['name']}.yaml"
        dump_yaml(cfg, sweep_dir / rel)
        paths.append(sweep_dir / rel)
        entry = {"name": run["name"], "config": str(rel), "output_dir": out_dir, "overrides": run["overrides"]}
        if run["variant"] is not None:
            entry["variant"] = run["variant"]
        entries.append(entry)

    exe = None
    if validate:
        exe = find_gemina_run(gemina_run)
        if exe is None:
            raise SweepError("gemina-run not found for validation; pass --gemina-run, set GEMINA_RUN, "
                             "or use --no-validate")
        failures = validate_configs(exe, paths, jobs)
        if failures:
            lines = "\n".join(f"  {p.name}: {msg}" for p, msg in failures)
            raise SweepError(f"{len(failures)} generated config(s) failed validation:\n{lines}")

    manifest = {
        "sweep_name": sweep_name,
        "spec": str(spec_path),
        "template": str((spec_path.parent / spec["template"]).resolve()),
        "created": _dt.datetime.now(_dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "validated_with": exe,
        "runs": entries,
    }
    dump_yaml(manifest, manifest_path)
    return manifest_path


def main(argv=None) -> int:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("spec", help="sweep spec YAML")
    p.add_argument("--output-root", help="directory that receives <sweep_name>/ (default: the spec's output_root)")
    p.add_argument("--gemina-run", help="gemina-run executable used for validation")
    p.add_argument("--no-validate", action="store_true", help="skip gemina-run --validate")
    p.add_argument("--force", action="store_true", help="overwrite an existing manifest")
    p.add_argument("--dry-run", action="store_true", help="print the run names and overrides only")
    p.add_argument("--jobs", type=int, default=4, help="parallel validations (default 4)")
    args = p.parse_args(argv)
    try:
        if args.dry_run:
            spec_path = Path(args.spec).resolve()
            _, runs = expand(load_yaml(spec_path), spec_path.parent)
            for r in runs:
                print(r["name"], r["overrides"])
            print(f"{len(runs)} run(s)")
            return 0
        manifest = generate(args.spec, args.output_root, args.gemina_run, not args.no_validate, args.force, args.jobs)
    except SweepError as e:
        print(f"generate_cfgs: {e}", file=sys.stderr)
        return 2
    print(manifest)
    return 0


if __name__ == "__main__":
    sys.exit(main())
