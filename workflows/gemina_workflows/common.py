"""Shared helpers: dotted paths, value specs, run names, YAML and gemina-run lookup."""

from __future__ import annotations

import copy
import math
import os
import random
import re
import shutil
from pathlib import Path
from typing import Any, Iterable

import yaml


class SweepError(ValueError):
    """A mistake in a sweep spec or manifest."""


# --------------------------------------------------------------------------- YAML


def load_yaml(path: str | os.PathLike) -> Any:
    with open(path) as f:
        return yaml.safe_load(f)


def dump_yaml(data: Any, path: str | os.PathLike) -> None:
    Path(path).parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w") as f:
        yaml.safe_dump(data, f, sort_keys=False, default_flow_style=None)


# --------------------------------------------------------------------------- dotted paths


def _parts(key: str) -> list[str]:
    if not key or any(p == "" for p in key.split(".")):
        raise SweepError(f"bad dotted key '{key}'")
    return key.split(".")


def deep_get(tree: Any, key: str) -> Any:
    """Value at a dotted key; integer parts index lists (``mesh.cells.0``)."""
    node = tree
    for part in _parts(key):
        if isinstance(node, list):
            try:
                node = node[int(part)]
            except (ValueError, IndexError):
                raise KeyError(key) from None
        elif isinstance(node, dict) and part in node:
            node = node[part]
        else:
            raise KeyError(key)
    return node


def deep_set(tree: dict, key: str, value: Any) -> None:
    """Set a dotted key, creating maps on the way. Integer parts index existing lists."""
    parts = _parts(key)
    node: Any = tree
    for i, part in enumerate(parts):
        last = i == len(parts) - 1
        if isinstance(node, list):
            try:
                idx = int(part)
            except ValueError:
                raise SweepError(f"'{key}': '{part}' indexes a list, so it must be an integer") from None
            if not 0 <= idx < len(node):
                raise SweepError(f"'{key}': index {idx} is out of range (list has {len(node)} entries)")
            if last:
                node[idx] = copy.deepcopy(value)
            else:
                node = node[idx]
        elif isinstance(node, dict):
            if last:
                node[part] = copy.deepcopy(value)
            else:
                if not isinstance(node.get(part), (dict, list)):
                    node[part] = {}
                node = node[part]
        else:
            raise SweepError(f"'{key}': cannot descend into a {type(node).__name__}")


def apply_overrides(tree: dict, overrides: dict) -> dict:
    """A deep copy of ``tree`` with every dotted override applied, in order."""
    out = copy.deepcopy(tree)
    for k, v in overrides.items():
        deep_set(out, k, v)
    return out


# --------------------------------------------------------------------------- value specs


def expand_values(spec: Any, where: str = "") -> list:
    """A parameter's values: a list, a scalar, or a ``{linspace|logspace|random: ...}`` spec.

    * ``{linspace: [a, b, n]}``: ``n`` evenly spaced values from ``a`` to ``b``.
    * ``{logspace: [a, b, n]}``: ``n`` geometrically spaced values from ``a`` to ``b`` (both > 0).
    * ``{random: {low, high, n, seed: 0, distribution: uniform|loguniform}}``: reproducible samples.
    """
    if isinstance(spec, list):
        if not spec:
            raise SweepError(f"{where}: empty value list")
        return list(spec)
    if isinstance(spec, dict) and len(spec) == 1:
        (kind, args), = spec.items()
        if kind in ("linspace", "logspace"):
            if not (isinstance(args, list) and len(args) == 3):
                raise SweepError(f"{where}: {kind} takes [start, stop, count]")
            a, b, n = float(args[0]), float(args[1]), int(args[2])
            if n < 1:
                raise SweepError(f"{where}: {kind} count must be at least 1")
            if n == 1:
                return [a]
            if kind == "linspace":
                return [a + (b - a) * i / (n - 1) for i in range(n)]
            if a <= 0 or b <= 0:
                raise SweepError(f"{where}: logspace endpoints must be positive")
            la, lb = math.log(a), math.log(b)
            return [math.exp(la + (lb - la) * i / (n - 1)) for i in range(n)]
        if kind == "random":
            if not isinstance(args, dict):
                raise SweepError(f"{where}: random takes a map {{low, high, n, seed, distribution}}")
            unknown = set(args) - {"low", "high", "n", "seed", "distribution"}
            if unknown:
                raise SweepError(f"{where}: unknown random keys {sorted(unknown)}")
            low, high, n = float(args["low"]), float(args["high"]), int(args["n"])
            rng = random.Random(args.get("seed", 0))
            dist = args.get("distribution", "uniform")
            if dist == "uniform":
                return [rng.uniform(low, high) for _ in range(n)]
            if dist == "loguniform":
                if low <= 0 or high <= 0:
                    raise SweepError(f"{where}: loguniform bounds must be positive")
                return [math.exp(rng.uniform(math.log(low), math.log(high))) for _ in range(n)]
            raise SweepError(f"{where}: unknown distribution '{dist}' (uniform, loguniform)")
    if isinstance(spec, dict):
        raise SweepError(f"{where}: a value spec is a list or one of {{linspace, logspace, random}}")
    return [spec]


# --------------------------------------------------------------------------- run names

_FIELD = re.compile(r"\{([^{}]+)\}")


def format_value(value: Any) -> str:
    if isinstance(value, list):
        return "x".join(format_value(v) for v in value)
    if isinstance(value, float):
        return f"{value:g}"
    if isinstance(value, dict):
        return "-".join(f"{k}-{format_value(v)}" for k, v in value.items())
    return str(value)


def sanitize(name: str) -> str:
    return re.sub(r"[^A-Za-z0-9._+-]+", "_", name).strip("_") or "run"


def render_name(template: str, config: dict, extra: dict) -> str:
    """Fill ``{dotted.key}`` fields from ``extra`` (e.g. ``variant``, ``index``) or the config."""

    def sub(m: re.Match) -> str:
        key = m.group(1)
        if key in extra:
            return format_value(extra[key])
        try:
            return format_value(deep_get(config, key))
        except KeyError:
            raise SweepError(f"run_name_template field '{{{key}}}' is not set in the config") from None

    return sanitize(_FIELD.sub(sub, template))


# --------------------------------------------------------------------------- gemina-run lookup


def find_gemina_run(explicit: str | None = None) -> str | None:
    """``explicit``, then ``$GEMINA_RUN``, then ``build/gemina-run`` in the repository, then ``PATH``."""
    candidates: Iterable[str | None] = (
        explicit,
        os.environ.get("GEMINA_RUN"),
        str(Path(__file__).resolve().parents[2] / "build" / "gemina-run"),
        shutil.which("gemina-run"),
    )
    for c in candidates:
        if c and Path(c).is_file() and os.access(c, os.X_OK):
            return str(Path(c).resolve())
    if explicit:
        raise SweepError(f"gemina-run not found or not executable: {explicit}")
    return None
