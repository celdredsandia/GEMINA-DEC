import pytest

from gemina_workflows.common import (SweepError, apply_overrides, deep_get, deep_set, expand_values, format_value,
                                     render_name)


def test_deep_set_creates_maps_and_indexes_lists():
    t = {"mesh": {"cells": [8, 8]}}
    deep_set(t, "mesh.cells.1", 16)
    deep_set(t, "output.directory", "out")
    assert t == {"mesh": {"cells": [8, 16]}, "output": {"directory": "out"}}
    assert deep_get(t, "mesh.cells.1") == 16
    with pytest.raises(SweepError):
        deep_set(t, "mesh.cells.5", 1)
    with pytest.raises(SweepError):
        deep_set(t, "mesh.cells.x", 1)
    with pytest.raises(KeyError):
        deep_get(t, "mesh.lengths")


def test_apply_overrides_does_not_touch_the_template():
    t = {"a": {"b": [1, 2]}}
    out = apply_overrides(t, {"a.b.0": 5, "c": None})
    assert t == {"a": {"b": [1, 2]}}
    assert out == {"a": {"b": [5, 2]}, "c": None}


def test_value_specs():
    assert expand_values([1, 2]) == [1, 2]
    assert expand_values("weno5") == ["weno5"]
    assert expand_values({"linspace": [0, 1, 3]}) == [0.0, 0.5, 1.0]
    assert expand_values({"logspace": [1e-3, 1e-1, 3]}) == pytest.approx([1e-3, 1e-2, 1e-1])
    r1 = expand_values({"random": {"low": 0, "high": 1, "n": 4, "seed": 3}})
    r2 = expand_values({"random": {"low": 0, "high": 1, "n": 4, "seed": 3}})
    assert r1 == r2 and len(r1) == 4 and all(0 <= v <= 1 for v in r1)
    with pytest.raises(SweepError):
        expand_values({"linspace": [0, 1]})
    with pytest.raises(SweepError):
        expand_values({"logspace": [0, 1, 3]})
    with pytest.raises(SweepError):
        expand_values([])


def test_render_name():
    cfg = {"mesh": {"cells": [32, 32]}, "model": {"transport": {"reconstruction": "weno5"}}, "dt": 0.25}
    assert render_name("{variant}__{model.transport.reconstruction}__nx-{mesh.cells.0}", cfg,
                       {"variant": "lp"}) == "lp__weno5__nx-32"
    assert render_name("{mesh.cells}_{dt}", cfg, {}) == "32x32_0.25"
    assert format_value({"a": 1}) == "a-1"
    with pytest.raises(SweepError):
        render_name("{nope}", cfg, {})
