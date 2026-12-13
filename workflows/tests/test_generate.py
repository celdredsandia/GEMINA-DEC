import textwrap

import pytest
import yaml

from gemina_workflows.common import SweepError, load_yaml
from gemina_workflows.generate_cfgs import expand, generate, main, refinement_overrides


def write_spec(tmp_path, text):
    p = tmp_path / "sweep.yaml"
    p.write_text(textwrap.dedent(text))
    return p


def test_grid_tied_variants_and_exclude(tmp_path, template):
    spec = yaml.safe_load(textwrap.dedent("""\
        template: template.yaml
        run_name_template: "{variant}-{model.transport.reconstruction}-{mesh.cells.0}"
        variants:
          a: {}
          b: {timestepping.method: rk4}
        parameters:
          model.transport.reconstruction: [upwind, weno5]
        tied_parameter_sets:
          - {mesh.cells: [16, 16]}
          - {mesh.cells: [32, 32]}
        fixed: {output.stats_every: 5}
        exclude:
          - {variant: b, model.transport.reconstruction: upwind}
        """))
    _, runs = expand(spec, tmp_path)
    names = [r["name"] for r in runs]
    assert names == ["a-upwind-16", "a-upwind-32", "a-weno5-16", "a-weno5-32", "b-weno5-16", "b-weno5-32"]
    b = runs[-1]["config"]
    assert b["timestepping"]["method"] == "rk4"
    assert b["mesh"]["cells"] == [32, 32]
    assert b["output"]["stats_every"] == 5


def test_refinement_scaling_keeps_courant_number():
    cfg = {"mesh": {"cells": [64, 64]}, "timestepping": {}}
    out = refinement_overrides(cfg, {
        "refinement_keys": ["mesh.cells"],
        "reference_overrides": {"mesh.cells": [16, 16], "timestepping.dt": 0.1, "timestepping.num_steps": 10,
                                "output.fields_every": 5, "timestepping.method": "rk4"}})
    assert out == {"timestepping.dt": 0.025, "timestepping.num_steps": 40, "output.fields_every": 20,
                   "timestepping.method": "rk4"}


def test_refinement_scaling_rejects_nonuniform_and_fractional_steps():
    with pytest.raises(SweepError):
        refinement_overrides({"mesh": {"cells": [32, 16]}}, {
            "refinement_keys": ["mesh.cells"], "reference_overrides": {"mesh.cells": [16, 16]}})
    with pytest.raises(SweepError):
        refinement_overrides({"mesh": {"cells": [24]}}, {
            "refinement_keys": ["mesh.cells"],
            "reference_overrides": {"mesh.cells": [16], "timestepping.num_steps": 3}})


def test_duplicate_names_and_unknown_keys_are_errors(tmp_path, template):
    with pytest.raises(SweepError, match="duplicate"):
        expand({"template": "template.yaml", "run_name_template": "x",
                "parameters": {"model.transport.reconstruction": ["a", "b"]}}, tmp_path)
    with pytest.raises(SweepError, match="unknown sweep keys"):
        expand({"template": "template.yaml", "paramters": {}}, tmp_path)


def test_default_run_names_use_the_swept_keys(tmp_path, template):
    _, runs = expand({"template": "template.yaml",
                      "parameters": {"model.transport.reconstruction": ["upwind", "weno5"]}}, tmp_path)
    assert [r["name"] for r in runs] == ["upwind", "weno5"]


def test_generate_writes_configs_and_manifest(tmp_path, template, fake_gemina_run):
    spec = write_spec(tmp_path, """\
        template: template.yaml
        sweep_name: demo
        output_root: out
        parameters:
          mesh.cells: [[16, 16], [32, 32]]
        """)
    manifest_path = generate(spec, gemina_run=fake_gemina_run)
    assert manifest_path == (tmp_path / "out" / "demo" / "manifest.yaml").resolve()
    m = load_yaml(manifest_path)
    assert [r["name"] for r in m["runs"]] == ["16x16", "32x32"]
    cfg = load_yaml(manifest_path.parent / m["runs"][1]["config"])
    assert cfg["mesh"]["cells"] == [32, 32]
    assert cfg["output"]["directory"] == "runs/32x32"
    with pytest.raises(SweepError, match="exists"):
        generate(spec, gemina_run=fake_gemina_run)
    generate(spec, gemina_run=fake_gemina_run, force=True)


def test_generate_fails_before_writing_the_manifest_when_validation_fails(tmp_path, template, fake_gemina_run):
    spec = write_spec(tmp_path, """\
        template: template.yaml
        sweep_name: bad
        parameters:
          timestepping.dt: [0.1]
        """)
    with pytest.raises(SweepError, match="failed validation"):
        generate(spec, gemina_run=fake_gemina_run)
    assert not (tmp_path / "bad" / "manifest.yaml").exists()
    assert main([str(spec), "--gemina-run", fake_gemina_run]) == 2


def test_dry_run_prints_runs(tmp_path, template, capsys):
    spec = write_spec(tmp_path, """\
        template: template.yaml
        parameters:
          model.transport.reconstruction: [upwind, weno5]
        """)
    assert main([str(spec), "--dry-run"]) == 0
    assert "2 run(s)" in capsys.readouterr().out


def test_a_variant_can_start_from_its_own_template(tmp_path, template):
    (tmp_path / "other.yaml").write_text("mesh: {cells: [3]}\ntimestepping: {method: yee, dt: 0.5}\n")
    spec = yaml.safe_load(textwrap.dedent("""\
        template: template.yaml
        variants:
          a: {}
          b: {template: other.yaml, timestepping.dt: 0.25}
        tied_parameter_sets:
          - {mesh.cells: [8]}
        """))
    _, runs = expand(spec, tmp_path)
    a, b = (r["config"] for r in runs)
    assert "template" not in runs[1]["overrides"]
    assert b == {"mesh": {"cells": [8]}, "timestepping": {"method": "yee", "dt": 0.25}}
    assert a["mesh"]["cells"] == [8] and a != b
    spec["variants"]["c"] = {"template": "missing.yaml"}
    with pytest.raises(FileNotFoundError):
        expand(spec, tmp_path)


def test_links_tie_a_value_to_another(tmp_path, template):
    spec = yaml.safe_load(textwrap.dedent("""\
        template: template.yaml
        run_name_template: "{variant}-{model.transport.reconstruction}"
        variants:
          straight: {}
          twisted: {}
        parameters:
          model.transport.reconstruction: [upwind, weno5]
        links:
          - when: {variant: twisted}
            set: {mesh.grid_mapping: twisted-on-primal}
          - when: {variant: straight, model.transport.reconstruction: weno5}
            set: {mesh.stencil_width: 4}
        """))
    _, runs = expand(spec, tmp_path)
    by_name = {r["name"]: r for r in runs}
    assert by_name["twisted-upwind"]["config"]["mesh"]["grid_mapping"] == "twisted-on-primal"
    assert by_name["twisted-upwind"]["overrides"]["mesh.grid_mapping"] == "twisted-on-primal"
    assert "grid_mapping" not in by_name["straight-upwind"]["config"]["mesh"]
    assert by_name["straight-weno5"]["config"]["mesh"]["stencil_width"] == 4
    assert "stencil_width" not in by_name["twisted-weno5"]["config"]["mesh"]
    for bad in ([{"when": {}, "set": {"a": 1}}], [{"when": {"a": 1}}], ["x"]):
        spec["links"] = bad
        with pytest.raises(SweepError, match="links"):
            expand(spec, tmp_path)
