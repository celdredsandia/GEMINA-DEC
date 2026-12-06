"""The verification report: suite parsing, levels, values, and a whole report with a stand-in gemina-run."""

import math
import textwrap

import pytest
import yaml

from gemina_workflows import report

from conftest import ROOT


def test_the_verification_suite_loads_and_every_sweep_expands():
    from gemina_workflows.generate_cfgs import expand

    title, studies = report.load_suite(ROOT / "workflows" / "verification" / "suite.yaml")
    assert title and len(studies) >= 10
    for s in studies:
        for level in ("ci", "full"):
            spec = report.effective_spec(s, level)
            _, runs = expand(spec, s.sweep.parent)
            assert runs, (s.name, level)


def test_suite_errors(tmp_path):
    p = tmp_path / "suite.yaml"
    p.write_text("sections: [{studies: [{name: a, sweep: a.yaml, analysis: {type: bogus}}]}]")
    with pytest.raises(report.ReportError):
        report.load_suite(p)
    p.write_text("sections: [{studies: [{name: a, sweep: a.yaml}]}]")
    with pytest.raises(report.ReportError):
        report.load_suite(p)


def test_levels_replace_keys_and_select_variants(tmp_path):
    (tmp_path / "t.yaml").write_text("mesh: {cells: [4]}\n")
    (tmp_path / "s.yaml").write_text(yaml.safe_dump({
        "template": "t.yaml", "variants": {"a": {}, "b": {}, "c": {}},
        "tied_parameter_sets": [{"mesh.cells": [4]}]}))
    study = report.Study("s", "S", tmp_path / "s.yaml", {"type": "table"},
                         levels={"ci": {"variants": ["a", "c"]}, "full": {"tied_parameter_sets": [{"mesh.cells": [8]}]}})
    assert list(report.effective_spec(study, "ci")["variants"]) == ["a", "c"]
    assert report.effective_spec(study, "full")["tied_parameter_sets"] == [{"mesh.cells": [8]}]
    assert report.effective_spec(study, "other")["template"] == str(tmp_path / "t.yaml")
    study.levels["bad"] = {"variants": ["z"]}
    with pytest.raises(report.ReportError):
        report.effective_spec(study, "bad")


def test_values_from_statistics(tmp_path):
    (tmp_path / "statistics.csv").write_text("step,energy,entropy\n0,2.0,1.0\n1,2.002,1.5\n2,1.999,1.4\n")
    row = {"energy": "1.999"}
    assert report.value("energy", row, tmp_path) == 1.999
    assert report.value("drift:energy", row, tmp_path) == pytest.approx(0.001)
    assert report.value("decrease:entropy", row, tmp_path) == pytest.approx(0.1 / 1.5)
    assert math.isnan(report.value("missing", row, tmp_path))
    with pytest.raises(report.ReportError):
        report.value("bogus:x", row, tmp_path)


def test_a_report_with_a_stand_in_gemina_run(tmp_path, fake_gemina_run, template):
    (tmp_path / "conv.yaml").write_text(textwrap.dedent(f"""\
        template: {template}
        run_name_template: "{{variant}}__nx-{{mesh.cells.0}}"
        variants: {{a: {{}}, b: {{model.transport.reconstruction: centered}}}}
        tied_parameter_sets: [{{mesh.cells: [8, 8]}}, {{mesh.cells: [16, 16]}}, {{mesh.cells: [32, 32]}}]
        """))
    (tmp_path / "suite.yaml").write_text(textwrap.dedent("""\
        title: Test report
        sections:
          - title: Tracer
            studies:
              - name: conv
                title: convergence
                sweep: conv.yaml
                text: The stand-in reports an error of 1/n^2.
                analysis: {type: convergence, resolution: mesh.cells.0, values: [error_q], min_order: {a: 1.9, b: 2.5}}
              - name: mass
                title: mass
                sweep: conv.yaml
                analysis: {type: table, values: [mass_q, drift:mass_q], max: {drift:mass_q: 1.0e-13}}
        """))
    out = tmp_path / "out"
    assert report.main([str(tmp_path / "suite.yaml"), "-o", str(out), "--gemina-run", fake_gemina_run]) == 0
    page = (out / "conv.md").read_text()
    assert "| 32 | 9.766e-04 | 2.00 |" in page
    assert "expected ≥ 1.9) ✓" in page and "expected ≥ 2.5) ✗" in page
    index = (out / "index.md").read_text()
    assert "| 6 | 0 | 1 of 2 |" in index and "| 6 | 0 | 6 of 6 |" in index
    assert (out / "conv.csv").is_file() and "drift:mass_q" in (out / "mass.md").read_text()
    # --strict turns the failed expectation into a nonzero exit; completed runs are reused.
    assert report.main([str(tmp_path / "suite.yaml"), "-o", str(out), "--gemina-run", fake_gemina_run,
                        "--strict", "--only", "conv"]) == 1


def test_a_failed_run_fails_every_limit_of_a_table(tmp_path):
    (tmp_path / "statistics.csv").write_text("step,mass\n0,1.0\n1,1.0\n")
    study = report.Study("t", "T", tmp_path / "t.yaml", {"type": "table"})
    runs = [{"name": "good", "variant": "good", "overrides": {}, "ok": True, "row": {"mass": "1.0"}, "dir": tmp_path},
            {"name": "bad", "variant": "bad", "overrides": {}, "ok": False, "row": {"status": "failed"}, "dir": tmp_path}]
    res = report.Result(study, "")
    report._table({"values": ["drift:mass"], "max": {"drift:mass": 1.0e-13}}, runs, res, tmp_path)
    assert (res.checks, res.failures) == (2, 1)
    assert "| bad | failed ✗ |" in res.markdown
