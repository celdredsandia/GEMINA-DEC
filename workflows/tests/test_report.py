"""The verification report: suite parsing, levels, values, and a whole report with a stand-in gemina-run."""

import math
import textwrap

import pytest
import yaml

from gemina_workflows import report

from conftest import ROOT, write_statistics


def test_the_verification_suite_loads_and_every_sweep_expands():
    from gemina_workflows.generate_cfgs import expand

    title, studies = report.load_suite(ROOT / "workflows" / "verification" / "suite.yaml")
    assert title and len(studies) >= 10
    for s in studies:
        for level in ("ci", "full"):
            if report.skipped(s, level):
                with pytest.raises(report.ReportError):
                    report.effective_spec(s, level)
                continue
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
    study.levels["own"] = {"variants": {"a": {"template": "u.yaml"}}}
    assert report.effective_spec(study, "own")["variants"]["a"]["template"] == str(tmp_path / "u.yaml")
    study.levels["bad"] = {"variants": ["z"]}
    with pytest.raises(report.ReportError):
        report.effective_spec(study, "bad")


def test_values_from_statistics(tmp_path):
    write_statistics(tmp_path, {"step": [0, 1, 2], "energy": [2.0, 2.002, 1.999], "entropy": [1.0, 1.5, 1.4]})
    row = {"energy": 1.999}
    assert report.value("energy", row, tmp_path) == 1.999
    assert report.value("drift:energy", row, tmp_path) == pytest.approx(0.001)
    assert report.value("decrease:entropy", row, tmp_path) == pytest.approx(0.1 / 1.5)
    assert (report.value("min:energy", row, tmp_path), report.value("max:energy", row, tmp_path)) == (1.999, 2.002)
    assert math.isnan(report.value("min:missing", row, tmp_path))
    assert math.isnan(report.value("missing", row, tmp_path))
    with pytest.raises(report.ReportError):
        report.value("bogus:x", row, tmp_path)


def test_values_from_the_spectrum_of_an_eigen_run(tmp_path):
    import h5py

    write_statistics(tmp_path, {"max_eigenvalue_error": [0.003]})
    with h5py.File(tmp_path / "statistics.h5", "a") as f:
        g = f.create_group("spectrum")
        g.attrs["columns"] = ["index", "eigenvalue", "error"]
        for k, v in {"index": [0, 1], "eigenvalue": [9.86, 19.72], "error": [8e-4, 3e-3]}.items():
            g.create_dataset(k, data=v)
    assert report.value("spectrum:error:1", {}, tmp_path) == pytest.approx(3e-3)
    assert report.value("spectrum:eigenvalue:0", {}, tmp_path) == pytest.approx(9.86)
    assert math.isnan(report.value("spectrum:error:2", {}, tmp_path))  # fewer eigenpairs
    assert math.isnan(report.value("spectrum:exact:0", {}, tmp_path))  # no exact spectrum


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
    assert "DecLib++ 0123456," in index  # the DecLib++ commit of the runs, from run-metadata.yaml
    assert (out / "conv.csv").is_file() and "drift:mass_q" in (out / "mass.md").read_text()
    # --strict turns the failed expectation into a nonzero exit; completed runs are reused, and the
    # index keeps the study that was not rerun.
    assert report.main([str(tmp_path / "suite.yaml"), "-o", str(out), "--gemina-run", fake_gemina_run,
                        "--strict", "--only", "conv"]) == 1
    index = (out / "index.md").read_text()
    assert "(mass.md)" in index and "(conv.md)" in index and "1 of 2 studies" in index


def test_a_comparison_and_a_study_skipped_at_a_level(tmp_path, fake_gemina_run, template):
    (tmp_path / "cmp.yaml").write_text(textwrap.dedent(f"""\
        template: {template}
        run_name_template: "{{variant}}__{{model.transport.reconstruction}}__nx-{{mesh.cells.0}}"
        variants: {{a: {{}}, b: {{}}}}
        parameters: {{model.transport.reconstruction: [upwind, centered]}}
        tied_parameter_sets: [{{mesh.cells: [8, 8]}}, {{mesh.cells: [16, 16]}}]
        """))
    (tmp_path / "suite.yaml").write_text(textwrap.dedent("""\
        sections:
          - title: Tracer
            studies:
              - name: cmp
                sweep: cmp.yaml
                levels: {ci: skip}
                analysis: {type: comparison, resolution: mesh.cells.0,
                           tables: [{value: error_q, at: max}, {value: error_q, at: 8}]}
        """))
    out = tmp_path / "out"
    suite = str(tmp_path / "suite.yaml")
    # Skipped at the default level: nothing runs, and naming it is an error.
    assert report.main([suite, "-o", str(out), "--gemina-run", fake_gemina_run]) == 0
    assert not (out / "cmp.md").exists()
    assert report.main([suite, "-o", str(out), "--gemina-run", fake_gemina_run, "--only", "cmp"]) == 2
    assert report.main([suite, "-o", str(out), "--gemina-run", fake_gemina_run, "--level", "full"]) == 0
    page = (out / "cmp.md").read_text()
    assert "**`error_q` at the finest resolution**" in page and "**`error_q` at cells = 8**" in page
    # The stand-in's error does not depend on the scheme: every row scores 1 and is best in each column.
    assert page.count("| upwind | 1.00 | **3.906e-03** | **3.906e-03** |") == 1
    assert page.count("| centered | 1.00 | **1.562e-02** | **1.562e-02** |") == 1
    # A later report at the default level keeps the skipped study's page and index row.
    assert report.main([suite, "-o", str(out), "--gemina-run", fake_gemina_run]) == 0
    assert (out / "cmp.md").is_file() and "(cmp.md)" in (out / "index.md").read_text()


def test_a_failed_run_fails_every_limit_of_a_table(tmp_path):
    write_statistics(tmp_path, {"step": [0, 1], "mass": [1.0, 1.0]})
    study = report.Study("t", "T", tmp_path / "t.yaml", {"type": "table"})
    runs = [{"name": "good", "variant": "good", "overrides": {}, "ok": True, "row": {"mass": "1.0"}, "dir": tmp_path},
            {"name": "bad", "variant": "bad", "overrides": {}, "ok": False, "row": {"status": "failed"}, "dir": tmp_path}]
    res = report.Result(study, "")
    report._table({"values": ["drift:mass"], "max": {"drift:mass": 1.0e-13}}, runs, res, tmp_path)
    assert (res.checks, res.failures) == (2, 1)
    assert "| bad | failed ✗ |" in res.markdown


def test_a_table_checks_lower_limits(tmp_path):
    write_statistics(tmp_path, {"step": [0, 1], "low": [0.0, -1.0e-20]})
    study = report.Study("t", "T", tmp_path / "t.yaml", {"type": "table"})
    runs = [{"name": n, "variant": n, "overrides": {}, "ok": True, "row": {}, "dir": tmp_path} for n in ("a", "b")]
    res = report.Result(study, "")
    report._table({"values": ["min:low"], "min": {"min:low": {"a": 0.0, "b": -1.0}}}, runs, res, tmp_path)
    assert (res.checks, res.failures) == (2, 1)
    assert "✗ (< 0)" in res.markdown and "≥" in res.markdown


def _run(tmp_path, name, cfg, defaults=None, ok=True):
    d = tmp_path / name
    d.mkdir()
    (d / "run.yaml").write_text(yaml.safe_dump(cfg))
    (d / "run-metadata.yaml").write_text(yaml.safe_dump({"status": "completed", "defaults": defaults or {}}))
    return {"name": name, "variant": name, "overrides": {}, "ok": ok, "row": {}, "dir": d, "config": cfg}


def test_solver_options_list_given_swept_and_default_values(tmp_path):
    base = {"mesh": {"dim": 1, "cells": [8], "periodic": False},
            "model": {"poisson_brackets": [{"type": "lie-poisson", "transport": {"reconstruction": "weno5"}}]},
            "output": {"directory": "x"}}
    other = yaml.safe_load(yaml.safe_dump(base))
    other["mesh"]["cells"] = [16]
    runs = [_run(tmp_path, "a", base, {"model.poisson_brackets[0].transport.velocity_order": 2,
                                       "model.metric_brackets[0].coefficient.c_E": 8}),
            _run(tmp_path, "b", other, {"model.poisson_brackets[0].transport.velocity_order": 2})]
    opts = report.run_options(runs[0])
    assert opts["model.poisson_brackets[0].transport.reconstruction"] == ("weno5", False)
    assert opts["model.poisson_brackets[0].transport.velocity_order"] == (2, True)
    assert not any(k.startswith("output.") for k in opts)
    md = report.options_markdown(runs)
    assert "| `mesh.cells` | swept: `[8]`, `[16]` |" in md
    assert "| `mesh.periodic` | `false` |" in md
    assert "| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |" in md
    assert "`8` (default, only where it applies)" in md
    # a default sits with the other keys of its block
    lines = md.splitlines()
    rec = next(i for i, l in enumerate(lines) if "transport.reconstruction" in l)
    assert "transport.velocity_order" in lines[rec + 1]


def test_figures_of_spectra_and_modes(tmp_path):
    h5py = pytest.importorskip("h5py")
    np = pytest.importorskip("numpy")
    pytest.importorskip("matplotlib")
    from gemina_workflows import figures

    r = _run(tmp_path, "a", {"mesh": {"dim": 2, "cells": [4, 6]}})
    # A sheared mesh with the constant fields 3, (2, -1) and density 5, which every mode reproduces exactly.
    x, y = np.meshgrid(np.arange(5) / 4, np.arange(7) / 3, indexing="ij")
    v = np.stack([x + 0.3 * y, y], axis=-1)
    with h5py.File(r["dir"] / "fields.h5", "w") as f:
        m = f.create_group("meshes/mesh")
        m.attrs["cells"], m.attrs["lengths"], m.attrs["origin"] = [4, 6], [1.0, 2.0], [0.0, 0.0]
        f["meshes/mesh/coordinates/vertex"] = np.transpose(v, (1, 0, 2))
        f["forms/u_mode_0/vertex"] = np.full((7, 5), 3.0)
        f["forms/u_mode_1/edge_x"] = ((v[1:] - v[:-1]) @ [2.0, -1.0]).T
        f["forms/u_mode_1/edge_y"] = ((v[:, 1:] - v[:, :-1]) @ [2.0, -1.0]).T
        f["forms/sigma_mode_1/vertex"] = np.zeros((7, 5))
        f["forms/u_mode_2/element"] = np.full((6, 4), 5.0 / 12)
        for k in range(3):
            f[f"forms/u_mode_{k}"].attrs["degree"], f[f"forms/u_mode_{k}"].attrs["complex"] = k, "primal"
    for k, value in enumerate((3.0, [2.0, -1.0], 5.0)):
        name, degree, vertices, values = figures._mode(r["dir"], k)
        assert (name, degree) == ("u", k) and np.allclose(vertices, v) and np.allclose(values, value)
    with pytest.raises(figures.FigureError, match="no mode 7"):
        figures._mode(r["dir"], 7)
    with h5py.File(r["dir"] / "fields.h5", "a") as f:
        f["forms/u_mode_2"].attrs["complex"] = "dual"
    with pytest.raises(figures.FigureError, match="dual"):
        figures._mode(r["dir"], 2)

    # Nearest a target first in the file, in increasing order in the figure; with and without labels.
    spectrum = {"eigenvalue": [20.0, 10.0, 0.0], "exact": [21.0, 10.5, 0.0], "error": [0.05, 0.05, 0.0], "kind": [2, 1, 0]}
    ctx = figures.Context("s", tmp_path, None, report._label, report._group_keys, report._resolution)
    for columns in (spectrum, {"eigenvalue": spectrum["eigenvalue"]}):
        with h5py.File(r["dir"] / "statistics.h5", "w") as f:
            for k, col in columns.items():
                f[f"spectrum/{k}"] = np.array(col, dtype=float)
        assert list(figures._ordered_spectrum(r["dir"])["eigenvalue"]) == [0, 10, 20]
        for spec in ({"type": "spectrum"}, {"type": "modes", "modes": [0, 1]}):
            ((png, caption),) = figures.draw(spec, [r], ctx)
            assert (tmp_path / png).stat().st_size > 1000
            if spec["type"] == "spectrum":
                assert ("the exact ones" in caption) == ("exact" in columns)


def test_solution_maps_and_histories(tmp_path):
    h5py = pytest.importorskip("h5py")
    np = pytest.importorskip("numpy")
    pytest.importorskip("matplotlib")
    from gemina_workflows import figures

    cfg = {"mesh": {"dim": 2, "cells": [4, 6], "lengths": [2.0, 3.0]}, "model": {"hamiltonian": {"type": "x"}},
           "initial-conditions": {"name": "none"}}
    r = _run(tmp_path, "a", cfg)
    with h5py.File(r["dir"] / "fields.h5", "w") as f:
        m = f.create_group("meshes/mesh")
        m.attrs["cells"], m.attrs["lengths"], m.attrs["origin"] = [4, 6], [2.0, 3.0], [0.0, 0.0]
        h = np.arange(1, 25, dtype=float).reshape(6, 4)  # stored last axis first
        f["forms/h/element"] = np.stack([h, 2 * h])
        f["forms/S/element"] = np.stack([h, 6 * h])
        f["forms/h/time"] = f["forms/S/time"] = np.array([[0.0], [1.5]])
    a, t, cells, _, _ = figures.cell_field(r["dir"], "h")
    assert t == 1.5 and cells == (4, 6) and a.shape == (4, 6)
    assert a[1, 0] == pytest.approx(2 * 2 / 0.25)  # x index 1, y index 0, divided by the cell area
    ratio = figures.cell_field(r["dir"], "S/h")[0]
    assert np.allclose(ratio, 3.0)
    # 0-forms: point values, on the cells or on the vertices of a periodic mesh.
    with h5py.File(r["dir"] / "fields.h5", "a") as f:
        z = np.arange(35, dtype=float).reshape(7, 5)
        f["forms/relative_vorticity/vertex"], f["forms/potential_vorticity/element"] = z[None], h[None]
        for q in ("relative_vorticity", "potential_vorticity"):
            f[f"forms/{q}/time"] = np.array([[1.5]])
            f[f"forms/{q}"].attrs["degree"] = 0
        with pytest.raises(figures.FigureError, match="walls"):
            f["meshes/mesh"].attrs["boundary"] = "periodic,ghosted"
            f.flush()
            figures.cell_field(r["dir"], "relative_vorticity")
        f["meshes/mesh"].attrs["boundary"] = "periodic,periodic"
    a, _, cells, _, origin = figures.cell_field(r["dir"], "relative_vorticity")
    assert a.shape == cells and a[3, 5] == z[5, 3] and origin == (-0.25, -0.25)
    assert np.array_equal(figures.cell_field(r["dir"], "potential_vorticity")[0], h.T)
    # A density of the dual cells is stored on the vertices too, and is divided by the cell area.
    with h5py.File(r["dir"] / "fields.h5", "a") as f:
        f["forms/dual_h/vertex"], f["forms/dual_h/time"] = z[None], np.array([[1.5]])
        f["forms/dual_h"].attrs["degree"] = 2
    assert figures.cell_field(r["dir"], "dual_h")[0][3, 5] == pytest.approx(z[5, 3] / 0.25)
    write_statistics(r["dir"], {"step": [0, 1, 2], "time": [0, 0.5, 1.0], "energy": [2.0, 2.0000002, 1.9999998]})
    ctx = figures.Context("s", tmp_path, None, report._label, report._group_keys, report._resolution)
    out = figures.draw({"type": "maps", "fields": ["h", "S/h", "relative_vorticity"]}, [r], ctx)
    # A column only some runs have (shadow_energy) is skipped for the others.
    out += figures.draw({"type": "history", "values": ["energy", "shadow_energy"]}, [r], ctx)
    assert figures._series(r["dir"], "shadow_energy") == ([], [])
    assert [png for png, _ in out] == ["s-solution-1.png", "s-solution-2.png"]
    assert all((tmp_path / png).is_file() for png, _ in out)
    assert "t = 1.5" in out[0][1]
    with pytest.raises(figures.FigureError):
        figures.draw({"type": "maps", "select": {"resolution": "max"}}, [r], ctx)
    assert figures.draw({"type": "maps", "fields": ["h"], "columns": 2}, [r, r, r], ctx)
    with pytest.raises(figures.FigureError, match="columns"):
        figures.draw({"type": "maps", "fields": ["h", "S/h"], "columns": 2}, [r], ctx)


def test_expected_orders_per_group_and_value():
    assert report._expected(1.8, "a") == 1.8
    spec = {"a": {"error_D": 3.8}, "b": 2.0, "default": 1.0}
    assert report._expected(spec, "a") == {"error_D": 3.8}
    assert report._expected(spec, "x=1, b") == 2.0
    assert report._expected(spec, "c") == 1.0


def test_convergence_checks_only_the_values_an_order_names(tmp_path):
    runs = []
    for n, (d, b) in {8: (1.0, 1e-18), 16: (0.25, 3e-18)}.items():
        r = _run(tmp_path, f"a{n}", {"mesh": {"cells": [n]}})
        r["variant"] = "a"
        r["row"].update(error_D=str(d), error_B=str(b))
        runs.append(r)
    study = report.Study("s", "S", tmp_path / "s.yaml", {"type": "convergence"})
    res = report.Result(study, "")
    a = {"resolution": "mesh.cells.0", "values": ["error_D", "error_B"], "min_order": {"default": {"error_D": 1.9}}}
    report._convergence(a, runs, res, tmp_path, self_conv=False)
    assert (res.checks, res.failures) == (1, 0)
    assert "`error_B`: last observed order" not in res.markdown


def test_self_convergence_compares_the_fields_in_values(tmp_path, monkeypatch):
    np = pytest.importorskip("numpy")
    errors = {8: 4e-2, 16: 1e-2, 32: 0.0}
    runs = []
    for n in errors:
        r = _run(tmp_path, f"a{n}", {"mesh": {"cells": [n]}})
        r["variant"] = "a"
        runs.append(r)
    fields = {r["dir"]: {"h": np.array([1.0 + e]), "Qr": np.zeros(1)} for r, e in zip(runs, errors.values())}
    monkeypatch.setattr(report, "final_fields", lambda d: fields[d])
    study = report.Study("s", "S", tmp_path / "s.yaml", {"type": "self-convergence"})
    res = report.Result(study, "")
    a = {"resolution": "mesh.cells.0", "values": ["h"], "min_order": 1.9}
    report._convergence(a, runs, res, tmp_path, self_conv=True)
    assert (res.checks, res.failures) == (1, 0)
    assert "Qr" not in res.markdown
    with pytest.raises(report.ReportError, match="no output field"):
        report._convergence({**a, "values": ["h", "Qx"]}, runs, res, tmp_path, self_conv=True)


def test_self_convergence_of_a_spectrum(tmp_path, monkeypatch):
    # Two stars whose finest runs differ by 1e-5, with a harmonic mode that is zero up to round-off.
    exact, runs, spectra = [0.0, 2.0, 5.0], [], {}
    for star, shift in (("galerkin", 0.0), ("collocation", 1e-5)):
        for n, error in ((8, 4e-2), (16, 1e-2), (32, shift)):
            r = _run(tmp_path, f"{star}{n}", {"mesh": {"cells": [n]}})
            r["variant"] = None
            r["overrides"] = {"model.hodge_star": {"scheme": star}, "mesh.cells": [n]}
            spectra[r["dir"]] = {"eigenvalue": [str(1e-15 * n + v * (1 + error)) for v in exact]}
            runs.append(r)
    monkeypatch.setattr(report, "read_statistics", lambda d, table: spectra[d])
    study = report.Study("s", "S", tmp_path / "s.yaml", {"type": "self-convergence"})
    a = {"resolution": "mesh.cells.0", "values": ["spectrum:eigenvalue", "spectrum:eigenvalue:0"],
         "min_order": {"default": {"spectrum:eigenvalue": 1.9}},
         "agree": {"across": "model.hodge_star", "tolerance": 1e-4}}

    def checks(**changes):
        res = report.Result(study, "")
        report._convergence({**a, **changes}, runs, res, tmp_path, self_conv=True)
        return res

    res = checks()
    assert (res.checks, res.failures) == (4, 0)
    assert "Agreement of the references" in res.markdown and "| all | 1.000e-05 ✓ | 0 ✓ |" in res.markdown
    assert [round(row["spectrum:eigenvalue"], 6) for row in res.csv_rows[:2]] == [0.04, 0.01]
    assert checks(agree={"across": "model.hodge_star", "tolerance": 1e-6}).failures == 1
    with pytest.raises(report.ReportError, match="agree needs"):
        checks(agree={"across": "mesh.cells", "tolerance": 1e-6})


def test_lines_of_a_quasi_one_dimensional_run(tmp_path):
    h5py = pytest.importorskip("h5py")
    np = pytest.importorskip("numpy")
    pytest.importorskip("matplotlib")
    from gemina_workflows import figures

    cfg = {"mesh": {"dim": 3, "cells": [8, 2, 2], "lengths": [4.0, 1.0, 1.0]}}
    r = _run(tmp_path, "a", cfg)
    x = (np.arange(8) + 0.0) * 0.5
    for name, scale in (("fields.h5", 1.0), ("exact.h5", 1.1)):
        with h5py.File(r["dir"] / name, "w") as f:
            m = f.create_group("meshes/mesh")
            m.attrs["cells"], m.attrs["lengths"], m.attrs["origin"] = [8, 2, 2], [4.0, 1.0, 1.0], [0.0, 0.0, 0.0]
            ey = np.broadcast_to(scale * np.sin(x), (2, 2, 8)) * 0.25  # dual-face area 0.5 * 0.5
            f["forms/D/edge_y"] = np.stack([0 * ey, ey])
            f["forms/D/edge_x"] = np.zeros((2, 2, 2, 8))
            f["forms/D/time"] = np.array([[0.0], [2.0]])
    xs, v, name, t = figures._line(r["dir"], "D", "fields.h5")
    assert name == "edge_y" and t == 2.0
    assert np.allclose(xs, x) and np.allclose(v, np.sin(x))
    ctx = figures.Context("s", tmp_path, None, report._label, report._group_keys, report._resolution)
    out = figures.draw({"type": "lines", "forms": ["D"]}, [r], ctx)
    assert len(out) == 1 and (tmp_path / out[0][0]).is_file() and "exact" in out[0][1]
