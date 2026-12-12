import csv
import textwrap

import yaml

from gemina_workflows.collect import collect, read_summary, write_csv
from gemina_workflows.collect import main as collect_main
from gemina_workflows.common import load_yaml
from gemina_workflows.generate_cfgs import generate
from gemina_workflows.run_batch import main as run_batch


def make_manifest(tmp_path, fake, extra=""):
    spec = tmp_path / "sweep.yaml"
    spec.write_text(textwrap.dedent("""\
        template: template.yaml
        sweep_name: demo
        parameters:
          mesh.cells: [[16, 16], [32, 32]]
        """) + extra)
    return generate(spec, gemina_run=fake)


def test_dry_run_prints_commands(tmp_path, template, fake_gemina_run, capsys):
    manifest = make_manifest(tmp_path, fake_gemina_run)
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run, "--dry-run", "--ranks", "4"]) == 0
    out = capsys.readouterr().out
    assert out.count("mpiexec -n 4") == 2
    assert "--output-dir" in out
    assert not (manifest.parent / "runs").exists()


def test_runs_skip_existing_and_collect(tmp_path, template, fake_gemina_run, capsys):
    manifest = make_manifest(tmp_path, fake_gemina_run)
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run]) == 0
    for name in ("16x16", "32x32"):
        assert (manifest.parent / "runs" / name / "statistics.h5").is_file()
    logs = list(manifest.parent.glob("batch-*.yaml"))
    assert logs and all(r["status"] == "completed" for r in load_yaml(logs[0])["runs"])

    capsys.readouterr()
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run, "--skip-existing", "--dry-run"]) == 0
    assert capsys.readouterr().out.count("# skipped") == 2
    # A run whose metadata records a failure is run again unless --skip-failed.
    meta = manifest.parent / "runs" / "16x16" / "run-metadata.yaml"
    meta.write_text("status: 'failed: nonpositive temperature'\n")
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run, "--skip-existing", "--dry-run"]) == 0
    assert capsys.readouterr().out.count("# skipped") == 1
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run, "--skip-existing", "--skip-failed",
                      "--dry-run"]) == 0
    assert capsys.readouterr().out.count("# skipped") == 2
    meta.write_text("status: completed\n")

    rows = collect(manifest)
    assert [r["name"] for r in rows] == ["16x16", "32x32"]
    assert rows[1]["error_q"] == 1 / 32 ** 2
    assert rows[0]["mesh.cells"] == "16x16"
    out = tmp_path / "results.csv"
    write_csv(rows, out)
    assert len(list(csv.DictReader(open(out)))) == 2

    # summary.h5 beside the manifest (the default of the command), and a CSV copy.
    assert collect_main([str(manifest), "--csv", str(tmp_path / "copy.csv")]) == 0
    s = read_summary(manifest.parent / "summary.h5")
    assert s["name"] == ["16x16", "32x32"] and s["status"] == ["completed", "completed"]
    assert s["final"]["error_q"][1] == 1 / 32 ** 2
    assert list(s["mpi_ranks"]) == [-1, 1]  # the first run's metadata was replaced above: unknown
    assert s["params"]["mesh.cells"] == ["16x16", "32x32"]  # lists are kept as their text
    assert len(list(csv.DictReader(open(tmp_path / "copy.csv")))) == 2


def test_parallel_backend_and_fail_fast(tmp_path, template, fake_gemina_run):
    manifest = make_manifest(tmp_path, fake_gemina_run)
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run, "--backend", "local-parallel",
                      "--jobs", "2", "--quiet"]) == 0
    # Make the first run fail: the second is not launched with --fail-fast.
    m = load_yaml(manifest)
    cfg_path = manifest.parent / m["runs"][0]["config"]
    cfg = load_yaml(cfg_path)
    cfg["fail"] = True
    cfg_path.write_text(yaml.safe_dump(cfg))
    second = manifest.parent / "runs" / "32x32" / "statistics.h5"
    second.unlink()
    assert run_batch([str(manifest), "--gemina-run", fake_gemina_run, "--fail-fast", "--quiet"]) == 1
    assert not second.exists()


def test_config_files_as_inputs(tmp_path, template, fake_gemina_run, monkeypatch):
    monkeypatch.chdir(tmp_path)
    assert run_batch([str(template), "--gemina-run", fake_gemina_run, "--quiet"]) == 0
    assert (tmp_path / "runs" / "template" / "run-metadata.yaml").is_file()
