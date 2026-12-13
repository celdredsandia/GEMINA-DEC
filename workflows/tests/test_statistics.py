"""Reading statistics.h5, and tools/check_stats.py on it."""

import subprocess
import sys

import h5py
import numpy as np
import pytest

from gemina_workflows.statistics import final_statistics, read_statistics, statistics_path, statistics_rows

from conftest import ROOT, write_statistics


def test_columns_keep_the_order_gemina_run_wrote(tmp_path):
    write_statistics(tmp_path, {"step": [0, 1], "time": [0, 0.5], "mass_q": [1.0, 1.0 + 2 ** -52], "a": [3, 4]})
    cols = read_statistics(tmp_path)
    assert list(cols) == ["step", "time", "mass_q", "a"]  # not alphabetical
    assert cols["mass_q"][1] == 1.0 + 2 ** -52  # full precision
    assert statistics_rows(tmp_path)[1] == {"step": 1.0, "time": 0.5, "mass_q": 1.0 + 2 ** -52, "a": 4.0}
    assert final_statistics(tmp_path / "statistics.h5")["a"] == 4.0
    assert statistics_path(tmp_path) == tmp_path / "statistics.h5"


def test_a_row_cut_short_is_dropped_and_a_missing_file_is_empty(tmp_path):
    write_statistics(tmp_path, {"step": [0, 1], "energy": [2.0, 2.5]})
    with h5py.File(tmp_path / "statistics.h5", "a") as f:
        f["statistics/step"].resize((3,))  # a kill between two columns of the third row
    assert [len(v) for v in read_statistics(tmp_path).values()] == [2, 2]
    assert final_statistics(tmp_path)["energy"] == 2.5
    assert read_statistics(tmp_path / "missing") == {} and final_statistics(tmp_path / "missing") == {}


def test_other_tables_of_the_file(tmp_path):
    write_statistics(tmp_path, {"time": [0.0], "eigenpairs": [2.0]})
    with h5py.File(tmp_path / "statistics.h5", "a") as f:
        g = f.create_group("spectrum")
        for name, values in {"index": [0, 1], "eigenvalue": [9.87, 19.7]}.items():
            g.create_dataset(name, data=np.asarray(values, dtype=float))
        g.attrs["columns"] = ["index", "eigenvalue"]
    spectrum = read_statistics(tmp_path, group="spectrum")
    assert list(spectrum) == ["index", "eigenvalue"] and spectrum["eigenvalue"][1] == 19.7
    assert read_statistics(tmp_path, group="missing") == {}
    assert list(read_statistics(tmp_path)) == ["time", "eigenpairs"]


def test_a_file_written_by_gemina_run(tmp_path, real_gemina_run):
    out = tmp_path / "run"
    subprocess.run([real_gemina_run, str(ROOT / "configs" / "tracer-advection" / "tracer-2d.yaml"),
                    "--set", "timestepping.num_steps=4", "--set", "timestepping.final_time=null",
                    "--set", "output.stats_every=1", "--output-dir", str(out)], check=True, capture_output=True)
    cols = read_statistics(out)
    assert list(cols)[:3] == ["step", "time", "dt"]
    assert list(cols["step"]) == [0, 1, 2, 3, 4]
    assert np.all(np.abs(cols["mass_q"] - cols["mass_q"][0]) <= 1e-13 * abs(cols["mass_q"][0]))


@pytest.mark.parametrize("args, ok", [(["--conserved", "mass"], True), (["--conserved", "energy"], False),
                                      (["--max", "energy=2.5"], True), (["--max", "energy=2.4"], False),
                                      (["--nondecreasing", "energy"], True), (["--conserved", "nope"], False)])
def test_check_stats(tmp_path, args, ok):
    write_statistics(tmp_path, {"step": [0, 1, 2], "mass": [1.0, 1.0, 1.0], "energy": [2.0, 2.2, 2.5]})
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "check_stats.py"), str(tmp_path), *args],
                       capture_output=True, text=True)
    assert (r.returncode == 0) == ok, r.stdout + r.stderr


def test_check_stats_without_a_file(tmp_path):
    r = subprocess.run([sys.executable, str(ROOT / "tools" / "check_stats.py"), str(tmp_path)],
                       capture_output=True, text=True)
    assert r.returncode == 1 and "no such file" in r.stderr
