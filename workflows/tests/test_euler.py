"""The compressible Euler workflow: generated configs, the run reader, references and errors."""

import math
import subprocess

import pytest
import yaml

from gemina_workflows import euler, riemann

from conftest import ROOT

CONFIGS = ROOT / "configs" / "compressible-euler"


def test_committed_configs_are_the_generated_ones():
    generated = euler.example_configs()
    committed = {p.stem: p for p in CONFIGS.glob("*.yaml")
                 if p.stem.startswith(("riemann-", "lax-liu-", "eos-"))
                 or p.stem in euler.BOUNDARY_PROBLEMS + euler.MAPPED_PROBLEMS}
    assert sorted(committed) == sorted(generated)
    for stem, path in committed.items():
        assert yaml.safe_load(path.read_text()) == yaml.safe_load(yaml.safe_dump(generated[stem])), stem


def test_riemann_configs_follow_the_problem_list():
    for name in riemann.available():
        sol = riemann.load(name)
        cfg = euler.riemann_config(name, cells=100)
        assert cfg["mesh"]["origin"] == [sol.domain[0]]
        assert math.isclose(cfg["mesh"]["lengths"][0], sol.domain[1] - sol.domain[0])
        assert cfg["timestepping"]["final_time"] == sol.t
        if sol.eos.type == "ideal-gas":
            assert cfg["model"]["hamiltonian"]["gamma"] == sol.gamma
        else:
            assert cfg["model"]["hamiltonian"]["eos"] == sol.eos_block
        assert euler.match_riemann_problem(cfg) == name


def test_lax_liu_table():
    assert sorted(euler.LAX_LIU) == list(range(1, 20))
    for n, c in euler.LAX_LIU.items():
        assert set(c) == {"t", "ne", "nw", "sw", "se"}
        for q in ("ne", "nw", "sw", "se"):
            rho, u, v, p = c[q]
            assert rho > 0 and p > 0, (n, q)
    # Configuration 3 (Kurganov-Tadmor's figure 3.3).
    assert euler.LAX_LIU[3]["sw"] == (0.138, 1.206, 1.206, 0.029)
    cfg = euler.lax_liu_config(3, cells=32)
    assert cfg["initial-conditions"]["params"]["ne"] == {"rho": 1.5, "u": 0.0, "v": 0.0, "p": 1.5}
    with pytest.raises(euler.EulerRunError):
        euler.lax_liu_config(20)


def test_block_average():
    np = pytest.importorskip("numpy")
    a = np.arange(16.0).reshape(4, 4)
    b = euler.block_average(a, (2, 2))
    assert b.tolist() == [[2.5, 4.5], [10.5, 12.5]]
    with pytest.raises(euler.EulerRunError):
        euler.block_average(a, (3, 2))


def _fake_run(path, cells, rho, u, p, gamma=1.4, gas=1.0, t=0.3):
    """A run directory with the layout gemina-run writes (last axis first in fields.h5)."""
    np = pytest.importorskip("numpy")
    h5py = pytest.importorskip("h5py")
    path.mkdir()
    cfg = euler.lax_liu_config(3, cells=cells[0])
    cfg["mesh"]["cells"] = list(cells)
    cfg["model"]["hamiltonian"].update(gamma=gamma, gas_constant=gas)
    (path / "run.yaml").write_text(yaml.safe_dump(cfg))
    vol = 1.0 / (cells[0] * cells[1])
    mass = rho * vol
    cv = gas / (gamma - 1)
    s = mass * cv * np.log(p / rho ** gamma)
    m = np.stack([mass * ui for ui in u], axis=-1)
    with h5py.File(path / "fields.h5", "w") as f:
        f["meshes/mesh"] = 0
        f["meshes/mesh"].attrs.update(cells=np.array(cells), lengths=np.array([1.0, 1.0]), origin=np.zeros(2))
        for name, arr in (("rho", mass.T), ("s", s.T), ("m", np.swapaxes(m, 0, 1))):
            f[f"forms/{name}/element"] = arr[None]
            f[f"forms/{name}/time"] = np.array([[t]])
    return path


def test_read_run_reference_and_compare(tmp_path):
    np = pytest.importorskip("numpy")
    x = (np.arange(8) + 0.5) / 8
    X, Y = np.meshgrid(x, (np.arange(4) + 0.5) / 4, indexing="ij")
    rho, p = 1 + X + 2 * Y, 2 + X * Y
    u = [X - Y, 3 * Y]
    run = _fake_run(tmp_path / "fine", (8, 4), rho, u, p, gamma=5 / 3, gas=2.0)
    r = euler.read_run(run)
    assert r.cells == (8, 4) and r.time == 0.3 and r.gamma == pytest.approx(5 / 3)
    assert np.allclose(r.rho, rho) and np.allclose(r.p, p)
    assert np.allclose(r.velocity[0], u[0]) and np.allclose(r.field("v"), u[1])
    assert np.allclose(r.T, p / (2.0 * rho))
    ref = euler.write_reference(run, tmp_path / "ref.npz", (4, 2))
    with np.load(ref) as data:
        assert np.allclose(data["rho"], euler.block_average(rho, (4, 2)))
        assert tuple(data["source_cells"]) == (8, 4)
    coarse = _fake_run(tmp_path / "coarse", (4, 2), euler.block_average(rho, (4, 2)),
                       [euler.block_average(rho * c, (4, 2)) / euler.block_average(rho, (4, 2)) for c in u],
                       euler.block_average(p, (4, 2)), gamma=5 / 3, gas=2.0)
    diff = euler.compare(coarse, ref)
    assert set(diff) == {"rho", "u", "v", "p"} and max(diff.values()) < 1e-12
    with pytest.raises(euler.EulerRunError):
        euler.compare(run, ref)  # 8 x 4 cells against a 4 x 2 reference


def test_sod_errors_shrink_with_refinement(tmp_path, real_gemina_run):
    pytest.importorskip("h5py")
    errors = {}
    for cells in (100, 200):
        cfg = euler.riemann_config("sod", cells=cells)
        path = tmp_path / f"sod-{cells}.yaml"
        path.write_text(yaml.safe_dump(cfg))
        out = tmp_path / f"sod-{cells}"
        subprocess.run([real_gemina_run, str(path), "--output-dir", str(out)], check=True, capture_output=True)
        errors[cells] = euler.riemann_errors(out)
    for k in ("rho", "u", "p"):
        assert errors[200][k] < 0.8 * errors[100][k], (k, errors)
    assert errors[200]["rho"] < 0.012


def test_command_line(tmp_path, capsys):
    assert euler.main(["configs", "-o", str(tmp_path)]) == 0
    assert (tmp_path / "riemann-sod.yaml").is_file() and (tmp_path / "lax-liu-19.yaml").is_file()
    assert euler.main(["error", str(tmp_path / "missing")]) == 2
    assert "needs run.yaml" in capsys.readouterr().err


def test_entropy_wave_converges_at_second_order(tmp_path, real_gemina_run):
    pytest.importorskip("h5py")
    errors = {}
    for cells in (32, 64):
        out = tmp_path / f"ew-{cells}"
        subprocess.run([real_gemina_run, str(CONFIGS / "entropy-wave.yaml"), "--set", f"mesh.cells=[{cells}]",
                        "--output-dir", str(out)], check=True, capture_output=True)
        errors[cells] = euler.exact_errors(out)
    # Measured orders 2.00 (rho), 1.79 (u) and 2.20 (p) from 32 to 64 cells.
    for k, order in (("rho", 1.9), ("u", 1.7), ("p", 1.9)):
        assert math.log2(errors[32][k] / errors[64][k]) > order, (k, errors)


def test_boundary_problem_configs_use_segments_and_moving_inflow():
    cfgs = {stem: cfg for stem, (_, cfg) in euler.boundary_problem_configs().items()}
    assert sorted(cfgs) == sorted(euler.BOUNDARY_PROBLEMS)
    dmr = cfgs["double-mach-reflection"]["mesh"]["boundaries"]
    assert [s["type"] for s in dmr["y-low"]] == ["inflow", "slip-wall"] and dmr["y-high"]["moving"]
    jet = cfgs["mach-80-jet"]["mesh"]["boundaries"]["x-low"]
    assert jet[0]["y"] == [-0.05, 0.05] and jet[0]["state"]["name"] == "uniform"
    assert cfgs["noh-3d"]["mesh"]["boundaries"]["z-high"] == {"type": "inflow", "moving": True}


def test_mapped_problem_configs_use_mesh_geometry():
    cfgs = {stem: cfg for stem, (_, cfg) in euler.mapped_problem_configs().items()}
    assert sorted(cfgs) == sorted(euler.MAPPED_PROBLEMS)
    assert cfgs["quirk-duct"]["mesh"]["geometry"]["type"] == "perturbed-line"
    for stem in ("cylinder-bow-shock", "polar-noh", "polar-sedov"):
        assert cfgs[stem]["mesh"]["geometry"]["type"] == "annulus", stem
        assert "lengths" not in cfgs[stem]["mesh"], stem
    assert cfgs["polar-noh"]["mesh"]["boundaries"]["x-low"] == {"type": "inflow", "moving": True}
    assert cfgs["polar-sedov"]["initial-conditions"]["name"] == "sedov"


def test_polar_noh_on_a_mapped_mesh(tmp_path, real_gemina_run):
    # Noh's implosion on a 16^2 quarter annulus to t = 0.3: the reader takes the cell centres,
    # vertices and volumes from the mapped coordinates (the volumes sum to the annulus' area),
    # the exact solution is evaluated at the centres (L1 density error 0.056 measured), and the
    # radial and map figures draw the curved cells.
    pytest.importorskip("h5py")
    pytest.importorskip("matplotlib")
    from gemina_workflows import figures, report

    out = tmp_path / "polar-noh"
    subprocess.run([real_gemina_run, str(CONFIGS / "polar-noh.yaml"), "--set", "mesh.cells=[16,16]",
                    "--set", "timestepping.final_time=0.3", "--output-dir", str(out)], check=True, capture_output=True)
    run = euler.read_run(out)
    assert run.vertices is not None and run.vertices.shape == (17, 17, 2)
    assert math.isclose(run.cell_volumes().sum(), math.pi / 4 * (1.0 - 0.1 ** 2), rel_tol=1e-12)
    x, y = run.cell_centres()
    r = (x ** 2 + y ** 2) ** 0.5
    assert 0.1 < r.min() and r.max() < 1.0 and x.min() > 0 and y.min() > 0
    errors = euler.exact_errors(out)
    assert errors["rho"] < 0.08, errors
    ctx = figures.Context("s", tmp_path, None, report._label, report._group_keys, report._resolution)
    runs = [{"dir": out, "ok": True, "variant": "abd", "overrides": {}, "params": {},
             "config": yaml.safe_load((out / "run.yaml").read_text())}]
    for kind in ("radial", "maps"):
        (png, caption), = figures.draw({"type": kind, "fields": ["rho", "p"]}, runs, ctx)
        assert (tmp_path / png).stat().st_size > 0 and "exact" in caption, kind


def test_noh_with_moving_exact_inflow(tmp_path, real_gemina_run):
    # The quadrant Noh problem at p0 = 1e-2 to t = 0.3 on 32^2 cells: the run follows the exact
    # solution (L1 density error 0.059 measured) and takes in mass through the inflow faces.
    pytest.importorskip("h5py")
    out = tmp_path / "noh"
    subprocess.run([real_gemina_run, str(CONFIGS / "noh-2d.yaml"), "--set", "mesh.cells=[32,32]",
                    "--set", "initial-conditions.params.p0=0.01", "--set", "timestepping.final_time=0.3",
                    "--set", "output.stats_every=1", "--output-dir", str(out)], check=True, capture_output=True)
    errors = euler.exact_errors(out)
    assert errors["rho"] < 0.1, errors
    run = euler.read_run(out)
    ex = euler.exact_solution(run)
    assert abs(ex["rho"].max() - 16.0) < 1e-12  # the shocked state
    rows = (out / "statistics.csv").read_text().splitlines()
    head, last = rows[0].split(","), rows[-1].split(",")
    assert float(last[head.index("boundary_mass_rate_rho")]) > 0
