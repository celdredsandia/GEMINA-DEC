"""The exact Maxwell solutions satisfy their equations and boundary conditions, and runs converge to them."""

import math
import subprocess
from pathlib import Path

import pytest

np = pytest.importorskip("numpy")
pytest.importorskip("h5py")

from gemina_workflows import maxwell  # noqa: E402

CONFIGS = Path(__file__).resolve().parents[2] / "configs" / "maxwell"


def _nodes(cells, lengths=(2.0, 2.0, 2.0), origin=(-1.0, -1.0, -1.0)):
    return [o + L * np.arange(n + 1) / n for n, L, o in zip(cells, lengths, origin)]


@pytest.mark.parametrize("shape", ["gaussian-pulse", "ricker"])
def test_pulse_integral(shape):
    pulse = maxwell.Pulse(shape, 0.5, 0.2)
    s, w = maxwell._gauss_rule(0.0, 0.8, 20)
    assert float(pulse.integral(np.array([0.8]))[0]) == pytest.approx(float((w * pulse.value(s)).sum()), abs=1e-13)


def test_dipole_potential_solves_the_wave_equation():
    # A_tt / c^2 - laplace(A) = mu J at a few radii, the centre included, with fourth-order differences.
    w, mu, c, h = 0.3, 2.0, 0.5, 0.01
    pulse = maxwell.Pulse("gaussian-pulse", 0.6, 0.3)
    r = np.array([0.0, 0.1, 0.35, 0.6])
    at = {k: maxwell.DipolePotential(1.5, w, pulse, 1.0 + k * h, c, mu) for k in range(-2, 3)}
    d2 = {-2: -1 / 12, -1: 4 / 3, 0: -5 / 2, 1: 4 / 3, 2: -1 / 12}
    tt = sum(f * at[k].value(r**2) for k, f in d2.items()) / h**2
    laplace = sum(f * (at[0].value((r + k * h) ** 2) + 2 * at[0].value(r**2 + (k * h) ** 2)) for k, f in d2.items()) / h**2
    source = mu * 1.5 * np.exp(-(r / w) ** 2) * float(pulse.value(1.0))
    assert np.abs(tt / c**2 - laplace - source).max() < 1e-4 * np.abs(laplace).max()
    # the slope is that of the value
    x = np.array([0.2, 0.5])
    slope = (at[0].value((x + 1e-4) ** 2) - at[0].value((x - 1e-4) ** 2)) / 2e-4
    assert np.allclose(at[0].slope(x**2) * x, slope, rtol=1e-6)


@pytest.mark.parametrize("periodic, axis", [((False,) * 3, 2), ((False, True, False), 0), ((True,) * 3, 1)])
def test_dipole_fields_satisfy_the_discrete_laws(periodic, axis):
    # div B = 0, and no flux through the walls or a difference between the two ends of a periodic axis.
    nodes = _nodes((8, 10, 12))
    args = {"amplitude": 1.0, "axis": axis, "center": [0.2, 0.1, -0.1], "width": 0.2,
            "pulse": maxwell.Pulse("gaussian-pulse", 0.5, 0.2), "eps": 2.0, "mu": 0.5}
    D, B = maxwell.dipole_fields(nodes, periodic, time=1.9, **args)
    size = max(np.abs(b).max() for b in B)
    assert np.abs(sum(np.diff(b, axis=k) for k, b in enumerate(B))).max() < 1e-12 * size
    for k in range(3):
        ends = np.take(B[k], [0, -1], axis=k)
        assert np.abs(ends - np.roll(ends, 1, axis=k) if periodic[k] else ends).max() < 1e-12 * size
    # Away from the source D has no divergence: dual cells at the corner of the box farthest from it.
    div = sum(np.diff(D[k][tuple(slice(0, 3) if j == k else slice(1, 3) for j in range(3))], axis=k) for k in range(3))
    assert div.shape == (2, 2, 2)
    assert np.abs(div).max() < 1e-7 * max(np.abs(d).max() for d in D)


def test_dipole_fields_satisfy_faradays_law(monkeypatch):
    # B_t = -curl E at a point, with E = D / eps from the dual faces of a fine patch of edges.
    h, t, dt, eps = 0.02, 1.0, 0.01, 2.0
    nodes = [0.3 + h * np.arange(4), -0.2 + h * np.arange(4), 0.1 + h * np.arange(4)]
    args = {"amplitude": 1.0, "axis": 2, "center": [0.3, -0.1, 0.0], "width": 0.25, "eps": eps,
            "pulse": maxwell.Pulse("ricker", 0.5, 0.2)}
    # The patch is a periodic box only in name: its images are far away.
    monkeypatch.setattr(maxwell, "_images", lambda center, *_: [(center, 1)])
    D, _ = maxwell.dipole_fields(nodes, (True,) * 3, time=t, **args)
    B = [maxwell.dipole_fields(nodes, (True,) * 3, time=t + s * dt, **args)[1] for s in (-1, 1)]
    E = [d / (eps * h * h) * h for d in D]
    for k in (0, 1):
        i, j = (k + 1) % 3, (k + 2) % 3
        curl = np.diff(E[j], axis=i) - np.diff(E[i], axis=j)
        rate = (B[1][k] - B[0][k]) / (2 * dt)
        assert np.abs(rate + curl).max() < 5e-3 * np.abs(rate).max()


def test_thermoelectric_mode_solves_its_equations():
    c = {"heat": 0.01, "conductivity": 1.3, "thermoelectric": 0.05, "capacity": 1.5, "background": 2.0, "eps": 0.7}
    k, t, h = 7.0, 0.8, 1e-4
    (a0, e0), (a, e), (a1, e1) = (maxwell.thermoelectric_mode(k, t + s, **c) for s in (-h, 0, h))
    assert maxwell.thermoelectric_mode(k, 0.0, **c) == (1.0, 0.0)
    assert 1.5 * (a1 - a0) / (2 * h) == pytest.approx(-2.0 * k * (0.01 * k * a + 0.05 * e), rel=1e-6)
    assert 0.7 * (e1 - e0) / (2 * h) == pytest.approx(-(1.3 * e + 0.05 * k * a), rel=1e-5)


def test_conduction_keeps_the_heat_and_starts_from_the_spot():
    nodes = _nodes((8, 10, 12), (1.0, 1.0, 1.0), (0.0, 0.0, 0.0))
    width = [np.where((np.arange(x.size) % (x.size - 1)) == 0, 0.5, 1.0) * (x[1] - x[0]) for x in nodes]
    args = {"center": [0.5, 0.4, 0.3], "width": 0.2, "amplitude": 2.0, "diffusivity": 0.1}
    heat = [np.einsum("ijk,i,j,k", maxwell.conduction_temperature(nodes, time=t, **args), *width) for t in (0.3, 50.0)]
    erf = [math.erf((1 - c) / 0.2) + math.erf(c / 0.2) for c in args["center"]]
    assert heat[0] == pytest.approx(2.0 * (0.1 * math.sqrt(math.pi)) ** 3 * math.prod(erf), rel=1e-12)
    assert heat[1] == pytest.approx(heat[0], rel=1e-12)
    start = maxwell.conduction_temperature(nodes, time=0.0, **{**args, "width": 0.05})
    r2 = sum(np.meshgrid(*[(x - c) ** 2 for x, c in zip(nodes, args["center"])], indexing="ij"))
    assert np.allclose(start, 2.0 * np.exp(-r2 / 0.05**2), rtol=0, atol=1e-9)
    end = maxwell.conduction_temperature(nodes, time=50.0, **args)
    assert np.allclose(end, heat[0], rtol=1e-12)


def _errors(run, out, config, *overrides):
    args = [x for o in overrides for x in ("--set", o)]
    subprocess.run([run, str(config), *args, "--output-dir", str(out)], check=True, capture_output=True)
    return maxwell.exact_errors(out)


@pytest.mark.parametrize("method", ["yee", "stormer-verlet"])
def test_dipole_run_follows_the_exact_fields(tmp_path, real_gemina_run, method):
    # Measured at 24 cells, after the pulse came back from the walls: 0.038 (D) and 0.087 (B) with yee.
    text = (CONFIGS / "hertzian-dipole.yaml").read_text()
    for a, b in (("width: 0.05", "width: 0.2"), ("center: 0.3, width: 0.1", "center: 0.6, width: 0.2")):
        assert a in text
        text = text.replace(a, b)
    (tmp_path / "dipole.yaml").write_text(text)
    errors = _errors(real_gemina_run, tmp_path / "out", tmp_path / "dipole.yaml", "mesh.cells=[24,24,24]",
                     "timestepping.final_time=2.0", f"timestepping.method={method}")
    assert errors["D"] < 0.06 and errors["B"] < 0.11, errors
    assert maxwell.main(["error", str(tmp_path / "out"), "--max", "B=0.11"]) == 0
    assert maxwell.main(["error", str(tmp_path / "out"), "--max", "B=1e-6"]) == 1


def test_temperature_runs_follow_the_linear_solutions(tmp_path, real_gemina_run):
    wave = _errors(real_gemina_run, tmp_path / "wave", CONFIGS / "thermoelectric-relaxation.yaml", "mesh.cells=[16,4,4]",
                   "timestepping.final_time=2.0")
    assert wave["T"] < 0.01 and wave["D"] < 0.01, wave  # 0.0082 and 0.0076 measured
    spot = _errors(real_gemina_run, tmp_path / "spot", CONFIGS / "heat-conduction-box.yaml",
                   "initial-conditions.params.temperature.amplitude=1e-3", "timestepping.final_time=0.1",
                   "timestepping.dt=0.025", "timestepping.energy-conserving.stages=2")
    assert spot["T"] < 0.045, spot  # 0.037 measured


def test_runs_without_a_solution_say_so(tmp_path):
    (tmp_path / "run.yaml").write_text("model: {hamiltonian: {type: compressible-euler}}\n")
    (tmp_path / "fields.h5").write_bytes(b"")
    with pytest.raises(maxwell.MaxwellRunError, match="not maxwell"):
        maxwell.read_run(tmp_path)
    assert maxwell.main(["error", str(tmp_path)]) == 2
