"""The general equation of state layer: thermodynamic consistency of every type, the exact Riemann
solver for any convex equation of state, the fine-grid reference solver and the reference data of
``tools/riemann/problems-general.toml``."""

import math

import pytest

from gemina_workflows import eos, euler, riemann, riemann_general
from gemina_workflows.riemann_exact import ExactRiemann

from conftest import ROOT

BLOCKS = [
    ({"type": "ideal-gas", "gamma": 1.4}, [(1.0, 1.0), (0.125, 0.1)]),
    ({"type": "stiffened-gas", "gamma": 4.4, "p_inf": 6e8, "cv": 1816.0}, [(1000.0, 1e9), (1000.0, 1e5)]),
    ({"type": "noble-abel", "gamma": 1.4, "b": 0.5}, [(1.0, 1.0), (1.9, 10.0)]),
    ({"type": "noble-abel-stiffened-gas", "gamma": 1.19, "p_inf": 6.217e8, "b": 6.61e-4, "cv": 3610.0,
      "q": -1.177788e6}, [(1050.0, 1e9)]),
    ({"type": "van-der-waals", "a": 1.0, "b": 0.075, "gamma": 1.4}, [(1.0, 5.0), (0.1, 0.09)]),
    ({"type": "jwl", "A": 8.545, "B": 0.205, "R1": 4.6, "R2": 1.35, "omega": 0.25, "rho0": 1.84},
     [(1.7, 10.0), (1.0, 1.0)]),
    ({"type": "mie-gruneisen", "rho0": 2790.0, "c0": 5330.0, "s": 1.34, "Gamma0": 2.0, "cv": 900.0},
     [(3200.0, 4e10), (2790.0, 1e9)]),
]


def diff(f, x, h):
    return (f(x + h) - f(x - h)) / (2 * h)


@pytest.mark.parametrize("block,states", BLOCKS, ids=[b["type"] for b, _ in BLOCKS])
def test_equations_of_state_are_thermodynamically_consistent(block, states):
    gas = eos.create(block)
    for rho, p in states:
        eta = gas.entropy(rho, p)
        assert math.isclose(gas.pressure(rho, eta), p, rel_tol=1e-10)
        T, e = gas.temperature(rho, eta), gas.energy(rho, eta)
        hr, he = 1e-5 * rho, 1e-5 * max(1.0, abs(eta))
        scale = abs(e) + T * max(1.0, abs(eta)) + abs(p) / rho
        assert abs(diff(lambda s: gas.energy(rho, s), eta, he) - T) <= 1e-7 * scale / max(1.0, abs(eta))
        assert abs(rho * rho * diff(lambda r: gas.energy(r, eta), rho, hr) - p) <= 1e-7 * rho * scale
        c2 = gas.sound_speed2(rho, eta)
        assert abs(c2 - diff(lambda r: gas.pressure(r, eta), rho, hr)) <= 1e-6 * (c2 + abs(p) / rho)
        assert math.isclose(gas.chemical_potential(rho, eta), e + p / rho - T * eta, rel_tol=1e-10, abs_tol=1e-12 * scale)
        # The energy-based inversions used by the reference solvers.
        assert math.isclose(gas.pressure_from_energy(rho, e), p, rel_tol=1e-9, abs_tol=1e-12 * abs(p))
        assert math.isclose(gas.energy_from_pressure(rho, p), e, rel_tol=1e-9, abs_tol=1e-12 * scale)


def test_configuration_errors():
    for block in ({"type": "bogus"}, {"type": "ideal-gas", "gamma": 1.0}, {"type": "stiffened-gas", "p_inf": -1},
                  {"type": "ideal-gas", "gamma": 1.4, "bogus": 1}, {"type": "jwl", "A": 1.0}):
        with pytest.raises(eos.EosError):
            eos.create(block)
    assert eos.from_hamiltonian({"type": "compressible-euler", "gamma": 1.4}).type == "ideal-gas"


@pytest.mark.parametrize("name", ["sod", "lax", "toro-1", "toro-2", "toro-3", "toro-4", "toro-5", "leblanc"])
def test_exact_solver_reproduces_the_ideal_gas_references(name):
    """The general solver (Hugoniot in rho, isentropes by quadrature) against the Julia reference data."""
    ref = riemann.load(name)
    gas = eos.create({"type": "ideal-gas", "gamma": ref.gamma})
    ex = ExactRiemann(gas, (ref.left.rho, ref.left.u, ref.left.p), (ref.right.rho, ref.right.u, ref.right.p), ref.x0)
    a, b = ref.domain
    x = [a + (i + 0.5) * (b - a) / 400 for i in range(400)]
    mine, theirs = ex.sample(x, ref.t), ref.sample(x)
    for k in ("rho", "u", "p"):
        scale = max(abs(v) for v in theirs[k])
        # Points within round-off of a wave front may fall on either side.
        bad = [i for i, (m, r) in enumerate(zip(mine[k], theirs[k])) if abs(m - r) > 1e-8 * scale]
        assert len(bad) <= 1, (name, k, bad[:5])


def test_stiffened_gas_is_a_shifted_ideal_gas():
    """With q = 0 the stiffened-gas solution in (rho, u, p + p_inf) is the ideal-gas one."""
    pinf, g = 6e8, 4.4
    sg = eos.create({"type": "stiffened-gas", "gamma": g, "p_inf": pinf, "cv": 1816.0})
    ig = eos.create({"type": "ideal-gas", "gamma": g})
    L, R = (1000.0, 0.0, 1e9), (1000.0, 0.0, 1e5)
    a = ExactRiemann(sg, L, R, 0.5)
    b = ExactRiemann(ig, (L[0], L[1], L[2] + pinf), (R[0], R[1], R[2] + pinf), 0.5)
    x = [(i + 0.5) / 200 for i in range(200)]
    sa, sb = a.sample(x, 1.2e-4), b.sample(x, 1.2e-4)
    for i in range(200):
        assert math.isclose(sa["rho"][i], sb["rho"][i], rel_tol=1e-9)
        assert math.isclose(sa["u"][i], sb["u"][i], rel_tol=1e-8, abs_tol=1e-9)
        assert math.isclose(sa["p"][i] + pinf, sb["p"][i], rel_tol=1e-9)


def test_every_catalogue_problem_has_reference_data():
    cat = riemann_general.catalogue()
    assert sorted(cat) == riemann.available("general")
    for name, prob in cat.items():
        sol = riemann.load(name)
        assert sol.kind == prob["kind"] and sol.eos_block == prob["eos"], name
        assert math.isclose(sol.t, prob["t"]) and list(sol.domain) == prob["domain"], name


@pytest.mark.parametrize("name", ["sod-gamma-3", "water-shock-tube", "noh-stiffened", "vacuum-generation",
                                  "nasg-water-shock-tube", "vdw-shock-tube", "jwl-shock-tube"])
def test_stored_exact_references_are_reproducible(name):
    prob = riemann_general.catalogue()[name]
    fresh = riemann_general.solve_problem(name, prob)
    stored = riemann.load(name)
    for k in ("rho", "u", "p", "e"):
        scale = max(abs(v) for v in stored.profile[k])
        assert max(abs(a - b) for a, b in zip(fresh.profile[k], stored.profile[k])) <= 1e-9 * scale, (name, k)


@pytest.mark.parametrize("name", ["water-shock-tube", "vdw-shock-tube", "jwl-shock-tube"])
def test_exact_solutions_satisfy_the_conservation_laws(name):
    """With waves inside the domain, the cell averages of mass, momentum and energy change only by
    the (constant) boundary fluxes."""
    sol = riemann.load(name)
    edges = sol.uniform_edges(2000)
    a, b = sol.domain
    gas, L, R = sol.eos, sol.left, sol.right
    eL, eR = gas.energy_from_pressure(L.rho, L.p), gas.energy_from_pressure(R.rho, R.p)
    flux = lambda rho, u, p, e: (rho * u, rho * u * u + p, u * (rho * e + 0.5 * rho * u * u + p))  # noqa: E731
    init = lambda rho, u, e: (rho, rho * u, rho * e + 0.5 * rho * u * u)  # noqa: E731
    avg = sol.cell_averages(edges)
    h = (b - a) / 2000
    total = [sum(avg[k]) * h for k in ("rho", "m", "E")]
    start = [ql * (sol.x0 - a) + qr * (b - sol.x0) for ql, qr in zip(init(L.rho, L.u, eL), init(R.rho, R.u, eR))]
    fl, fr = flux(L.rho, L.u, L.p, eL), flux(R.rho, R.u, R.p, eR)
    for k in range(3):
        expect = start[k] + sol.t * (fl[k] - fr[k])
        assert math.isclose(total[k], expect, rel_tol=1e-8, abs_tol=1e-10 * abs(start[k])), (name, k)


def test_fine_grid_solver_converges_to_the_exact_solution():
    """The MUSCL-HLLC reference solver against the exact solution of the van der Waals shock tube."""
    from gemina_workflows import reference_fv

    sol = riemann.load("vdw-shock-tube")
    errs = []
    for n in (200, 400):
        run = reference_fv.solve(sol.eos, sol.domain, n, sol.t, sol.ic, sol.boundaries)
        errs.append(sol.l1_error("rho", run.primitives()["rho"], sol.uniform_edges(n)))
    assert errs[1] < 0.7 * errs[0] and errs[1] < 1e-2, errs


def test_generated_studies_are_committed():
    import yaml

    for study, spec in ((euler.EXTENDED_STUDY, euler.riemann_sweep(euler.study_problems(euler.EXTENDED_STUDY))),
                        (euler.EOS_STUDY, euler.riemann_sweep(euler.study_problems(euler.EOS_STUDY))),
                        (euler.EOS_SMOOTH_STUDY, euler.eos_smooth_sweep()),
                        (euler.CONSERVATIVE_STUDY, euler.limited_sweep(False)),
                        (euler.EXPANDING_STUDY, euler.limited_sweep(True)),
                        (euler.ENERGY_CONSERVING_STUDY, euler.limited_sweep(False, energy_conserving=True)),
                        (euler.FOURTH_ORDER_STUDY, euler.fourth_order_sweep())):
        committed = yaml.safe_load((ROOT / "workflows" / "verification" / f"{study}.yaml").read_text())
        assert committed == yaml.safe_load(yaml.safe_dump(spec)), study
    assert set(euler.study_problems(euler.EXTENDED_STUDY)) | set(euler.study_problems(euler.EOS_STUDY)) == \
        set(riemann.available("general"))
    for expanding in (False, True):
        spec = euler.limited_sweep(expanding)
        assert set(spec["variants"]) == set(riemann.available())
        template = yaml.safe_load((ROOT / "workflows" / "verification" / spec["template"]).read_text())
        assert ("expanding_faces" in template["model"]["poisson_brackets"][0]) == expanding
        assert template["model"]["metric_brackets"][0]["convex_limiter"] is True
    spec = euler.limited_sweep(False, energy_conserving=True)
    assert set(spec["variants"]) == set(riemann.available())
    template = yaml.safe_load((ROOT / "workflows" / "verification" / spec["template"]).read_text())
    assert template["timestepping"]["energy-conserving"] == {"solver": "sweeps", "sweeps": 3, "quadrature_points": 5}
    assert template["model"]["metric_brackets"][0]["convex_limiter"] is True
    assert "expanding_faces" not in template["model"]["poisson_brackets"][0]
    with pytest.raises(euler.EulerRunError):
        euler.limited_sweep(True, energy_conserving=True)
