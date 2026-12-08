"""The 1D Riemann reference data: it matches the problem list, satisfies the jump conditions and
conservation laws, and the Python evaluator reproduces the stored samples."""

import math

import pytest

from gemina_workflows import riemann
from gemina_workflows.riemann import RiemannDataError, State

from conftest import ROOT

NAMES = riemann.available("ideal")  # problems.toml; problems-general.toml is in test_riemann_general.py
EXPECTED = ["lax", "leblanc", "modified-sod", "slow-shock", "sod", "stationary-contact",
            "toro-1", "toro-2", "toro-3", "toro-4", "toro-5"]


def close(a, b, rtol=1e-12, atol=0.0):
    return abs(a - b) <= atol + rtol * max(abs(a), abs(b))


def test_every_problem_has_reference_data():
    assert NAMES == EXPECTED


def test_reference_data_matches_the_problem_list():
    tomllib = pytest.importorskip("tomllib")
    with open(ROOT / "tools" / "riemann" / "problems.toml", "rb") as f:
        problems = tomllib.load(f)
    assert sorted(problems) == NAMES
    for name, pr in problems.items():
        sol = riemann.load(name)
        assert sol.description == pr["description"]
        assert (sol.gamma, list(sol.domain), sol.x0, sol.t) == (pr["gamma"], pr["domain"], pr["x0"], pr["t"])
        assert sol.left == State(**pr["left"]) and sol.right == State(**pr["right"])


@pytest.mark.parametrize("name", NAMES)
def test_python_evaluator_reproduces_the_stored_samples(name):
    sol = riemann.load(name)
    assert len(sol.profile["x"]) == 1000
    values = sol.sample(sol.profile["x"])
    for k in riemann.FIELDS:
        for x, stored, mine in zip(sol.profile["x"], sol.profile[k], values[k]):
            assert close(stored, mine, rtol=1e-13, atol=1e-300), (k, x, stored, mine)


def _star_pressure_residual(sol):
    # Toro (4.5): f_L(p*) + f_R(p*) + u_R - u_L = 0, written independently of the solver.
    g = sol.gamma

    def f(p, s):
        if p > s.p:
            a, b = 2.0 / ((g + 1.0) * s.rho), (g - 1.0) / (g + 1.0) * s.p
            return (p - s.p) * math.sqrt(a / (p + b))
        c = math.sqrt(g * s.p / s.rho)
        return 2.0 * c / (g - 1.0) * ((p / s.p) ** ((g - 1.0) / (2.0 * g)) - 1.0)

    scale = abs(sol.left.u) + abs(sol.right.u) + math.sqrt(g * max(sol.left.p / sol.left.rho,
                                                                   sol.right.p / sol.right.rho))
    return (f(sol.p_star, sol.left) + f(sol.p_star, sol.right) + sol.right.u - sol.left.u) / scale


@pytest.mark.parametrize("name", NAMES)
def test_star_state_solves_the_pressure_equation(name):
    sol = riemann.load(name)
    assert abs(_star_pressure_residual(sol)) < 1e-13
    assert sol.wave_left == ("shock" if sol.p_star > sol.left.p else "rarefaction")
    assert sol.wave_right == ("shock" if sol.p_star > sol.right.p else "rarefaction")


@pytest.mark.parametrize("name", NAMES)
def test_jump_conditions_across_each_wave(name):
    sol = riemann.load(name)
    g = sol.gamma
    star_l = State(sol.rho_star_left, sol.u_star, sol.p_star)
    star_r = State(sol.rho_star_right, sol.u_star, sol.p_star)

    def flux(s, speed):
        # Euler flux minus speed times the conserved state.
        m, e = s.rho * s.u, s.p / (g - 1.0) + 0.5 * s.rho * s.u ** 2
        return (m - speed * s.rho, m * s.u + s.p - speed * m, (e + s.p) * s.u - speed * e)

    for wave, outer, star, head, tail in (
            (sol.wave_left, sol.left, star_l, sol.head_speed_left, sol.tail_speed_left),
            (sol.wave_right, sol.right, star_r, sol.head_speed_right, sol.tail_speed_right)):
        if wave == "shock":
            assert head == tail
            for a, b in zip(flux(outer, head), flux(star, head)):
                assert close(a, b, rtol=1e-11, atol=1e-12 * (abs(a) + abs(b) + outer.p + star.p))
        else:
            # Isentropic, with the Riemann invariant of the other family constant across the fan.
            sign = -1.0 if outer is sol.left else 1.0
            assert close(outer.p / outer.rho ** g, star.p / star.rho ** g)
            inv = [s.u - sign * 2.0 / (g - 1.0) * math.sqrt(g * s.p / s.rho) for s in (outer, star)]
            assert close(inv[0], inv[1], atol=1e-12 * (abs(outer.u) + math.sqrt(g * outer.p / outer.rho)))
            c_star = math.sqrt(g * star.p / star.rho)
            assert close(head, outer.u + sign * math.sqrt(g * outer.p / outer.rho))
            assert close(tail, sol.u_star + sign * c_star)
    # Wave fronts are ordered left to right.
    pos = sol.wave_positions()
    assert pos == sorted(pos)


@pytest.mark.parametrize("name", NAMES)
def test_waves_of_non_negligible_strength_stay_in_the_domain(name):
    sol = riemann.load(name)
    a, b = sol.domain
    hl, tl, contact, tr, hr = sol.wave_positions()
    if abs(sol.p_star / sol.left.p - 1.0) > 1e-5:
        assert a < hl
    if abs(sol.p_star / sol.right.p - 1.0) > 1e-5:
        assert hr < b
    if abs(sol.rho_star_left / sol.rho_star_right - 1.0) > 1e-5:
        assert a < contact < b


@pytest.mark.parametrize("name", NAMES)
def test_cell_averages_conserve_mass_momentum_and_energy(name):
    # Over an interval that holds every wave, the integral of each conserved variable changes only
    # by the boundary fluxes of the constant end states: int q(t) = int q(0) + t (F(q_L) - F(q_R)).
    sol = riemann.load(name)
    g = sol.gamma
    pos = sol.wave_positions()
    a = min(pos[0], sol.domain[0]) - 0.1
    b = max(pos[-1], sol.domain[1]) + 0.1
    edges = [a + (b - a) * i / 397 for i in range(398)]
    avg = sol.cell_averages(edges)
    dx = (b - a) / 397

    def cons(s):
        return (s.rho, s.rho * s.u, s.p / (g - 1.0) + 0.5 * s.rho * s.u ** 2)

    def flux(s):
        q = cons(s)
        return (q[1], q[1] * s.u + s.p, (q[2] + s.p) * s.u)

    for i, key in enumerate(riemann.CONSERVED):
        initial = (sol.x0 - a) * cons(sol.left)[i] + (b - sol.x0) * cons(sol.right)[i]
        expected = initial + sol.t * (flux(sol.left)[i] - flux(sol.right)[i])
        total = sum(avg[key]) * dx
        scale = (b - a) * max(abs(c) for c in cons(sol.left) + cons(sol.right))
        assert abs(total - expected) <= 1e-12 * scale, (key, total, expected)


def test_cell_averages_of_constant_regions_and_point_values():
    sol = riemann.load("sod")
    # Cells left of the rarefaction head and right of the shock hold the initial states exactly.
    avg = sol.cell_averages([0.0, 0.1, 0.2, 0.9, 1.0])
    assert avg["rho"][0] == avg["rho"][1] == 1.0
    assert avg["rho"][3] == 0.125 and avg["p"][3] == 0.1
    # A cell inside the star region on the right of the contact.
    avg = sol.cell_averages([0.7, 0.72])
    assert close(avg["rho"][0], sol.rho_star_right) and close(avg["u"][0], sol.u_star)
    # The point values at t = 0 are the initial condition.
    init = sol.sample([0.25, 0.75], t=0.0)
    assert init["rho"] == [1.0, 0.125] and init["p"] == [1.0, 0.1]


def test_published_star_states():
    # Toro, Table 4.2 (p*, u*) and the Sod star pressure, to the digits published.
    for name, p_star, u_star in (("toro-1", 0.30313, 0.92745), ("toro-2", 0.00189, 0.0),
                                 ("toro-3", 460.894, 19.5975), ("toro-4", 46.0950, -6.19633),
                                 ("toro-5", 1691.64, 8.68975), ("sod", 0.30313, 0.92745)):
        sol = riemann.load(name)
        assert abs(sol.p_star - p_star) <= 1e-5 * abs(p_star) + 1e-5, name
        assert abs(sol.u_star - u_star) <= 1e-5 * abs(u_star) + 1e-5, name


def test_l1_error_is_zero_for_the_exact_averages_and_first_order_for_a_shifted_shock():
    sol = riemann.load("sod")
    edges = sol.uniform_edges(200)
    exact = sol.cell_averages(edges)["rho"]
    assert sol.l1_error("rho", exact, edges) == 0.0
    shifted = sol.cell_averages(edges, t=sol.t * 1.01)["rho"]
    err = sol.l1_error("rho", shifted, edges)
    assert 0.0 < err < 0.01
    with pytest.raises(ValueError):
        sol.l1_error("rho", exact[:-1], edges)


def test_load_errors_name_the_problem(tmp_path):
    with pytest.raises(RiemannDataError, match="no reference data 'nope'"):
        riemann.load("nope")
    bad = tmp_path / "bad.csv"
    bad.write_text("# name = bad\nx,rho\n0.5,1.0\n")
    with pytest.raises(RiemannDataError, match="malformed"):
        riemann.load(bad)


def test_command_line(tmp_path, capsys):
    assert riemann.main(["list"]) == 0
    assert "sod" in capsys.readouterr().out
    assert riemann.main(["show", "toro-3"]) == 0
    assert "p_star" in capsys.readouterr().out
    out = tmp_path / "sod.csv"
    assert riemann.main(["sample", "sod", "--cells", "50", "--average", "-o", str(out)]) == 0
    lines = out.read_text().splitlines()
    assert lines[0] == "x,rho,u,p,e,m,E" and len(lines) == 51
    assert riemann.main(["show", "nope"]) == 1
