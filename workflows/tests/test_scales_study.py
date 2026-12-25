from pathlib import Path

import pytest

from gemina_workflows import scales_study


@pytest.mark.parametrize("case", scales_study.CASES)
def test_a_variant_changes_only_the_solver_and_the_scales(case):
    config = scales_study.base_config(case)
    assert config["scales"] and config["timestepping"]["num_steps"] == scales_study.STEPS
    tight = {"rtol": 1e-9, "atol": 0.0}
    for solver in scales_study.solvers_of(case, list(scales_study.SOLVERS)):
        scaled, si = (scales_study.variant(config, solver, tight, s, Path("out")) for s in (True, False))
        assert "scales" not in si and scaled.pop("scales") == config["scales"]
        assert si == scaled
        assert si["model"] == config["model"] and si["mesh"] == config["mesh"]


def test_the_curl_form_does_not_run_sdirk2():
    assert scales_study.solvers_of("galewsky", ["newton", "sdirk2"]) == ["newton"]
    assert scales_study.solvers_of("damped-cavity", ["newton", "sdirk2"]) == ["newton", "sdirk2"]


def test_table_pairs_the_runs():
    r = {"case": "a", "solver": "newton", "tolerance": 1e-9}
    si = {**r, "scaled": False, "failed": "DIVERGED_MAX_IT", "steps": 2}
    scaled = {**r, "scaled": True, "iterations": 2.0, "linear": 15.2, "errors": {"h": 1e-12, "v": 3e-11}}
    text = scales_study.table([si, scaled])
    assert text.splitlines()[-1] == "| a | newton | 1e-09 | fails in step 3 |  | 2.0 (15) | 3e-11 |"
