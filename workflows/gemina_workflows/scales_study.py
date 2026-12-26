"""Iterations and accuracy of the implicit solvers with and without the ``scales`` block.

Usage::

    python -m gemina_workflows.scales_study --out runs/scales-study --jobs 4
    python -m gemina_workflows.scales_study --out runs/scales-study --only galewsky --solvers newton

Every case is a short run of an example configuration in SI units. It runs once with a tight tolerance as the
reference, and then with every solver and tolerance, with and without its ``scales``. A solver's tolerance is relative
(``atol: 0``), so that both runs stop by the same rule; ``default`` keeps GEMINA's default tolerances.

The iterations alone do not compare two runs whose stopping tests weigh the variables differently, so each line also
gives the error of the final state: per variable the norm of its difference from the reference over the norm of the
reference's change during the run, and of these the largest.

``results.yaml`` in the output directory holds the numbers, and ``table.md`` the table of the user guide.
"""

from __future__ import annotations

import argparse
import concurrent.futures
import copy
import re
import subprocess
from pathlib import Path

import h5py
import numpy as np

from .common import dump_yaml, find_gemina_run, load_yaml

REPO = Path(__file__).resolve().parents[2]

STEPS = 10
CASES = {
    "double-vortex-lp": "shallow-water/double-vortex-ec",
    "double-vortex": "shallow-water/double-vortex-curl-form-scaled",
    "double-vortex-moist": "shallow-water/double-vortex-moist-curl-form-scaled",
    "galewsky": "shallow-water/galewsky-curl-form-scaled",
    "water-shock-tube": "compressible-euler/riemann-water-shock-tube-scaled",
    "damped-cavity": "maxwell/damped-cavity-scaled",
}
SCALES = {"double-vortex-lp": {"length": 5.0e6, "depth": 750.0, "buoyancy": 9.80616}}  # of an example without them
# The exact linearization of the curl form is dense: a step of sdirk2 takes half a minute on these meshes.
NO_SDIRK2 = {"double-vortex", "double-vortex-moist", "galewsky"}
# The solvers of the energy-conserving step, and Newton's method of the diagonally implicit sdirk2. Newton's method of
# the energy-conserving step takes the derivative along a direction by differences: `newton-ds` with another increment.
SOLVERS = {
    "newton": ("energy-conserving", {"solver": "newton"}, ""),
    "newton-ds": ("energy-conserving", {"solver": "newton"}, "-mat_mffd_type ds"),
    "picard": ("energy-conserving", {"solver": "picard"}, ""),
    "sdirk2": ("sdirk2", {}, ""),
}
# The reference of a method: the scaled run with the tightest tolerance that its round-off allows.
TIGHT = {"rtol": 1e-13, "atol": 1e-14}
REFERENCES = {"energy-conserving": ("newton-ds", TIGHT), "sdirk2": ("sdirk2", TIGHT)}
REFERENCE_OF_CASE = {("water-shock-tube", "energy-conserving"): ("picard", {"rtol": 1e-12, "atol": 0.0})}
TOLERANCES = ["default", 1e-6, 1e-9, 1e-12]


def base_config(case: str) -> dict:
    """The first steps of @p case, with its scales."""
    config = load_yaml(REPO / "configs" / f"{CASES[case]}.yaml")
    config.setdefault("scales", SCALES.get(case))
    if case == "double-vortex-lp":
        # With upwind transport the implicit step has several solutions, and solvers find different ones.
        config["model"]["poisson_brackets"][0]["transport"] = {"reconstruction": "centered"}
    config["timestepping"].pop("final_time", None)
    config["timestepping"]["num_steps"] = STEPS
    return config


def solvers_of(case: str, solvers: list[str]) -> list[str]:
    """Those of @p solvers that run @p case."""
    return [s for s in solvers if s != "sdirk2" or case not in NO_SDIRK2]


def variant(config: dict, solver: str, tolerance: dict, scaled: bool, out: Path) -> dict:
    """@p config with one solver, tolerance and output directory."""
    c = copy.deepcopy(config)
    if not scaled:
        del c["scales"]
    time = c["timestepping"]
    if time["method"] == "split":
        time = next(g for g in time["split"]["groups"] if g["method"] == "energy-conserving")
    method, keys, options = SOLVERS[solver]
    block = time.pop("energy-conserving")
    time["method"] = method
    if method != "energy-conserving":
        block = {}
    for key in ("rtol", "atol", "solver"):
        block.pop(key, None)
    time[method] = {**block, **keys, **tolerance, "max_iterations": 200}
    c["output"] = {"directory": str(out), "stats_every": 1}
    if solver.startswith("newton"):
        c["petsc"] = {"options": f"-ec_ksp_converged_reason {options}".strip()}
    return c


def run(gemina_run: str, config: dict, out: Path) -> dict:
    """Run @p config; the iterations per step, or why it stopped."""
    out.mkdir(parents=True, exist_ok=True)
    path = out / "config.yaml"
    dump_yaml(config, path)
    done = subprocess.run([gemina_run, str(path)], capture_output=True, text=True, check=False)
    text = done.stdout + done.stderr
    (out / "log.txt").write_text(text)
    result: dict = {}
    if done.returncode != 0:
        reason = re.search(r"(DIVERGED_\w+)", text)
        if reason is None and "did not converge" not in text:
            raise SystemExit(f"{path}: {text.strip().splitlines()[-1]}")
        with h5py.File(out / "statistics.h5") as f:
            steps = int(f["statistics/step"][-1])
        return {"failed": reason.group(1) if reason else "maximum of iterations", "steps": steps}
    with h5py.File(out / "statistics.h5") as f:
        stats = f["statistics"]
        name = next(k for k in stats if k.endswith(("solver_iterations", "nonlinear_iterations")))
        result["iterations"] = float(np.mean(stats[name][1:]))
        for name in stats:
            if name.endswith("linear_iterations") and not name.endswith("nonlinear_iterations"):
                result["linear"] = float(np.mean(stats[name][1:]))
        steps = int(f["statistics/step"][-1])
    linear = [int(n) for n in re.findall(r"solve converged due to \w+ iterations (\d+)", text)]
    linear += [int(n) for n in re.findall(r"solve did not converge due to \w+ iterations (\d+)", text)]
    if linear:
        result["linear"] = sum(linear) / steps
    return result


def fields(out: Path) -> dict[str, tuple[np.ndarray, np.ndarray]]:
    """The first and the last state in fields.h5, per variable."""
    states = {}
    with h5py.File(out / "fields.h5") as f:
        for name, group in f["forms"].items():
            parts = [d for k, d in group.items() if k != "time"]
            states[name] = tuple(np.concatenate([np.ravel(d[i]) for d in parts]) for i in (0, -1))
    return states


def errors(out: Path, reference: Path) -> dict[str, float]:
    """||x - reference|| / ||reference - its start|| per variable that changes."""
    a, b = fields(out), fields(reference)
    result = {}
    for name, (start, end) in b.items():
        change = float(np.linalg.norm(end - start))
        if change > 0:
            result[name] = float(np.linalg.norm(a[name][1] - end)) / change
    return result


def table(results: list[dict]) -> str:
    """The results as a Markdown table."""

    def cell(r: dict | None) -> tuple[str, str]:
        if r is None:
            return "", ""
        if "failed" in r:
            return f"fails in step {r['steps'] + 1}", ""
        its = f"{r['iterations']:.1f}" + (f" ({r['linear']:.0f})" if "linear" in r else "")
        return its, f"{max(r['errors'].values()):.0e}"

    keyed = {(r["case"], r["solver"], str(r["tolerance"]), r["scaled"]): r for r in results}
    lines = ["| Run | Solver | `rtol` | Iterations, SI | Error, SI | Iterations, scaled | Error, scaled |",
             "|---|---|---|---|---|---|---|"]
    for case, solver, tolerance in dict.fromkeys(k[:3] for k in keyed):
        si, scaled = (cell(keyed.get((case, solver, tolerance, s))) for s in (False, True))
        lines.append(f"| {case} | {solver} | {tolerance} | {si[0]} | {si[1]} | {scaled[0]} | {scaled[1]} |")
    return "\n".join(lines) + "\n"


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--out", type=Path, required=True, help="output directory")
    parser.add_argument("--only", nargs="*", default=list(CASES), choices=list(CASES), help="cases to run")
    parser.add_argument("--solvers", nargs="*", default=list(SOLVERS), choices=list(SOLVERS))
    parser.add_argument("--jobs", type=int, default=2, help="runs at the same time")
    parser.add_argument("--gemina-run", help="the gemina-run executable")
    args = parser.parse_args(argv)
    gemina_run = str(find_gemina_run(args.gemina_run))
    out = args.out.resolve()

    # The references first: they also compile the kernels that the other runs share.
    references = {}
    for case in args.only:
        for method in dict.fromkeys(SOLVERS[solver][0] for solver in solvers_of(case, args.solvers)):
            solver, tolerance = REFERENCE_OF_CASE.get((case, method), REFERENCES[method])
            where = out / case / f"reference-{method}"
            references[case, method] = (variant(base_config(case), solver, tolerance, True, where), where)
    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        for (_, where), r in zip(references.values(), pool.map(lambda j: run(gemina_run, *j), references.values())):
            if "failed" in r:
                raise SystemExit(f"the reference {where} failed: {r['failed']}")

    results = [{"case": case, "solver": solver, "tolerance": tolerance, "scaled": scaled}
               for case in args.only for solver in solvers_of(case, args.solvers)
               for tolerance in TOLERANCES for scaled in (False, True)]

    def one(r: dict) -> None:
        where = out / r["case"] / f"{r['solver']}-{r['tolerance']}-{'scaled' if r['scaled'] else 'si'}"
        tolerance = {} if r["tolerance"] == "default" else {"rtol": r["tolerance"], "atol": 0.0}
        r.update(run(gemina_run, variant(base_config(r["case"]), r["solver"], tolerance, r["scaled"], where), where))
        if "failed" not in r:
            r["errors"] = errors(where, references[r["case"], SOLVERS[r["solver"]][0]][1])

    with concurrent.futures.ThreadPoolExecutor(args.jobs) as pool:
        list(pool.map(one, results))
    dump_yaml(results, out / "results.yaml")
    text = table(results)
    (out / "table.md").write_text(text)
    print(text)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
