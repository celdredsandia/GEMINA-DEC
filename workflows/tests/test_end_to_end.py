"""The example sweep through the real gemina-run (skipped when it is not built)."""
import math
from pathlib import Path

from gemina_workflows.collect import collect
from gemina_workflows.generate_cfgs import generate
from gemina_workflows.run_batch import main as run_batch

EXAMPLE = Path(__file__).resolve().parents[1] / "examples" / "tracer-weno-refinement.yaml"


def test_tracer_refinement_sweep_converges(tmp_path, real_gemina_run):
    manifest = generate(EXAMPLE, output_root=tmp_path, gemina_run=real_gemina_run)
    assert run_batch([str(manifest), "--gemina-run", real_gemina_run, "--backend", "local-parallel",
                      "--jobs", "4", "--quiet"]) == 0
    rows = {r["name"]: r for r in collect(manifest)}
    assert all(r["status"] == "completed" for r in rows.values())
    for rec, expected in [("upwind", 0.6), ("centered", 1.8), ("weno3", 2.0), ("weno5", 4.5)]:
        e32 = float(rows[f"{rec}__nx-32"]["error_q"])
        e64 = float(rows[f"{rec}__nx-64"]["error_q"])
        assert math.log2(e32 / e64) > expected, (rec, e32, e64)
    # Refinement scaling kept every run ending at t = 1.
    for r in rows.values():
        assert r["time"] == "1"
