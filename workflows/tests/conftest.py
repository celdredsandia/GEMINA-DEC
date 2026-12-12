import os
import stat
import sys
import textwrap
from pathlib import Path

import pytest

ROOT = Path(__file__).resolve().parents[2]
# Kokkos/OpenMP threads per rank: one, so parallel runs do not oversubscribe the machine.
os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OMP_PROC_BIND", "false")
sys.path.insert(0, str(ROOT / "workflows"))

FAKE = r'''#!{python}
"""Stand-in for gemina-run: validates by reading YAML, 'runs' by writing outputs."""
import sys, yaml, os
args = sys.argv[1:]
cfg_path = args[0]
cfg = yaml.safe_load(open(cfg_path))
if cfg.get("fail"):
    print("gemina-run: forced failure", file=sys.stderr); sys.exit(1)
if "--validate" in args:
    ts = cfg.get("timestepping", {{}})
    if (ts.get("dt") is None) == (ts.get("cfl") is None):
        print("timestepping: give exactly one of dt and cfl", file=sys.stderr); sys.exit(2)
    sys.exit(0)
out = args[args.index("--output-dir") + 1]
os.makedirs(out, exist_ok=True)
n = cfg["mesh"]["cells"][0]
with open(os.path.join(out, "statistics.csv"), "w") as f:
    f.write("step,time,mass_q,error_q\n0,0,1.0,0\n10,1,1.0,%r\n" % (1.0 / n ** 2))
with open(os.path.join(out, "run-metadata.yaml"), "w") as f:
    yaml.safe_dump({{"status": "completed", "mpi_ranks": 1, "wall_seconds": 0.1,
                    "declib_git_hash": "0123456789abcdef0123456789abcdef01234567"}}, f)
'''


@pytest.fixture
def fake_gemina_run(tmp_path):
    path = tmp_path / "fake-gemina-run"
    path.write_text(FAKE.format(python=sys.executable))
    path.chmod(path.stat().st_mode | stat.S_IXUSR)
    return str(path)


@pytest.fixture
def template(tmp_path):
    p = tmp_path / "template.yaml"
    p.write_text(textwrap.dedent("""\
        mesh: {dim: 2, cells: [16, 16], lengths: [1.0, 1.0], periodic: true}
        model:
          type: prescribed-advection
          transport: {reconstruction: upwind}
        timestepping: {method: ssprk3, cfl: 0.4, final_time: 1.0}
        output: {stats_every: 1}
        """))
    return p


@pytest.fixture
def real_gemina_run():
    exe = os.environ.get("GEMINA_RUN") or str(ROOT / "build" / "gemina-run")
    if not (Path(exe).is_file() and os.access(exe, os.X_OK)):
        pytest.skip("gemina-run is not built (set GEMINA_RUN)")
    return exe
