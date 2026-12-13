# Quickstart

Advect a Gaussian tracer across a doubly periodic square and check that its
mass is conserved:

```bash
mpiexec -n 4 build/gemina-run configs/tracer-advection/tracer-2d.yaml --output-dir runs/quickstart
python3 tools/check_stats.py runs/quickstart --conserved mass_q
```

The run directory holds:

- `statistics.h5`: one entry per recorded step in each column (mass, extrema,
  norms, and the error against the exact solution when the model has one),
- `fields.h5` and `fields.xmf`: the fields, readable by ParaView and by
  `declib.post`,
- `run.yaml`: the fully resolved configuration, rerunnable as it is,
- `run-metadata.yaml`: versions, git hashes, host, ranks, timings and status.

Change any value from the command line with `--set`:

```bash
build/gemina-run configs/tracer-advection/tracer-2d.yaml \
    --set mesh.cells=[64,64] --set model.transport.reconstruction=weno3
```

`gemina-run --validate CONFIG` checks a file without running it, and
`gemina-run --list-components` lists every registered model, initial
condition, integrator and profile shape.
