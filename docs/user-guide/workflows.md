# Parameter sweeps and batch runs

The `gemina_workflows` package (in `workflows/`, needs PyYAML) writes YAML
and launches `gemina-run`; it never imports PETSc.

```bash
cd workflows
python -m gemina_workflows.generate_cfgs examples/tracer-weno-refinement.yaml
python -m gemina_workflows.run_batch ../runs/tracer-weno-refinement/manifest.yaml \
    --backend local-parallel --jobs 4 --ranks 1
python -m gemina_workflows.collect ../runs/tracer-weno-refinement/manifest.yaml -o results.csv
```

## Sweep specs

| Key | Meaning |
|---|---|
| `template` | base config, relative to the spec |
| `sweep_name`, `output_root` | the sweep goes to `output_root/sweep_name/` |
| `run_name_template` | e.g. `"{variant}__{model.transport.reconstruction}__nx-{mesh.cells.0}"`; defaults to the swept keys |
| `variants` | named override sets, one axis |
| `parameters` | dotted key → list or value spec; the Cartesian product |
| `tied_parameter_sets` | a list of override maps, one more axis |
| `refinement_scaling` | `refinement_keys` and `reference_overrides`: `dt` keys are divided by the refinement ratio, `num_steps` and `*_every` keys multiplied by it |
| `fixed` | overrides for every run |
| `exclude` | maps that drop matching runs (`variant` matches the variant name) |

Value specs: `{linspace: [a, b, n]}`, `{logspace: [a, b, n]}` (geometric from
`a` to `b`) and `{random: {low, high, n, seed, distribution: uniform|loguniform}}`.
Dotted keys index lists with integers (`mesh.cells.0`).

Overrides apply in the order fixed, variant, parameters, tied set,
refinement scaling. Every generated config is checked with
`gemina-run --validate` before `manifest.yaml` is written.

## Running

`run_batch` takes a manifest or a list of config files. Options:
`--ranks`, `--mpiexec`, `--mpiexec-args`, `--backend local|local-parallel`,
`--jobs`, `--only NAME`, `--set KEY=VALUE`, `--petsc '...'`, `--dry-run`,
`--skip-existing` (skips runs whose `run-metadata.yaml` says `completed`) and
`--fail-fast`. Each run's output goes to `gemina-run.log` in its directory,
and the batch writes `batch-<time>.yaml` with every command, exit code and
wall time.

`collect` writes one CSV row per run: name, variant, status, the run's
overrides, wall time, ranks, and the last row of its `statistics.csv`.
