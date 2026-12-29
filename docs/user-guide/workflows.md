# Parameter sweeps and batch runs

The `gemina_workflows` package (in `workflows/`, needs PyYAML, numpy and
h5py) writes YAML, launches `gemina-run` and reads its output; it never
imports PETSc.

```bash
cd workflows
python -m gemina_workflows.generate_cfgs examples/tracer-weno-refinement.yaml
python -m gemina_workflows.run_batch ../runs/tracer-weno-refinement/manifest.yaml \
    --backend local-parallel --jobs 4 --ranks 1
python -m gemina_workflows.collect ../runs/tracer-weno-refinement/manifest.yaml --csv results.csv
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
| `links` | rules `{when: {key: value, ...}, set: {key: value, ...}}`: in every run whose config has the `when` values (`variant` matches the variant name), set the `set` keys; a value tied to another, such as the grid mapping that hosts a form of either orientation on the primal complex |
| `exclude` | maps that drop matching runs (`variant` matches the variant name) |

Value specs: `{linspace: [a, b, n]}`, `{logspace: [a, b, n]}` (geometric from
`a` to `b`) and `{random: {low, high, n, seed, distribution: uniform|loguniform}}`.
Dotted keys index lists with integers (`mesh.cells.0`).

Overrides apply in the order fixed, variant, parameters, tied set, links,
refinement scaling. A parameter's values may be whole blocks, but a link
keeps the run names short: sweep `initial-conditions.params.q.shape` and
let links add each shape's own keys.

```yaml
links:
  - when: {model.variables.tracers.0.orientation: twisted}
    set: {mesh.grid_mapping: twisted-on-primal}
  - when: {initial-conditions.params.q.shape: cosine-bell}
    set: {initial-conditions.params.q.radius: 0.2}
```
 Every generated config is checked with
`gemina-run --validate` before `manifest.yaml` is written.

## Running

`run_batch` takes a manifest or a list of config files. Options:
`--ranks`, `--mpiexec`, `--mpiexec-args`, `--backend local|local-parallel`,
`--jobs`, `--only NAME`, `--set KEY=VALUE`, `--petsc '...'`, `--dry-run`,
`--skip-existing` (skips runs whose `run-metadata.yaml` says `completed`),
`--skip-failed` (also skips runs whose metadata records a failure) and
`--fail-fast`. Each run's output goes to `gemina-run.log` in its directory,
and the batch writes `batch-<time>.yaml` with every command, exit code and
wall time.

`collect` writes `summary.h5` beside the manifest (`-o` for another path),
with one entry per run in each dataset: `name`, `variant`, `status` and
`output_dir` (strings), `wall_seconds` (NaN where unknown), `mpi_ranks` (-1
where unknown), `params/<dotted key>` (the run's overrides: numbers where
every run's value is a number, otherwise their text) and `final/<column>`
(the last row of the run's `statistics.h5`, NaN where a run lacks the
column). `--csv FILE` also writes the table as CSV (`-` for standard
output), one row per run. `gemina_workflows.collect.read_summary` reads the
file back.

To read one run, `gemina_workflows.statistics` has `read_statistics(run)`
(every column as an array, in the order gemina-run wrote them),
`statistics_rows(run)` and `final_statistics(run)`, for a run directory or
its `statistics.h5`.

## Verification report

`gemina_workflows.report` runs a suite of studies and writes Markdown pages
(see {doc}`../verification/index`). A suite lists sections and studies. Each
study names a sweep spec, its analysis, its text, and optional replacements
of top-level spec keys per level (`variants` given as a list selects a subset
of the spec's variants by name):

```yaml
sections:
  - title: Maxwell
    studies:
      - name: maxwell-spatial
        title: spatial convergence
        sweep: maxwell-spatial.yaml
        text: Markdown shown above the results.
        levels: {full: {tied_parameter_sets: [...]}}
        analysis: {type: convergence, resolution: mesh.cells.0, values: [error_D, error_B], min_order: 1.8}
```

Analyses:

- `convergence`: one table per group of runs (grouped by every swept key
  other than the resolution and by variant), with the values and the observed
  order between successive resolutions, a log-log plot, and a check of the
  last order against `min_order` (a number, or a map from a variant name or
  `key=value` label to a number).
- `self-convergence`: the same, with each run compared with the finest run of
  its group (relative L2 difference of every form's final values), for
  studies without an exact solution, such as temporal orders. For eigen runs
  the values are `spectrum:eigenvalue:i`, the relative difference of eigenvalue
  $i$ from the finest run's, or `spectrum:eigenvalue`, the largest one over all.
  With `agree: {across: model.hodge_star, tolerance: 1.0e-5}` the finest runs
  of groups that differ only in the swept key `across` are compared too, and
  must agree to the tolerance: a scheme can converge to a wrong limit.
- `table`: one row per run, with optional `max` limits per value (a number or
  a map by label) and `figure: rho` for a grid of the final 2D field of a
  compressible Euler run.
- `comparison`: for each entry `{value, at}` of `tables` (`at` a resolution or
  `max`), one table with a row per combination of the swept keys other than
  the variant and the resolution, a column per variant, and a score per row:
  the geometric mean, over the variants where every row ran, of the value
  divided by the best value of its column. Rows are sorted by score.

A study can be left out of a level with `levels: {ci: skip}`: a report at that
level does not run it and keeps its pages and index row from an earlier report.
The comparison of every viscosity coefficient and limiter (3850 runs) is
skipped at `ci`, so CI on `main` keeps the committed pages; it is regenerated
by a manual run of the CI workflow with `report_level: full` and
`report_only: euler-riemann-viscosity`, whose log carries the new pages as a
base64 tar.gz.

Values: a statistics column of the final row (`error_D`), the largest
relative drift of a column over the run (`drift:energy`), its largest
relative decrease between rows (`decrease:entropy`), its smallest or largest
value over the run (`min:min_ratio_q`, `max:max_ratio_q`), and L1 errors of
compressible Euler fields against an exact Riemann solution (`riemann:rho`)
or a smooth exact solution (`exact:rho`). Runs reuse completed results
and failed ones, so a rerun only does new runs; `--retry-failed` runs the
failed ones again. Each study page lists the solver options of its runs and
the solution figures of the study's `solutions` entries (profiles, maps,
slices, histories; see {mod}`gemina_workflows.figures`).
