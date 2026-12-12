# Maxwell: current-driven fields

Fields driven by a prescribed current sheet (quasi-1D, N x 4 x 4 cells): `current-sheet` radiates
two plane waves into vacuum (Yee scheme at cfl 0.5), `skin-effect` oscillates inside a conductor
(sigma > 0, energy-conserving method with the forcing at the stages, `forcings: midpoint`), so
the fields decay over the skin depth. The exact solutions sum the Fourier modes of the sheet with
the modal Duhamel integral.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[64, 4, 4]`, `[128, 4, 4]`, `[256, 4, 4]` |
| `mesh.lengths` | `[4, 0.0625, 0.0625]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.forcings[0].type` | `current` |
| `model.forcings[0].amplitude` | `1` |
| `model.forcings[0].direction` | `[0, 0, 1]` |
| `model.forcings[0].profile.shape` | `gaussian` |
| `model.forcings[0].profile.center` | `[2, 0.03125, 0.03125]` |
| `model.forcings[0].profile.widths` | swept: `[0.05, 0, 0]`, `[0.02, 0, 0]` |
| `model.forcings[0].profile.background` | `0` (default) |
| `model.forcings[0].profile.amplitude` | `1` (default) |
| `model.forcings[0].time.shape` | swept: `gaussian-pulse`, `sine` |
| `model.forcings[0].time.center` | `0.3` (only where it applies) |
| `model.forcings[0].time.width` | `0.1` (only where it applies) |
| `model.forcings[0].time.frequency` | `4` (only where it applies) |
| `model.forcings[0].time.ramp` | `0.25` (only where it applies) |
| `model.forcings[0].time.phase` | `0` (default, only where it applies) |
| `initial-conditions.name` | `current-driven` |
| `timestepping.method` | swept: `yee`, `energy-conserving` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | `1.5` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.yee.order` | `2` (default, only where it applies) |
| `timestepping.yee.half_steps` | `""` (default, only where it applies) |
| `model.metric_brackets[0].type` | `dissipative-em` (only where it applies) |
| `model.metric_brackets[0].coefficients` | `hat` (only where it applies) |
| `model.metric_brackets[0].conductivity` | `8` (only where it applies) |
| `model.metric_brackets[0].heat_conduction` | `0` (default, only where it applies) |
| `model.metric_brackets[0].magnetization_relaxation` | `0` (default, only where it applies) |
| `model.metric_brackets[0].polarization_relaxation` | `0` (default, only where it applies) |
| `model.metric_brackets[0].thermoelectric` | `0` (default, only where it applies) |
| `model.hamiltonian.internal_energy.heat_capacity` | `1` (only where it applies) |
| `model.hamiltonian.internal_energy.reference_temperature` | `1` (only where it applies) |
| `model.entropy.type` | `total-entropy` (only where it applies) |
| `model.entropy.variable` | `s` (default, only where it applies) |
| `timestepping.energy-conserving.stages` | `2` (only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `6` (only where it applies) |
| `timestepping.energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.energy-conserving.forcings` | `midpoint` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |

## Solutions

![current-driven fields](maxwell-sources-solution-1.png)

Final D, B (t = 1.5) along x through the middle of the box: the component with the largest values, as a density (cochain value over its edge length or face area), every resolution; dashed black: the exact solution of the finest run.

## Results

![current-driven fields](maxwell-sources.png)


**current-sheet**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 64 | 4.142e-01 | – | 3.941e-01 | – |
| 128 | 1.259e-01 | 1.72 | 1.024e-01 | 1.94 |
| 256 | 2.575e-02 | 2.29 | 2.248e-02 | 2.19 |

`error_D`: last observed order 2.29 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.19 (expected ≥ 1.8) ✓

**skin-effect**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 64 | 8.314e-01 | – | 1.019e+00 | – |
| 128 | 1.618e-01 | 2.36 | 1.536e-01 | 2.73 |
| 256 | 3.651e-02 | 2.15 | 3.558e-02 | 2.11 |

`error_D`: last observed order 2.15 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.11 (expected ≥ 1.8) ✓

Data: [maxwell-sources.csv](maxwell-sources.csv); sweep spec `workflows/verification/maxwell-sources.yaml`.
