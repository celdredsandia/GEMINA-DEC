# Maxwell: time integration of dissipative problems

Problems whose reference is the exact solution of the semi-discrete equations, so the error is
the time integrator's alone: charge relaxation in a conductor, a damped and a driven-damped
cavity mode (8^3 cells), a uniform current in a conductor, and an overdamped plane wave at the
discrete wavenumber. The fourth-order energy-conserving method (two stages) runs to t = 1 with
dt = 0.04, 0.02 and 0.01; the forcing joins the stages (`forcings: midpoint`).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[8, 8, 8]`, `[16, 4, 4]` |
| `mesh.lengths` | swept: `[1, 1, 1]`, `[1, 0.25, 0.25]` |
| `mesh.periodic` | swept: `true`, `false` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.metric_brackets[0].type` | `dissipative-em` |
| `model.metric_brackets[0].coefficients` | `hat` |
| `model.metric_brackets[0].conductivity` | swept: `10`, `0.5`, `2`, `50` |
| `model.metric_brackets[0].heat_conduction` | `0` (default) |
| `model.metric_brackets[0].magnetization_relaxation` | swept: `0`, `0.01` |
| `model.metric_brackets[0].polarization_relaxation` | swept: `0`, `0.01` |
| `model.metric_brackets[0].thermoelectric` | `0` (default) |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.internal_energy.heat_capacity` | `1` |
| `model.hamiltonian.internal_energy.reference_temperature` | `1` |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | swept: `electrostatic`, `cavity-mode`, `current-driven`, `plane-wave` |
| `timestepping.method` | `energy-conserving` |
| `timestepping.dt` | swept: `0.04`, `0.02`, `0.01` |
| `timestepping.final_time` | `1` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.stages` | `2` |
| `timestepping.energy-conserving.quadrature_points` | `6` |
| `timestepping.energy-conserving.rtol` | `1e-13` |
| `timestepping.energy-conserving.nodes` | `gauss` (default) |
| `timestepping.energy-conserving.solver` | `newton` (default) |
| `timestepping.energy-conserving.atol` | `1e-14` (default) |
| `timestepping.energy-conserving.max_iterations` | `50` (default) |
| `timestepping.energy-conserving.forcings` | swept: `none`, `midpoint` |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |
| `model.forcings[0].type` | `current` (only where it applies) |
| `model.forcings[0].amplitude` | `1` (only where it applies) |
| `model.forcings[0].direction` | `[0, 0, 1]` (only where it applies) |
| `model.forcings[0].profile.shape` | `sine` (only where it applies) |
| `model.forcings[0].profile.wavenumbers` | `[0.5, 0.5, 0]` (only where it applies) |
| `model.forcings[0].profile.phase` | `0` (default, only where it applies) |
| `model.forcings[0].profile.background` | `0` (default, only where it applies) |
| `model.forcings[0].profile.amplitude` | `1` (default, only where it applies) |
| `model.forcings[0].time.shape` | `sine` (only where it applies) |
| `model.forcings[0].time.frequency` | `0.707107` (only where it applies) |
| `model.forcings[0].time.phase` | `0` (default, only where it applies) |
| `model.forcings[0].time.ramp` | `0` (default, only where it applies) |

## Solutions

![time integration of dissipative problems](maxwell-dissipative-temporal-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy (floored at 1e-17).

## Results

![time integration of dissipative problems](maxwell-dissipative-temporal.png)


**charge-relaxation**

| dt | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 0.04 | 3.590e-04 | – | 3.959e-18 | – |
| 0.02 | 2.228e-05 | 4.01 | 1.029e-18 | 1.94 |
| 0.01 | 1.390e-06 | 4.00 | 2.230e-19 | 2.21 |

`error_D`: last observed order 4.00 (expected ≥ 3.8) ✓

**damped-cavity**

| dt | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 0.04 | 2.383e-05 | – | 1.247e-06 | – |
| 0.02 | 1.491e-06 | 4.00 | 7.989e-08 | 3.96 |
| 0.01 | 9.323e-08 | 4.00 | 6.711e-09 | 3.57 |

`error_D`: last observed order 4.00 (expected ≥ 3.8) ✓

`error_B`: last observed order 3.57 (expected ≥ 3.5) ✓

**driven-damped-cavity**

| dt | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 0.04 | 2.709e-06 | – | 4.557e-05 | – |
| 0.02 | 1.696e-07 | 4.00 | 2.853e-06 | 4.00 |
| 0.01 | 1.060e-08 | 4.00 | 1.801e-07 | 3.99 |

`error_D`: last observed order 4.00 (expected ≥ 3.8) ✓

`error_B`: last observed order 3.99 (expected ≥ 3.8) ✓

**uniform-current-conductor**

| dt | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 0.04 | 1.782e-08 | – | 0 | – |
| 0.02 | 1.113e-09 | 4.00 | 0 | – |
| 0.01 | 6.957e-11 | 4.00 | 0 | – |

`error_D`: last observed order 4.00 (expected ≥ 3.8) ✓

**overdamped-plane-wave**

| dt | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 0.04 | 1.108e-09 | – | 1.108e-09 | – |
| 0.02 | 6.926e-11 | 4.00 | 6.926e-11 | 4.00 |
| 0.01 | 4.329e-12 | 4.00 | 4.328e-12 | 4.00 |

`error_D`: last observed order 4.00 (expected ≥ 3.8) ✓

`error_B`: last observed order 4.00 (expected ≥ 3.8) ✓

Data: [maxwell-dissipative-temporal.csv](maxwell-dissipative-temporal.csv); sweep spec `workflows/verification/maxwell-dissipative-temporal.yaml`.
