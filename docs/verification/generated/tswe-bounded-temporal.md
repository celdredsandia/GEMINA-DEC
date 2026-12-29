# Shallow water: temporal order of the bounded energy-conserving step

The double vortex (32^2 cells, 6 hours) with a smooth tracer and `local` bounds on S and the tracer, with 48 to
192 steps, compared with the same method at 768 steps. Three sweeps, four sweeps and the converged step are
second order in both forms, with the same errors. The limiter (`-none`: without it) acts at the extrema of S
and of the tracer, where its factors switch from step to step; this shows in the potential vorticity
of the curl form, whose order is 1.8 with and 2.1 without it.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[32, 32]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default, only where it applies) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default, only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
| `model.poisson_brackets[0].step_limiter.default.bounds` | swept: `local`, `none` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `model.variables.tracers[0].name` | `q` |
| `model.variables.tracers[0].degree` | `2` (default) |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | `energy-conserving` |
| `timestepping.num_steps` | swept: `48`, `96`, `192`, `768` |
| `timestepping.dt` | swept: `450`, `225`, `112.5`, `28.125` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.solver` | `sweeps` |
| `timestepping.energy-conserving.sweeps` | swept: `3`, `4`, `converged` |
| `timestepping.energy-conserving.stages` | `1` (default) |
| `timestepping.energy-conserving.nodes` | `gauss` (default) |
| `timestepping.energy-conserving.quadrature_points` | swept: `auto`, `4` |
| `timestepping.energy-conserving.anderson` | `0` (default) |
| `timestepping.energy-conserving.rtol` | swept: `1e-10`, `1e-13` |
| `timestepping.energy-conserving.atol` | swept: `1e-14`, `1e-30` |
| `timestepping.energy-conserving.max_iterations` | `50` (default) |
| `timestepping.energy-conserving.forcings` | `none` (default) |
| `model.poisson_brackets[0].step_limiter.equilibrium` | `cap` (default) |

## Results

![temporal order of the bounded energy-conserving step](tswe-bounded-temporal.png)


**curl-3-sweeps** (reference: the finest run, dt = 28.125)

| dt | `S` | order | `h` | order | `potential_vorticity` | order | `q` | order | `relative_vorticity` | order | `v` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 1.156e-04 | – | 1.156e-04 | – | 1.824e-05 | – | 1.049e-04 | – | 3.589e-04 | – | 1.817e-03 | – |
| 225 | 2.852e-05 | 2.02 | 2.859e-05 | 2.02 | 4.425e-06 | 2.04 | 2.720e-05 | 1.95 | 8.670e-05 | 2.05 | 4.534e-04 | 2.00 |
| 112.5 | 6.764e-06 | 2.08 | 6.803e-06 | 2.07 | 1.229e-06 | 1.85 | 6.820e-06 | 2.00 | 2.049e-05 | 2.08 | 1.085e-04 | 2.06 |

`S`: last observed order 2.08 (expected ≥ 1.9) ✓

`h`: last observed order 2.07 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 1.85 (expected ≥ 1.7) ✓

`q`: last observed order 2.00 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.08 (expected ≥ 1.9) ✓

`v`: last observed order 2.06 (expected ≥ 1.9) ✓

**curl-3-sweeps-none** (reference: the finest run, dt = 28.125)

| dt | `S` | order | `h` | order | `potential_vorticity` | order | `q` | order | `relative_vorticity` | order | `v` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 1.155e-04 | – | 1.155e-04 | – | 1.760e-05 | – | 1.034e-04 | – | 3.588e-04 | – | 1.817e-03 | – |
| 225 | 2.845e-05 | 2.02 | 2.847e-05 | 2.02 | 3.252e-06 | 2.44 | 2.545e-05 | 2.02 | 8.617e-05 | 2.06 | 4.532e-04 | 2.00 |
| 112.5 | 6.735e-06 | 2.08 | 6.739e-06 | 2.08 | 7.484e-07 | 2.12 | 6.021e-06 | 2.08 | 2.023e-05 | 2.09 | 1.083e-04 | 2.06 |

`S`: last observed order 2.08 (expected ≥ 1.9) ✓

`h`: last observed order 2.08 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 2.12 (expected ≥ 1.9) ✓

`q`: last observed order 2.08 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.09 (expected ≥ 1.9) ✓

`v`: last observed order 2.06 (expected ≥ 1.9) ✓

**curl-4-sweeps** (reference: the finest run, dt = 28.125)

| dt | `S` | order | `h` | order | `potential_vorticity` | order | `q` | order | `relative_vorticity` | order | `v` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 1.183e-04 | – | 1.184e-04 | – | 1.249e-05 | – | 1.083e-04 | – | 3.524e-04 | – | 1.915e-03 | – |
| 225 | 2.845e-05 | 2.06 | 2.853e-05 | 2.05 | 4.112e-06 | 1.60 | 2.713e-05 | 2.00 | 8.515e-05 | 2.05 | 4.621e-04 | 2.05 |
| 112.5 | 6.735e-06 | 2.08 | 6.774e-06 | 2.07 | 1.215e-06 | 1.76 | 6.788e-06 | 2.00 | 2.027e-05 | 2.07 | 1.094e-04 | 2.08 |

`S`: last observed order 2.08 (expected ≥ 1.9) ✓

`h`: last observed order 2.07 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 1.76 (expected ≥ 1.7) ✓

`q`: last observed order 2.00 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.07 (expected ≥ 1.9) ✓

`v`: last observed order 2.08 (expected ≥ 1.9) ✓

**curl-converged** (reference: the finest run, dt = 28.125)

| dt | `S` | order | `h` | order | `potential_vorticity` | order | `q` | order | `relative_vorticity` | order | `v` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 1.127e-04 | – | 1.128e-04 | – | 1.225e-05 | – | 1.025e-04 | – | 3.372e-04 | – | 1.831e-03 | – |
| 225 | 2.809e-05 | 2.00 | 2.817e-05 | 2.00 | 4.099e-06 | 1.58 | 2.678e-05 | 1.94 | 8.420e-05 | 2.00 | 4.568e-04 | 2.00 |
| 112.5 | 6.713e-06 | 2.07 | 6.751e-06 | 2.06 | 1.214e-06 | 1.76 | 6.768e-06 | 1.98 | 2.021e-05 | 2.06 | 1.091e-04 | 2.07 |

`S`: last observed order 2.07 (expected ≥ 1.9) ✓

`h`: last observed order 2.06 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 1.76 (expected ≥ 1.7) ✓

`q`: last observed order 1.98 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.06 (expected ≥ 1.9) ✓

`v`: last observed order 2.07 (expected ≥ 1.9) ✓

**lie-poisson-3-sweeps** (reference: the finest run, dt = 28.125)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `q` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 9.907e-05 | – | 9.875e-05 | – | 1.796e-03 | – | 9.707e-05 | – | 1.161e-04 | – | 4.204e-04 | – |
| 225 | 2.439e-05 | 2.02 | 2.432e-05 | 2.02 | 4.426e-04 | 2.02 | 2.322e-05 | 2.06 | 2.726e-05 | 2.09 | 1.041e-04 | 2.01 |
| 112.5 | 5.799e-06 | 2.07 | 5.782e-06 | 2.07 | 1.051e-04 | 2.07 | 5.483e-06 | 2.08 | 6.427e-06 | 2.08 | 2.490e-05 | 2.06 |

`S`: last observed order 2.07 (expected ≥ 1.9) ✓

`h`: last observed order 2.07 (expected ≥ 1.9) ✓

`m`: last observed order 2.07 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 2.08 (expected ≥ 1.9) ✓

`q`: last observed order 2.08 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.06 (expected ≥ 1.9) ✓

**lie-poisson-converged** (reference: the finest run, dt = 28.125)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `q` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 9.777e-05 | – | 9.748e-05 | – | 1.768e-03 | – | 9.156e-05 | – | 1.085e-04 | – | 4.201e-04 | – |
| 225 | 2.430e-05 | 2.01 | 2.423e-05 | 2.01 | 4.391e-04 | 2.01 | 2.289e-05 | 2.00 | 2.704e-05 | 2.00 | 1.050e-04 | 2.00 |
| 112.5 | 5.795e-06 | 2.07 | 5.778e-06 | 2.07 | 1.047e-04 | 2.07 | 5.468e-06 | 2.07 | 6.435e-06 | 2.07 | 2.508e-05 | 2.07 |

`S`: last observed order 2.07 (expected ≥ 1.9) ✓

`h`: last observed order 2.07 (expected ≥ 1.9) ✓

`m`: last observed order 2.07 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 2.07 (expected ≥ 1.9) ✓

`q`: last observed order 2.07 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.07 (expected ≥ 1.9) ✓

Data: [tswe-bounded-temporal.csv](tswe-bounded-temporal.csv); sweep spec `workflows/verification/tswe-bounded-temporal.yaml`.
