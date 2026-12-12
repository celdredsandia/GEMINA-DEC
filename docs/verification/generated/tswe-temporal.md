# Lie–Poisson shallow water: temporal order of the integrators

The double vortex (32^2 cells, centered transport, 6 hours) with 24 to 96 steps, compared with the
same method at 384 steps. The low-storage Kinnmark–Gray methods (`-pP`) are second order on
nonlinear problems (their third order holds for linear ones only); the near-optimal ones (`-n3`)
are third order on nonlinear problems too.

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
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | swept: `ssprk3`, `ssprk43`, `rk4`, `kinnmark-gray-s4-p3`, `kinnmark-gray-s5-p3`, `kinnmark-gray-s3-n3`, `kinnmark-gray-s5-n3`, `energy-conserving` |
| `timestepping.energy-conserving` | `–` (only where it applies) |
| `timestepping.dt` | swept: `900`, `450`, `225`, `56.25` |
| `timestepping.final_time` | `–` |
| `timestepping.num_steps` | swept: `24`, `48`, `96`, `384` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.stages` | swept: `1`, `2` |
| `timestepping.energy-conserving.quadrature_points` | `6` (only where it applies) |
| `timestepping.energy-conserving.rtol` | swept: `1e-13`, `1e-12` |
| `timestepping.energy-conserving.atol` | swept: `1e-30`, `0.001` |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |

## Solutions

![temporal order of the integrators](tswe-temporal-solution-1.png)

Final h, S/h (t = 21600).

## Results

![temporal order of the integrators](tswe-temporal.png)


**ssprk3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 1.020e-04 | – | 1.011e-04 | – | 1.711e-03 | – |
| 450 | 1.299e-05 | 2.97 | 1.288e-05 | 2.97 | 2.193e-04 | 2.96 |
| 225 | 1.603e-06 | 3.02 | 1.590e-06 | 3.02 | 2.721e-05 | 3.01 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

**ssprk43** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 5.187e-05 | – | 5.139e-05 | – | 8.718e-04 | – |
| 450 | 6.510e-06 | 2.99 | 6.453e-06 | 2.99 | 1.102e-04 | 2.98 |
| 225 | 8.016e-07 | 3.02 | 7.947e-07 | 3.02 | 1.362e-05 | 3.02 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.02 (expected ≥ 2.8) ✓

**rk4** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 9.366e-06 | – | 9.319e-06 | – | 1.736e-04 | – |
| 450 | 5.901e-07 | 3.99 | 5.871e-07 | 3.99 | 1.084e-05 | 4.00 |
| 225 | 3.688e-08 | 4.00 | 3.669e-08 | 4.00 | 6.737e-07 | 4.01 |

`S`: last observed order 4.00 (expected ≥ 3.8) ✓

`h`: last observed order 4.00 (expected ≥ 3.8) ✓

`m`: last observed order 4.01 (expected ≥ 3.8) ✓

**kinnmark-gray-s4-p3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 9.667e-06 | – | 9.617e-06 | – | 1.792e-04 | – |
| 450 | 7.245e-07 | 3.74 | 7.202e-07 | 3.74 | 1.332e-05 | 3.75 |
| 225 | 1.164e-07 | 2.64 | 1.154e-07 | 2.64 | 2.060e-06 | 2.69 |

`S`: last observed order 2.64 (expected ≥ 1.9) ✓

`h`: last observed order 2.64 (expected ≥ 1.9) ✓

`m`: last observed order 2.69 (expected ≥ 1.9) ✓

**kinnmark-gray-s5-p3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 2.466e-05 | – | 2.441e-05 | – | 4.120e-04 | – |
| 450 | 3.351e-06 | 2.88 | 3.317e-06 | 2.88 | 5.622e-05 | 2.87 |
| 225 | 4.638e-07 | 2.85 | 4.590e-07 | 2.85 | 7.797e-06 | 2.85 |

`S`: last observed order 2.85 (expected ≥ 1.9) ✓

`h`: last observed order 2.85 (expected ≥ 1.9) ✓

`m`: last observed order 2.85 (expected ≥ 1.9) ✓

**kinnmark-gray-s3-n3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 1.024e-04 | – | 1.014e-04 | – | 1.716e-03 | – |
| 450 | 1.303e-05 | 2.97 | 1.291e-05 | 2.97 | 2.199e-04 | 2.96 |
| 225 | 1.607e-06 | 3.02 | 1.593e-06 | 3.02 | 2.728e-05 | 3.01 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

**kinnmark-gray-s5-n3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 2.029e-05 | – | 2.010e-05 | – | 3.407e-04 | – |
| 450 | 2.599e-06 | 2.96 | 2.576e-06 | 2.96 | 4.398e-05 | 2.95 |
| 225 | 3.218e-07 | 3.01 | 3.190e-07 | 3.01 | 5.476e-06 | 3.01 |

`S`: last observed order 3.01 (expected ≥ 2.8) ✓

`h`: last observed order 3.01 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

**energy-conserving-s1** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 4.381e-04 | – | 4.365e-04 | – | 8.016e-03 | – |
| 450 | 1.110e-04 | 1.98 | 1.106e-04 | 1.98 | 2.022e-03 | 1.99 |
| 225 | 2.659e-05 | 2.06 | 2.649e-05 | 2.06 | 4.838e-04 | 2.06 |

`S`: last observed order 2.06 (expected ≥ 1.9) ✓

`h`: last observed order 2.06 (expected ≥ 1.9) ✓

`m`: last observed order 2.06 (expected ≥ 1.9) ✓

**energy-conserving-s2** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 1.557e-06 | – | 1.549e-06 | – | 2.830e-05 | – |
| 450 | 9.845e-08 | 3.98 | 9.792e-08 | 3.98 | 1.789e-06 | 3.98 |
| 225 | 6.149e-09 | 4.00 | 6.115e-09 | 4.00 | 1.117e-07 | 4.00 |

`S`: last observed order 4.00 (expected ≥ 3.8) ✓

`h`: last observed order 4.00 (expected ≥ 3.8) ✓

`m`: last observed order 4.00 (expected ≥ 3.8) ✓

Data: [tswe-temporal.csv](tswe-temporal.csv); sweep spec `workflows/verification/tswe-temporal.yaml`.
