# Shallow water: temporal order of the integrators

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
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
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
| `timestepping.ssprk3.close_energy` | `none` (default, only where it applies) |
| `timestepping.ssprk43.close_energy` | `none` (default, only where it applies) |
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

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 8.744e-05 | – | 8.659e-05 | – | 1.453e-03 | – | 9.416e-05 | – | 3.870e-04 | – |
| 450 | 1.116e-05 | 2.97 | 1.106e-05 | 2.97 | 1.863e-04 | 2.96 | 1.249e-05 | 2.91 | 4.908e-05 | 2.98 |
| 225 | 1.379e-06 | 3.02 | 1.366e-06 | 3.02 | 2.310e-05 | 3.01 | 1.562e-06 | 3.00 | 6.034e-06 | 3.02 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

`potential_vorticity`: last observed order 3.00 (expected ≥ 2.8) ✓

`relative_vorticity`: last observed order 3.02 (expected ≥ 2.8) ✓

**ssprk43** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 4.451e-05 | – | 4.408e-05 | – | 7.407e-04 | – | 4.896e-05 | – | 1.964e-04 | – |
| 450 | 5.595e-06 | 2.99 | 5.543e-06 | 2.99 | 9.357e-05 | 2.98 | 6.306e-06 | 2.96 | 2.455e-05 | 3.00 |
| 225 | 6.894e-07 | 3.02 | 6.831e-07 | 3.02 | 1.157e-05 | 3.02 | 7.832e-07 | 3.01 | 3.013e-06 | 3.03 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.02 (expected ≥ 2.8) ✓

`potential_vorticity`: last observed order 3.01 (expected ≥ 2.8) ✓

`relative_vorticity`: last observed order 3.03 (expected ≥ 2.8) ✓

**rk4** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 8.194e-06 | – | 8.148e-06 | – | 1.493e-04 | – | 9.933e-06 | – | 3.821e-05 | – |
| 450 | 5.155e-07 | 3.99 | 5.127e-07 | 3.99 | 9.336e-06 | 4.00 | 6.117e-07 | 4.02 | 2.457e-06 | 3.96 |
| 225 | 3.219e-08 | 4.00 | 3.201e-08 | 4.00 | 5.804e-07 | 4.01 | 3.800e-08 | 4.01 | 1.552e-07 | 3.99 |

`S`: last observed order 4.00 (expected ≥ 3.8) ✓

`h`: last observed order 4.00 (expected ≥ 3.8) ✓

`m`: last observed order 4.01 (expected ≥ 3.8) ✓

`potential_vorticity`: last observed order 4.01 (expected ≥ 3.8) ✓

`relative_vorticity`: last observed order 3.99 (expected ≥ 3.8) ✓

**kinnmark-gray-s4-p3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 8.435e-06 | – | 8.385e-06 | – | 1.534e-04 | – | 1.123e-05 | – | 4.076e-05 | – |
| 450 | 6.131e-07 | 3.78 | 6.090e-07 | 3.78 | 1.103e-05 | 3.80 | 1.112e-06 | 3.34 | 3.848e-06 | 3.41 |
| 225 | 9.201e-08 | 2.74 | 9.108e-08 | 2.74 | 1.589e-06 | 2.80 | 2.100e-07 | 2.40 | 7.395e-07 | 2.38 |

`S`: last observed order 2.74 (expected ≥ 1.9) ✓

`h`: last observed order 2.74 (expected ≥ 1.9) ✓

`m`: last observed order 2.80 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 2.40 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.38 (expected ≥ 1.9) ✓

**kinnmark-gray-s5-p3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 2.099e-05 | – | 2.078e-05 | – | 3.475e-04 | – | 2.298e-05 | – | 9.446e-05 | – |
| 450 | 2.843e-06 | 2.88 | 2.813e-06 | 2.88 | 4.711e-05 | 2.88 | 3.290e-06 | 2.80 | 1.299e-05 | 2.86 |
| 225 | 3.902e-07 | 2.87 | 3.859e-07 | 2.87 | 6.463e-06 | 2.87 | 4.810e-07 | 2.77 | 1.865e-06 | 2.80 |

`S`: last observed order 2.87 (expected ≥ 1.9) ✓

`h`: last observed order 2.87 (expected ≥ 1.9) ✓

`m`: last observed order 2.87 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 2.77 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.80 (expected ≥ 1.9) ✓

**kinnmark-gray-s3-n3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 8.768e-05 | – | 8.684e-05 | – | 1.457e-03 | – | 9.470e-05 | – | 3.886e-04 | – |
| 450 | 1.119e-05 | 2.97 | 1.108e-05 | 2.97 | 1.868e-04 | 2.96 | 1.255e-05 | 2.92 | 4.924e-05 | 2.98 |
| 225 | 1.381e-06 | 3.02 | 1.369e-06 | 3.02 | 2.315e-05 | 3.01 | 1.568e-06 | 3.00 | 6.051e-06 | 3.02 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

`potential_vorticity`: last observed order 3.00 (expected ≥ 2.8) ✓

`relative_vorticity`: last observed order 3.02 (expected ≥ 2.8) ✓

**kinnmark-gray-s5-n3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 1.738e-05 | – | 1.721e-05 | – | 2.892e-04 | – | 1.880e-05 | – | 7.690e-05 | – |
| 450 | 2.231e-06 | 2.96 | 2.210e-06 | 2.96 | 3.732e-05 | 2.95 | 2.505e-06 | 2.91 | 9.815e-06 | 2.97 |
| 225 | 2.765e-07 | 3.01 | 2.740e-07 | 3.01 | 4.644e-06 | 3.01 | 3.142e-07 | 2.99 | 1.211e-06 | 3.02 |

`S`: last observed order 3.01 (expected ≥ 2.8) ✓

`h`: last observed order 3.01 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

`potential_vorticity`: last observed order 2.99 (expected ≥ 2.8) ✓

`relative_vorticity`: last observed order 3.02 (expected ≥ 2.8) ✓

**energy-conserving-s1** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 3.726e-04 | – | 3.711e-04 | – | 6.732e-03 | – | 3.328e-04 | – | 1.542e-03 | – |
| 450 | 9.441e-05 | 1.98 | 9.404e-05 | 1.98 | 1.699e-03 | 1.99 | 8.495e-05 | 1.97 | 3.989e-04 | 1.95 |
| 225 | 2.262e-05 | 2.06 | 2.253e-05 | 2.06 | 4.068e-04 | 2.06 | 2.041e-05 | 2.06 | 9.607e-05 | 2.05 |

`S`: last observed order 2.06 (expected ≥ 1.9) ✓

`h`: last observed order 2.06 (expected ≥ 1.9) ✓

`m`: last observed order 2.06 (expected ≥ 1.9) ✓

`potential_vorticity`: last observed order 2.06 (expected ≥ 1.9) ✓

`relative_vorticity`: last observed order 2.05 (expected ≥ 1.9) ✓

**energy-conserving-s2** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order | `potential_vorticity` | order | `relative_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|
| 900 | 1.358e-06 | – | 1.350e-06 | – | 2.440e-05 | – | 1.607e-06 | – | 6.621e-06 | – |
| 450 | 8.588e-08 | 3.98 | 8.539e-08 | 3.98 | 1.543e-06 | 3.98 | 1.019e-07 | 3.98 | 4.193e-07 | 3.98 |
| 225 | 5.364e-09 | 4.00 | 5.333e-09 | 4.00 | 9.635e-08 | 4.00 | 6.367e-09 | 4.00 | 2.620e-08 | 4.00 |

`S`: last observed order 4.00 (expected ≥ 3.8) ✓

`h`: last observed order 4.00 (expected ≥ 3.8) ✓

`m`: last observed order 4.00 (expected ≥ 3.8) ✓

`potential_vorticity`: last observed order 4.00 (expected ≥ 3.8) ✓

`relative_vorticity`: last observed order 4.00 (expected ≥ 3.8) ✓

Data: [tswe-temporal.csv](tswe-temporal.csv); sweep spec `workflows/verification/tswe-temporal.yaml`.
