# Shallow water: the curl form against the Lie–Poisson form

Both forms with centred edge values on three exact solutions: the steady thermal jet (12 hours),
geostrophic adjustment (12 hours) and a jet along slip walls (one day), the curl form on both grid
mappings. Both forms are second order without walls, and on a periodic grid the two mappings of the curl
form give the same errors. The curl form's errors are 2.3 times smaller on the jet and 3.4 times smaller in the
adjustment: its gradients and divergences span one cell where those of the Lie–Poisson form span
two. Along walls both are second order, the curl form on both mappings, and the Lie–Poisson form,
whose Coriolis and pressure forces cancel there, has an error 30 times smaller at 128 cells. Values are relative L2 errors.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | swept: `[2.8306e7, 2.0016e7]`, `[1.0e7, 1.0e7]`, `[2.8306e7, 1.0008e7]` |
| `mesh.periodic` | swept: `true`, `[true, false]` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | swept: `0.00010313`, `0.0001` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | swept: `zonal-flow`, `geostrophic-adjustment` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `–` (only where it applies) |
| `timestepping.final_time` | swept: `43200`, `86400` |
| `timestepping.dt` | swept: `600`, `300`, `150` |
| `timestepping.adaptive` | `false` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` (only where it applies) |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default, only where it applies) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default, only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |

## Solutions

Solution figure `maps` could not be drawn: maps: columns must be a positive number, and needs a single image per run

## Results

![the curl form against the Lie–Poisson form](tswe-models.png)


**jet-curl**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.054e-05 | – | 3.064e-05 | – |
| 64 | 7.426e-06 | 2.04 | 7.449e-06 | 2.04 |
| 128 | 1.844e-06 | 2.01 | 1.849e-06 | 2.01 |

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.01 (expected ≥ 1.8) ✓

**jet-curl-straight**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.054e-05 | – | 3.064e-05 | – |
| 64 | 7.426e-06 | 2.04 | 7.449e-06 | 2.04 |
| 128 | 1.844e-06 | 2.01 | 1.849e-06 | 2.01 |

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.01 (expected ≥ 1.8) ✓

**jet-lie-poisson**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 7.076e-05 | – | 7.098e-05 | – |
| 64 | 1.691e-05 | 2.07 | 1.695e-05 | 2.07 |
| 128 | 4.179e-06 | 2.02 | 4.188e-06 | 2.02 |

`error_h`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.02 (expected ≥ 1.8) ✓

**adjustment-curl**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 1.148e-04 | – | 1.148e-04 | – |
| 64 | 2.947e-05 | 1.96 | 2.947e-05 | 1.96 |
| 128 | 7.015e-06 | 2.07 | 7.015e-06 | 2.07 |

`error_h`: last observed order 2.07 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.07 (expected ≥ 1.8) ✓

**adjustment-curl-straight**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 1.148e-04 | – | 1.148e-04 | – |
| 64 | 2.947e-05 | 1.96 | 2.947e-05 | 1.96 |
| 128 | 7.015e-06 | 2.07 | 7.015e-06 | 2.07 |

`error_h`: last observed order 2.07 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.07 (expected ≥ 1.8) ✓

**adjustment-lie-poisson**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.122e-04 | – | 3.122e-04 | – |
| 64 | 9.538e-05 | 1.71 | 9.538e-05 | 1.71 |
| 128 | 2.368e-05 | 2.01 | 2.368e-05 | 2.01 |

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.01 (expected ≥ 1.8) ✓

**channel-curl**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 8.654e-06 | – | 8.806e-06 | – |
| 64 | 1.916e-06 | 2.18 | 1.951e-06 | 2.17 |
| 128 | 4.092e-07 | 2.23 | 4.160e-07 | 2.23 |

`error_h`: last observed order 2.23 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.23 (expected ≥ 1.8) ✓

**channel-curl-straight**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 4.887e-06 | – | 4.937e-06 | – |
| 64 | 1.235e-06 | 1.98 | 1.249e-06 | 1.98 |
| 128 | 3.109e-07 | 1.99 | 3.145e-07 | 1.99 |

`error_h`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.99 (expected ≥ 1.8) ✓

**channel-lie-poisson**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 2.095e-07 | – | 2.129e-07 | – |
| 64 | 5.194e-08 | 2.01 | 5.285e-08 | 2.01 |
| 128 | 1.296e-08 | 2.00 | 1.319e-08 | 2.00 |

`error_h`: last observed order 2.00 (expected ≥ 1.7) ✓

`error_S`: last observed order 2.00 (expected ≥ 1.7) ✓

Data: [tswe-models.csv](tswe-models.csv); sweep spec `workflows/verification/tswe-models.yaml`.
