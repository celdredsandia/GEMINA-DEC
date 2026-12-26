# Shallow water: edge values of the Coriolis term in curl form

The vorticity term of the curl form is the sum of one for ζ/h, whose edge values are `vorticity.edge`, and one
for f/h, whose edge values are centred of the order in `vorticity.coriolis_edge`. The jet in a channel of the
wall study, on both grid mappings (`-straight`), where the Coriolis force balances the pressure gradient: with WENO5
values of ζ/h the error is that of f/h. Fourth-order values of f/h (`weno5-centered4`) make the error in v
3 to 4 times smaller at 64 cells. `weno5-combined` upwinds f/h together with ζ/h. In this
smooth jet it is more accurate than second-order values of f/h, but for the coarsest grid with `-straight`.
Values are relative L2 errors.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[16, 16]`, `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | `[2.8306e7, 1.0008e7]` |
| `mesh.periodic` | `[true, false]` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | `0.00010313` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `zonal-flow` |
| `timestepping.method` | `rk4` |
| `timestepping.dt` | swept: `1200`, `600`, `300` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `model.poisson_brackets[0].vorticity.edge` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.coriolis_edge` | swept: `centered`, `centered4`, `combined` |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weno_upwind` | `smooth` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.half_cells` | `corrected` (default, only where it applies) |

## Results

![edge values of the Coriolis term in curl form](tswe-coriolis.png)


**centered**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.005e-04 | – | 4.971e-05 | – |
| 32 | 7.844e-05 | 1.94 | 8.654e-06 | 2.52 |
| 64 | 2.005e-05 | 1.97 | 1.916e-06 | 2.18 |

`error_v`: last observed order 1.97 (expected ≥ 1.7) ✓

`error_h`: last observed order 2.18 (expected ≥ 1.7) ✓

**weno5**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.003e-04 | – | 4.983e-05 | – |
| 32 | 7.844e-05 | 1.94 | 8.677e-06 | 2.52 |
| 64 | 2.005e-05 | 1.97 | 1.920e-06 | 2.18 |

`error_v`: last observed order 1.97 (expected ≥ 1.7) ✓

`error_h`: last observed order 2.18 (expected ≥ 1.7) ✓

**weno5-centered4**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.514e-04 | – | 3.900e-05 | – |
| 32 | 3.158e-05 | 2.26 | 5.780e-06 | 2.75 |
| 64 | 6.906e-06 | 2.19 | 1.211e-06 | 2.25 |

`error_v`: last observed order 2.19 (expected ≥ 1.7) ✓

`error_h`: last observed order 2.25 (expected ≥ 1.7) ✓

**weno5-combined**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 9.937e-05 | – | 2.604e-05 | – |
| 32 | 2.296e-05 | 2.11 | 3.791e-06 | 2.78 |
| 64 | 5.727e-06 | 2.00 | 7.800e-07 | 2.28 |

`error_v`: last observed order 2.00 (expected ≥ 1.7) ✓

`error_h`: last observed order 2.28 (expected ≥ 1.7) ✓

**centered-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.236e-04 | – | 1.937e-05 | – |
| 32 | 8.183e-05 | 1.98 | 4.887e-06 | 1.99 |
| 64 | 2.061e-05 | 1.99 | 1.235e-06 | 1.98 |

`error_v`: last observed order 1.99 (expected ≥ 1.7) ✓

`error_h`: last observed order 1.98 (expected ≥ 1.7) ✓

**weno5-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.238e-04 | – | 1.939e-05 | – |
| 32 | 8.184e-05 | 1.98 | 4.888e-06 | 1.99 |
| 64 | 2.061e-05 | 1.99 | 1.235e-06 | 1.98 |

`error_v`: last observed order 1.99 (expected ≥ 1.7) ✓

`error_h`: last observed order 1.98 (expected ≥ 1.7) ✓

**weno5-centered4-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 7.327e-05 | – | 5.003e-06 | – |
| 32 | 2.202e-05 | 1.73 | 1.324e-06 | 1.92 |
| 64 | 5.779e-06 | 1.93 | 3.433e-07 | 1.95 |

`error_v`: last observed order 1.93 (expected ≥ 1.7) ✓

`error_h`: last observed order 1.95 (expected ≥ 1.7) ✓

**weno5-combined-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 4.478e-04 | – | 8.724e-05 | – |
| 32 | 6.654e-05 | 2.75 | 1.524e-05 | 2.52 |
| 64 | 1.071e-05 | 2.64 | 3.078e-06 | 2.31 |

`error_v`: last observed order 2.64 (expected ≥ 1.7) ✓

`error_h`: last observed order 2.31 (expected ≥ 1.7) ✓

Data: [tswe-coriolis.csv](tswe-coriolis.csv); sweep spec `workflows/verification/tswe-coriolis.yaml`.
