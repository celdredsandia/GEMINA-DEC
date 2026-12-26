# Shallow water: the curl form next to walls

The curl form with slip walls on both grid mappings, against three exact solutions: a uniform jet
in thermal geostrophic balance in a channel (one day), a coastal Kelvin wave (12 hours) and a
steady geostrophic gyre in a closed basin (one day), the last two at an amplitude of 1e-4 of
the depth, so that the linear solution holds. With `twisted-on-primal` walls the velocity along
the walls is the variable `v_wall`, and every case converges at second order. With
`straight-on-primal` walls (`-straight`) the mass cells beside a wall are halves. The two steady flows are
second order with the errors of the other mapping. The Kelvin wave, whose flow converges at the wall, has
order 1.5 in v and at 64 cells 12 times the error. `-compatible` leaves out the correction of the vorticity term
next to the half cells (`half_cells: compatible`): the errors in v of the steady flows are 20 to 90 times larger
and that of the Kelvin wave is half as large. Values are relative L2 errors.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[16, 16]`, `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | swept: `[2.8306e7, 1.0008e7]`, `[5.0e6, 5.0e6]` |
| `mesh.periodic` | swept: `[true, false]`, `false` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | swept: `0.00010313`, `0.0001` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | swept: `zonal-flow`, `kelvin-wave`, `geostrophic-gyre` |
| `timestepping.method` | `rk4` |
| `timestepping.dt` | swept: `1200`, `600`, `300` |
| `timestepping.final_time` | swept: `86400`, `43200` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `model.poisson_brackets[0].vorticity.half_cells` | `compatible` (only where it applies) |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.edge` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weno_upwind` | `smooth` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default, only where it applies) |

## Solutions

![the curl form next to walls](tswe-walls-solution-1.png)

Final h (t = 86400); the exact h and the error (run minus exact).

## Results

![the curl form next to walls](tswe-walls.png)


**jet-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.005e-04 | – | 4.971e-05 | – |
| 32 | 7.844e-05 | 1.94 | 8.654e-06 | 2.52 |
| 64 | 2.005e-05 | 1.97 | 1.916e-06 | 2.18 |

`error_v`: last observed order 1.97 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.18 (expected ≥ 1.8) ✓

**jet-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.236e-04 | – | 1.937e-05 | – |
| 32 | 8.183e-05 | 1.98 | 4.887e-06 | 1.99 |
| 64 | 2.061e-05 | 1.99 | 1.235e-06 | 1.98 |

`error_v`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

**kelvin-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.139e-02 | – | 6.184e-07 | – |
| 32 | 7.809e-03 | 2.01 | 1.570e-07 | 1.98 |
| 64 | 1.963e-03 | 1.99 | 3.969e-08 | 1.98 |

`error_v`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

**kelvin-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.720e-01 | – | 2.532e-06 | – |
| 32 | 6.824e-02 | 1.33 | 8.837e-07 | 1.52 |
| 64 | 2.453e-02 | 1.48 | 2.541e-07 | 1.80 |

`error_v`: last observed order 1.48 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.80 (expected ≥ 1.3) ✓

**gyre-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.825e-03 | – | 1.516e-07 | – |
| 32 | 1.009e-03 | 1.92 | 3.935e-08 | 1.95 |
| 64 | 2.659e-04 | 1.92 | 1.036e-08 | 1.93 |

`error_v`: last observed order 1.92 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.93 (expected ≥ 1.8) ✓

**gyre-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.544e-03 | – | 2.172e-07 | – |
| 32 | 9.535e-04 | 1.89 | 3.955e-08 | 2.46 |
| 64 | 2.615e-04 | 1.87 | 1.018e-08 | 1.96 |

`error_v`: last observed order 1.87 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.96 (expected ≥ 1.8) ✓

**jet-compatible**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.956e-02 | – | 4.144e-03 | – |
| 32 | 5.832e-03 | 1.75 | 1.727e-03 | 1.26 |
| 64 | 1.820e-03 | 1.68 | 5.324e-04 | 1.70 |

`error_v`: last observed order 1.68 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.70 (expected ≥ 1.3) ✓

**kelvin-compatible**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.312e-01 | – | 3.021e-06 | – |
| 32 | 4.096e-02 | 1.68 | 1.029e-06 | 1.55 |
| 64 | 1.252e-02 | 1.71 | 3.286e-07 | 1.65 |

`error_v`: last observed order 1.71 (expected ≥ 1.5) ✓

`error_h`: last observed order 1.65 (expected ≥ 1.5) ✓

**gyre-compatible**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 4.149e-02 | – | 2.737e-06 | – |
| 32 | 1.562e-02 | 1.41 | 8.789e-07 | 1.64 |
| 64 | 5.611e-03 | 1.48 | 2.864e-07 | 1.62 |

`error_v`: last observed order 1.48 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.62 (expected ≥ 1.3) ✓

Data: [tswe-walls.csv](tswe-walls.csv); sweep spec `workflows/verification/tswe-walls.yaml`.
