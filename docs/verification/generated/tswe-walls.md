# Shallow water: the curl form next to walls

The curl form with slip walls on both grid mappings, against three exact solutions: a uniform jet
in thermal geostrophic balance in a channel (one day), a coastal Kelvin wave (12 hours) and a
steady geostrophic gyre in a closed basin (one day), the last two at an amplitude of 1e-4 of
the depth, so that the linear solution holds. With `twisted-on-primal` walls the velocity along
the walls is the variable `v_wall`, and every case converges at second order. With
`straight-on-primal` walls the mass cells beside a wall are halves whose mean depth sits a
quarter of a cell inside, while the pressure acts at the wall: the scheme is inconsistent for a
depth gradient normal to the wall, the errors at 64 cells are 5 to 45 times larger in v (up to
140 times in h) and the order is 1.5 to 1.8. Values are relative L2 errors.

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
| 16 | 9.686e-03 | – | 2.077e-03 | – |
| 32 | 2.894e-03 | 1.74 | 8.644e-04 | 1.26 |
| 64 | 9.055e-04 | 1.68 | 2.662e-04 | 1.70 |

`error_v`: last observed order 1.68 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.70 (expected ≥ 1.3) ✓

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
| 16 | 1.201e-01 | – | 2.295e-06 | – |
| 32 | 3.522e-02 | 1.77 | 7.353e-07 | 1.64 |
| 64 | 9.768e-03 | 1.85 | 2.162e-07 | 1.77 |

`error_v`: last observed order 1.85 (expected ≥ 1.5) ✓

`error_h`: last observed order 1.77 (expected ≥ 1.5) ✓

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
| 16 | 2.185e-02 | – | 1.389e-06 | – |
| 32 | 8.020e-03 | 1.45 | 4.437e-07 | 1.65 |
| 64 | 2.846e-03 | 1.49 | 1.441e-07 | 1.62 |

`error_v`: last observed order 1.49 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.62 (expected ≥ 1.3) ✓

Data: [tswe-walls.csv](tswe-walls.csv); sweep spec `workflows/verification/tswe-walls.yaml`.
