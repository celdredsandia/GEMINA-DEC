# Shallow water: the curl form with open faces

The curl form with `inflow` faces on both grid mappings, against four exact solutions: a steady sine jet in
thermal geostrophic balance through a channel with open ends (`jet`, one day), the same with a uniform flow, which is
not zero at the walls (`westerly`), and a disc of 20% higher buoyancy at uniform pressure that leaves the box
(`leaves`) or enters it (`enters`) with a uniform flow, the exterior state being the moving solution. With
`twisted-on-primal` every case is second order. With `straight-on-primal` the mass cells beside a face are halves, whose
values do not sit where the scheme uses them: the velocity is first order where the disc leaves, and in the
corners where the uniform flow along the walls meets the open ends; its errors there at 64 cells are 20 and 190
times larger. Values are relative L2 errors.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[16, 16]`, `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | swept: `[2.0016e7, 2.0016e7]`, `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.boundaries.default` | `slip-wall` (only where it applies) |
| `mesh.boundaries.x-low` | `inflow` (only where it applies) |
| `mesh.boundaries.x-high` | `inflow` (only where it applies) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | `0.00010313` (only where it applies) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | swept: `zonal-flow`, `buoyancy-patch` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | swept: `0.5`, `0.8` |
| `timestepping.final_time` | swept: `86400`, `4.0e4` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default.type` | `inflow` (only where it applies) |
| `mesh.boundaries.default.moving` | `true` (only where it applies) |

## Solutions

![the curl form with open faces](tswe-open-solution-1.png)

Final S/h, h (t = 40000); the exact S/h and the error (run minus exact).

## Results

![the curl form with open faces](tswe-open.png)


**jet-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 8.155e-03 | – | 3.831e-04 | – |
| 32 | 2.094e-03 | 1.96 | 9.207e-05 | 2.06 |
| 64 | 5.278e-04 | 1.99 | 2.259e-05 | 2.03 |

`error_v`: last observed order 1.99 (expected ≥ 1.6) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.6) ✓

**jet-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.174e-02 | – | 3.344e-04 | – |
| 32 | 2.581e-03 | 2.19 | 7.345e-05 | 2.19 |
| 64 | 5.905e-04 | 2.13 | 1.795e-05 | 2.03 |

`error_v`: last observed order 2.13 (expected ≥ 1.7) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.7) ✓

**westerly-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.389e-03 | – | 1.537e-04 | – |
| 32 | 1.101e-03 | 1.62 | 3.831e-05 | 2.00 |
| 64 | 2.856e-04 | 1.95 | 9.166e-06 | 2.06 |

`error_v`: last observed order 1.95 (expected ≥ 1.6) ✓

`error_h`: last observed order 2.06 (expected ≥ 1.6) ✓

**westerly-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 2.561e-01 | – | 6.550e-03 | – |
| 32 | 1.237e-01 | 1.05 | 2.167e-03 | 1.60 |
| 64 | 5.392e-02 | 1.20 | 6.763e-04 | 1.68 |

`error_v`: last observed order 1.20 (expected ≥ 0.8) ✓

`error_h`: last observed order 1.68 (expected ≥ 0.8) ✓

**leaves-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.096e-04 | – | 2.601e-03 | – |
| 32 | 3.190e-05 | 1.78 | 7.922e-04 | 1.72 |
| 64 | 8.413e-06 | 1.92 | 2.073e-04 | 1.93 |

`error_v`: last observed order 1.92 (expected ≥ 1.6) ✓

`error_h`: last observed order 1.93 (expected ≥ 1.6) ✓

**leaves-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 9.455e-04 | – | 2.888e-03 | – |
| 32 | 4.090e-04 | 1.21 | 8.762e-04 | 1.72 |
| 64 | 1.924e-04 | 1.09 | 2.496e-04 | 1.81 |

`error_v`: last observed order 1.09 (expected ≥ 0.9) ✓

`error_h`: last observed order 1.81 (expected ≥ 0.9) ✓

**enters-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 8.038e-05 | – | 2.500e-03 | – |
| 32 | 2.175e-05 | 1.89 | 7.953e-04 | 1.65 |
| 64 | 5.603e-06 | 1.96 | 2.117e-04 | 1.91 |

`error_v`: last observed order 1.96 (expected ≥ 1.6) ✓

`error_h`: last observed order 1.91 (expected ≥ 1.6) ✓

**enters-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.272e-05 | – | 2.796e-03 | – |
| 32 | 9.183e-06 | 1.83 | 9.578e-04 | 1.55 |
| 64 | 2.336e-06 | 1.97 | 3.181e-04 | 1.59 |

`error_v`: last observed order 1.97 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.59 (expected ≥ 1.3) ✓

Data: [tswe-open.csv](tswe-open.csv); sweep spec `workflows/verification/tswe-open.yaml`.
