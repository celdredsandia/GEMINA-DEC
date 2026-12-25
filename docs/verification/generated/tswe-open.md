# Shallow water: the curl form with open faces

The curl form with `inflow` faces on both grid mappings, against five exact solutions: a steady sine jet in
thermal geostrophic balance through a channel with open ends (`jet`, one day), the same with a uniform flow, which is
not zero at the walls (`westerly`), that flow in a box with four open faces, two of them along it (`along`), and a disc of 20% higher buoyancy at uniform pressure that leaves the box
(`leaves`) or enters it (`enters`) with a uniform flow, the exterior state being the moving solution. Every case is second
order on both mappings. The errors at 64 cells differ by less than half, but for the velocity of the disc, a
thousandth of the flow or less: with `straight-on-primal` it is 5 times larger where the disc leaves and 2.6 times smaller
where it enters. Values are relative L2 errors.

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
| `mesh.boundaries.default` | swept: `slip-wall`, `inflow` |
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

`error_v`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.8) ✓

**jet-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.399e-02 | – | 7.162e-04 | – |
| 32 | 2.969e-03 | 2.24 | 8.349e-05 | 3.10 |
| 64 | 7.229e-04 | 2.04 | 2.272e-05 | 1.88 |

`error_v`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.88 (expected ≥ 1.8) ✓

**westerly-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 3.389e-03 | – | 1.537e-04 | – |
| 32 | 1.101e-03 | 1.62 | 3.831e-05 | 2.00 |
| 64 | 2.856e-04 | 1.95 | 9.166e-06 | 2.06 |

`error_v`: last observed order 1.95 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.06 (expected ≥ 1.8) ✓

**westerly-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 8.283e-03 | – | 1.865e-04 | – |
| 32 | 1.912e-03 | 2.12 | 4.138e-05 | 2.17 |
| 64 | 4.084e-04 | 2.23 | 9.652e-06 | 2.10 |

`error_v`: last observed order 2.23 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.10 (expected ≥ 1.8) ✓

**along-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 5.860e-03 | – | 2.997e-04 | – |
| 32 | 1.530e-03 | 1.94 | 6.085e-05 | 2.30 |
| 64 | 3.915e-04 | 1.97 | 1.267e-05 | 2.26 |

`error_v`: last observed order 1.97 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.26 (expected ≥ 1.8) ✓

**along-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 8.795e-03 | – | 1.752e-04 | – |
| 32 | 1.986e-03 | 2.15 | 3.897e-05 | 2.17 |
| 64 | 4.224e-04 | 2.23 | 9.470e-06 | 2.04 |

`error_v`: last observed order 2.23 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.04 (expected ≥ 1.8) ✓

**leaves-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 1.096e-04 | – | 2.601e-03 | – |
| 32 | 3.190e-05 | 1.78 | 7.922e-04 | 1.72 |
| 64 | 8.413e-06 | 1.92 | 2.073e-04 | 1.93 |

`error_v`: last observed order 1.92 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.93 (expected ≥ 1.8) ✓

**leaves-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 6.024e-04 | – | 2.785e-03 | – |
| 32 | 1.619e-04 | 1.90 | 8.259e-04 | 1.75 |
| 64 | 4.133e-05 | 1.97 | 2.144e-04 | 1.95 |

`error_v`: last observed order 1.97 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.95 (expected ≥ 1.8) ✓

**enters-twisted**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 8.038e-05 | – | 2.500e-03 | – |
| 32 | 2.175e-05 | 1.89 | 7.953e-04 | 1.65 |
| 64 | 5.603e-06 | 1.96 | 2.117e-04 | 1.91 |

`error_v`: last observed order 1.96 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.91 (expected ≥ 1.8) ✓

**enters-straight**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 16 | 2.819e-05 | – | 2.600e-03 | – |
| 32 | 8.472e-06 | 1.73 | 8.076e-04 | 1.69 |
| 64 | 2.189e-06 | 1.95 | 2.127e-04 | 1.92 |

`error_v`: last observed order 1.95 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.92 (expected ≥ 1.8) ✓

Data: [tswe-open.csv](tswe-open.csv); sweep spec `workflows/verification/tswe-open.yaml`.
