# Shallow water: edge values of the curl form on a smooth front

A disc of 20% higher buoyancy at uniform pressure $s h^2/2$, carried diagonally once through the
periodic box by a uniform flow without rotation; its edge is a smooth step of width 250 km (4
cells at 64). The exact solution is the moving disc. `error_h` and `error_S` are relative L2
errors. The variants change the edge values: `ratio-of-means` is the centred default for
every quantity, `upwind`, `weno3` and `weno5` take these for the depth and the buoyancy (the
WENO variants for the potential vorticity too), and `lie-weno5` moves the depth and the
buoyancy with WENO5 interior products and their adjoints. The centred values are second order
once the edge is resolved, but at 128 cells WENO5 is 70 times more accurate.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `buoyancy-patch` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `0.8` |
| `timestepping.final_time` | `1.25e5` |
| `timestepping.adaptive` | `false` (default) |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default) |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default) |
| `model.poisson_brackets[0].vorticity.edge` | swept: `centered`, `weno3`, `weno5` |
| `model.poisson_brackets[0].vorticity.weno_upwind` | `smooth` (default) |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default) |
| `model.poisson_brackets[0].transport.scheme` | swept: `trisk`, `lie` |
| `model.poisson_brackets[0].transport.depth` | swept: `centered`, `upwind`, `weno3`, `weno5` |
| `model.poisson_brackets[0].transport.buoyancy` | swept: `ratio-of-means`, `upwind`, `weno3`, `weno5` |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |

## Solutions

![edge values of the curl form on a smooth front](tswe-patch-solution-1.png)

Final S/h, h (t = 125000).

## Results

![edge values of the curl form on a smooth front](tswe-patch.png)


**ratio-of-means**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 8.624e-03 | – | 9.072e-03 | – |
| 64 | 3.980e-03 | 1.12 | 4.182e-03 | 1.12 |
| 128 | 1.316e-03 | 1.60 | 1.383e-03 | 1.60 |

`error_h`: last observed order 1.60 (expected ≥ 1.5) ✓

`error_S`: last observed order 1.60 (expected ≥ 1.5) ✓

**upwind**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 1.857e-02 | – | 1.972e-02 | – |
| 64 | 1.306e-02 | 0.51 | 1.392e-02 | 0.50 |
| 128 | 8.923e-03 | 0.55 | 9.503e-03 | 0.55 |

`error_h`: last observed order 0.55 (expected ≥ 0.4) ✓

`error_S`: last observed order 0.55 (expected ≥ 0.4) ✓

**weno3**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 5.430e-03 | – | 5.778e-03 | – |
| 64 | 1.745e-03 | 1.64 | 1.853e-03 | 1.64 |
| 128 | 3.261e-04 | 2.42 | 3.446e-04 | 2.43 |

`error_h`: last observed order 2.42 (expected ≥ 2) ✓

`error_S`: last observed order 2.43 (expected ≥ 2) ✓

**weno5**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 1.525e-03 | – | 1.616e-03 | – |
| 64 | 1.869e-04 | 3.03 | 1.976e-04 | 3.03 |
| 128 | 1.900e-05 | 3.30 | 2.010e-05 | 3.30 |

`error_h`: last observed order 3.30 (expected ≥ 2.8) ✓

`error_S`: last observed order 3.30 (expected ≥ 2.8) ✓

**lie-weno5**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 1.504e-03 | – | 1.587e-03 | – |
| 64 | 2.128e-04 | 2.82 | 2.247e-04 | 2.82 |
| 128 | 1.851e-05 | 3.52 | 1.959e-05 | 3.52 |

`error_h`: last observed order 3.52 (expected ≥ 2.8) ✓

`error_S`: last observed order 3.52 (expected ≥ 2.8) ✓

Data: [tswe-patch.csv](tswe-patch.csv); sweep spec `workflows/verification/tswe-patch.yaml`.
