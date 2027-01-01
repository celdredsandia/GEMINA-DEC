# Shallow water: accuracy of the fourth- and second-order brackets on a steady vortex

A steady thermal vortex with the radius 2 to t = 10, in the curl form (`cf`) and the Lie–Poisson form (`lp`) with centered transport,
without a bracket and with each order at `strength` 1/256. The fourth-order bracket keeps the second order of the
transport, and its own error shrinks faster. The second-order bracket is a diffusion proportional to the cell
width, so the error becomes first order.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.origin` | `[-4, -4]` |
| `mesh.lengths` | `[8, 8]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `1` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.edge` | `centered` (only where it applies) |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.coriolis_edge` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weno_upwind` | `smooth` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.half_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `ratio-of-means` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `centered` (default, only where it applies) |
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
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `model.entropy.type` | `shallow-water` |
| `model.entropy.g` | `1` |
| `model.entropy.family` | `ideal-gas-like` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.metric_brackets` | `[]` (only where it applies) |
| `initial-conditions.name` | `thermal-vortex` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | `10` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default) |
| `model.metric_brackets[0].type` | swept: `fourth-order-regularization`, `second-order-regularization` |
| `model.metric_brackets[0].variable` | `entropy` (default, only where it applies) |
| `model.metric_brackets[0].strength` | `0.00390625` (only where it applies) |
| `model.metric_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.metric_brackets[0].limiter` | `relaxed` (default, only where it applies) |
| `model.metric_brackets[0].velocity_strength` | `0.00390625` (default, only where it applies) |

## Results

![accuracy of the fourth- and second-order brackets on a steady vortex](tswe-regularization-accuracy.png)


**cf-none**

| cells | `error_S` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 6.599e-04 | – | 5.800e-04 | – |
| 64 | 1.602e-04 | 2.04 | 1.470e-04 | 1.98 |
| 128 | 4.028e-05 | 1.99 | 3.607e-05 | 2.03 |

`error_S`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.8) ✓

**cf-fourth**

| cells | `error_S` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.078e-03 | – | 5.503e-04 | – |
| 64 | 2.243e-04 | 2.26 | 1.497e-04 | 1.88 |
| 128 | 4.766e-05 | 2.23 | 3.686e-05 | 2.02 |

`error_S`: last observed order 2.23 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.02 (expected ≥ 1.8) ✓

**cf-second**

| cells | `error_S` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.409e-03 | – | 5.238e-04 | – |
| 64 | 6.667e-04 | 1.08 | 1.658e-04 | 1.66 |
| 128 | 3.215e-04 | 1.05 | 5.378e-05 | 1.62 |

`error_S`: last observed order 1.05 (expected ≥ 0.9) ✓

**lp-none**

| cells | `error_S` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.231e-03 | – | 8.672e-04 | – |
| 64 | 3.158e-04 | 1.96 | 2.171e-04 | 2.00 |
| 128 | 8.002e-05 | 1.98 | 5.306e-05 | 2.03 |

`error_S`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.8) ✓

**lp-fourth**

| cells | `error_S` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.352e-03 | – | 7.282e-04 | – |
| 64 | 3.411e-04 | 1.99 | 2.120e-04 | 1.78 |
| 128 | 8.351e-05 | 2.03 | 5.305e-05 | 2.00 |

`error_S`: last observed order 2.03 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.00 (expected ≥ 1.8) ✓

**lp-second**

| cells | `error_S` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.793e-03 | – | 7.130e-04 | – |
| 64 | 7.675e-04 | 1.22 | 1.997e-04 | 1.84 |
| 128 | 3.545e-04 | 1.11 | 5.313e-05 | 1.91 |

`error_S`: last observed order 1.11 (expected ≥ 0.9) ✓

Data: [tswe-regularization-accuracy.csv](tswe-regularization-accuracy.csv); sweep spec `workflows/verification/tswe-regularization-accuracy.yaml`.
