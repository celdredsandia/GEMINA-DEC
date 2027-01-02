# Shallow water: fourth- and second-order brackets in the curl form on the thermal instability of a vortex

The [fourth- and second-order brackets](../../user-guide/models.md) of thermal shallow water in the curl form with centered edge
values, on the thermal instability of a vortex, 96 x 96 cells to t = 100. `noise_*` is the share of the variance at the grid
scale.

Without a metric bracket the buoyancy breaks up at the grid scale. With either order at `strength` 1/256 and a concave
entropy the instability grows into spiral arms, with no more noise than with WENO5 edge values. The fourth-order
bracket leaves finer arms; the second-order (H1) one also smooths the core of the vortex. At 1/1024 the second-order one is
too weak (`second-entropy-weak`). `second-lie-poisson` is the second-order bracket in the Lie–Poisson form.

With the total of S as the entropy (`fourth-total-of-S`) waves of the buoyancy at uniform depth have no force, and the
buoyancy breaks up.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[96, 96]` |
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
| `model.poisson_brackets[0].vorticity.edge` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.coriolis_edge` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.weno_upwind` | `smooth` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default, only where it applies) |
| `model.poisson_brackets[0].vorticity.half_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].transport.buoyancy` | swept: `ratio-of-means`, `weno5` |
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
| `model.entropy.type` | swept: `shallow-water`, `total-entropy` |
| `model.entropy.g` | `1` (only where it applies) |
| `model.entropy.family` | `ideal-gas-like` (default, only where it applies) |
| `model.entropy.alpha` | `20` (default, only where it applies) |
| `model.entropy.variable` | `S` (only where it applies) |
| `model.metric_brackets` | `[]` (only where it applies) |
| `initial-conditions.name` | `thermal-vortex` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | `100` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default) |
| `model.metric_brackets[0].type` | swept: `fourth-order-regularization`, `second-order-regularization` |
| `model.metric_brackets[0].variable` | swept: `entropy`, `buoyancy` |
| `model.metric_brackets[0].strength` | swept: `0.00390625`, `0.000976562` |
| `model.metric_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.metric_brackets[0].limiter` | `relaxed` (default, only where it applies) |
| `model.metric_brackets[0].velocity_strength` | swept: `0.00390625`, `0.000976562` |

## Solutions

![fourth- and second-order brackets in the curl form on the thermal instability of a vortex](tswe-curl-form-regularization-solution-1.png)

Final S/h (t = 100).

## Results

| Run | `noise_buoyancy` | `noise_h` | `min_buoyancy` | `max_buoyancy` | `kinetic_energy` | `drift:energy` | `drift:mass_h` | `drift:mass_S` |
|---|---|---|---|---|---|---|---|---|
| centered | 1.098e-01 | 2.320e-01 | 6.247e-01 | 1.136e+00 | 4.968e-02 | 1.594e-07 ✓ | 1.492e-13 ✓ | 1.589e-13 |
| weno5 | 9.486e-05 | 4.665e-03 | 6.712e-01 | 1.000e+00 | 4.193e-02 | 1.325e-07 ✓ | 1.465e-13 ✓ | 1.587e-13 |
| fourth-entropy | 4.069e-05 ✓ | 1.601e-03 | 6.715e-01 | 1.000e+00 | 4.204e-02 | 9.330e-08 ✓ | 1.443e-13 ✓ | 3.217e-06 |
| fourth-buoyancy | 3.915e-05 ✓ | 1.594e-03 | 6.687e-01 | 1.000e+00 | 4.205e-02 | 9.337e-08 ✓ | 1.457e-13 ✓ | 3.069e-06 |
| fourth-total-of-S | 1.317e-02 | 9.858e-02 | 5.792e-01 | 1.027e+00 | 4.158e-02 | 8.928e-08 ✓ | 1.494e-13 ✓ | 9.387e-05 |
| second-entropy | 5.306e-05 ✓ | 5.079e-03 | 6.758e-01 | 1.000e+00 | 3.772e-02 | 9.318e-08 ✓ | 1.514e-13 ✓ | 1.502e-04 |
| second-entropy-weak | 1.071e-02 | 5.780e-02 | 6.511e-01 | 1.001e+00 | 4.224e-02 | 1.351e-07 ✓ | 1.406e-13 ✓ | 2.521e-05 |
| second-lie-poisson | 3.976e-05 ✓ | 5.006e-03 | 6.717e-01 | 1.000e+00 | 3.782e-02 | 4.500e-08 ✓ | 1.477e-13 ✓ | 1.431e-04 |

Limits: `noise_buoyancy` ≤ 0.0001 (fourth-entropy), 0.0001 (fourth-buoyancy), 0.0001 (second-entropy), 0.0001 (second-lie-poisson); `drift:energy` ≤ 1e-06; `drift:mass_h` ≤ 1e-12.

Data: [tswe-curl-form-regularization.csv](tswe-curl-form-regularization.csv); sweep spec `workflows/verification/tswe-curl-form-regularization.yaml`.
