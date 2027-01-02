# Shallow water: the fourth-order bracket on the thermal instability of a vortex

The [fourth-order bracket](../../user-guide/models.md) of thermal shallow water (`variable: entropy` or
`buoyancy`) on the thermal instability of a vortex, 96 x 96 cells to t = 100, in the Lie–Poisson form with centered
transport. `noise_*` is the share of the variance at the grid scale.

Without a metric bracket the buoyancy breaks up at the grid scale. With the bracket at `strength` 1/256 and a concave
entropy (`shallow-water`) the instability grows into clean spiral arms, as with WENO5 transport, with as little noise and the same
kinetic energy. The two variables give nearly the same flow. The energy keeps the time error of the integrator, and the total of S
(`drift:mass_S`) grows by the heating.

The strength has to fit the flow. The rate scales with the speed of the gravity waves, which are 10 times faster than this
vortex. At the default of 1/16 (`default-strength`) the bracket damps the perturbation, which is a few cells wide, before it
grows, and the vortex stays round.

With the total of S as the entropy (`total-of-S`) the buoyancy breaks up in spite of the bracket: smoothing
it at uniform depth changes neither the energy nor that entropy, so it has no force.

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
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `1` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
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
| `model.metric_brackets[0].type` | `fourth-order-regularization` (only where it applies) |
| `model.metric_brackets[0].variable` | swept: `entropy`, `buoyancy` |
| `model.metric_brackets[0].strength` | swept: `0.00390625`, `0.0625` |
| `model.metric_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.metric_brackets[0].limiter` | `relaxed` (default, only where it applies) |

## Solutions

![the fourth-order bracket on the thermal instability of a vortex](tswe-fourth-order-solution-1.png)

Final S/h (t = 100).

## Results

| Run | `noise_buoyancy` | `noise_h` | `min_buoyancy` | `max_buoyancy` | `kinetic_energy` | `drift:energy` | `drift:mass_h` | `drift:mass_S` |
|---|---|---|---|---|---|---|---|---|
| centered | 1.078e-01 | 2.573e-01 | 6.016e-01 | 1.256e+00 | 4.993e-02 | 1.429e-07 ✓ | 1.470e-13 ✓ | 1.617e-13 |
| weno5 | 5.109e-05 | 3.767e-03 | 6.775e-01 | 1.000e+00 | 4.221e-02 | 6.141e-08 ✓ | 1.452e-13 ✓ | 1.597e-13 |
| entropy | 4.874e-05 ✓ | 1.836e-03 | 6.742e-01 | 1.000e+00 | 4.217e-02 | 4.166e-08 ✓ | 1.477e-13 ✓ | 1.080e-05 |
| buoyancy | 4.933e-05 ✓ | 1.885e-03 | 6.751e-01 | 1.000e+00 | 4.217e-02 | 4.166e-08 ✓ | 1.470e-13 ✓ | 1.077e-05 |
| default-strength | 7.932e-08 | 2.033e-03 | 6.484e-01 | 1.000e+00 | 4.158e-02 | 2.745e-09 ✓ | 1.463e-13 ✓ | 3.818e-05 |
| total-of-S | 1.851e-02 | 1.332e-01 | 5.906e-01 | 1.095e+00 | 4.237e-02 | 4.222e-08 ✓ | 1.472e-13 ✓ | 5.711e-05 |

Limits: `noise_buoyancy` ≤ 0.0001 (entropy), 0.0001 (buoyancy); `drift:energy` ≤ 1e-06; `drift:mass_h` ≤ 1e-12.

Data: [tswe-fourth-order.csv](tswe-fourth-order.csv); sweep spec `workflows/verification/tswe-fourth-order.yaml`.
