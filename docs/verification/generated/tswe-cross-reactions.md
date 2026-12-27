# Shallow water: coupled phase changes

The moist double vortex with phase changes that take time (32 x 32 cells, 12 hours), in which condensation and the
evaporation of rain drive each other (0.6) and the divergence of the flow drives both, with a time of 15 minutes. Both
entropies, both models, and the curl form without the coupling. The matrix of the coupled reactions stays positive
semidefinite and its forces vanish on the energy: water is conserved to round-off, energy to the time
error of RK4 as without the coupling, and the entropy grows in every record.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[32, 32]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `lie-poisson`, `curl-form` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].mixing_ratios` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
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
| `model.poisson_brackets[0].transport.buoyancy` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `centered` (default, only where it applies) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.family` | swept: `zerroukat-allen`, `ideal-gas-like` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.metric_brackets[0].type` | `phase-change` |
| `model.metric_brackets[0].coupling` | `–` (only where it applies) |
| `model.metric_brackets[0].condensation.tau` | `1800` |
| `model.metric_brackets[0].rain_evaporation.tau` | `7200` |
| `model.metric_brackets[0].coupling.reactions` | `0.6` (only where it applies) |
| `model.metric_brackets[0].coupling.condensation` | `900` (only where it applies) |
| `model.metric_brackets[0].coupling.rain_evaporation` | `900` (only where it applies) |
| `model.forcings[0].type` | `rain-formation` |
| `model.forcings[0].rate` | `0.0001` |
| `model.forcings[0].threshold` | `5e-05` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | `rk4` |
| `timestepping.dt` | `200` |
| `timestepping.final_time` | `43200` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![coupled phase changes](tswe-cross-reactions-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy, entropy (floored at 1e-17).

## Results

| Run | `drift:total_water` | `drift:energy` | `decrease:entropy` | `total_cloud` | `total_rain` |
|---|---|---|---|---|---|
| lie-poisson, family=zerroukat-allen | 1.756e-15 ✓ | 2.439e-11 ✓ | 0 ✓ | 5.281e+11 | 2.639e+07 |
| lie-poisson, family=ideal-gas-like | 2.415e-15 ✓ | 2.699e-11 ✓ | 0 ✓ | 1.188e+12 | 2.712e+12 |
| curl-form, family=zerroukat-allen | 1.976e-15 ✓ | 3.458e-11 ✓ | 0 ✓ | 5.281e+11 | 1.039e+07 |
| curl-form, family=ideal-gas-like | 2.195e-15 ✓ | 3.973e-11 ✓ | 0 ✓ | 1.168e+12 | 2.740e+12 |
| curl-form-uncoupled, family=zerroukat-allen | 2.415e-15 ✓ | 3.500e-11 ✓ | 0 ✓ | 5.289e+11 | 5.704e+08 |
| curl-form-uncoupled, family=ideal-gas-like | 2.195e-15 ✓ | 2.659e-11 ✓ | 0 ✓ | 1.079e+12 | 2.974e+12 |

Limits: `drift:total_water` ≤ 1e-12; `drift:energy` ≤ 1e-09; `decrease:entropy` ≤ 0.

Data: [tswe-cross-reactions.csv](tswe-cross-reactions.csv); sweep spec `workflows/verification/tswe-cross-reactions.yaml`.
