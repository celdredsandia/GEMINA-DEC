# Shallow water: water, energy and entropy of the moist model

The moist double vortex (32^2 cells, 20 steps of 400 s) through the `split` integrator: the
Lie–Poisson brackets advanced by RK4 or SSPRK3, or the curl form by the energy-conserving method,
and the `phase-change` bracket by `saturation-adjustment`, which takes every cell to saturation at
the energy and the water it has. Total water and depth are conserved to round-off with either
splitting. The energy, with its latent part, changes by the time error of the bracket steps
only: to the solver tolerance in curl form. There the edge values are `entropy-conserving`, so
the entropy only rises.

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
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno3` (only where it applies) |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default, only where it applies) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default, only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `centered` (default, only where it applies) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.metric_brackets[0].type` | `phase-change` |
| `model.metric_brackets[0].condensation.tau` | `0` |
| `model.forcings[0].type` | `rain-formation` (only where it applies) |
| `model.forcings[0].rate` | `2.5e-06` (only where it applies) |
| `model.forcings[0].threshold` | `0.0001` (only where it applies) |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | `split` |
| `timestepping.dt` | `400` |
| `timestepping.final_time` | `–` |
| `timestepping.num_steps` | `20` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | swept: `lie`, `strang` |
| `timestepping.split.groups[0].terms` | swept: `[model, rain-formation]`, `[model]` |
| `timestepping.split.groups[0].method` | swept: `rk4`, `ssprk3`, `energy-conserving` |
| `timestepping.split.groups[0].subcycles` | swept: `2`, `1` |
| `timestepping.split.groups[1].terms` | `[phase-change]` |
| `timestepping.split.groups[1].method` | `saturation-adjustment` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |
| `timestepping.split.groups[1].saturation-adjustment.iterations` | `4` (default) |
| `timestepping.split.groups[0].ssprk3.close_energy` | `none` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.stages` | `1` (only where it applies) |
| `timestepping.split.groups[0].energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.split.groups[0].energy-conserving.atol` | `1e-30` (only where it applies) |
| `timestepping.split.groups[0].energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.quadrature_points` | `auto` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.forcings` | `none` (default, only where it applies) |

## Solutions

![water, energy and entropy of the moist model](tswe-moist-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy, entropy (floored at 1e-17).

![water, energy and entropy of the moist model](tswe-moist-solution-2.png)

Final h, Qv/h, Qc/h, Qr/h (t = 8000).

## Results

| Run | `drift:total_water` | `drift:mass_h` | `drift:energy` |
|---|---|---|---|
| rk4, scheme=lie | 1.317e-15 ✓ | 1.494e-15 ✓ | 2.824e-12 ✓ |
| rk4, scheme=strang | 1.317e-15 ✓ | 1.707e-15 ✓ | 2.091e-14 ✓ |
| ssprk3, scheme=lie | 3.732e-15 ✓ | 3.628e-15 ✓ | 4.319e-09 ✓ |
| ssprk3, scheme=strang | 4.829e-15 ✓ | 5.549e-15 ✓ | 5.402e-10 ✓ |
| curl-form, scheme=lie | 2.415e-15 ✓ | 1.707e-15 ✓ | 1.923e-15 ✓ |
| curl-form, scheme=strang | 1.537e-15 ✓ | 1.494e-15 ✓ | 1.803e-15 ✓ |

Limits: `drift:total_water` ≤ 1e-12; `drift:mass_h` ≤ 1e-12; `drift:energy` ≤ 1e-07.

Data: [tswe-moist.csv](tswe-moist.csv); sweep spec `workflows/verification/tswe-moist.yaml`.
