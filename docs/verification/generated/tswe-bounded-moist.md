# Shallow water: water that stays non-negative

A sharp patch of supersaturated air in dry surroundings, carried by the double vortex for 12 hours (103 steps),
with diffusion of heat and vapour, condensation over 20 minutes and evaporation of the cloud in the dry air.
`-none` is the same step without `step_limiter`: vapour and cloud become
negative at the edge of the patch. With `positive` bounds no cell is negative after any step, with three
sweeps, converged or with explicit steps (`-ssprk3`, and `-ssprk43` in 62 steps):
the transport is limited, and diffusion and phase changes take no more than it leaves.
In `-tau-60` and `-tau-0` the phase changes take 60 s and no time at all, with steps of 420 s: they stop at saturation,
and the converged step takes about as many sweeps as with slow ones (`max:solver_iterations`).
Rain forms inside the bounded step (`-rain-unsplit`, `-rain-ssprk3`) or as a group of a split step (`-rain`), with the
same cloud and rain to 0.1%.
Water and the energy with its latent part are conserved to round-off, and the entropy never falls.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[64, 64]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` (only where it applies) |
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
| `model.poisson_brackets[0].step_limiter.default.bounds` | swept: `none`, `positive` |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.metric_brackets[0].type` | `moist-diffusion` |
| `model.metric_brackets[0].conductivity` | `1.0e4` |
| `model.metric_brackets[0].vapour_diffusivity` | `1.0e4` |
| `model.metric_brackets[0].cloud_diffusivity` | `0` (default) |
| `model.metric_brackets[0].rain_diffusivity` | `0` (default) |
| `model.metric_brackets[1].type` | `phase-change` |
| `model.metric_brackets[1].condensation.tau` | swept: `1200`, `60`, `0` |
| `model.metric_brackets[1].rain_evaporation.tau` | swept: `7200`, `360`, `0` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | swept: `energy-conserving`, `ssprk3`, `ssprk43`, `split` |
| `timestepping.cfl` | swept: `0.6`, `1` |
| `timestepping.final_time` | `43200` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.energy-conserving.sweeps` | swept: `3`, `converged` |
| `timestepping.energy-conserving.quadrature_points` | `3` (only where it applies) |
| `timestepping.energy-conserving.stages` | `1` (default, only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.anderson` | swept: `0`, `5` |
| `timestepping.energy-conserving.rtol` | swept: `1e-10`, `1e-12` |
| `timestepping.energy-conserving.atol` | swept: `1e-14`, `1e-30` |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | swept: `none`, `midpoint` |
| `model.poisson_brackets[0].step_limiter.equilibrium` | `cap` (default) |
| `model.poisson_brackets[0].step_limiter.per_variable.S.bounds` | `local` (only where it applies) |
| `timestepping.ssprk3.close_energy` | `velocity` (only where it applies) |
| `timestepping.ssprk43.close_energy` | `velocity` (only where it applies) |
| `model.forcings[0].type` | `rain-formation` (only where it applies) |
| `model.forcings[0].rate` | `0.0001` (only where it applies) |
| `model.forcings[0].threshold` | `0.0001` (only where it applies) |
| `timestepping.split.scheme` | `strang` (only where it applies) |
| `timestepping.split.groups[0].terms` | `[model]` (only where it applies) |
| `timestepping.split.groups[0].method` | `energy-conserving` (only where it applies) |
| `timestepping.split.groups[0].subcycles` | `1` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.split.groups[0].energy-conserving.sweeps` | `3` (only where it applies) |
| `timestepping.split.groups[0].energy-conserving.quadrature_points` | `3` (only where it applies) |
| `timestepping.split.groups[0].energy-conserving.stages` | `1` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.anderson` | `0` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.rtol` | `1e-10` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.split.groups[0].energy-conserving.forcings` | `none` (default, only where it applies) |
| `timestepping.split.groups[1].terms` | `[rain-formation]` (only where it applies) |
| `timestepping.split.groups[1].method` | `ssprk3` (only where it applies) |
| `timestepping.split.groups[1].subcycles` | `1` (default, only where it applies) |
| `timestepping.split.groups[1].ssprk3.close_energy` | `none` (default, only where it applies) |

## Solutions

![water that stays non-negative](tswe-bounded-moist-solution-1.png)

Final Qv/h, Qc/h (t = 43200).

## Results

| Run | `drift:energy` | `drift:total_water` | `min:min_ratio_Qv` | `min:min_ratio_Qc` | `min:min_ratio_Qr` | `decrease:entropy` | `total_cloud` | `total_rain` | `max:solver_iterations` | `solver_unconverged` |
|---|---|---|---|---|---|---|---|---|---|---|
| curl-none | 4.748e-16 ✓ | 7.969e-15 ✓ | -2.102e-08 | -2.166e-06 | 0 | 0 ✓ | 3.904e+12 | 0 | 3.000e+00 | 0 |
| curl-bounded | 2.374e-16 ✓ | 8.594e-15 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.905e+12 | 0 | 3.000e+00 | 0 |
| curl-bounded-converged | 4.748e-16 ✓ | 8.594e-15 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.905e+12 | 0 | 1.900e+01 | 0 ✓ |
| curl-bounded-converged-tau-60 | 2.374e-16 ✓ | 8.594e-15 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.899e+12 | 0 | 2.000e+01 | 0 ✓ |
| curl-bounded-converged-tau-0 | 1.187e-16 ✓ | 8.125e-15 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.898e+12 | 0 | 2.000e+01 | 0 ✓ |
| curl-bounded-straight | 2.374e-16 ✓ | 1.110e-14 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.942e+12 | 0 | 3.000e+00 | 0 |
| lie-poisson-none | 2.374e-16 ✓ | 7.344e-15 ✓ | -4.321e-06 | -1.307e-05 | 0 | 0 ✓ | 3.925e+12 | 0 | 3.000e+00 | 0 |
| lie-poisson-bounded | 4.748e-16 ✓ | 8.281e-15 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.926e+12 | 0 | 3.000e+00 | 0 |
| curl-bounded-ssprk3 | 2.374e-16 ✓ | 1.359e-14 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.904e+12 | 0 | – | – |
| curl-bounded-ssprk43 | 2.374e-16 ✓ | 1.219e-14 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.904e+12 | 0 | – | – |
| curl-bounded-rain-unsplit | 1.187e-16 ✓ | 7.969e-15 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 4.797e+11 | 3.442e+12 | 3.000e+00 | 0 |
| curl-bounded-rain-ssprk3 | 3.561e-16 ✓ | 1.297e-14 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 4.793e+11 | 3.442e+12 | – | – |
| curl-bounded-rain | 7.478e-15 ✓ | 1.250e-14 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 4.794e+11 | 3.442e+12 | – | – |

Limits: `drift:energy` ≤ 1e-12; `drift:total_water` ≤ 1e-12; `decrease:entropy` ≤ 0; `solver_unconverged` ≤ 0 (curl-bounded-converged), 0 (curl-bounded-converged-tau-60), 0 (curl-bounded-converged-tau-0); `min:min_ratio_Qv` ≥ 0 (curl-bounded), 0 (curl-bounded-converged), 0 (curl-bounded-converged-tau-60), 0 (curl-bounded-converged-tau-0), 0 (curl-bounded-straight), 0 (curl-bounded-ssprk3), 0 (curl-bounded-ssprk43), 0 (curl-bounded-rain-unsplit), 0 (curl-bounded-rain-ssprk3), 0 (curl-bounded-rain), 0 (lie-poisson-bounded); `min:min_ratio_Qc` ≥ 0 (curl-bounded), 0 (curl-bounded-converged), 0 (curl-bounded-converged-tau-60), 0 (curl-bounded-converged-tau-0), 0 (curl-bounded-straight), 0 (curl-bounded-ssprk3), 0 (curl-bounded-ssprk43), 0 (curl-bounded-rain-unsplit), 0 (curl-bounded-rain-ssprk3), 0 (curl-bounded-rain), 0 (lie-poisson-bounded); `min:min_ratio_Qr` ≥ 0 (curl-bounded), 0 (curl-bounded-converged), 0 (curl-bounded-converged-tau-60), 0 (curl-bounded-converged-tau-0), 0 (curl-bounded-straight), 0 (curl-bounded-ssprk3), 0 (curl-bounded-ssprk43), 0 (curl-bounded-rain-unsplit), 0 (curl-bounded-rain-ssprk3), 0 (curl-bounded-rain), 0 (lie-poisson-bounded).

Data: [tswe-bounded-moist.csv](tswe-bounded-moist.csv); sweep spec `workflows/verification/tswe-bounded-moist.yaml`.
