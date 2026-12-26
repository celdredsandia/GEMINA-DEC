# Shallow water: phase changes from slow to instantaneous

The patch of supersaturated air on 32^2 cells for 12 hours with steps of 847 s, and phase changes that take from an hour to
no time at all (`tau`). Three sweeps, the converged step and `ssprk3` keep them inside the bounded step, `-split` takes them in a group
of their own (Strang; saturation adjustment at `tau` = 0). The references are `ssprk3` with a tenth of the step, without the energy closure.
Every method ends within 0.1% of the cloud of its reference (split: 0.11%), with an entropy that never falls, also where the reaction number
(the step over the time of the reaction) is 20 and the step does not resolve the phase changes: they
stop at saturation. Without that cap (`equilibrium: none`, `-uncapped`) the same step gives three times the cloud and a
falling entropy, although water and energy look right. The number of sweeps of the converged step hardly depends on `tau`.
The split step leaves cloud of -1e-28 in some cells (round-off); the unsplit ones leave none.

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
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].transport.depth` | `weno5` |
| `model.poisson_brackets[0].transport.buoyancy` | `weno5` |
| `model.poisson_brackets[0].transport.tracers` | `weno5` |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default) |
| `model.poisson_brackets[0].step_limiter.default.bounds` | `positive` |
| `model.poisson_brackets[0].step_limiter.per_variable.S.bounds` | `local` |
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
| `model.metric_brackets[1].condensation.tau` | swept: `3600`, `600`, `60`, `0` |
| `model.metric_brackets[1].rain_evaporation.tau` | swept: `21600`, `3600`, `360`, `0` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | swept: `ssprk3`, `energy-conserving`, `split` |
| `timestepping.cfl` | swept: `0.06`, `0.6` |
| `timestepping.final_time` | `43200` |
| `timestepping.adaptive` | `false` (default) |
| `model.poisson_brackets[0].step_limiter.equilibrium` | swept: `cap`, `none` |
| `timestepping.ssprk3.close_energy` | swept: `none`, `velocity` |
| `timestepping.energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.energy-conserving.sweeps` | swept: `3`, `converged` |
| `timestepping.energy-conserving.quadrature_points` | `3` (only where it applies) |
| `timestepping.energy-conserving.stages` | `1` (default, only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.anderson` | swept: `0`, `5` |
| `timestepping.energy-conserving.rtol` | swept: `1e-10`, `1e-12` |
| `timestepping.energy-conserving.atol` | swept: `1e-14`, `1e-30` |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |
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
| `timestepping.split.groups[1].terms` | `[phase-change]` (only where it applies) |
| `timestepping.split.groups[1].method` | swept: `ssprk3`, `saturation-adjustment` |
| `timestepping.split.groups[1].subcycles` | swept: `2`, `20`, `1` |
| `timestepping.split.groups[1].ssprk3.close_energy` | `none` (default, only where it applies) |
| `timestepping.split.groups[1].saturation-adjustment.iterations` | `4` (default, only where it applies) |

## Results

| Run | `total_cloud` | `min:min_ratio_Qv` | `min:min_ratio_Qc` | `decrease:entropy` | `drift:energy` | `max:max_reaction_number` | `max:capped_cells` | `max:solver_iterations` |
|---|---|---|---|---|---|---|---|---|
| tau-3600-reference | 3.825e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.714e-09 | 3.444e-02 | 2.000e+00 | – |
| tau-3600-3-sweeps | 3.825e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 2.374e-16 ✓ | 3.443e-01 | 4.000e+00 | 3.000e+00 |
| tau-3600-converged | 3.825e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.187e-16 ✓ | 3.444e-01 | 6.000e+00 | 2.000e+01 |
| tau-3600-ssprk3 | 3.825e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 2.374e-16 ✓ | 3.443e-01 | 1.000e+01 | – |
| tau-3600-split | 3.825e+12 ✓ ✓ | 0 ✓ | -7.380e-30 | 0 ✓ | 1.246e-14 ✓ | 0 | 0 | – |
| tau-600-reference | 3.808e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.868e-09 | 2.068e-01 | 8.000e+00 | – |
| tau-600-3-sweeps | 3.809e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.187e-16 ✓ | 2.068e+00 | 1.020e+02 | 3.000e+00 |
| tau-600-converged | 3.809e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 2.068e+00 | 1.040e+02 | 2.100e+01 |
| tau-600-ssprk3 | 3.808e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 3.561e-16 ✓ | 2.068e+00 | 2.560e+02 | – |
| tau-600-split | 3.809e+12 ✓ ✓ | 0 ✓ | -7.200e-29 | 0 ✓ | 5.697e-15 ✓ | 0 | 0 | – |
| tau-60-reference | 3.804e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.780e-09 | 2.068e+00 | 2.560e+02 | – |
| tau-60-3-sweeps | 3.806e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.187e-16 ✓ | 2.068e+01 | 2.560e+02 | 3.000e+00 |
| tau-60-converged | 3.806e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 2.068e+01 | 2.560e+02 | 2.100e+01 |
| tau-60-ssprk3 | 3.806e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.187e-16 ✓ | 2.068e+01 | 2.560e+02 | – |
| tau-60-3-sweeps-uncapped | 1.166e+13 | 0 ✓ | 0 | 6.805e-01 | 2.374e-16 ✓ | 2.468e+01 | 0 | 3.000e+00 |
| tau-60-split | 3.808e+12 ✓ ✓ | 0 ✓ | -7.200e-28 | 0 ✓ | 1.899e-14 ✓ | 0 | 0 | – |
| tau-0-reference | 3.804e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.778e-09 | 0 | 0 | – |
| tau-0-3-sweeps | 3.805e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.187e-16 ✓ | 0 | 0 | 3.000e+00 |
| tau-0-converged | 3.806e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 1.187e-16 ✓ | 0 | 0 | 2.100e+01 |
| tau-0-ssprk3 | 3.804e+12 ✓ ✓ | 0 ✓ | 0 ✓ | 0 ✓ | 2.374e-16 ✓ | 0 | 0 | – |
| tau-0-split | 3.808e+12 ✓ ✓ | 0 ✓ | 0 | 0 ✓ | 9.258e-15 ✓ | 0 | 0 | – |

Limits: `total_cloud` ≤ 3.83e+12 (tau-3600-reference), 3.83e+12 (tau-600-reference), 3.83e+12 (tau-60-reference), 3.83e+12 (tau-0-reference), 3.83e+12 (tau-3600-3-sweeps), 3.83e+12 (tau-3600-converged), 3.83e+12 (tau-3600-ssprk3), 3.83e+12 (tau-3600-split), 3.83e+12 (tau-600-3-sweeps), 3.83e+12 (tau-600-converged), 3.83e+12 (tau-600-ssprk3), 3.83e+12 (tau-600-split), 3.83e+12 (tau-60-3-sweeps), 3.83e+12 (tau-60-converged), 3.83e+12 (tau-60-ssprk3), 3.83e+12 (tau-60-split), 3.83e+12 (tau-0-3-sweeps), 3.83e+12 (tau-0-converged), 3.83e+12 (tau-0-ssprk3), 3.83e+12 (tau-0-split); `decrease:entropy` ≤ 0 (tau-3600-reference), 0 (tau-600-reference), 0 (tau-60-reference), 0 (tau-0-reference), 0 (tau-3600-3-sweeps), 0 (tau-3600-converged), 0 (tau-3600-ssprk3), 0 (tau-3600-split), 0 (tau-600-3-sweeps), 0 (tau-600-converged), 0 (tau-600-ssprk3), 0 (tau-600-split), 0 (tau-60-3-sweeps), 0 (tau-60-converged), 0 (tau-60-ssprk3), 0 (tau-60-split), 0 (tau-0-3-sweeps), 0 (tau-0-converged), 0 (tau-0-ssprk3), 0 (tau-0-split); `drift:energy` ≤ 1e-12 (tau-3600-3-sweeps), 1e-12 (tau-3600-converged), 1e-12 (tau-3600-ssprk3), 1e-12 (tau-3600-split), 1e-12 (tau-600-3-sweeps), 1e-12 (tau-600-converged), 1e-12 (tau-600-ssprk3), 1e-12 (tau-600-split), 1e-12 (tau-60-3-sweeps), 1e-12 (tau-60-converged), 1e-12 (tau-60-ssprk3), 1e-12 (tau-60-split), 1e-12 (tau-0-3-sweeps), 1e-12 (tau-0-converged), 1e-12 (tau-0-ssprk3), 1e-12 (tau-0-split), 1e-12 (tau-60-3-sweeps-uncapped); `total_cloud` ≥ 3.8e+12 (tau-3600-reference), 3.8e+12 (tau-600-reference), 3.8e+12 (tau-60-reference), 3.8e+12 (tau-0-reference), 3.8e+12 (tau-3600-3-sweeps), 3.8e+12 (tau-3600-converged), 3.8e+12 (tau-3600-ssprk3), 3.8e+12 (tau-3600-split), 3.8e+12 (tau-600-3-sweeps), 3.8e+12 (tau-600-converged), 3.8e+12 (tau-600-ssprk3), 3.8e+12 (tau-600-split), 3.8e+12 (tau-60-3-sweeps), 3.8e+12 (tau-60-converged), 3.8e+12 (tau-60-ssprk3), 3.8e+12 (tau-60-split), 3.8e+12 (tau-0-3-sweeps), 3.8e+12 (tau-0-converged), 3.8e+12 (tau-0-ssprk3), 3.8e+12 (tau-0-split); `min:min_ratio_Qv` ≥ 0; `min:min_ratio_Qc` ≥ 0 (tau-3600-reference), 0 (tau-600-reference), 0 (tau-60-reference), 0 (tau-0-reference), 0 (tau-3600-3-sweeps), 0 (tau-3600-converged), 0 (tau-3600-ssprk3), 0 (tau-600-3-sweeps), 0 (tau-600-converged), 0 (tau-600-ssprk3), 0 (tau-60-3-sweeps), 0 (tau-60-converged), 0 (tau-60-ssprk3), 0 (tau-0-3-sweeps), 0 (tau-0-converged), 0 (tau-0-ssprk3).

Data: [tswe-bounded-stiff.csv](tswe-bounded-stiff.csv); sweep spec `workflows/verification/tswe-bounded-stiff.yaml`.
