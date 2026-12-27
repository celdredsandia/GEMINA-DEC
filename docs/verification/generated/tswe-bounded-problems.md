# Shallow water: the moist problems with the bounded step

Four of the moist problems of `tswe-moist-problems` for one day in Lie–Poisson form with WENO5: flow over a mountain and the
Galewsky jet in a channel with slip walls, the double Galewsky jet and geostrophic adjustment periodic. The bounded step takes the phase changes to saturation inside
the step (`tau: 0`), with three sweeps and with `ssprk3`, both with the energy closure. No water is negative after any step, and mass, water and energy are
conserved to round-off. The two methods agree on the cloud to 1 to 2% in the mountain flow and the adjustment, to 9% in the channel and to 18% in the double jet,
where little cloud has formed yet. The entropy falls by up to 3e-9 of its value in a step of the jets. That is the transport, whose upwind values keep no entropy.

The jets need the smooth upwind switch, the default here. The cross-flow of a zonal jet is close to zero, and with
`upwind_switch: sign` its sign decides which upwind value of the depth the pressure force sees: on the double jet the momentum
of the two methods then differs by 7% with WENO5 and by 32% with WENO3 after the day, with two to four times as much cloud
as here. With the smooth switch it differs by 0.9% and 2.3%.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[64, 32]`, `[64, 48]`, `[64, 64]` |
| `mesh.lengths` | swept: `[2.8306e7, 1.0008e7]`, `[2.8306e7, 2.0016e7]`, `[1.0e7, 1.0e7]` |
| `mesh.periodic` | swept: `[true, false]`, `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default) |
| `model.poisson_brackets[0].coriolis` | swept: `0.00010313`, `0.0001` |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default) |
| `model.poisson_brackets[0].coriolis.shape` | `linear` (only where it applies) |
| `model.poisson_brackets[0].coriolis.background` | `0.00010313` (only where it applies) |
| `model.poisson_brackets[0].coriolis.gradient` | `[0, 1.6186e-11]` (only where it applies) |
| `model.poisson_brackets[0].coriolis.center` | `[0, 5.004e6]` (only where it applies) |
| `model.poisson_brackets[0].step_limiter.default.bounds` | `positive` |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | swept: `2.922e5`, `4.903e5`, `3.677e4` |
| `model.hamiltonian.topography.shape` | `cone` (only where it applies) |
| `model.hamiltonian.topography.center` | `[2.12295e7, 3.33597e6]` (only where it applies) |
| `model.hamiltonian.topography.radius` | `2.22398e6` (only where it applies) |
| `model.hamiltonian.topography.amplitude` | `2000` (only where it applies) |
| `model.hamiltonian.topography.background` | `0` (default, only where it applies) |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | swept: `0.007`, `0.0027`, `0.002` |
| `model.entropy.H0` | swept: `5960`, `10000`, `750` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.metric_brackets[0].type` | `phase-change` |
| `model.metric_brackets[0].initial_relative_humidity` | `1` |
| `model.metric_brackets[0].condensation.tau` | `0` |
| `initial-conditions.name` | swept: `zonal-flow`, `geostrophic-adjustment` |
| `timestepping.method` | swept: `energy-conserving`, `ssprk3` |
| `timestepping.cfl` | `0.6` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.energy-conserving.sweeps` | `3` (only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `3` (only where it applies) |
| `timestepping.energy-conserving.stages` | `1` (default, only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.anderson` | `0` (default, only where it applies) |
| `timestepping.energy-conserving.rtol` | `1e-10` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |
| `model.poisson_brackets[0].step_limiter.equilibrium` | `cap` (default) |
| `timestepping.ssprk3.close_energy` | `velocity` (only where it applies) |

## Solutions

![the moist problems with the bounded step](tswe-bounded-problems-solution-1.png)

Final Qv/h, Qc/h (t = 86400).

## Results

| Run | `drift:mass_h` | `drift:total_water` | `drift:energy` | `min:min_ratio_Qv` | `min:min_ratio_Qc` | `decrease:entropy` | `total_cloud` |
|---|---|---|---|---|---|---|---|
| w5-mountain-3-sweeps | 1.587e-14 ✓ | 1.751e-14 ✓ | 3.265e-16 ✓ | 1.763e-03 ✓ | 0 ✓ | 0 ✓ | 1.229e+13 |
| w5-mountain-ssprk3 | 1.510e-14 ✓ | 1.997e-14 ✓ | 6.531e-16 ✓ | 1.763e-03 ✓ | 0 ✓ | 0 ✓ | 1.230e+13 |
| galewsky-channel-3-sweeps | 2.367e-14 ✓ | 3.562e-14 ✓ | 8.067e-16 ✓ | 9.358e-04 ✓ | 0 ✓ | 5.467e-10 ✓ | 5.076e+11 |
| galewsky-channel-ssprk3 | 2.783e-14 ✓ | 3.081e-14 ✓ | 5.762e-16 ✓ | 9.358e-04 ✓ | 0 ✓ | 5.507e-10 ✓ | 5.461e+11 |
| galewsky-double-3-sweeps | 2.602e-14 ✓ | 8.228e-14 ✓ | 6.916e-16 ✓ | 9.368e-04 ✓ | 0 ✓ | 3.248e-09 ✓ | 1.626e+12 |
| galewsky-double-ssprk3 | 2.331e-14 ✓ | 8.085e-14 ✓ | 4.611e-16 ✓ | 9.368e-04 ✓ | 0 ✓ | 2.568e-09 ✓ | 1.789e+12 |
| geostrophic-moist-3-sweeps | 1.699e-14 ✓ | 6.667e-15 ✓ | 0 ✓ | 1.672e-03 ✓ | 0 ✓ | 0 ✓ | 5.226e+11 |
| geostrophic-moist-ssprk3 | 1.486e-14 ✓ | 8.333e-15 ✓ | 0 ✓ | 1.672e-03 ✓ | 0 ✓ | 0 ✓ | 5.289e+11 |

Limits: `drift:mass_h` ≤ 1e-12; `drift:total_water` ≤ 1e-12; `drift:energy` ≤ 1e-12; `decrease:entropy` ≤ 1e-08; `min:min_ratio_Qv` ≥ 0; `min:min_ratio_Qc` ≥ 0.

Data: [tswe-bounded-problems.csv](tswe-bounded-problems.csv); sweep spec `workflows/verification/tswe-bounded-problems.yaml`.
