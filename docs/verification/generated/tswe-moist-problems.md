# Shallow water: budgets of the moist problems

The moist problems without an exact solution, for one day on coarse grids: the planar
Williamson case 5 (flow over an isolated mountain), the Galewsky jet in a channel, the double
jet on the periodic plane and turned 45 degrees, and the moist geostrophic adjustment. Total
water and depth are conserved to round-off. The phase changes conserve the energy with its
latent part cell by cell, so its drift is the time error of the RK4 steps of the brackets.
`total_cloud` is the integral of Qc over the domain at the end (m^3; total water is 1.5e14 to
8e15): every problem forms cloud.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[64, 32]`, `[64, 48]`, `[64, 64]` |
| `mesh.lengths` | swept: `[2.8306e7, 1.0008e7]`, `[2.8306e7, 2.0016e7]`, `[2.8306e7, 2.8306e7]`, `[1.0e7, 1.0e7]` |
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
| `model.poisson_brackets[0].transport.reconstruction` | `weno3` |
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
| `model.poisson_brackets[0].mixing_ratios.Qv.carrier` | `h` |
| `model.poisson_brackets[0].mixing_ratios.Qv.lower` | `0` |
| `model.poisson_brackets[0].mixing_ratios.Qv.upper` | `inf` (default) |
| `model.poisson_brackets[0].mixing_ratios.Qc.carrier` | `h` |
| `model.poisson_brackets[0].mixing_ratios.Qc.lower` | `0` |
| `model.poisson_brackets[0].mixing_ratios.Qc.upper` | `inf` (default) |
| `model.poisson_brackets[0].mixing_ratios.Qr.carrier` | `h` |
| `model.poisson_brackets[0].mixing_ratios.Qr.lower` | `0` |
| `model.poisson_brackets[0].mixing_ratios.Qr.upper` | `inf` (default) |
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
| `timestepping.method` | `split` |
| `timestepping.dt` | swept: `600`, `300` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | `lie` |
| `timestepping.split.groups[0].terms` | `[model]` |
| `timestepping.split.groups[0].method` | `rk4` |
| `timestepping.split.groups[0].subcycles` | `2` |
| `timestepping.split.groups[1].terms` | `[phase-change]` |
| `timestepping.split.groups[1].method` | `saturation-adjustment` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |
| `timestepping.split.groups[1].saturation-adjustment.iterations` | `4` (default) |

## Solutions

![budgets of the moist problems](tswe-moist-problems-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy, total_cloud (floored at 1e-17).

![budgets of the moist problems](tswe-moist-problems-solution-2.png)

Final h, S/h, Qv/h, Qc/h (t = 86400).

## Results

| Run | `drift:mass_h` | `drift:total_water` | `drift:energy` | `total_cloud` |
|---|---|---|---|---|
| w5-mountain | 8.391e-15 ✓ | 9.869e-15 ✓ | 9.593e-12 ✓ | 1.200e+13 |
| galewsky-channel | 1.988e-14 ✓ | 2.832e-14 ✓ | 6.148e-11 ✓ | 9.875e+11 |
| galewsky-double | 3.109e-14 ✓ | 6.536e-14 ✓ | 9.725e-11 ✓ | 4.690e+12 |
| galewsky-diagonal | 3.412e-14 ✓ | 2.443e-14 ✓ | 1.003e-11 ✓ | 1.653e+13 |
| geostrophic-moist | 1.571e-14 ✓ | 3.958e-15 ✓ | 5.887e-11 ✓ | 5.179e+11 |

Limits: `drift:mass_h` ≤ 1e-12; `drift:total_water` ≤ 1e-12; `drift:energy` ≤ 1e-06.

Data: [tswe-moist-problems.csv](tswe-moist-problems.csv); sweep spec `workflows/verification/tswe-moist-problems.yaml`.
