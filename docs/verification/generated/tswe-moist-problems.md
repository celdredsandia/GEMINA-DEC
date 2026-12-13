# Lie–Poisson shallow water: budgets of the moist problems

The moist problems without an exact solution, for one day on coarse grids: the planar
Williamson case 5 (flow over an isolated mountain), the Galewsky jet in a channel, the double
jet on the periodic plane and turned 45 degrees, and the moist geostrophic adjustment. Total
water and depth are conserved to round-off; the equivalent buoyancy S - β2 Qv (β2 = gL) is
conserved by the phase changes, so its drift is round-off as well. `total_cloud` and
`total_rain` are the integrals of Qc and Qr over the domain at the end (m^3; total water is
1.5e14 to 8e15, so the cloud is 0.1% to 0.4% of it): every problem forms cloud, and none rains within
a day.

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
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].coriolis` | swept: `0.00010313`, `0.0001` |
| `model.poisson_brackets[0].transport.reconstruction` | `weno3` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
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
| `model.hamiltonian.topography.shape` | `cone` (only where it applies) |
| `model.hamiltonian.topography.center` | `[2.12295e7, 3.33597e6]` (only where it applies) |
| `model.hamiltonian.topography.radius` | `2.22398e6` (only where it applies) |
| `model.hamiltonian.topography.amplitude` | `2000` (only where it applies) |
| `model.hamiltonian.topography.background` | `0` (default, only where it applies) |
| `model.forcings[0].type` | `three-way-physics` |
| `model.forcings[0].tau` | swept: `600`, `300` |
| `model.forcings[0].q0` | swept: `0.007`, `0.0027`, `0.002` |
| `model.forcings[0].H0` | swept: `5960`, `10000`, `750` |
| `model.forcings[0].L` | `10` |
| `model.forcings[0].initial_relative_humidity` | `1` |
| `model.forcings[0].gamma_r` | `0.001` (default) |
| `model.forcings[0].qprecip` | `0.0001` (default) |
| `model.forcings[0].g` | `9.80616` (default) |
| `initial-conditions.name` | swept: `zonal-flow`, `geostrophic-adjustment` |
| `timestepping.method` | `split` |
| `timestepping.dt` | swept: `600`, `300` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | `lie` |
| `timestepping.split.groups[0].terms` | `[model]` |
| `timestepping.split.groups[0].method` | `rk4` |
| `timestepping.split.groups[0].subcycles` | `2` |
| `timestepping.split.groups[1].terms` | `[three-way-physics]` |
| `timestepping.split.groups[1].method` | `euler` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |

## Solutions

![budgets of the moist problems](tswe-moist-problems-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for total_water, equivalent_buoyancy (floored at 1e-17).

![budgets of the moist problems](tswe-moist-problems-solution-2.png)

Final h, S/h, Qv/h, Qc/h (t = 86400).

## Results

| Run | `drift:mass_h` | `drift:total_water` | `drift:equivalent_buoyancy` | `total_cloud` | `total_rain` |
|---|---|---|---|---|---|
| w5-mountain | 5.034e-15 ✓ | 1.473e-14 ✓ | 7.649e-15 ✓ | 4.916e+12 | 0 |
| galewsky-channel | 1.771e-14 ✓ | 2.885e-14 ✓ | 4.365e-14 ✓ | 4.958e+12 | 0 |
| galewsky-double | 1.753e-14 ✓ | 6.554e-14 ✓ | 2.410e-14 ✓ | 2.093e+13 | 0 |
| galewsky-diagonal | 1.725e-14 ✓ | 2.405e-14 ✓ | 4.531e-14 ✓ | 1.835e+13 | 0 |
| geostrophic-moist | 1.465e-14 ✓ | 6.042e-15 ✓ | 4.331e-14 ✓ | 5.027e+11 | 0 |

Limits: `drift:mass_h` ≤ 1e-12; `drift:total_water` ≤ 1e-12; `drift:equivalent_buoyancy` ≤ 1e-12.

Data: [tswe-moist-problems.csv](tswe-moist-problems.csv); sweep spec `workflows/verification/tswe-moist-problems.yaml`.
