# Shallow water: the same rest with cross effects between heat and vapour

The closed box of `tswe-equilibration` with the entropy `ideal-gas-like`, twice the diffusion of vapour and
Soret and Dufour effects of `moist-diffusion`: a correlation of 0.6 between heat and vapour along the gradients
and 0.5 across them. The state of largest entropy at the given energy, mass and water does not depend on the
cross effects, so the runs with and without them have to end at the same temperature and mixing ratio. They
do, but more slowly: the fluxes across the gradients bring in wider patterns than the two symmetric vortices start with, and those
take four times as long to even out. After 60 days the vapour is uniform to a relative $6\cdot10^{-3}$ and the temperature to
$2\cdot10^{-4}$, against $10^{-6}$ or less for the vapour without cross effects.
Water is exact, energy has the time error of RK4, and the entropy grows in every record.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[32, 32]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].mixing_ratios` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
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
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.family` | `ideal-gas-like` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.metric_brackets[0].type` | `shallow-water-viscosity` |
| `model.metric_brackets[0].nu` | `2.0e6` |
| `model.metric_brackets[0].lambda` | `4000000` (default) |
| `model.metric_brackets[1].type` | `moist-diffusion` |
| `model.metric_brackets[1].conductivity` | `4.0e7` |
| `model.metric_brackets[1].vapour_diffusivity` | `4.0e6` |
| `model.metric_brackets[1].cloud_diffusivity` | `0` (default) |
| `model.metric_brackets[1].rain_diffusivity` | `0` (default) |
| `model.metric_brackets[1].correlations.heat_vapour` | `0.6` (only where it applies) |
| `model.metric_brackets[1].odd_correlations.heat_vapour` | `0.5` (only where it applies) |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | `rk4` |
| `timestepping.dt` | `900` |
| `timestepping.final_time` | `5.184e6` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default) |

## Solutions

![the same rest with cross effects between heat and vapour](tswe-cross-equilibration-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for min_temperature, max_temperature, min_vapour, max_vapour (floored at 1e-17).

## Results

| Run | `drift:total_water` | `drift:energy` | `decrease:entropy` | `min_temperature` | `max_temperature` | `min_vapour` | `max_vapour` |
|---|---|---|---|---|---|---|---|
| curl-form | 4.758e-15 ✓ | 5.256e-09 ✓ | 0 ✓ | 3.780e+02 ✓ | 3.781e+02 ✓ | 1.487e-03 ✓ | 1.493e-03 ✓ |
| curl-form-uncoupled | 4.758e-15 ✓ | 5.270e-09 ✓ | 0 ✓ | 3.780e+02 ✓ | 3.780e+02 ✓ | 1.489e-03 ✓ | 1.489e-03 ✓ |
| curl-form-straight | 3.079e-15 ✓ | 5.257e-09 ✓ | 0 ✓ | 3.780e+02 ✓ | 3.781e+02 ✓ | 1.487e-03 ✓ | 1.493e-03 ✓ |
| lie-poisson | 4.478e-15 ✓ | 5.602e-09 ✓ | 0 ✓ | 3.780e+02 ✓ | 3.780e+02 ✓ | 1.487e-03 ✓ | 1.493e-03 ✓ |

Limits: `drift:total_water` ≤ 1e-12; `drift:energy` ≤ 1e-06; `decrease:entropy` ≤ 0; `max_temperature` ≤ 378.08; `max_vapour` ≤ 0.001496; `min_temperature` ≥ 377.95; `min_vapour` ≥ 0.001485.

Data: [tswe-cross-equilibration.csv](tswe-cross-equilibration.csv); sweep spec `workflows/verification/tswe-cross-equilibration.yaml`.
