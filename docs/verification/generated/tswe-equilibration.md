# Shallow water: a closed box of moist fluid comes to rest

Two warm vortices of unsaturated moist fluid in a closed box without rotation, with viscosity, heat
conduction and diffusion of vapour for 60 days on 32 x 32 cells. The fluid comes to rest: the kinetic
energy falls by a factor of $2\cdot10^8$. The temperature starts between 378 and 968 and the vapour
between 0.62 and 1.59 g/kg, and both end uniform to a relative $10^{-5}$, the state of largest entropy at the given
energy, mass and water. The two models end at slightly different temperatures (445.09 and
444.27) because the Lie–Poisson form starts with 2% less kinetic energy: its momentum is
a cell integral. Water is exact, energy has the time error of RK4, and
the entropy grows in every record.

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
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].mixing_ratios` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `entropy-conserving` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` (only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.metric_brackets[0].type` | `shallow-water-viscosity` |
| `model.metric_brackets[0].nu` | `2.0e6` |
| `model.metric_brackets[0].lambda` | `4000000` (default) |
| `model.metric_brackets[1].type` | `moist-diffusion` |
| `model.metric_brackets[1].conductivity` | `1.0e6` |
| `model.metric_brackets[1].vapour_diffusivity` | `2.0e6` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | `rk4` |
| `timestepping.dt` | `900` |
| `timestepping.final_time` | `5.184e6` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default) |

## Solutions

![a closed box of moist fluid comes to rest](tswe-equilibration-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy, min_temperature, max_temperature, min_vapour, max_vapour (floored at 1e-17).

## Results

| Run | `drift:total_water` | `drift:energy` | `decrease:entropy` | `min_temperature` | `max_temperature` | `min_vapour` | `max_vapour` |
|---|---|---|---|---|---|---|---|
| curl-form | 5.318e-15 ✓ | 4.856e-09 ✓ | 0 ✓ | 4.451e+02 | 4.451e+02 ✓ | 1.489e-03 | 1.489e-03 ✓ |
| curl-form-straight | 2.239e-15 ✓ | 4.857e-09 ✓ | 0 ✓ | 4.451e+02 | 4.451e+02 ✓ | 1.489e-03 | 1.489e-03 ✓ |
| lie-poisson | 4.198e-15 ✓ | 5.110e-09 ✓ | 0 ✓ | 4.443e+02 | 4.443e+02 ✓ | 1.489e-03 | 1.489e-03 ✓ |

Limits: `drift:total_water` ≤ 1e-12; `drift:energy` ≤ 1e-06; `decrease:entropy` ≤ 0; `max_temperature` ≤ 444.28 (lie-poisson), 445.1 (default); `max_vapour` ≤ 0.0014895.

Data: [tswe-equilibration.csv](tswe-equilibration.csv); sweep spec `workflows/verification/tswe-equilibration.yaml`.
