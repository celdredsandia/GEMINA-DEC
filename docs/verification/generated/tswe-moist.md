# Lie–Poisson shallow water: water budget of the moist model

The moist double vortex (32^2 cells, 20 steps of 400 s) through the `split` integrator, with the
brackets advanced by RK4 or SSPRK3 and the `three-way-physics` forcing by forward Euler. The
forcing moves water between vapour, cloud and rain cell by cell, so total water and depth are
conserved to round-off with either splitting.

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
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno3` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.forcings[0].type` | `three-way-physics` |
| `model.forcings[0].tau` | `400` |
| `model.forcings[0].gamma_r` | `0.001` |
| `model.forcings[0].qprecip` | `0.0001` |
| `model.forcings[0].L` | `10` |
| `model.forcings[0].g` | `9.80616` (default) |
| `model.forcings[0].q0` | `0.002` (default) |
| `model.forcings[0].H0` | `750` (default) |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | `split` |
| `timestepping.dt` | `400` |
| `timestepping.final_time` | `–` |
| `timestepping.num_steps` | `20` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | swept: `lie`, `strang` |
| `timestepping.split.groups[0].terms` | `[model]` |
| `timestepping.split.groups[0].method` | swept: `rk4`, `ssprk3` |
| `timestepping.split.groups[0].subcycles` | `2` |
| `timestepping.split.groups[1].terms` | `[three-way-physics]` |
| `timestepping.split.groups[1].method` | `euler` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |

## Solutions

![water budget of the moist model](tswe-moist-solution-1.png)

Final h, Qv/h, Qc/h, Qr/h (t = 8000).

## Results

| Run | `drift:total_water` | `drift:mass_h` |
|---|---|---|
| rk4, scheme=lie | 1.756e-15 ✓ | 2.134e-15 ✓ |
| rk4, scheme=strang | 1.976e-15 ✓ | 1.921e-15 ✓ |
| ssprk3, scheme=lie | 2.854e-15 ✓ | 4.055e-15 ✓ |
| ssprk3, scheme=strang | 5.049e-15 ✓ | 4.482e-15 ✓ |

Limits: `drift:total_water` ≤ 1e-12; `drift:mass_h` ≤ 1e-12.

Data: [tswe-moist.csv](tswe-moist.csv); sweep spec `workflows/verification/tswe-moist.yaml`.
