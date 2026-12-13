# Lie–Poisson compressible Euler: double Mach reflection (segmented and moving boundaries)

Woodward and Colella's Mach 10 shock at 60 degrees hitting a wall that starts at x = 1/6, on
[0, 4] x [0, 1] to t = 0.2 (240 x 60 cells at level `ci`, 480 x 120 at `full`; cfl 0.15, since at
0.3 the 240 x 60 run fails in its second step). The bottom face is
two segments, post-shock inflow left of x = 1/6 and a slip wall after it; the top face is a
`moving` inflow whose exterior state is the incident shock at each stage time (the
`oblique-shock` initial condition, defined at every time). There is no exact solution: compare the
positions of the incident shock at the top (x = 3.05) and of the Mach stem on the wall (about
x = 2.75 at t = 0.2) with the literature. The centered transport leaves ripples behind the waves.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[240, 60]` |
| `mesh.lengths` | `[4, 1]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.boundaries.x-low` | `inflow` |
| `mesh.boundaries.x-high` | `transmissive` |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `mesh.boundaries.y-low[0].type` | `inflow` |
| `mesh.boundaries.y-low[0].x` | `[0, 0.166667]` |
| `mesh.boundaries.y-low[1].type` | `slip-wall` |
| `mesh.boundaries.y-high.type` | `inflow` |
| `mesh.boundaries.y-high.moving` | `true` |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `gibbs-duhem` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `symmetric` (default) |
| `model.metric_brackets[0].target` | `diffusion` (default) |
| `model.metric_brackets[0].convex_limiter` | `false` (default) |
| `model.metric_brackets[0].low_order_substeps` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | swept: `entropy-viscosity`, `wavespeed` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `oblique-shock` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.15` |
| `timestepping.final_time` | `0.2` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![double Mach reflection (segmented and moving boundaries)](euler-double-mach-solution-1.png)

Final rho, p, s (t = 0.2).

## Results

| Run | `min_rho` | `min_T` | `max_mach` | `boundary_mass_rate_rho` |
|---|---|---|---|---|
| type=entropy-viscosity | 1.400e+00 | 7.143e-01 | 3.291e+00 | 1.515e+02 |
| type=wavespeed | 1.400e+00 | 7.143e-01 | 2.281e+00 | 1.516e+02 |

Data: [euler-double-mach.csv](euler-double-mach.csv); sweep spec `workflows/verification/euler-double-mach.yaml`.
