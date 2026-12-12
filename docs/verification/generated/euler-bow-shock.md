# Lie–Poisson compressible Euler: bow shock in front of a cylinder (polar grid)

Mach 3 flow (rho 1.4, p 1, u = 3) past a cylinder of radius R = 0.5, on the half annulus
0.5 < r < 2 facing the flow (40 x 80 cells, t = 4): a slip wall on the cylinder, inflow on the
outer circle, transmissive on the outflow rays. Billig's correlation gives the shock stand-off
distance 0.386 exp(4.67 / M^2) R = 0.648 R, and the stagnation pressure is Rayleigh's pitot
pressure 12.06. With the viscous regularization the shock (half-height of the density jump on
the stagnation line) stands 0.68 R off the cylinder and the stagnation pressure is 12.0, but a
checkerboard grows in the free stream just ahead of the shock (density down to 1.0, Mach number
up to 3.6). The entropy-variable dissipation has no oscillations; its shock is spread over about
six cells and stands 0.75 R off, with stagnation pressure 11.3.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[40, 80]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.lengths` | `[1, 1]` (default) |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.geometry.type` | `annulus` |
| `mesh.geometry.radii` | `[0.5, 2]` |
| `mesh.geometry.angles` | `[90, 270]` |
| `mesh.boundaries.x-low` | `slip-wall` |
| `mesh.boundaries.x-high` | `inflow` |
| `mesh.boundaries.y-low` | `transmissive` |
| `mesh.boundaries.y-high` | `transmissive` |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | swept: `gibbs-duhem`, `reconstruction` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.metric_brackets[0].type` | swept: `viscous-regularization`, `entropy-dissipation` |
| `model.metric_brackets[0].stress` | `symmetric` (default, only where it applies) |
| `model.metric_brackets[0].target` | `diffusion` (default, only where it applies) |
| `model.metric_brackets[0].convex_limiter` | `false` (default, only where it applies) |
| `model.metric_brackets[0].low_order_substeps` | `1` (default, only where it applies) |
| `model.metric_brackets[0].reconstruction` | `jump` (only where it applies) |
| `model.metric_brackets[0].coefficient` | `1` (only where it applies) |
| `model.metric_brackets[0].linearization` | `path` (only where it applies) |
| `model.metric_brackets[0].weno_epsilon` | `1e-06` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.type` | `entropy-viscosity` (only where it applies) |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `uniform` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | `4` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![bow shock in front of a cylinder (polar grid)](euler-bow-shock-solution-1.png)

Final rho, p, s (t = 4).

## Results

| Run | `min_rho` | `min_T` | `max_mach` | `boundary_mass_rate_rho` |
|---|---|---|---|---|
| viscous-regularization | 1.006e+00 | 5.890e-01 | 3.616e+00 | 1.344e-01 |
| entropy-dissipation | 1.400e+00 | 7.143e-01 | 3.000e+00 | 1.462e-01 |

Data: [euler-bow-shock.csv](euler-bow-shock.csv); sweep spec `workflows/verification/euler-bow-shock.yaml`.
