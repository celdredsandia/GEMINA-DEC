# Lie–Poisson compressible Euler: 2D Riemann problems (Lax–Liu)

Lax–Liu configurations on the unit square (64^2 cells at level `ci`, 128^2 at `full`;
centered transport, entropy viscosity, transmissive boundaries). The panels show the final
density, velocity, temperature, pressure, specific internal energy and specific entropy. There is no exact solution; the CTest gate compares configuration 3 with a 256^2 run.
The centered transport leaves grid-scale ripples behind the waves that the viscous
regularization does not remove at this resolution (see TODO.md).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[64, 64]` |
| `mesh.lengths` | `[1, 1]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.boundaries.default` | `transmissive` |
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
| `model.metric_brackets[0].coefficient.type` | `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `riemann-2d` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.3`, `0.25` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![2D Riemann problems (Lax–Liu)](euler-lax-liu-solution-1.png)

Final rho, u, v, T, p, e, s (t = 0.25).

## Results

| Run | `min_rho` | `max_mach` | `entropy` |
|---|---|---|---|
| config-3 | 1.110e-01 | 3.459e+00 | -5.061e-01 |
| config-4 | 4.967e-01 | 1.205e+00 | -1.159e-01 |
| config-6 | 4.442e-01 | 1.433e+00 | -4.024e+00 |
| config-12 | 5.313e-01 | 1.005e+00 | 1.565e-01 |

Data: [euler-lax-liu.csv](euler-lax-liu.csv); sweep spec `workflows/verification/euler-lax-liu.yaml`.
