# Lie–Poisson compressible Euler: boundary budgets

Slip walls close the bracket's fluxes, so mass is conserved to round-off and the entropy never
decreases (Sod reflecting off both walls to t = 0.6, and a 2D quadrant problem at rest in a closed box to t = 0.5).
Sod with transmissive ends conserves mass until a wave reaches an end (not before t = 0.2); the
wall-reflection run takes in mass through its inflow face, which `boundary_mass_rate_rho`
reports. Its profiles show odd-even oscillations behind the reflected shock, which moves slowly
(the noise of the slow-shock Riemann problem), and ahead of it waves of two cells' length of about 2% in
density, which the start at the wall emits and the centred transport carries against the flow:
they reach the inflow face at the end of the run. The face itself keeps the state to round-off.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | swept: `1`, `2` |
| `mesh.cells` | swept: `[400]`, `[32, 32]` |
| `mesh.lengths` | swept: `[1]`, `[1, 1]` |
| `mesh.origin` | swept: `[0]`, `[0, 0]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.boundaries.default` | swept: `slip-wall`, `transmissive` |
| `mesh.boundaries.x-low` | `inflow` (only where it applies) |
| `mesh.boundaries.x-high` | `slip-wall` (only where it applies) |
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
| `initial-conditions.name` | swept: `riemann`, `riemann-2d` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.6`, `0.2`, `0.5` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![boundary budgets](euler-boundaries-solution-1.png)

**sod-walls**: final rho, u, T, p, e, s (t = 0.6).

![boundary budgets](euler-boundaries-solution-2.png)

**sod-transmissive**: final rho, u, T, p, e, s (t = 0.2); black: exact or reference solution.

![boundary budgets](euler-boundaries-solution-3.png)

**wall-reflection-inflow**: final rho, u, T, p, e, s (t = 0.5).

![boundary budgets](euler-boundaries-solution-4.png)

Final rho, u, v, T, p, e, s (t = 0.5).

## Results

| Run | `drift:mass_rho` | `decrease:entropy` | `boundary_mass_rate_rho` |
|---|---|---|---|
| sod-walls | 4.796e-14 ✓ | 0 ✓ | – |
| sod-transmissive | 1.362e-14 ✓ | 0 ✓ | 9.913e-14 |
| wall-reflection-inflow | 5.000e-01 | 3.741e-04 | 9.939e-01 |
| quadrant-walls | 9.851e-15 ✓ | 0 ✓ | – |

Limits: `drift:mass_rho` ≤ 1e-13 (sod-walls), 1e-13 (quadrant-walls), 1e-13 (sod-transmissive); `decrease:entropy` ≤ 1e-13 (sod-walls), 1e-13 (quadrant-walls), 1e-13 (sod-transmissive).

Data: [euler-boundaries.csv](euler-boundaries.csv); sweep spec `workflows/verification/euler-boundaries.yaml`.
