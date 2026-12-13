# Lie–Poisson compressible Euler: Quirk's odd-even decoupling test (perturbed grid line)

Quirk's test: a Mach 6 shock runs along a duct of 400 x 20 unit cells (inflow at the left,
transmissive at the right, slip walls at the sides) to t = 40. The vertices of the centre grid
line y = 10 are moved by +-1e-3 cell widths in alternation (`mesh.geometry: {type:
perturbed-line}`), the perturbation that makes some approximate Riemann solvers (Roe's, HLLC)
break the planar shock into the odd-even "carbuncle". The entropy-dissipation variant uses the
path linearization (`linearization: path`) and reconstructed face means: with the mean
linearization or the Gibbs-Duhem face means it fails in the first step. Neither variant
decouples: at t = 40 the shock is in the same cell of every row, at x = 246 as its speed 6
predicts, and the density varies across the duct by at most 1.6% (viscous regularization) and
0.4% (entropy dissipation). The centered transport leaves ripples of about 2% along the duct
behind the shock.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[400, 20]` |
| `mesh.lengths` | `[400, 20]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.geometry.type` | `perturbed-line` |
| `mesh.geometry.axis` | `1` |
| `mesh.geometry.position` | `10` |
| `mesh.geometry.amplitude` | `0.001` |
| `mesh.boundaries.x-low` | `inflow` |
| `mesh.boundaries.x-high` | `transmissive` |
| `mesh.boundaries.y-low` | `slip-wall` |
| `mesh.boundaries.y-high` | `slip-wall` |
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
| `initial-conditions.name` | `oblique-shock` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | `40` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![Quirk's odd-even decoupling test (perturbed grid line)](euler-quirk-duct-solution-1.png)

Final rho, p (t = 40).

## Results

| Run | `min_rho` | `min_T` | `max_mach` | `boundary_mass_rate_rho` |
|---|---|---|---|---|
| viscous-regularization | 1.400e+00 | 7.143e-01 | 1.790e+00 | 7.171e+02 |
| entropy-dissipation | 1.400e+00 | 7.143e-01 | 1.774e+00 | 7.171e+02 |

Data: [euler-quirk-duct.csv](euler-quirk-duct.csv); sweep spec `workflows/verification/euler-quirk-duct.yaml`.
