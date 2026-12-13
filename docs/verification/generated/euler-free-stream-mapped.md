# Lie–Poisson compressible Euler: free stream on a polar grid

A uniform flow (rho 1.4, u = 3, p 1) on the half annulus 0.5 < r < 2 (`mesh.geometry: {type:
annulus}`), with inflow of the same state on every face, to t = 0.1, with the viscous
regularization and with the first-order entropy-variable dissipation. On a rectilinear grid the
state stays uniform to round-off; on the curved grid it does not (DecLib++ evaluates the
Jacobian at face centres), and the free-stream error is the error of the grid. Values are L1
errors against the uniform state, cell volumes as weights. Both brackets converge at second
order (density error 3.1e-3 to 1.9e-4 with the viscous regularization, 2.2e-3 to 1.3e-4 with
the entropy-variable dissipation, from 16 x 32 to 64 x 128 cells).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[16, 32]`, `[32, 64]`, `[64, 128]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.lengths` | `[1, 1]` (default) |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.geometry.type` | `annulus` |
| `mesh.geometry.radii` | `[0.5, 2]` |
| `mesh.geometry.angles` | `[90, 270]` |
| `mesh.boundaries.default` | `inflow` |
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
| `timestepping.final_time` | `0.1` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![free stream on a polar grid](euler-free-stream-mapped-solution-1.png)

Final rho, p (t = 0.1); the exact rho and the error (run minus exact).

## Results

![free stream on a polar grid](euler-free-stream-mapped.png)


**viscous-regularization**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 3.123e-03 | – | 4.103e-04 | – | 3.123e-03 | – |
| 32 | 7.798e-04 | 2.00 | 1.314e-04 | 1.64 | 7.798e-04 | 2.00 |
| 64 | 1.934e-04 | 2.01 | 3.567e-05 | 1.88 | 1.934e-04 | 2.01 |

`exact:rho`: last observed order 2.01 (expected ≥ 1.8) ✓

`exact:u`: last observed order 1.88 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.01 (expected ≥ 1.8) ✓

**entropy-dissipation**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 2.230e-03 | – | 1.923e-04 | – | 2.230e-03 | – |
| 32 | 5.377e-04 | 2.05 | 5.264e-05 | 1.87 | 5.377e-04 | 2.05 |
| 64 | 1.295e-04 | 2.05 | 1.309e-05 | 2.01 | 1.295e-04 | 2.05 |

`exact:rho`: last observed order 2.05 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.01 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.05 (expected ≥ 1.8) ✓

Data: [euler-free-stream-mapped.csv](euler-free-stream-mapped.csv); sweep spec `workflows/verification/euler-free-stream-mapped.yaml`.
