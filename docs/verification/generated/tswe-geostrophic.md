# Shallow water: geostrophic adjustment

A Gaussian height anomaly of 1% adjusting to geostrophic balance on the f-plane (12 hours,
SSPRK3 at cfl 0.4), against the exact solution of the linearized equations (Fourier–Bessel
sum), with WENO3 and centered transport. The nonlinear terms are about 1e-4 of the solution,
so the error must level off once the discretization error falls below them; up to 128 cells
both converge at second order, and the two reconstructions differ by less than 0.1% (the
flow is smooth and slow).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | `[1.0e7, 1.0e7]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `0.0001` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `weno3`, `centered` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `geostrophic-adjustment` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.4` |
| `timestepping.final_time` | `43200` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default) |

## Solutions

![geostrophic adjustment](tswe-geostrophic-solution-1.png)

Final h (t = 43200); the exact h and the error (run minus exact).

## Results

![geostrophic adjustment](tswe-geostrophic.png)


**reconstruction=weno3**

| cells | `error_m` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 5.301e-01 | – | 3.085e-04 | – |
| 64 | 1.597e-01 | 1.73 | 9.498e-05 | 1.70 |
| 128 | 3.991e-02 | 2.00 | 2.366e-05 | 2.01 |

`error_m`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

**reconstruction=centered**

| cells | `error_m` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 5.302e-01 | – | 3.086e-04 | – |
| 64 | 1.597e-01 | 1.73 | 9.501e-05 | 1.70 |
| 128 | 3.991e-02 | 2.00 | 2.366e-05 | 2.01 |

`error_m`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

Data: [tswe-geostrophic.csv](tswe-geostrophic.csv); sweep spec `workflows/verification/tswe-geostrophic.yaml`.
