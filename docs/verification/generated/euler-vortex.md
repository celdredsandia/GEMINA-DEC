# Lie–Poisson compressible Euler: convergence on the isentropic vortex

The isentropic vortex (2D, doubly periodic, advected diagonally to t = 1) without the metric
bracket, against its exact solution.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[16, 16]`, `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | `[10, 10]` |
| `mesh.origin` | `[-5, -5]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `isentropic-vortex` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.4` |
| `timestepping.final_time` | `1` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![convergence on the isentropic vortex](euler-vortex-solution-1.png)

Final rho (t = 1); the exact rho and the error (run minus exact).

## Results

![convergence on the isentropic vortex](euler-vortex.png)


**reconstruction=centered**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 6.771e-01 | – | 1.569e+00 | – | 8.997e-01 | – |
| 32 | 1.750e-01 | 1.95 | 4.323e-01 | 1.86 | 2.339e-01 | 1.94 |
| 64 | 4.495e-02 | 1.96 | 1.098e-01 | 1.98 | 6.018e-02 | 1.96 |
| 128 | 1.129e-02 | 1.99 | 2.755e-02 | 2.00 | 1.512e-02 | 1.99 |

`exact:rho`: last observed order 1.99 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.99 (expected ≥ 1.8) ✓

**reconstruction=weno5**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 5.056e-01 | – | 9.153e-01 | – | 6.821e-01 | – |
| 32 | 1.155e-01 | 2.13 | 1.837e-01 | 2.32 | 1.583e-01 | 2.11 |
| 64 | 2.739e-02 | 2.08 | 4.071e-02 | 2.17 | 3.776e-02 | 2.07 |
| 128 | 6.849e-03 | 2.00 | 1.005e-02 | 2.02 | 9.449e-03 | 2.00 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.02 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.00 (expected ≥ 1.8) ✓

Data: [euler-vortex.csv](euler-vortex.csv); sweep spec `workflows/verification/euler-vortex.yaml`.
