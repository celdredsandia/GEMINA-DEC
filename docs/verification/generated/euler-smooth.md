# Lie–Poisson compressible Euler: convergence on a smooth wave

The entropy wave (a density wave carried at constant velocity and pressure, periodic, t = 1)
without the metric bracket, at cfl 0.4 with SSPRK3, for every reconstruction and both momentum
advection options. Values are L1 errors of the final density, velocity and pressure against the
exact solution (cell-centre values). WENO5 converges at second order, like the centered scheme;
raising the order of the face velocity (`transport.velocity_order: 4`) does not change that
(checked at 32 to 256 cells), so another part of the discrete bracket limits the order (see
TODO.md).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[32]`, `[64]`, `[128]`, `[256]` |
| `mesh.lengths` | `[1]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].momentum_advection` | swept: `adjoint-fiber`, `velocity-gradient` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `upwind`, `centered`, `weno3`, `weno5` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `entropy-wave` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.4` |
| `timestepping.final_time` | `1` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![convergence on a smooth wave](euler-smooth-solution-1.png)

final rho (t = 1), every resolution; black: exact or reference solution.

## Results

![convergence on a smooth wave](euler-smooth.png)


**reconstruction=upwind, momentum_advection=adjoint-fiber**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 6.011e-02 | – | 2.488e-02 | – | 1.010e-02 | – |
| 64 | 3.502e-02 | 0.78 | 1.643e-02 | 0.60 | 6.612e-03 | 0.61 |
| 128 | 1.898e-02 | 0.88 | 9.550e-03 | 0.78 | 3.825e-03 | 0.79 |
| 256 | 9.885e-03 | 0.94 | 5.163e-03 | 0.89 | 2.062e-03 | 0.89 |

`exact:rho`: last observed order 0.94 (expected ≥ 0.8) ✓

`exact:u`: last observed order 0.89 (expected ≥ 0.8) ✓

`exact:p`: last observed order 0.89 (expected ≥ 0.8) ✓

**reconstruction=upwind, momentum_advection=velocity-gradient**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 5.989e-02 | – | 2.463e-02 | – | 1.009e-02 | – |
| 64 | 3.512e-02 | 0.77 | 1.621e-02 | 0.60 | 6.612e-03 | 0.61 |
| 128 | 1.907e-02 | 0.88 | 9.404e-03 | 0.79 | 3.825e-03 | 0.79 |
| 256 | 9.945e-03 | 0.94 | 5.078e-03 | 0.89 | 2.062e-03 | 0.89 |

`exact:rho`: last observed order 0.94 (expected ≥ 0.8) ✓

`exact:u`: last observed order 0.89 (expected ≥ 0.8) ✓

`exact:p`: last observed order 0.89 (expected ≥ 0.8) ✓

**reconstruction=centered, momentum_advection=adjoint-fiber**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 5.020e-03 | – | 2.054e-04 | – | 1.690e-04 | – |
| 64 | 1.256e-03 | 2.00 | 5.931e-05 | 1.79 | 3.680e-05 | 2.20 |
| 128 | 3.142e-04 | 2.00 | 1.532e-05 | 1.95 | 8.985e-06 | 2.03 |
| 256 | 7.857e-05 | 2.00 | 3.858e-06 | 1.99 | 2.235e-06 | 2.01 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:u`: last observed order 1.99 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.01 (expected ≥ 1.8) ✓

**reconstruction=centered, momentum_advection=velocity-gradient**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 5.020e-03 | – | 2.054e-04 | – | 1.690e-04 | – |
| 64 | 1.256e-03 | 2.00 | 5.931e-05 | 1.79 | 3.680e-05 | 2.20 |
| 128 | 3.142e-04 | 2.00 | 1.532e-05 | 1.95 | 8.985e-06 | 2.03 |
| 256 | 7.857e-05 | 2.00 | 3.858e-06 | 1.99 | 2.235e-06 | 2.01 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:u`: last observed order 1.99 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.01 (expected ≥ 1.8) ✓

**reconstruction=weno3, momentum_advection=adjoint-fiber**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 2.491e-03 | – | 7.476e-04 | – | 3.457e-04 | – |
| 64 | 3.371e-04 | 2.89 | 9.199e-05 | 3.02 | 6.976e-05 | 2.31 |
| 128 | 4.331e-05 | 2.96 | 1.183e-05 | 2.96 | 1.697e-05 | 2.04 |
| 256 | 6.784e-06 | 2.67 | 1.920e-06 | 2.62 | 4.216e-06 | 2.01 |

`exact:rho`: last observed order 2.67 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.62 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.01 (expected ≥ 1.8) ✓

**reconstruction=weno3, momentum_advection=velocity-gradient**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 2.481e-03 | – | 7.364e-04 | – | 3.742e-04 | – |
| 64 | 3.329e-04 | 2.90 | 1.063e-04 | 2.79 | 7.897e-05 | 2.24 |
| 128 | 4.088e-05 | 3.03 | 2.089e-05 | 2.35 | 1.979e-05 | 2.00 |
| 256 | 5.494e-06 | 2.90 | 4.681e-06 | 2.16 | 4.981e-06 | 1.99 |

`exact:rho`: last observed order 2.90 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.16 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.99 (expected ≥ 1.8) ✓

**reconstruction=weno5, momentum_advection=adjoint-fiber**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 2.961e-04 | – | 1.423e-04 | – | 2.116e-04 | – |
| 64 | 7.049e-05 | 2.07 | 2.715e-05 | 2.39 | 6.430e-05 | 1.72 |
| 128 | 1.762e-05 | 2.00 | 6.226e-06 | 2.12 | 1.661e-05 | 1.95 |
| 256 | 4.411e-06 | 2.00 | 1.521e-06 | 2.03 | 4.183e-06 | 1.99 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.03 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.99 (expected ≥ 1.8) ✓

**reconstruction=weno5, momentum_advection=velocity-gradient**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 1.870e-04 | – | 3.011e-04 | – | 2.626e-04 | – |
| 64 | 4.850e-05 | 1.95 | 7.189e-05 | 2.07 | 7.691e-05 | 1.77 |
| 128 | 1.228e-05 | 1.98 | 1.768e-05 | 2.02 | 1.996e-05 | 1.95 |
| 256 | 3.081e-06 | 1.99 | 4.405e-06 | 2.00 | 5.033e-06 | 1.99 |

`exact:rho`: last observed order 1.99 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.99 (expected ≥ 1.8) ✓

Data: [euler-smooth.csv](euler-smooth.csv); sweep spec `workflows/verification/euler-smooth.yaml`.
