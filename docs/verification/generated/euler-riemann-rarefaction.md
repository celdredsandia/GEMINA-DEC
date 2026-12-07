# Lie–Poisson compressible Euler: 1D Riemann problems, shock-only viscosity with WENO5 transport

The double rarefaction (Toro test 2) heats its near-vacuum center whenever the viscosity acts in
expansions: in the first few steps it brakes the two center cells and turns the kinetic energy of
the initial velocity jump into heat, an error independent of resolution (see the theory page
"Rarefactions and entropy-neutral regularization"). This study compares centered and WENO5
transport (smooth `tanh` upwind switch, width 0.05) with the `wavespeed` viscosity without a
limiter, with the per-channel van Leer limiter, and with the compression switch, which keeps the
viscosity only where the flow compresses (20 to 400 cells, 800 at level `full`; cfl 0.3,
transmissive ends). The WENO correction of the Lie-Poisson bracket is energy-conserving and makes
no entropy, and it keeps the drained center cells positive where centered transport fails.

- Toro test 2: WENO5 with the compression switch has an L1 internal-energy error of 3.2e-3 at 400
  cells, against 0.21 with plain `wavespeed` and 9.4e-2 with WENO5 and per-channel van Leer, and
  its center temperature is within 1% of the exact 0.0865 (0.36 with plain `wavespeed`). With
  centered transport the compression switch fails on Toro test 2.
- Sod and Toro test 1: WENO5 with the compression switch has the lowest density errors
  (3.2e-3 and 3.7e-3 at 400 cells) and internal-energy errors within 14% of WENO5 with van Leer,
  but 30 to 80% higher velocity and pressure errors.
- Lax and modified Sod: WENO5 with van Leer stays best (density 25 to 55% lower); the sonic
  rarefaction of modified Sod gets no viscosity with the switch.
- Toro test 5 and the slow shock are worse with the switch, and with WENO5 and either limiter the
  slow shock fails at 50 and 100 cells.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[50]`, `[100]`, `[400]` |
| `mesh.lengths` | swept: `[1]`, `[9]` |
| `mesh.origin` | `[0]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.boundaries.default` | `transmissive` |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `tanh` (only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `0.05` (only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `velocity-jump` (default) |
| `model.metric_brackets[0].mass` | `1` (default) |
| `model.metric_brackets[0].momentum` | `1` (default) |
| `model.metric_brackets[0].entropy` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | `wavespeed` |
| `model.metric_brackets[0].coefficient.limiter` | swept: `none`, `van-leer`, `compression` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter_variable` | `channel` (only where it applies) |
| `model.metric_brackets[0].coefficient.compression_threshold` | `0.01` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | swept: `1.4`, `1.66667` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `riemann` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.14`, `6`, `0.2`, `2`, `0.012`, `0.25`, `0.15`, `0.035` |

## Solutions

![1D Riemann problems, shock-only viscosity with WENO5 transport](euler-riemann-rarefaction-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, shock-only viscosity with WENO5 transport](euler-riemann-rarefaction-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, shock-only viscosity with WENO5 transport](euler-riemann-rarefaction-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, transport=reconstruction-weno5-upwind_switch-tanh-switch_width-0.05, coefficient=type-wavespeed-limiter-van-leer-limiter_variable-channel, cells = 100; slow-shock, transport=reconstruction-weno5-upwind_switch-tanh-switch_width-0.05, coefficient=type-wavespeed-limiter-compression, cells = 100.

![1D Riemann problems, shock-only viscosity with WENO5 transport](euler-riemann-rarefaction-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, shock-only viscosity with WENO5 transport](euler-riemann-rarefaction-solution-5.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact solution. Failed runs (not shown): toro-2, transport=reconstruction-centered, coefficient=type-wavespeed-limiter-compression, cells = 100.

![1D Riemann problems, shock-only viscosity with WENO5 transport](euler-riemann-rarefaction-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact solution. Failed runs (not shown): toro-2, transport=reconstruction-centered, coefficient=type-wavespeed-limiter-compression, cells = 400.

## Results

**`riemann:e` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, slow-shock, sod, toro-1, toro-5; bold: the best of a column)

| transport | coefficient | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| weno5 tanh 0.05 | wavespeed van-leer channel | 1.32 | **2.626e-01** | failed | **2.734e-02** | 1.082e+00 | **1.513e-02** | failed | **1.627e-02** | 9.368e-02 | failed | failed | 1.611e+01 |
| centered | wavespeed van-leer channel | 1.41 | 3.365e-01 | failed | 3.714e-02 | 9.530e-01 | 1.879e-02 | failed | 2.188e-02 | 1.046e-01 | failed | failed | **9.109e+00** |
| weno5 tanh 0.05 | wavespeed compression | 1.64 | 3.617e-01 | failed | 4.777e-02 | 9.749e-01 | 1.562e-02 | failed | 1.860e-02 | 3.247e-03 | failed | failed | 2.260e+01 |
| centered | wavespeed compression | 1.81 | 4.505e-01 | failed | 5.458e-02 | 2.026e+00 | 1.916e-02 | failed | 2.276e-02 | failed | failed | failed | 9.340e+00 |
| weno5 tanh 0.05 | wavespeed none | 2.19 | 6.978e-01 | failed | 7.319e-02 | **3.590e-01** | 4.523e-02 | failed | 5.120e-02 | 2.070e-01 | failed | failed | 1.519e+01 |
| centered | wavespeed none | 2.25 | 7.098e-01 | failed | 7.251e-02 | 4.743e-01 | 4.537e-02 | failed | 5.136e-02 | 2.111e-01 | failed | failed | 1.324e+01 |

**`riemann:rho` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, slow-shock, sod, toro-1, toro-5; bold: the best of a column)

| transport | coefficient | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| weno5 tanh 0.05 | wavespeed compression | 1.34 | 1.890e-02 | failed | 8.575e-03 | 5.766e-01 | **3.171e-03** | failed | **3.669e-03** | 2.999e-03 | failed | failed | 1.609e+00 |
| weno5 tanh 0.05 | wavespeed van-leer channel | 1.37 | **1.496e-02** | failed | **5.576e-03** | 8.197e-01 | 3.478e-03 | failed | 3.673e-03 | 5.146e-03 | failed | failed | 2.284e+00 |
| centered | wavespeed van-leer channel | 1.37 | 2.314e-02 | failed | 7.103e-03 | 4.451e-01 | 4.164e-03 | failed | 4.698e-03 | 5.160e-03 | failed | failed | 1.434e+00 |
| centered | wavespeed compression | 1.85 | 2.808e-02 | failed | 1.310e-02 | 1.784e+00 | 3.739e-03 | failed | 4.345e-03 | failed | failed | failed | **1.142e+00** |
| centered | wavespeed none | 2.37 | 4.214e-02 | failed | 1.692e-02 | 3.162e-01 | 1.179e-02 | failed | 1.301e-02 | 1.789e-02 | failed | failed | 1.579e+00 |
| weno5 tanh 0.05 | wavespeed none | 2.38 | 4.105e-02 | failed | 1.710e-02 | **2.778e-01** | 1.179e-02 | failed | 1.300e-02 | 1.769e-02 | failed | failed | 1.889e+00 |

**`riemann:u` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, slow-shock, sod, toro-1, toro-5; bold: the best of a column)

| transport | coefficient | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| weno5 tanh 0.05 | wavespeed van-leer channel | 1.40 | **2.156e-02** | failed | **9.686e-03** | 6.278e-01 | **5.719e-03** | failed | **5.866e-03** | 2.666e-02 | failed | failed | 1.552e+00 |
| centered | wavespeed van-leer channel | 1.98 | 4.645e-02 | failed | 1.582e-02 | 1.186e+00 | 7.942e-03 | failed | 9.747e-03 | 3.172e-02 | failed | failed | 8.155e-01 |
| weno5 tanh 0.05 | wavespeed compression | 2.14 | 3.450e-02 | failed | 2.381e-02 | 6.773e-01 | 9.228e-03 | failed | 1.055e-02 | 1.167e-02 | failed | failed | 1.602e+00 |
| centered | wavespeed none | 2.15 | 4.961e-02 | failed | 3.065e-02 | 2.611e-01 | 1.813e-02 | failed | 2.018e-02 | 4.980e-02 | failed | failed | **6.235e-01** |
| weno5 tanh 0.05 | wavespeed none | 2.18 | 4.625e-02 | failed | 3.180e-02 | **2.079e-01** | 1.827e-02 | failed | 2.033e-02 | 4.820e-02 | failed | failed | 8.558e-01 |
| centered | wavespeed compression | 2.51 | 6.710e-02 | failed | 2.714e-02 | 2.165e+00 | 8.891e-03 | failed | 1.036e-02 | failed | failed | failed | 6.264e-01 |

**`riemann:p` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, slow-shock, sod, toro-1, toro-5; bold: the best of a column)

| transport | coefficient | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| weno5 tanh 0.05 | wavespeed van-leer channel | 1.35 | **2.522e-02** | failed | **5.687e-03** | 2.518e+00 | **2.839e-03** | failed | **2.970e-03** | 3.422e-03 | failed | failed | 1.760e+02 |
| centered | wavespeed van-leer channel | 1.48 | 5.235e-02 | failed | 8.358e-03 | 1.152e+00 | 3.919e-03 | failed | 4.499e-03 | 3.827e-03 | failed | failed | 1.044e+02 |
| weno5 tanh 0.05 | wavespeed compression | 1.69 | 4.235e-02 | failed | 1.173e-02 | 2.085e+00 | 3.710e-03 | failed | 4.354e-03 | 1.175e-03 | failed | failed | 1.191e+02 |
| centered | wavespeed compression | 2.16 | 7.665e-02 | failed | 1.641e-02 | 5.798e+00 | 3.539e-03 | failed | 4.207e-03 | failed | failed | failed | **8.069e+01** |
| centered | wavespeed none | 2.17 | 5.298e-02 | failed | 1.760e-02 | 9.184e-01 | 1.075e-02 | failed | 1.192e-02 | 1.435e-02 | failed | failed | 8.182e+01 |
| weno5 tanh 0.05 | wavespeed none | 2.23 | 4.820e-02 | failed | 1.809e-02 | **8.912e-01** | 1.082e-02 | failed | 1.200e-02 | 1.420e-02 | failed | failed | 1.060e+02 |

**`riemann:e` at cells = 100** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-5; bold: the best of a column)

| transport | coefficient | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| centered | wavespeed van-leer channel | 1.10 | 6.134e-01 | failed | 5.696e-02 | 9.783e-01 | 4.118e-02 | failed | 4.503e-02 | 2.606e-01 | failed | failed | **1.067e+01** |
| weno5 tanh 0.05 | wavespeed van-leer channel | 1.20 | **5.496e-01** | failed | **5.414e-02** | failed | 3.962e-02 | failed | 4.287e-02 | 2.345e-01 | failed | failed | 2.087e+01 |
| centered | wavespeed compression | 1.24 | 7.099e-01 | failed | 7.359e-02 | 1.420e+00 | 3.974e-02 | failed | 4.293e-02 | failed | failed | failed | 1.377e+01 |
| weno5 tanh 0.05 | wavespeed compression | 1.29 | 7.706e-01 | failed | 5.740e-02 | failed | **3.553e-02** | failed | **3.740e-02** | 1.390e-02 | failed | failed | 2.531e+01 |
| centered | wavespeed none | 2.31 | 1.220e+00 | failed | 1.154e-01 | 5.196e-01 | 9.122e-02 | failed | 1.009e-01 | 4.165e-01 | failed | failed | 2.142e+01 |
| weno5 tanh 0.05 | wavespeed none | 2.42 | 1.243e+00 | failed | 1.136e-01 | 1.060e+00 | 9.081e-02 | failed | 1.003e-01 | 4.058e-01 | failed | failed | 2.704e+01 |

**`riemann:rho` at cells = 100** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-5; bold: the best of a column)

| transport | coefficient | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| centered | wavespeed van-leer channel | 1.11 | **3.879e-02** | failed | 1.388e-02 | 7.097e-01 | 1.127e-02 | failed | 1.162e-02 | 2.074e-02 | failed | failed | **1.546e+00** |
| centered | wavespeed compression | 1.18 | 4.896e-02 | failed | 2.067e-02 | 1.315e+00 | 9.300e-03 | failed | 9.673e-03 | failed | failed | failed | 1.644e+00 |
| weno5 tanh 0.05 | wavespeed compression | 1.19 | 5.473e-02 | failed | 1.477e-02 | failed | **8.859e-03** | failed | **8.958e-03** | 1.134e-02 | failed | failed | 2.439e+00 |
| weno5 tanh 0.05 | wavespeed van-leer channel | 1.27 | 3.921e-02 | failed | **1.350e-02** | failed | 1.110e-02 | failed | 1.149e-02 | 1.717e-02 | failed | failed | 3.141e+00 |
| centered | wavespeed none | 2.26 | 7.632e-02 | failed | 2.965e-02 | 3.188e-01 | 2.630e-02 | failed | 2.917e-02 | 5.125e-02 | failed | failed | 2.177e+00 |
| weno5 tanh 0.05 | wavespeed none | 2.44 | 8.277e-02 | failed | 2.955e-02 | 9.644e-01 | 2.635e-02 | failed | 2.916e-02 | 5.084e-02 | failed | failed | 2.963e+00 |

Data: [euler-riemann-rarefaction.csv](euler-riemann-rarefaction.csv); sweep spec `workflows/verification/euler-riemann-rarefaction.yaml`.
