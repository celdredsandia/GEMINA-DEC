# Lie–Poisson compressible Euler: 1D Riemann problems

Every 1D Riemann problem of the reference data (centered transport, the viscous regularization
with the `wavespeed` or `entropy-viscosity` coefficient, transmissive ends, cfl 0.3). Values are
L1 errors against the exact cell averages. The figures show density, velocity, temperature,
pressure, specific internal energy e = c_v T and specific entropy s = c_v ln(p / rho^gamma) at
every resolution from 20 to 400 cells. The `wavespeed` coefficient gives monotone, smeared
profiles; the `entropy-viscosity` coefficient is sharper but leaves oscillations at the contact
and behind the shock that do not shrink with resolution, and undershoots in the specific
entropy there (see TODO.md). Solutions with shocks and contacts converge at first
order at best; Sod, Toro test 1 and the double rarefaction (Toro test 2) reach order 0.5 to 0.7 in
every variable. Lax's tube and the modified Sod problem (sonic rarefaction) converge slowly
(orders 0.1 to 0.4), Toro test 5 and the slow shock do not converge at these resolutions, and
problems with pressure ratios of 10^5 or more across the initial jump (Toro tests 3 and 4, the
stationary contact, LeBlanc) fail in the first steps. These are listed in TODO.md; only the
converging problems carry an expected order.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[20]`, `[50]`, `[100]`, `[200]`, `[400]` |
| `mesh.lengths` | swept: `[1]`, `[9]` |
| `mesh.origin` | `[0]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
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
| `model.metric_brackets[0].coefficient.type` | swept: `wavespeed`, `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | swept: `1.4`, `1.66667` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `riemann` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.14`, `6`, `0.2`, `2`, `0.012`, `0.25`, `0.15`, `0.035` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![1D Riemann problems](euler-riemann-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact or reference solution.

![1D Riemann problems](euler-riemann-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D Riemann problems](euler-riemann-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact or reference solution.

![1D Riemann problems](euler-riemann-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D Riemann problems](euler-riemann-solution-5.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact or reference solution.

![1D Riemann problems](euler-riemann-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![1D Riemann problems](euler-riemann-solution-7.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact or reference solution.

No solution figure for leblanc, stationary-contact, toro-3, toro-4: every run failed.

## Results

![1D Riemann problems](euler-riemann.png)


**lax, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.348e-01 | – | 1.822e-01 | – | 2.200e-01 | – |
| 50 | 9.051e-02 | 0.44 | 1.104e-01 | 0.55 | 1.277e-01 | 0.59 |
| 100 | 6.558e-02 | 0.46 | 6.999e-02 | 0.66 | 8.174e-02 | 0.64 |
| 200 | 4.731e-02 | 0.47 | 4.386e-02 | 0.67 | 5.176e-02 | 0.66 |
| 400 | 3.199e-02 | 0.56 | 2.573e-02 | 0.77 | 3.143e-02 | 0.72 |

**lax, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 7.337e-02 | – | 1.175e-01 | – | 1.469e-01 | – |
| 50 | 4.363e-02 | 0.57 | 6.307e-02 | 0.68 | 8.905e-02 | 0.55 |
| 100 | 3.043e-02 | 0.52 | 4.532e-02 | 0.48 | 6.927e-02 | 0.36 |
| 200 | 2.273e-02 | 0.42 | 3.313e-02 | 0.45 | 5.137e-02 | 0.43 |
| 400 | 1.593e-02 | 0.51 | 2.599e-02 | 0.35 | 4.019e-02 | 0.35 |

**leblanc, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**leblanc, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**modified-sod, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.645e-02 | – | 1.535e-01 | – | 6.423e-02 | – |
| 50 | 3.832e-02 | 0.21 | 8.431e-02 | 0.65 | 4.143e-02 | 0.48 |
| 100 | 3.114e-02 | 0.30 | 5.318e-02 | 0.66 | 2.801e-02 | 0.57 |
| 200 | 2.197e-02 | 0.50 | 3.070e-02 | 0.79 | 1.741e-02 | 0.69 |
| 400 | 1.511e-02 | 0.54 | 1.764e-02 | 0.80 | 1.069e-02 | 0.70 |

**modified-sod, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.658e-02 | – | 6.657e-02 | – | 4.323e-02 | – |
| 50 | 2.073e-02 | 0.62 | 4.544e-02 | 0.42 | 2.917e-02 | 0.43 |
| 100 | 1.895e-02 | 0.13 | 3.501e-02 | 0.38 | 2.065e-02 | 0.50 |
| 200 | 1.300e-02 | 0.54 | 2.279e-02 | 0.62 | 1.420e-02 | 0.54 |
| 400 | 1.005e-02 | 0.37 | 1.584e-02 | 0.53 | 1.080e-02 | 0.40 |

**slow-shock, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 8.030e-01 | – | 4.991e-01 | – | 1.402e+00 | – |
| 50 | 1.101e-01 | 2.17 | 1.200e-01 | 1.56 | 3.265e-01 | 1.59 |
| 100 | 5.368e-02 | 1.04 | 5.850e-02 | 1.04 | 1.590e-01 | 1.04 |
| 200 | 2.548e-02 | 1.08 | 2.777e-02 | 1.07 | 7.531e-02 | 1.08 |
| 400 | 1.155e-02 | 1.14 | 1.393e-02 | 0.99 | 3.360e-02 | 1.16 |

**slow-shock, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.581e+00 | – | 2.494e+00 | – | 5.227e+00 | – |
| 50 | 2.053e+00 | -0.28 | 3.631e+00 | -0.41 | 7.401e+00 | -0.38 |
| 100 | 1.858e+00 | 0.14 | 2.322e+00 | 0.64 | 6.096e+00 | 0.28 |
| 200 | 1.526e+00 | 0.28 | 2.734e+00 | -0.24 | 5.072e+00 | 0.27 |
| 400 | 1.876e+00 | -0.30 | 3.479e+00 | -0.35 | 6.366e+00 | -0.33 |

**sod, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.609e-02 | – | 1.470e-01 | – | 6.470e-02 | – |
| 50 | 3.347e-02 | 0.35 | 7.690e-02 | 0.71 | 3.727e-02 | 0.60 |
| 100 | 2.574e-02 | 0.38 | 4.997e-02 | 0.62 | 2.454e-02 | 0.60 |
| 200 | 1.799e-02 | 0.52 | 2.942e-02 | 0.76 | 1.508e-02 | 0.70 |
| 400 | 1.174e-02 | 0.62 | 1.692e-02 | 0.80 | 9.064e-03 | 0.73 |

`riemann:rho`: last observed order 0.62 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.80 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.73 (expected ≥ 0.45) ✓

**sod, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.278e-02 | – | 7.674e-02 | – | 3.522e-02 | – |
| 50 | 1.655e-02 | 0.75 | 4.116e-02 | 0.68 | 1.957e-02 | 0.64 |
| 100 | 1.271e-02 | 0.38 | 3.036e-02 | 0.44 | 1.241e-02 | 0.66 |
| 200 | 7.983e-03 | 0.67 | 1.909e-02 | 0.67 | 7.534e-03 | 0.72 |
| 400 | 5.143e-03 | 0.63 | 1.194e-02 | 0.68 | 4.669e-03 | 0.69 |

`riemann:rho`: last observed order 0.63 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.68 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.69 (expected ≥ 0.45) ✓

**stationary-contact, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-contact, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-1, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.879e-02 | – | 1.244e-01 | – | 6.570e-02 | – |
| 50 | 3.891e-02 | 0.25 | 8.209e-02 | 0.45 | 4.112e-02 | 0.51 |
| 100 | 2.873e-02 | 0.44 | 5.056e-02 | 0.70 | 2.591e-02 | 0.67 |
| 200 | 1.921e-02 | 0.58 | 2.963e-02 | 0.77 | 1.568e-02 | 0.72 |
| 400 | 1.276e-02 | 0.59 | 1.764e-02 | 0.75 | 9.574e-03 | 0.71 |

`riemann:rho`: last observed order 0.59 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.75 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.71 (expected ≥ 0.45) ✓

**toro-1, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.473e-02 | – | 7.723e-02 | – | 3.485e-02 | – |
| 50 | 2.147e-02 | 0.53 | 4.842e-02 | 0.51 | 2.111e-02 | 0.55 |
| 100 | 1.299e-02 | 0.72 | 3.176e-02 | 0.61 | 1.325e-02 | 0.67 |
| 200 | 8.514e-03 | 0.61 | 2.020e-02 | 0.65 | 8.135e-03 | 0.70 |
| 400 | 5.721e-03 | 0.57 | 1.292e-02 | 0.65 | 5.029e-03 | 0.69 |

`riemann:rho`: last observed order 0.57 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.65 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.69 (expected ≥ 0.45) ✓

**toro-2, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.402e-01 | – | 2.892e-01 | – | 9.789e-02 | – |
| 50 | 7.392e-02 | 0.70 | 2.297e-01 | 0.25 | 5.250e-02 | 0.68 |
| 100 | 4.459e-02 | 0.73 | 1.597e-01 | 0.52 | 3.286e-02 | 0.68 |
| 200 | 2.799e-02 | 0.67 | 9.972e-02 | 0.68 | 2.067e-02 | 0.67 |
| 400 | 1.898e-02 | 0.56 | 5.864e-02 | 0.77 | 1.278e-02 | 0.69 |

`riemann:rho`: last observed order 0.56 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.77 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.69 (expected ≥ 0.45) ✓

**toro-2, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 8.815e-02 | – | 1.934e-01 | – | 7.025e-02 | – |
| 50 | 2.953e-02 | 1.19 | 1.167e-01 | 0.55 | 2.734e-02 | 1.03 |
| 100 | 1.650e-02 | 0.84 | 7.133e-02 | 0.71 | 1.333e-02 | 1.04 |
| 200 | 9.063e-03 | 0.86 | 4.405e-02 | 0.70 | 6.392e-03 | 1.06 |
| 400 | 4.898e-03 | 0.89 | 3.035e-02 | 0.54 | 3.065e-03 | 1.06 |

`riemann:rho`: last observed order 0.89 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.54 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.06 (expected ≥ 0.45) ✓

**toro-3, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-3, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-5, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.367e+00 | – | 1.740e+00 | – | 1.501e+02 | – |
| 50 | 1.863e+00 | 0.26 | 8.868e-01 | 0.74 | 7.956e+01 | 0.69 |
| 100 | 1.351e+00 | 0.46 | 4.849e-01 | 0.87 | 4.556e+01 | 0.80 |
| 200 | 9.148e-01 | 0.56 | 2.369e-01 | 1.03 | 2.020e+01 | 1.17 |
| 400 | 6.279e-01 | 0.54 | 1.250e-01 | 0.92 | 1.138e+01 | 0.83 |

**toro-5, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.562e+00 | – | 1.546e+00 | – | 8.794e+01 | – |
| 50 | 1.244e+00 | 0.25 | 9.054e-01 | 0.58 | 6.818e+01 | 0.28 |
| 100 | 1.154e+00 | 0.11 | 1.484e+00 | -0.71 | 9.308e+01 | -0.45 |
| 200 | 1.176e+00 | -0.03 | 1.584e+00 | -0.09 | 9.513e+01 | -0.03 |
| 400 | 1.021e+00 | 0.20 | 1.631e+00 | -0.04 | 8.699e+01 | 0.13 |

Data: [euler-riemann.csv](euler-riemann.csv); sweep spec `workflows/verification/euler-riemann.yaml`.
