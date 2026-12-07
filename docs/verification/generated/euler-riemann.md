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
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `velocity-jump` (default) |
| `model.metric_brackets[0].mass` | `1` (default) |
| `model.metric_brackets[0].momentum` | `1` (default) |
| `model.metric_brackets[0].entropy` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | swept: `wavespeed`, `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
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

## Solutions

![1D Riemann problems](euler-riemann-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems](euler-riemann-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems](euler-riemann-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, type=entropy-viscosity, cells = 100; slow-shock, type=entropy-viscosity, cells = 400.

![1D Riemann problems](euler-riemann-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems](euler-riemann-solution-5.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact solution.

![1D Riemann problems](euler-riemann-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact solution.

![1D Riemann problems](euler-riemann-solution-7.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact solution.

No solution figure for leblanc, stationary-contact, toro-3, toro-4: every run failed.

## Results

![1D Riemann problems](euler-riemann.png)


**lax, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.386e-01 | – | 2.312e-01 | – | 1.724e-01 | – |
| 50 | 9.979e-02 | 0.36 | 1.278e-01 | 0.65 | 9.814e-02 | 0.61 |
| 100 | 7.632e-02 | 0.39 | 8.210e-02 | 0.64 | 7.163e-02 | 0.45 |
| 200 | 5.585e-02 | 0.45 | 5.922e-02 | 0.47 | 5.575e-02 | 0.36 |
| 400 | 4.214e-02 | 0.41 | 4.961e-02 | 0.26 | 5.298e-02 | 0.07 |

**lax, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 8.178e-02 | – | 1.629e-01 | – | 2.194e-01 | – |
| 50 | 5.620e-02 | 0.41 | 1.218e-01 | 0.32 | 1.638e-01 | 0.32 |
| 100 | 4.387e-02 | 0.36 | 9.564e-02 | 0.35 | 1.314e-01 | 0.32 |
| 200 | 3.518e-02 | 0.32 | 7.839e-02 | 0.29 | 1.074e-01 | 0.29 |
| 400 | 2.862e-02 | 0.30 | 6.733e-02 | 0.22 | 8.966e-02 | 0.26 |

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
| 20 | 3.798e-02 | – | 1.241e-01 | – | 5.885e-02 | – |
| 50 | 3.532e-02 | 0.08 | 6.719e-02 | 0.67 | 3.990e-02 | 0.42 |
| 100 | 2.965e-02 | 0.25 | 4.885e-02 | 0.46 | 2.962e-02 | 0.43 |
| 200 | 2.200e-02 | 0.43 | 3.463e-02 | 0.50 | 2.202e-02 | 0.43 |
| 400 | 1.692e-02 | 0.38 | 3.065e-02 | 0.18 | 1.760e-02 | 0.32 |

**modified-sod, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.085e-02 | – | 6.982e-02 | – | 5.024e-02 | – |
| 50 | 2.530e-02 | 0.52 | 5.530e-02 | 0.25 | 3.733e-02 | 0.32 |
| 100 | 2.415e-02 | 0.07 | 4.423e-02 | 0.32 | 2.816e-02 | 0.41 |
| 200 | 1.916e-02 | 0.33 | 3.439e-02 | 0.36 | 2.409e-02 | 0.23 |
| 400 | 1.693e-02 | 0.18 | 3.100e-02 | 0.15 | 2.165e-02 | 0.15 |

**slow-shock, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.531e+00 | – | 2.075e+00 | – | 4.922e+00 | – |
| 50 | 3.296e-01 | 1.68 | 3.166e-01 | 2.05 | 9.738e-01 | 1.77 |
| 100 | 3.188e-01 | 0.05 | 2.844e-01 | 0.15 | 9.361e-01 | 0.06 |
| 200 | 3.169e-01 | 0.01 | 2.688e-01 | 0.08 | 9.243e-01 | 0.02 |
| 400 | 3.162e-01 | 0.00 | 2.611e-01 | 0.04 | 9.184e-01 | 0.01 |

**slow-shock, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.431e+00 | – | 2.623e+00 | – | 6.827e+00 | – |
| 50 | 1.288e+00 | 0.69 | 3.256e+00 | -0.24 | 4.499e+00 | 0.46 |
| 100 | failed | – | failed | – | failed | – |
| 200 | 2.195e+00 | – | 1.277e+00 | – | 6.447e+00 | – |
| 400 | failed | – | failed | – | failed | – |

**sod, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.834e-02 | – | 1.286e-01 | – | 6.510e-02 | – |
| 50 | 3.491e-02 | 0.36 | 6.609e-02 | 0.73 | 3.759e-02 | 0.60 |
| 100 | 2.630e-02 | 0.41 | 4.464e-02 | 0.57 | 2.550e-02 | 0.56 |
| 200 | 1.799e-02 | 0.55 | 2.784e-02 | 0.68 | 1.641e-02 | 0.64 |
| 400 | 1.179e-02 | 0.61 | 1.813e-02 | 0.62 | 1.075e-02 | 0.61 |

`riemann:rho`: last observed order 0.61 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.62 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.61 (expected ≥ 0.45) ✓

**sod, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.995e-02 | – | 7.643e-02 | – | 3.394e-02 | – |
| 50 | 1.466e-02 | 0.78 | 3.736e-02 | 0.78 | 1.708e-02 | 0.75 |
| 100 | 1.166e-02 | 0.33 | 3.048e-02 | 0.29 | 1.168e-02 | 0.55 |
| 200 | 7.830e-03 | 0.57 | 1.988e-02 | 0.62 | 7.549e-03 | 0.63 |
| 400 | 5.296e-03 | 0.56 | 1.358e-02 | 0.55 | 5.096e-03 | 0.57 |

`riemann:rho`: last observed order 0.56 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.55 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.57 (expected ≥ 0.45) ✓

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
| 20 | 5.153e-02 | – | 1.078e-01 | – | 6.662e-02 | – |
| 50 | 4.050e-02 | 0.26 | 7.363e-02 | 0.42 | 4.215e-02 | 0.50 |
| 100 | 2.917e-02 | 0.47 | 4.614e-02 | 0.67 | 2.741e-02 | 0.62 |
| 200 | 1.924e-02 | 0.60 | 2.895e-02 | 0.67 | 1.771e-02 | 0.63 |
| 400 | 1.301e-02 | 0.56 | 2.018e-02 | 0.52 | 1.192e-02 | 0.57 |

`riemann:rho`: last observed order 0.56 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.52 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.57 (expected ≥ 0.45) ✓

**toro-1, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.281e-02 | – | 7.098e-02 | – | 3.307e-02 | – |
| 50 | 2.022e-02 | 0.53 | 4.941e-02 | 0.40 | 2.031e-02 | 0.53 |
| 100 | 1.253e-02 | 0.69 | 3.147e-02 | 0.65 | 1.258e-02 | 0.69 |
| 200 | 8.361e-03 | 0.58 | 2.092e-02 | 0.59 | 8.137e-03 | 0.63 |
| 400 | 5.934e-03 | 0.49 | 1.501e-02 | 0.48 | 5.654e-03 | 0.53 |

`riemann:rho`: last observed order 0.49 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.48 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.53 (expected ≥ 0.45) ✓

**toro-2, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.487e-01 | – | 2.050e-01 | – | 1.092e-01 | – |
| 50 | 8.501e-02 | 0.61 | 1.592e-01 | 0.28 | 6.035e-02 | 0.65 |
| 100 | 5.125e-02 | 0.73 | 1.151e-01 | 0.47 | 3.791e-02 | 0.67 |
| 200 | 3.015e-02 | 0.77 | 7.686e-02 | 0.58 | 2.355e-02 | 0.69 |
| 400 | 1.789e-02 | 0.75 | 4.980e-02 | 0.63 | 1.435e-02 | 0.71 |

`riemann:rho`: last observed order 0.75 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.63 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.71 (expected ≥ 0.45) ✓

**toro-2, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 7.481e-02 | – | 1.316e-01 | – | 6.328e-02 | – |
| 50 | 2.830e-02 | 1.06 | 9.866e-02 | 0.31 | 2.388e-02 | 1.06 |
| 100 | 1.426e-02 | 0.99 | 7.065e-02 | 0.48 | 1.131e-02 | 1.08 |
| 200 | 6.963e-03 | 1.03 | 4.764e-02 | 0.57 | 5.397e-03 | 1.07 |
| 400 | 4.401e-03 | 0.66 | 3.217e-02 | 0.57 | 2.607e-03 | 1.05 |

`riemann:rho`: last observed order 0.66 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.57 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.05 (expected ≥ 0.45) ✓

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
| 20 | 2.040e+00 | – | 1.620e+00 | – | 1.425e+02 | – |
| 50 | 2.454e+00 | -0.20 | 1.049e+00 | 0.47 | 1.195e+02 | 0.19 |
| 100 | 2.177e+00 | 0.17 | 7.724e-01 | 0.44 | 1.004e+02 | 0.25 |
| 200 | 1.876e+00 | 0.21 | 6.687e-01 | 0.21 | 8.876e+01 | 0.18 |
| 400 | 1.579e+00 | 0.25 | 6.235e-01 | 0.10 | 8.182e+01 | 0.12 |

**toro-5, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.266e+00 | – | 3.309e+00 | – | 2.198e+02 | – |
| 50 | 3.142e+00 | -0.36 | 5.898e+00 | -0.63 | 3.023e+02 | -0.35 |
| 100 | 6.698e+00 | -1.09 | 4.469e+00 | 0.40 | 7.152e+02 | -1.24 |
| 200 | 9.731e+00 | -0.54 | 4.267e+00 | 0.07 | 1.208e+03 | -0.76 |
| 400 | 1.176e+01 | -0.27 | 5.417e+00 | -0.34 | 1.510e+03 | -0.32 |

Data: [euler-riemann.csv](euler-riemann.csv); sweep spec `workflows/verification/euler-riemann.yaml`.
