# Lie–Poisson compressible Euler: 1D Riemann problems with the minbee-limited wavespeed viscosity

The problems of the first study with the `wavespeed` coefficient limited by `limiter: minbee`
(total-energy indicator), with centered and WENO5 transport (transmissive ends, cfl 0.3, 20 to 400
cells). Against the plain `wavespeed` coefficient with centered transport, the L1 density error at
400 cells falls by a factor of 2.3 on Sod, 2.2 on Toro test 1, 3.2 on Toro test 2, 1.6 on modified
Sod and 1.2 on Lax's tube. On Sod and Toro test 1 this matches the `entropy-viscosity` coefficient
(5.2e-3 and 5.9e-3 against 5.3e-3 and 5.9e-3) without its oscillations at the contact. With the
limiter the reconstruction matters again: WENO5 is 10 to 16% more accurate than centered transport
on Sod, Toro test 1, modified Sod and Lax at 400 cells. The profiles stay close to monotone, with
small overshoots in u and T behind the shock on coarse grids and wiggles in the velocity plateau of
Lax's tube. The slow shock is worse than with the plain coefficient (density error 0.85 against
0.32 at 400 cells, growing from 100 cells), and with WENO5 it fails at 50 to 200 cells. Toro test 5
is unchanged with centered transport. With centered transport the velocity order of Toro test 1
drops to 0.32 from 200 to 400 cells, below the expected 0.45 (its shock is 0.06 from the right
end at t = 0.25; the cause is not checked). The problems that fail with the other coefficients
fail here too.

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
| `model.poisson_brackets[0].face_means` | `reconstruction` |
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
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `symmetric` (default) |
| `model.metric_brackets[0].target` | `diffusion` (default) |
| `model.metric_brackets[0].convex_limiter` | `false` (default) |
| `model.metric_brackets[0].low_order_substeps` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | `wavespeed` |
| `model.metric_brackets[0].coefficient.limiter` | `minbee` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter_variable` | `energy` (default) |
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

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact or reference solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact or reference solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-5.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact or reference solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-7.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact or reference solution.

No solution figure for leblanc, stationary-contact, toro-3, toro-4: every run failed.

## Results

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee.png)


**lax, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.022e-01 | – | 1.739e-01 | – | 2.198e-01 | – |
| 50 | 6.616e-02 | 0.47 | 8.544e-02 | 0.78 | 1.074e-01 | 0.78 |
| 100 | 4.234e-02 | 0.64 | 5.243e-02 | 0.70 | 7.049e-02 | 0.61 |
| 200 | 2.649e-02 | 0.68 | 2.974e-02 | 0.82 | 4.187e-02 | 0.75 |
| 400 | 1.546e-02 | 0.78 | 1.747e-02 | 0.77 | 2.491e-02 | 0.75 |

**lax, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.270e-01 | – | 1.694e-01 | – | 1.901e-01 | – |
| 50 | 7.921e-02 | 0.51 | 9.966e-02 | 0.58 | 1.102e-01 | 0.60 |
| 100 | 4.849e-02 | 0.71 | 5.780e-02 | 0.79 | 6.451e-02 | 0.77 |
| 200 | 2.993e-02 | 0.70 | 3.434e-02 | 0.75 | 3.911e-02 | 0.72 |
| 400 | 1.803e-02 | 0.73 | 2.189e-02 | 0.65 | 2.483e-02 | 0.66 |

**leblanc, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**leblanc, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**modified-sod, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.583e-02 | – | 9.159e-02 | – | 3.937e-02 | – |
| 50 | 2.431e-02 | 0.42 | 4.590e-02 | 0.75 | 2.031e-02 | 0.72 |
| 100 | 1.581e-02 | 0.62 | 2.815e-02 | 0.71 | 1.279e-02 | 0.67 |
| 200 | 9.333e-03 | 0.76 | 1.595e-02 | 0.82 | 7.253e-03 | 0.82 |
| 400 | 6.018e-03 | 0.63 | 9.897e-03 | 0.69 | 4.435e-03 | 0.71 |

**modified-sod, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.679e-02 | – | 9.959e-02 | – | 4.111e-02 | – |
| 50 | 2.363e-02 | 0.48 | 4.923e-02 | 0.77 | 2.195e-02 | 0.68 |
| 100 | 1.597e-02 | 0.57 | 2.975e-02 | 0.73 | 1.356e-02 | 0.69 |
| 200 | 9.550e-03 | 0.74 | 1.722e-02 | 0.79 | 7.853e-03 | 0.79 |
| 400 | 6.184e-03 | 0.63 | 1.094e-02 | 0.66 | 4.908e-03 | 0.68 |

**slow-shock, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 9.412e-01 | – | 6.263e-01 | – | 2.222e+00 | – |
| 50 | 5.104e-01 | 0.67 | 4.454e-01 | 0.37 | 1.489e+00 | 0.44 |
| 100 | 4.929e-01 | 0.05 | 4.163e-01 | 0.10 | 1.445e+00 | 0.04 |
| 200 | 4.849e-01 | 0.02 | 4.019e-01 | 0.05 | 1.423e+00 | 0.02 |
| 400 | 4.810e-01 | 0.01 | 3.947e-01 | 0.03 | 1.411e+00 | 0.01 |

**slow-shock, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.067e+00 | – | 1.543e+00 | – | 4.002e+00 | – |
| 50 | 5.491e-01 | 0.73 | 6.075e-01 | 1.02 | 2.012e+00 | 0.75 |
| 100 | 3.886e-01 | 0.50 | 3.750e-01 | 0.70 | 1.338e+00 | 0.59 |
| 200 | 3.172e-01 | 0.29 | 2.802e-01 | 0.42 | 1.023e+00 | 0.39 |
| 400 | 2.842e-01 | 0.16 | 2.375e-01 | 0.24 | 8.729e-01 | 0.23 |

**sod, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.580e-02 | – | 9.400e-02 | – | 4.154e-02 | – |
| 50 | 2.070e-02 | 0.60 | 4.022e-02 | 0.93 | 1.824e-02 | 0.90 |
| 100 | 1.290e-02 | 0.68 | 2.394e-02 | 0.75 | 1.057e-02 | 0.79 |
| 200 | 7.561e-03 | 0.77 | 1.269e-02 | 0.92 | 5.565e-03 | 0.93 |
| 400 | 4.278e-03 | 0.82 | 6.901e-03 | 0.88 | 2.961e-03 | 0.91 |

`riemann:rho`: last observed order 0.82 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.88 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.91 (expected ≥ 0.45) ✓

**sod, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.620e-02 | – | 9.737e-02 | – | 4.152e-02 | – |
| 50 | 2.090e-02 | 0.60 | 4.510e-02 | 0.84 | 1.942e-02 | 0.83 |
| 100 | 1.280e-02 | 0.71 | 2.581e-02 | 0.81 | 1.097e-02 | 0.82 |
| 200 | 7.597e-03 | 0.75 | 1.389e-02 | 0.89 | 5.838e-03 | 0.91 |
| 400 | 4.349e-03 | 0.80 | 7.790e-03 | 0.83 | 3.191e-03 | 0.87 |

`riemann:rho`: last observed order 0.80 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.83 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.87 (expected ≥ 0.45) ✓

**stationary-contact, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-contact, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-1, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.603e-02 | – | 7.496e-02 | – | 3.946e-02 | – |
| 50 | 2.273e-02 | 0.50 | 4.241e-02 | 0.62 | 1.962e-02 | 0.76 |
| 100 | 1.337e-02 | 0.77 | 2.222e-02 | 0.93 | 1.037e-02 | 0.92 |
| 200 | 7.494e-03 | 0.83 | 1.231e-02 | 0.85 | 5.439e-03 | 0.93 |
| 400 | 4.494e-03 | 0.74 | 7.193e-03 | 0.78 | 3.052e-03 | 0.83 |

`riemann:rho`: last observed order 0.74 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.78 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.83 (expected ≥ 0.45) ✓

**toro-1, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.571e-02 | – | 7.757e-02 | – | 3.904e-02 | – |
| 50 | 2.223e-02 | 0.52 | 4.461e-02 | 0.60 | 2.008e-02 | 0.73 |
| 100 | 1.340e-02 | 0.73 | 2.492e-02 | 0.84 | 1.070e-02 | 0.91 |
| 200 | 7.615e-03 | 0.82 | 1.387e-02 | 0.85 | 5.824e-03 | 0.88 |
| 400 | 4.574e-03 | 0.74 | 8.214e-03 | 0.76 | 3.324e-03 | 0.81 |

`riemann:rho`: last observed order 0.74 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.76 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.81 (expected ≥ 0.45) ✓

**toro-2, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 9.851e-02 | – | 1.808e-01 | – | 8.199e-02 | – |
| 50 | 4.054e-02 | 0.97 | 1.452e-01 | 0.24 | 3.649e-02 | 0.88 |
| 100 | 2.133e-02 | 0.93 | 9.852e-02 | 0.56 | 1.893e-02 | 0.95 |
| 200 | 1.222e-02 | 0.80 | 5.996e-02 | 0.72 | 9.554e-03 | 0.99 |
| 400 | 6.773e-03 | 0.85 | 3.679e-02 | 0.70 | 4.731e-03 | 1.01 |

`riemann:rho`: last observed order 0.85 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.70 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.01 (expected ≥ 0.45) ✓

**toro-2, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 9.983e-02 | – | 1.975e-01 | – | 7.735e-02 | – |
| 50 | 3.790e-02 | 1.06 | 1.485e-01 | 0.31 | 3.404e-02 | 0.90 |
| 100 | 1.964e-02 | 0.95 | 9.540e-02 | 0.64 | 1.769e-02 | 0.94 |
| 200 | 1.172e-02 | 0.74 | 5.449e-02 | 0.81 | 8.925e-03 | 0.99 |
| 400 | 6.650e-03 | 0.82 | 3.264e-02 | 0.74 | 4.422e-03 | 1.01 |

`riemann:rho`: last observed order 0.82 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.74 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.01 (expected ≥ 0.45) ✓

**toro-3, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-3, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-5, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.128e+00 | – | 1.380e+00 | – | 1.087e+02 | – |
| 50 | 1.600e+00 | 0.31 | 7.984e-01 | 0.60 | 7.493e+01 | 0.41 |
| 100 | 1.175e+00 | 0.45 | 6.197e-01 | 0.37 | 6.601e+01 | 0.18 |
| 200 | 9.957e-01 | 0.24 | 5.371e-01 | 0.21 | 6.566e+01 | 0.01 |
| 400 | 9.455e-01 | 0.07 | 5.389e-01 | -0.00 | 6.842e+01 | -0.06 |

**toro-5, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.511e+00 | – | 2.030e+00 | – | 2.072e+02 | – |
| 50 | 2.418e+00 | 0.04 | 1.654e+00 | 0.22 | 1.576e+02 | 0.30 |
| 100 | 1.802e+00 | 0.42 | 1.262e+00 | 0.39 | 1.217e+02 | 0.37 |
| 200 | 1.408e+00 | 0.36 | 9.884e-01 | 0.35 | 1.006e+02 | 0.27 |
| 400 | 1.135e+00 | 0.31 | 7.962e-01 | 0.31 | 8.644e+01 | 0.22 |

Data: [euler-riemann-minbee.csv](euler-riemann-minbee.csv); sweep spec `workflows/verification/euler-riemann-minbee.yaml`.
