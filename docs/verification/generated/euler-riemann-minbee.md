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
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default, only where it applies) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `velocity-jump` (default) |
| `model.metric_brackets[0].mass` | `1` (default) |
| `model.metric_brackets[0].momentum` | `1` (default) |
| `model.metric_brackets[0].entropy` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | `wavespeed` |
| `model.metric_brackets[0].coefficient.limiter` | `minbee` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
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

## Solutions

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, reconstruction=weno5, cells = 50; slow-shock, reconstruction=weno5, cells = 100; slow-shock, reconstruction=weno5, cells = 200.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-5.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact solution.

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee-solution-7.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact solution.

No solution figure for leblanc, stationary-contact, toro-3, toro-4: every run failed.

## Results

![1D Riemann problems with the minbee-limited wavespeed viscosity](euler-riemann-minbee.png)


**lax, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.193e-01 | – | 1.589e-01 | – | 1.289e-01 | – |
| 50 | 8.107e-02 | 0.42 | 8.759e-02 | 0.65 | 6.049e-02 | 0.83 |
| 100 | 6.083e-02 | 0.41 | 5.860e-02 | 0.58 | 5.102e-02 | 0.25 |
| 200 | 4.487e-02 | 0.44 | 4.679e-02 | 0.32 | 4.704e-02 | 0.12 |
| 400 | 3.417e-02 | 0.39 | 4.391e-02 | 0.09 | 4.745e-02 | -0.01 |

**lax, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.342e-01 | – | 2.028e-01 | – | 2.468e-01 | – |
| 50 | 9.747e-02 | 0.35 | 1.306e-01 | 0.48 | 1.472e-01 | 0.56 |
| 100 | 6.875e-02 | 0.50 | 7.580e-02 | 0.78 | 8.635e-02 | 0.77 |
| 200 | 4.489e-02 | 0.61 | 4.530e-02 | 0.74 | 5.536e-02 | 0.64 |
| 400 | 2.911e-02 | 0.63 | 2.657e-02 | 0.77 | 3.193e-02 | 0.79 |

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
| 20 | 3.395e-02 | – | 7.484e-02 | – | 4.704e-02 | – |
| 50 | 2.654e-02 | 0.27 | 3.939e-02 | 0.70 | 2.624e-02 | 0.64 |
| 100 | 1.887e-02 | 0.49 | 3.195e-02 | 0.30 | 1.895e-02 | 0.47 |
| 200 | 1.326e-02 | 0.51 | 2.406e-02 | 0.41 | 1.454e-02 | 0.38 |
| 400 | 1.046e-02 | 0.34 | 2.272e-02 | 0.08 | 1.217e-02 | 0.26 |

**modified-sod, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.325e-02 | – | 7.344e-02 | – | 4.321e-02 | – |
| 50 | 2.307e-02 | 0.40 | 3.728e-02 | 0.74 | 2.355e-02 | 0.66 |
| 100 | 1.618e-02 | 0.51 | 2.865e-02 | 0.38 | 1.633e-02 | 0.53 |
| 200 | 1.108e-02 | 0.55 | 1.977e-02 | 0.54 | 1.189e-02 | 0.46 |
| 400 | 8.759e-03 | 0.34 | 1.858e-02 | 0.09 | 1.005e-02 | 0.24 |

**slow-shock, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.681e+00 | – | 2.388e+00 | – | 5.362e+00 | – |
| 50 | 9.766e-01 | 0.59 | 1.670e+00 | 0.39 | 3.208e+00 | 0.56 |
| 100 | 5.014e-01 | 0.96 | 1.123e+00 | 0.57 | 1.478e+00 | 1.12 |
| 200 | 7.830e-01 | -0.64 | 8.370e-01 | 0.42 | 2.414e+00 | -0.71 |
| 400 | 8.497e-01 | -0.12 | 7.336e-01 | 0.19 | 2.556e+00 | -0.08 |

**slow-shock, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.759e+00 | – | 3.112e+00 | – | 5.884e+00 | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | 7.636e-01 | – | 6.379e-01 | – | 2.483e+00 | – |

**sod, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.798e-02 | – | 8.481e-02 | – | 4.193e-02 | – |
| 50 | 2.175e-02 | 0.61 | 3.477e-02 | 0.97 | 1.946e-02 | 0.84 |
| 100 | 1.357e-02 | 0.68 | 2.274e-02 | 0.61 | 1.168e-02 | 0.74 |
| 200 | 8.176e-03 | 0.73 | 1.345e-02 | 0.76 | 6.766e-03 | 0.79 |
| 400 | 5.195e-03 | 0.65 | 9.254e-03 | 0.54 | 4.467e-03 | 0.60 |

`riemann:rho`: last observed order 0.65 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.54 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.60 (expected ≥ 0.45) ✓

**sod, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.780e-02 | – | 8.891e-02 | – | 4.245e-02 | – |
| 50 | 2.115e-02 | 0.63 | 3.794e-02 | 0.93 | 1.935e-02 | 0.86 |
| 100 | 1.286e-02 | 0.72 | 2.242e-02 | 0.76 | 1.116e-02 | 0.79 |
| 200 | 7.613e-03 | 0.76 | 1.218e-02 | 0.88 | 6.150e-03 | 0.86 |
| 400 | 4.671e-03 | 0.70 | 7.172e-03 | 0.76 | 3.719e-03 | 0.73 |

`riemann:rho`: last observed order 0.70 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.76 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.73 (expected ≥ 0.45) ✓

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
| 20 | 3.908e-02 | – | 6.960e-02 | – | 4.140e-02 | – |
| 50 | 2.417e-02 | 0.52 | 3.977e-02 | 0.61 | 2.126e-02 | 0.73 |
| 100 | 1.421e-02 | 0.77 | 2.250e-02 | 0.82 | 1.199e-02 | 0.83 |
| 200 | 8.387e-03 | 0.76 | 1.398e-02 | 0.69 | 7.224e-03 | 0.73 |
| 400 | 5.851e-03 | 0.52 | 1.122e-02 | 0.32 | 5.105e-03 | 0.50 |

`riemann:rho`: last observed order 0.52 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.32 (expected ≥ 0.45) ✗

`riemann:p`: last observed order 0.50 (expected ≥ 0.45) ✓

**toro-1, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.846e-02 | – | 6.991e-02 | – | 3.990e-02 | – |
| 50 | 2.241e-02 | 0.59 | 3.899e-02 | 0.64 | 2.046e-02 | 0.73 |
| 100 | 1.342e-02 | 0.74 | 2.103e-02 | 0.89 | 1.117e-02 | 0.87 |
| 200 | 7.596e-03 | 0.82 | 1.141e-02 | 0.88 | 6.294e-03 | 0.83 |
| 400 | 5.133e-03 | 0.57 | 7.980e-03 | 0.52 | 4.187e-03 | 0.59 |

`riemann:rho`: last observed order 0.57 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.52 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.59 (expected ≥ 0.45) ✓

**toro-2, reconstruction=centered**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.112e-01 | – | 1.429e-01 | – | 8.949e-02 | – |
| 50 | 4.609e-02 | 0.96 | 1.213e-01 | 0.18 | 4.048e-02 | 0.87 |
| 100 | 2.203e-02 | 1.06 | 8.930e-02 | 0.44 | 2.081e-02 | 0.96 |
| 200 | 1.099e-02 | 1.00 | 5.987e-02 | 0.58 | 1.031e-02 | 1.01 |
| 400 | 5.542e-03 | 0.99 | 3.987e-02 | 0.59 | 5.014e-03 | 1.04 |

`riemann:rho`: last observed order 0.99 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.59 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.04 (expected ≥ 0.45) ✓

**toro-2, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.122e-01 | – | 1.599e-01 | – | 8.425e-02 | – |
| 50 | 4.557e-02 | 0.98 | 1.250e-01 | 0.27 | 3.780e-02 | 0.87 |
| 100 | 2.110e-02 | 1.11 | 8.616e-02 | 0.54 | 1.945e-02 | 0.96 |
| 200 | 1.037e-02 | 1.03 | 5.469e-02 | 0.66 | 9.656e-03 | 1.01 |
| 400 | 5.376e-03 | 0.95 | 3.605e-02 | 0.60 | 4.701e-03 | 1.04 |

`riemann:rho`: last observed order 0.95 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.60 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.04 (expected ≥ 0.45) ✓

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
| 20 | 2.010e+00 | – | 1.558e+00 | – | 1.425e+02 | – |
| 50 | 2.346e+00 | -0.17 | 9.800e-01 | 0.51 | 1.152e+02 | 0.23 |
| 100 | 2.067e+00 | 0.18 | 7.681e-01 | 0.35 | 1.029e+02 | 0.16 |
| 200 | 1.816e+00 | 0.19 | 7.077e-01 | 0.12 | 9.286e+01 | 0.15 |
| 400 | 1.565e+00 | 0.21 | 6.865e-01 | 0.04 | 9.001e+01 | 0.04 |

**toro-5, reconstruction=weno5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.086e+00 | – | 2.590e+00 | – | 2.638e+02 | – |
| 50 | 3.391e+00 | -0.10 | 2.251e+00 | 0.15 | 2.410e+02 | 0.10 |
| 100 | 3.103e+00 | 0.13 | 1.883e+00 | 0.26 | 2.042e+02 | 0.24 |
| 200 | 2.616e+00 | 0.25 | 1.518e+00 | 0.31 | 1.700e+02 | 0.26 |
| 400 | 2.165e+00 | 0.27 | 1.273e+00 | 0.25 | 1.452e+02 | 0.23 |

Data: [euler-riemann-minbee.csv](euler-riemann-minbee.csv); sweep spec `workflows/verification/euler-riemann-minbee.yaml`.
