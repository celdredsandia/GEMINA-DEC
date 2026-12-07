# Lie–Poisson compressible Euler: 1D Riemann problems with WENO5 transport

The problems of the previous study with WENO5 reconstruction of the transported densities
instead of centered values, and the viscous regularization with the `wavespeed` coefficient
only (transmissive ends, cfl 0.3, 20 to 400 cells). On Sod, Toro tests 1 and 2 and modified Sod
the errors are within 5% of the centered runs with the same coefficient at every resolution:
the viscosity `c_max h lambda` dominates the dissipation, so the reconstruction barely changes
the solution. Lax's tube is up to 40% worse than centered at 20 to 100 cells and about the same
at 200 and 400. The slow shock fails at 50
cells (it runs at 20, 100, 200 and 400) and its error stalls from 200 to 400 cells; Toro test 5
has larger errors than with centered transport, with its shocks ahead of the exact positions
at every resolution. The problems that fail with centered transport fail here too.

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
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `velocity-jump` (default) |
| `model.metric_brackets[0].mass` | `1` (default) |
| `model.metric_brackets[0].momentum` | `1` (default) |
| `model.metric_brackets[0].entropy` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | `wavespeed` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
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

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, cells = 50.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-5.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-7.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact solution.

No solution figure for leblanc, stationary-contact, toro-3, toro-4: every run failed.

## Results

![1D Riemann problems with WENO5 transport](euler-riemann-weno5.png)


**lax**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.475e-01 | – | 2.249e-01 | – | 2.128e-01 | – |
| 50 | 1.090e-01 | 0.33 | 1.435e-01 | 0.49 | 1.349e-01 | 0.50 |
| 100 | 8.276e-02 | 0.40 | 9.508e-02 | 0.59 | 8.751e-02 | 0.62 |
| 200 | 5.838e-02 | 0.50 | 6.216e-02 | 0.61 | 5.855e-02 | 0.58 |
| 400 | 4.105e-02 | 0.51 | 4.626e-02 | 0.43 | 4.821e-02 | 0.28 |

**leblanc**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**modified-sod**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.988e-02 | – | 1.292e-01 | – | 5.835e-02 | – |
| 50 | 3.531e-02 | 0.13 | 6.928e-02 | 0.68 | 4.012e-02 | 0.41 |
| 100 | 2.955e-02 | 0.26 | 4.968e-02 | 0.48 | 2.999e-02 | 0.42 |
| 200 | 2.206e-02 | 0.42 | 3.546e-02 | 0.49 | 2.244e-02 | 0.42 |
| 400 | 1.710e-02 | 0.37 | 3.180e-02 | 0.16 | 1.809e-02 | 0.31 |

**slow-shock**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.719e+00 | – | 3.119e+00 | – | 5.765e+00 | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | 9.644e-01 | – | 8.410e-01 | – | 2.856e+00 | – |
| 200 | 3.036e-01 | 1.67 | 1.125e-01 | 2.90 | 7.675e-01 | 1.90 |
| 400 | 2.778e-01 | 0.13 | 2.079e-01 | -0.89 | 8.912e-01 | -0.22 |

**sod**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 5.076e-02 | – | 1.316e-01 | – | 6.702e-02 | – |
| 50 | 3.572e-02 | 0.38 | 6.897e-02 | 0.71 | 3.850e-02 | 0.60 |
| 100 | 2.637e-02 | 0.44 | 4.573e-02 | 0.59 | 2.578e-02 | 0.58 |
| 200 | 1.797e-02 | 0.55 | 2.829e-02 | 0.69 | 1.654e-02 | 0.64 |
| 400 | 1.178e-02 | 0.61 | 1.824e-02 | 0.63 | 1.081e-02 | 0.61 |

`riemann:rho`: last observed order 0.61 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.63 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.61 (expected ≥ 0.45) ✓

**stationary-contact**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-1**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 5.262e-02 | – | 1.062e-01 | – | 6.688e-02 | – |
| 50 | 4.085e-02 | 0.28 | 7.505e-02 | 0.38 | 4.262e-02 | 0.49 |
| 100 | 2.917e-02 | 0.49 | 4.692e-02 | 0.68 | 2.761e-02 | 0.63 |
| 200 | 1.919e-02 | 0.60 | 2.909e-02 | 0.69 | 1.778e-02 | 0.63 |
| 400 | 1.298e-02 | 0.56 | 2.027e-02 | 0.52 | 1.198e-02 | 0.57 |

`riemann:rho`: last observed order 0.56 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.52 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.57 (expected ≥ 0.45) ✓

**toro-2**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.482e-01 | – | 2.122e-01 | – | 1.052e-01 | – |
| 50 | 8.443e-02 | 0.61 | 1.621e-01 | 0.29 | 5.884e-02 | 0.63 |
| 100 | 5.068e-02 | 0.74 | 1.143e-01 | 0.50 | 3.724e-02 | 0.66 |
| 200 | 2.971e-02 | 0.77 | 7.479e-02 | 0.61 | 2.323e-02 | 0.68 |
| 400 | 1.762e-02 | 0.75 | 4.803e-02 | 0.64 | 1.419e-02 | 0.71 |

`riemann:rho`: last observed order 0.75 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.64 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.71 (expected ≥ 0.45) ✓

**toro-3**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-5**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.963e+00 | – | 2.472e+00 | – | 2.618e+02 | – |
| 50 | 3.287e+00 | -0.11 | 2.022e+00 | 0.22 | 2.224e+02 | 0.18 |
| 100 | 2.963e+00 | 0.15 | 1.541e+00 | 0.39 | 1.772e+02 | 0.33 |
| 200 | 2.402e+00 | 0.30 | 1.125e+00 | 0.45 | 1.363e+02 | 0.38 |
| 400 | 1.887e+00 | 0.35 | 8.547e-01 | 0.40 | 1.059e+02 | 0.36 |

Data: [euler-riemann-weno5.csv](euler-riemann-weno5.csv); sweep spec `workflows/verification/euler-riemann-weno5.yaml`.
