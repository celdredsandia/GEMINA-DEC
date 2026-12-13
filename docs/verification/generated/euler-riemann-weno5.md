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
| `model.poisson_brackets[0].face_means` | `reconstruction` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default) |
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
| `model.metric_brackets[0].coefficient.type` | `wavespeed` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default) |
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

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-1.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact or reference solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-2.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-3.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact or reference solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-4.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-5.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact or reference solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-6.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![1D Riemann problems with WENO5 transport](euler-riemann-weno5-solution-7.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact or reference solution.

No solution figure for leblanc, stationary-contact, toro-3, toro-4: every run failed.

## Results

![1D Riemann problems with WENO5 transport](euler-riemann-weno5.png)


**lax**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.396e-01 | – | 1.907e-01 | – | 2.248e-01 | – |
| 50 | 9.567e-02 | 0.41 | 1.201e-01 | 0.50 | 1.376e-01 | 0.54 |
| 100 | 6.961e-02 | 0.46 | 7.594e-02 | 0.66 | 8.753e-02 | 0.65 |
| 200 | 4.951e-02 | 0.49 | 4.705e-02 | 0.69 | 5.575e-02 | 0.65 |
| 400 | 3.294e-02 | 0.59 | 2.763e-02 | 0.77 | 3.337e-02 | 0.74 |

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
| 20 | 5.157e-02 | – | 1.658e-01 | – | 6.810e-02 | – |
| 50 | 3.954e-02 | 0.29 | 8.969e-02 | 0.67 | 4.328e-02 | 0.49 |
| 100 | 3.159e-02 | 0.32 | 5.554e-02 | 0.69 | 2.881e-02 | 0.59 |
| 200 | 2.222e-02 | 0.51 | 3.198e-02 | 0.80 | 1.788e-02 | 0.69 |
| 400 | 1.527e-02 | 0.54 | 1.842e-02 | 0.80 | 1.101e-02 | 0.70 |

**slow-shock**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 6.735e-01 | – | 4.164e-01 | – | 1.167e+00 | – |
| 50 | 1.436e-01 | 1.69 | 1.305e-01 | 1.27 | 5.404e-01 | 0.84 |
| 100 | 7.761e-02 | 0.89 | 6.819e-02 | 0.94 | 2.917e-01 | 0.89 |
| 200 | 4.550e-02 | 0.77 | 3.727e-02 | 0.87 | 1.678e-01 | 0.80 |
| 400 | 3.126e-02 | 0.54 | 2.392e-02 | 0.64 | 1.100e-01 | 0.61 |

**sod**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.930e-02 | – | 1.525e-01 | – | 6.734e-02 | – |
| 50 | 3.468e-02 | 0.38 | 8.137e-02 | 0.69 | 3.853e-02 | 0.61 |
| 100 | 2.612e-02 | 0.41 | 5.189e-02 | 0.65 | 2.503e-02 | 0.62 |
| 200 | 1.816e-02 | 0.52 | 3.048e-02 | 0.77 | 1.533e-02 | 0.71 |
| 400 | 1.183e-02 | 0.62 | 1.750e-02 | 0.80 | 9.200e-03 | 0.74 |

`riemann:rho`: last observed order 0.62 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.80 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.74 (expected ≥ 0.45) ✓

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
| 20 | 4.993e-02 | – | 1.241e-01 | – | 6.615e-02 | – |
| 50 | 3.952e-02 | 0.26 | 8.405e-02 | 0.42 | 4.183e-02 | 0.50 |
| 100 | 2.907e-02 | 0.44 | 5.218e-02 | 0.69 | 2.631e-02 | 0.67 |
| 200 | 1.943e-02 | 0.58 | 3.095e-02 | 0.75 | 1.599e-02 | 0.72 |
| 400 | 1.284e-02 | 0.60 | 1.825e-02 | 0.76 | 9.716e-03 | 0.72 |

`riemann:rho`: last observed order 0.60 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.76 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.72 (expected ≥ 0.45) ✓

**toro-2**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.361e-01 | – | 2.763e-01 | – | 9.387e-02 | – |
| 50 | 7.172e-02 | 0.70 | 2.251e-01 | 0.22 | 5.086e-02 | 0.67 |
| 100 | 4.327e-02 | 0.73 | 1.578e-01 | 0.51 | 3.210e-02 | 0.66 |
| 200 | 2.734e-02 | 0.66 | 9.860e-02 | 0.68 | 2.025e-02 | 0.66 |
| 400 | 1.862e-02 | 0.55 | 5.788e-02 | 0.77 | 1.258e-02 | 0.69 |

`riemann:rho`: last observed order 0.55 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.77 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.69 (expected ≥ 0.45) ✓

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
| 20 | 2.547e+00 | – | 2.075e+00 | – | 2.164e+02 | – |
| 50 | 2.412e+00 | 0.06 | 1.424e+00 | 0.41 | 1.417e+02 | 0.46 |
| 100 | 1.789e+00 | 0.43 | 8.976e-01 | 0.67 | 8.818e+01 | 0.68 |
| 200 | 1.305e+00 | 0.46 | 5.745e-01 | 0.64 | 5.983e+01 | 0.56 |
| 400 | 9.412e-01 | 0.47 | 4.043e-01 | 0.51 | 4.459e+01 | 0.42 |

Data: [euler-riemann-weno5.csv](euler-riemann-weno5.csv); sweep spec `workflows/verification/euler-riemann-weno5.yaml`.
