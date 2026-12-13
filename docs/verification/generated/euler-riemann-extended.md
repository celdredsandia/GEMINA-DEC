# Lie–Poisson compressible Euler: more 1D problems (ideal gas)

The ideal-gas problems of `tools/riemann/problems-general.toml` (see
[Reference solutions](../../user-guide/reference-solutions.md)) with the generated Riemann configuration
(centered transport with Gibbs–Duhem face means, the viscous regularization with the `wavespeed` or
`entropy-viscosity` coefficient, cfl 0.3, 20 to 400 cells). Values are L1 errors against the exact
cell averages, or against the fine-grid reference for Shu–Osher, Titarev–Toro and Woodward–Colella.
Sod's problem in a moving frame (`sod-galilean`) has the errors of Sod's problem within 3% with
`wavespeed` (density 1.21e-2 against 1.18e-2 at 400 cells), 22% higher with `entropy-viscosity`.
Sod's states with gamma = 1.2, 5/3 and 3 converge like Sod (orders 0.5 to 0.8), and
`entropy-viscosity` lowers the density error 2 to 3.4 times. The stationary shocks of Mach 2 and 5
converge at first order with `wavespeed`; with `entropy-viscosity` the Mach 2 error stalls at
2.3e-2 and the Mach 5 shock leaves its place from 100 cells on. The two-shock collision converges at
order 0.7 to 0.9 (`wavespeed`). The contact with density ratio 100 is smeared over tens of cells
(density error 3.1 at 400 cells, order 0.45). Shu–Osher's density wave behind the shock is damped at
these resolutions (density error about 1, velocity order 0.5 to 0.75), and the Titarev–Toro density
does not converge (its post-shock wavelength is about five cells at 400 cells). The vacuum problem
runs only with `entropy-viscosity` at 100 cells and more. The contact with density ratio 10^4, both
Noh problems, the peak problem, the Mach 20 shock and the Woodward–Colella blast waves fail in the
first steps: like Toro's tests 3 and 4, a cell reaches a nonpositive temperature, which the
Gibbs–Duhem face means report (see TODO.md). No problem carries an expected order.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[20]`, `[50]`, `[100]`, `[200]`, `[400]` |
| `mesh.lengths` | swept: `[1]`, `[0.5]`, `[10]` |
| `mesh.origin` | swept: `[0]`, `[0.1]`, `[-5]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.boundaries.default` | swept: `transmissive`, `slip-wall` |
| `mesh.boundaries.x-low` | `inflow` (only where it applies) |
| `mesh.boundaries.x-high` | `transmissive` (only where it applies) |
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
| `model.hamiltonian.gamma` | swept: `1.4`, `1.66667`, `3`, `1.2` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | swept: `riemann`, `piecewise` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.5`, `0.6`, `0.0039`, `0.3`, `1.8`, `0.2`, `0.15`, `5`, … |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![more 1D problems (ideal gas)](euler-riemann-extended-solution-1.png)

**contact-100**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-2.png)

**shock-contact-shock**: final rho, u, T, p, e, s (t = 0.3), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-3.png)

**shu-osher**: final rho, u, T, p, e, s (t = 1.8), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-4.png)

**sod-galilean**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-5.png)

**sod-gamma-3**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-6.png)

**sod-gamma-5-3**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-7.png)

**sod-gamma-6-5**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-8.png)

**stationary-shock-m2**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-9.png)

**stationary-shock-m5**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-10.png)

**titarev-toro**: final rho, u, T, p, e, s (t = 5), every resolution; black: exact or reference solution.

![more 1D problems (ideal gas)](euler-riemann-extended-solution-11.png)

**vacuum-generation**: final rho, u, T, p, e, s (t = 0.1), every resolution; black: exact or reference solution. Failed runs (not shown): vacuum-generation, type=wavespeed, cells = 20; vacuum-generation, type=wavespeed, cells = 50; vacuum-generation, type=wavespeed, cells = 100; vacuum-generation, type=wavespeed, cells = 200; vacuum-generation, type=wavespeed, cells = 400; vacuum-generation, type=entropy-viscosity, cells = 20; vacuum-generation, type=entropy-viscosity, cells = 50.

No solution figure for contact-10000, noh-planar, noh-planar-gamma-7-5, peak, stationary-shock-m20, woodward-colella: every run failed.

## Results

![more 1D problems (ideal gas)](euler-riemann-extended.png)


**contact-100, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.143e+01 | – | 8.647e-03 | – | 1.133e-01 | – |
| 50 | 6.971e+00 | 0.54 | 3.245e-03 | 1.07 | 2.298e-02 | 1.74 |
| 100 | 5.914e+00 | 0.24 | 5.787e-03 | -0.83 | 1.947e-02 | 0.24 |
| 200 | 4.319e+00 | 0.45 | 3.455e-03 | 0.74 | 7.230e-03 | 1.43 |
| 400 | 3.121e+00 | 0.47 | 1.273e-03 | 1.44 | 3.219e-03 | 1.17 |

**contact-100, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.117e+01 | – | 2.688e-02 | – | 2.310e-01 | – |
| 50 | 6.244e+00 | 0.63 | 2.150e-02 | 0.24 | 6.553e-02 | 1.37 |
| 100 | 8.557e+00 | -0.45 | 2.293e-02 | -0.09 | 1.132e-01 | -0.79 |
| 200 | 6.264e+00 | 0.45 | 8.468e-03 | 1.44 | 8.523e-02 | 0.41 |
| 400 | 5.157e+00 | 0.28 | 6.582e-03 | 0.36 | 7.528e-02 | 0.18 |

**contact-10000, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**contact-10000, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar-gamma-7-5, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar-gamma-7-5, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**peak, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**peak, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**shock-contact-shock, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.156e-01 | – | 7.584e-02 | – | 1.196e-01 | – |
| 50 | 7.309e-02 | 0.50 | 4.347e-02 | 0.61 | 7.029e-02 | 0.58 |
| 100 | 4.887e-02 | 0.58 | 2.677e-02 | 0.70 | 4.216e-02 | 0.74 |
| 200 | 2.952e-02 | 0.73 | 1.440e-02 | 0.89 | 2.286e-02 | 0.88 |
| 400 | 1.805e-02 | 0.71 | 7.898e-03 | 0.87 | 1.239e-02 | 0.88 |

**shock-contact-shock, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 8.089e-02 | – | 7.450e-02 | – | 1.111e-01 | – |
| 50 | 6.864e-02 | 0.18 | 5.045e-02 | 0.43 | 9.713e-02 | 0.15 |
| 100 | 5.177e-02 | 0.41 | 3.900e-02 | 0.37 | 7.330e-02 | 0.41 |
| 200 | 3.853e-02 | 0.43 | 2.879e-02 | 0.44 | 5.457e-02 | 0.43 |
| 400 | 2.817e-02 | 0.45 | 2.084e-02 | 0.47 | 4.010e-02 | 0.44 |

**shu-osher, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.644e+00 | – | 2.219e+00 | – | 7.157e+00 | – |
| 50 | 1.851e+00 | 0.39 | 1.361e+00 | 0.53 | 5.179e+00 | 0.35 |
| 100 | 1.545e+00 | 0.26 | 8.925e-01 | 0.61 | 3.807e+00 | 0.44 |
| 200 | 1.456e+00 | 0.09 | 6.317e-01 | 0.50 | 3.205e+00 | 0.25 |
| 400 | 1.257e+00 | 0.21 | 4.533e-01 | 0.48 | 2.666e+00 | 0.27 |

**shu-osher, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.020e+00 | – | 1.245e+00 | – | 6.704e+00 | – |
| 50 | 1.189e+00 | 0.58 | 1.096e+00 | 0.14 | 3.549e+00 | 0.69 |
| 100 | 1.085e+00 | 0.13 | 6.193e-01 | 0.82 | 3.358e+00 | 0.08 |
| 200 | 1.082e+00 | 0.00 | 3.699e-01 | 0.74 | 2.575e+00 | 0.38 |
| 400 | 9.524e-01 | 0.18 | 2.204e-01 | 0.75 | 1.527e+00 | 0.75 |

**sod-galilean, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.653e-02 | – | 1.560e-01 | – | 6.343e-02 | – |
| 50 | 3.474e-02 | 0.32 | 7.863e-02 | 0.75 | 3.803e-02 | 0.56 |
| 100 | 2.673e-02 | 0.38 | 5.188e-02 | 0.60 | 2.624e-02 | 0.54 |
| 200 | 1.857e-02 | 0.53 | 3.098e-02 | 0.74 | 1.688e-02 | 0.64 |
| 400 | 1.212e-02 | 0.62 | 1.814e-02 | 0.77 | 1.052e-02 | 0.68 |

**sod-galilean, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.667e-02 | – | 7.755e-02 | – | 4.038e-02 | – |
| 50 | 1.993e-02 | 0.67 | 6.071e-02 | 0.27 | 2.429e-02 | 0.55 |
| 100 | 1.502e-02 | 0.41 | 4.632e-02 | 0.39 | 1.909e-02 | 0.35 |
| 200 | 9.905e-03 | 0.60 | 3.255e-02 | 0.51 | 1.249e-02 | 0.61 |
| 400 | 6.459e-03 | 0.62 | 2.247e-02 | 0.53 | 8.297e-03 | 0.59 |

**sod-gamma-3, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 5.040e-02 | – | 8.389e-02 | – | 6.794e-02 | – |
| 50 | 3.881e-02 | 0.29 | 5.547e-02 | 0.45 | 4.146e-02 | 0.54 |
| 100 | 3.173e-02 | 0.29 | 3.602e-02 | 0.62 | 2.671e-02 | 0.63 |
| 200 | 2.240e-02 | 0.50 | 2.241e-02 | 0.68 | 1.676e-02 | 0.67 |
| 400 | 1.537e-02 | 0.54 | 1.359e-02 | 0.72 | 1.029e-02 | 0.70 |

**sod-gamma-3, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.608e-02 | – | 5.241e-02 | – | 3.413e-02 | – |
| 50 | 1.761e-02 | 0.78 | 3.288e-02 | 0.51 | 1.964e-02 | 0.60 |
| 100 | 1.177e-02 | 0.58 | 2.205e-02 | 0.58 | 1.207e-02 | 0.70 |
| 200 | 6.980e-03 | 0.75 | 1.435e-02 | 0.62 | 7.376e-03 | 0.71 |
| 400 | 4.502e-03 | 0.63 | 9.350e-03 | 0.62 | 4.645e-03 | 0.67 |

**sod-gamma-5-3, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.405e-02 | – | 1.234e-01 | – | 6.498e-02 | – |
| 50 | 3.618e-02 | 0.21 | 7.132e-02 | 0.60 | 3.910e-02 | 0.55 |
| 100 | 2.892e-02 | 0.32 | 4.563e-02 | 0.64 | 2.540e-02 | 0.62 |
| 200 | 1.999e-02 | 0.53 | 2.680e-02 | 0.77 | 1.558e-02 | 0.70 |
| 400 | 1.344e-02 | 0.57 | 1.598e-02 | 0.75 | 9.420e-03 | 0.73 |

**sod-gamma-5-3, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.996e-02 | – | 5.760e-02 | – | 3.304e-02 | – |
| 50 | 1.704e-02 | 0.62 | 3.831e-02 | 0.44 | 1.878e-02 | 0.62 |
| 100 | 1.232e-02 | 0.47 | 2.773e-02 | 0.47 | 1.190e-02 | 0.66 |
| 200 | 7.936e-03 | 0.63 | 1.768e-02 | 0.65 | 7.465e-03 | 0.67 |
| 400 | 5.250e-03 | 0.60 | 1.150e-02 | 0.62 | 4.660e-03 | 0.68 |

**sod-gamma-6-5, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.790e-02 | – | 1.442e-01 | – | 5.949e-02 | – |
| 50 | 3.269e-02 | 0.42 | 8.523e-02 | 0.57 | 3.687e-02 | 0.52 |
| 100 | 2.267e-02 | 0.53 | 5.096e-02 | 0.74 | 2.334e-02 | 0.66 |
| 200 | 1.525e-02 | 0.57 | 3.134e-02 | 0.70 | 1.459e-02 | 0.68 |
| 400 | 9.723e-03 | 0.65 | 1.773e-02 | 0.82 | 8.780e-03 | 0.73 |

**sod-gamma-6-5, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.878e-02 | – | 6.970e-02 | – | 3.260e-02 | – |
| 50 | 1.653e-02 | 0.61 | 4.658e-02 | 0.44 | 2.005e-02 | 0.53 |
| 100 | 1.144e-02 | 0.53 | 3.161e-02 | 0.56 | 1.291e-02 | 0.63 |
| 200 | 7.779e-03 | 0.56 | 2.089e-02 | 0.60 | 8.278e-03 | 0.64 |
| 400 | 4.873e-03 | 0.67 | 1.296e-02 | 0.69 | 4.965e-03 | 0.74 |

**stationary-shock-m2, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.288e-01 | – | 1.872e-01 | – | 3.928e-01 | – |
| 50 | 1.025e-01 | 0.88 | 8.318e-02 | 0.89 | 1.711e-01 | 0.91 |
| 100 | 5.210e-02 | 0.98 | 4.214e-02 | 0.98 | 8.622e-02 | 0.99 |
| 200 | 2.627e-02 | 0.99 | 2.107e-02 | 1.00 | 4.307e-02 | 1.00 |
| 400 | 1.330e-02 | 0.98 | 1.054e-02 | 1.00 | 2.153e-02 | 1.00 |

**stationary-shock-m2, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 6.348e-02 | – | 7.036e-02 | – | 1.088e-01 | – |
| 50 | 3.897e-02 | 0.53 | 4.652e-02 | 0.45 | 6.481e-02 | 0.56 |
| 100 | 2.930e-02 | 0.41 | 3.878e-02 | 0.26 | 5.175e-02 | 0.32 |
| 200 | 2.496e-02 | 0.23 | 3.550e-02 | 0.13 | 4.534e-02 | 0.19 |
| 400 | 2.305e-02 | 0.11 | 3.494e-02 | 0.02 | 4.319e-02 | 0.07 |

**stationary-shock-m20, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-shock-m20, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-shock-m5, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 4.266e-01 | – | 5.442e-01 | – | 2.292e+00 | – |
| 50 | 1.669e-01 | 1.02 | 2.190e-01 | 0.99 | 9.170e-01 | 1.00 |
| 100 | 8.140e-02 | 1.04 | 1.095e-01 | 1.00 | 4.582e-01 | 1.00 |
| 200 | 3.957e-02 | 1.04 | 5.474e-02 | 1.00 | 2.291e-01 | 1.00 |
| 400 | 1.921e-02 | 1.04 | 2.737e-02 | 1.00 | 1.145e-01 | 1.00 |

**stationary-shock-m5, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.021e+00 | – | 9.812e-01 | – | 1.901e+01 | – |
| 50 | 4.502e-01 | 1.64 | 3.710e-01 | 1.06 | 3.326e+00 | 1.90 |
| 100 | 8.368e+00 | -4.22 | 4.489e+00 | -3.60 | 9.496e+01 | -4.84 |
| 200 | 8.684e+00 | -0.05 | 5.708e+00 | -0.35 | 9.898e+01 | -0.06 |
| 400 | 8.878e+00 | -0.03 | 6.248e+00 | -0.13 | 1.006e+02 | -0.02 |

**titarev-toro, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 5.135e-01 | – | 4.629e-01 | – | 6.993e-01 | – |
| 50 | 3.189e-01 | 0.52 | 2.994e-01 | 0.48 | 4.639e-01 | 0.45 |
| 100 | 1.858e-01 | 0.78 | 1.775e-01 | 0.75 | 2.722e-01 | 0.77 |
| 200 | 2.211e-01 | -0.25 | 1.173e-01 | 0.60 | 1.924e-01 | 0.50 |
| 400 | 2.349e-01 | -0.09 | 7.700e-02 | 0.61 | 1.337e-01 | 0.53 |

**titarev-toro, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 5.658e-01 | – | 4.868e-01 | – | 9.441e-01 | – |
| 50 | 4.585e-01 | 0.23 | 3.994e-01 | 0.22 | 7.561e-01 | 0.24 |
| 100 | 3.341e-01 | 0.46 | 2.840e-01 | 0.49 | 5.478e-01 | 0.46 |
| 200 | 3.395e-01 | -0.02 | 3.241e-01 | -0.19 | 5.280e-01 | 0.05 |
| 400 | 2.022e-01 | 0.75 | 1.602e-01 | 1.02 | 2.642e-01 | 1.00 |

**vacuum-generation, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**vacuum-generation, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | 6.540e-02 | – | 8.150e-02 | – | 6.039e-02 | – |
| 200 | 2.177e-02 | 1.59 | 2.462e-02 | 1.73 | 1.534e-02 | 1.98 |
| 400 | 1.201e-02 | 0.86 | 2.394e-02 | 0.04 | 6.195e-03 | 1.31 |

**woodward-colella, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**woodward-colella, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

Data: [euler-riemann-extended.csv](euler-riemann-extended.csv); sweep spec `workflows/verification/euler-riemann-extended.yaml`.
