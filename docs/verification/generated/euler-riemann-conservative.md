# Lie–Poisson compressible Euler: every 1D problem with the Guermond–Popov target and the convex limiter

The problems of `tools/riemann/problems.toml` and `problems-general.toml` (ideal gas and other
equations of state) with the fully conservative scheme: Gibbs–Duhem face values on every face, the
viscous regularization with `stress: full`, `target: guermond-popov` and `convex_limiter: true`
(transmissive ends unless the problem sets others, cfl 0.3, 100 to 400 cells). The high-order
factor of the target comes from the `wavespeed` coefficient with the `second-difference` sensor or
from the `entropy-viscosity` coefficient. Values are L1 errors against the exact cell averages, or
against the fine-grid reference where the problem has no exact solution. The scheme conserves
mass, momentum and energy with local fluxes, and the limiter keeps the density positive and the
specific entropy above its local minimum. 24 of the 38 problems run. With the sensor the density
errors at 400 cells are 6.7e-3 (Sod), 2.7e-2 (Lax), 7.3e-3 (Toro's tests 1 and 2), 5.9e-3 (slow
shock) and 2.56 (contact of density ratio 100). `entropy-viscosity` gives lower density errors on
most problems (Sod 4.2e-3, Lax 1.1e-2, the contact 1.25) and runs the Mie–Grüneisen shock tube,
which fails with the sensor, but its density error on the slow shock does not converge (0.139,
5.1e-2, 7.1e-2). The Titarev–Toro density does not converge at these resolutions. Fourteen
problems fail in every run (Toro's tests 3, 4 and 5, LeBlanc's tube, the stationary contact, the
contact of density ratio 10^4, the three planar Noh problems, the peak problem, the stationary
shocks of Mach 5 and 20, the Woodward–Colella and the JWL blast waves): a cell reaches a state
with no positive temperature, for the strong classic problems through the explicit entropy update
([One scheme for compressible Euler](../../theory/unified-scheme.md)). No problem carries an
expected order.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[100]`, `[200]`, `[400]` |
| `mesh.lengths` | swept: `[1]`, `[100]`, `[9]`, `[0.5]`, `[10]` |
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
| `model.metric_brackets[0].stress` | `full` |
| `model.metric_brackets[0].target` | `guermond-popov` |
| `model.metric_brackets[0].convex_limiter` | `true` |
| `model.metric_brackets[0].low_order_substeps` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | swept: `wavespeed`, `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.limiter` | swept: `second-difference`, `none` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | swept: `1.4`, `1.66667`, `3`, `1.2` |
| `model.hamiltonian.gas_constant` | `1` (default, only where it applies) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | swept: `riemann`, `piecewise` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.5`, `0.038`, `12`, `0.14`, `6`, `6e-05`, `0.2`, `0.00012`, … |
| `timestepping.adaptive` | `false` (default) |
| `model.hamiltonian.eos.A` | swept: `6321`, `8.545` |
| `model.hamiltonian.eos.B` | swept: `-4.472`, `0.205` |
| `model.hamiltonian.eos.R1` | swept: `11.3`, `4.6` |
| `model.hamiltonian.eos.R2` | swept: `1.13`, `1.35` |
| `model.hamiltonian.eos.omega` | swept: `0.8938`, `0.25` |
| `model.hamiltonian.eos.rho0` | swept: `1`, `1.84`, `2790` |
| `model.hamiltonian.eos.type` | swept: `jwl`, `mie-gruneisen`, `noble-abel-stiffened-gas`, `noble-abel`, `stiffened-gas`, `van-der-waals` |
| `model.hamiltonian.eos.q` | swept: `0`, `-1.17779e+06` |
| `model.hamiltonian.eos.cv` | swept: `1`, `900`, `3610`, `1.5`, `0.294118`, `1816` |
| `model.hamiltonian.eos.Gamma0` | `2` (only where it applies) |
| `model.hamiltonian.eos.c0` | `5330` (only where it applies) |
| `model.hamiltonian.eos.s` | `1.34` (only where it applies) |
| `model.hamiltonian.eos.table_cells` | `4096` (default, only where it applies) |
| `model.hamiltonian.eos.b` | swept: `0.000661`, `0.25`, `0`, `0.333333`, `0.1` |
| `model.hamiltonian.eos.gamma` | swept: `1.19`, `1.66667`, `4.4`, `1.0125`, `1.4` |
| `model.hamiltonian.eos.p_inf` | swept: `6.217e+08`, `0`, `1`, `6e+08` |
| `model.hamiltonian.eos.a` | swept: `3`, `1` |
| `model.hamiltonian.eos.gas_constant` | swept: `2.66667`, `1` |

## Solutions

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-1.png)

**contact-100**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-2.png)

**jwl-shock-tube**: final rho, u, T, p, e, s (t = 12), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-3.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-4.png)

**mie-gruneisen-shock-tube**: final rho, u, T, p, e, s (t = 6e-05), every resolution; black: exact or reference solution. Failed runs (not shown): mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference, cells = 100; mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference, cells = 200; mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference, cells = 400.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-5.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-6.png)

**nasg-water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-7.png)

**noh-stiffened**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-8.png)

**shock-contact-shock**: final rho, u, T, p, e, s (t = 0.3), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-9.png)

**shu-osher**: final rho, u, T, p, e, s (t = 1.8), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-10.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-11.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-12.png)

**sod-galilean**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-13.png)

**sod-gamma-3**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-14.png)

**sod-gamma-5-3**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-15.png)

**sod-gamma-6-5**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-16.png)

**stationary-shock-m2**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-17.png)

**titarev-toro**: final rho, u, T, p, e, s (t = 5), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-18.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-19.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-20.png)

**vacuum-generation**: final rho, u, T, p, e, s (t = 0.1), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-21.png)

**vdw-bzt**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-22.png)

**vdw-shock-tube**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-23.png)

**water-expansion**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative-solution-24.png)

**water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

No solution figure for contact-10000, jwl-blast, leblanc, noh-noble-abel, noh-planar, noh-planar-gamma-7-5, peak, stationary-contact, stationary-shock-m20, stationary-shock-m5, toro-3, toro-4, toro-5, woodward-colella: every run failed.

## Results

![every 1D problem with the Guermond–Popov target and the convex limiter](euler-riemann-conservative.png)


**contact-100, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.405e+00 | – | 6.498e-03 | – | 1.712e-02 | – |
| 200 | 3.837e+00 | 0.49 | 2.698e-03 | 1.27 | 8.116e-03 | 1.08 |
| 400 | 2.564e+00 | 0.58 | 6.761e-04 | 2.00 | 3.476e-03 | 1.22 |

**contact-100, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 4.183e+00 | – | 1.236e-02 | – | 2.856e-02 | – |
| 200 | 2.360e+00 | 0.83 | 3.797e-03 | 1.70 | 1.281e-02 | 1.16 |
| 400 | 1.252e+00 | 0.91 | 1.767e-03 | 1.10 | 5.173e-03 | 1.31 |

**contact-10000, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**contact-10000, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**jwl-blast, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**jwl-blast, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**jwl-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.092e+01 | – | 4.805e+00 | – | 1.314e+01 | – |
| 200 | 7.467e+00 | 0.55 | 2.604e+00 | 0.88 | 7.450e+00 | 0.82 |
| 400 | 5.395e+00 | 0.47 | 1.374e+00 | 0.92 | 4.053e+00 | 0.88 |

**jwl-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.515e+00 | – | 4.412e+00 | – | 1.536e+01 | – |
| 200 | 4.303e+00 | 0.60 | 2.893e+00 | 0.61 | 9.735e+00 | 0.66 |
| 400 | 2.734e+00 | 0.65 | 1.553e+00 | 0.90 | 5.242e+00 | 0.89 |

**lax, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.433e-02 | – | 4.177e-02 | – | 4.610e-02 | – |
| 200 | 3.846e-02 | 0.50 | 2.127e-02 | 0.97 | 2.394e-02 | 0.95 |
| 400 | 2.707e-02 | 0.51 | 1.117e-02 | 0.93 | 1.331e-02 | 0.85 |

**lax, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.857e-02 | – | 3.943e-02 | – | 5.733e-02 | – |
| 200 | 1.873e-02 | 0.61 | 2.340e-02 | 0.75 | 3.322e-02 | 0.79 |
| 400 | 1.116e-02 | 0.75 | 1.343e-02 | 0.80 | 1.935e-02 | 0.78 |

**leblanc, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**leblanc, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**mie-gruneisen-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.623e+01 | – | 4.586e+01 | – | 9.197e+08 | – |
| 200 | 1.507e+01 | 0.80 | 2.577e+01 | 0.83 | 5.242e+08 | 0.81 |
| 400 | 8.777e+00 | 0.78 | 1.493e+01 | 0.79 | 3.042e+08 | 0.78 |

**modified-sod, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.950e-02 | – | 2.543e-02 | – | 1.251e-02 | – |
| 200 | 1.284e-02 | 0.60 | 1.283e-02 | 0.99 | 6.402e-03 | 0.97 |
| 400 | 8.736e-03 | 0.56 | 6.334e-03 | 1.02 | 3.249e-03 | 0.98 |

**modified-sod, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.402e-02 | – | 2.987e-02 | – | 1.533e-02 | – |
| 200 | 7.753e-03 | 0.85 | 1.604e-02 | 0.90 | 8.485e-03 | 0.85 |
| 400 | 4.469e-03 | 0.79 | 8.013e-03 | 1.00 | 4.387e-03 | 0.95 |

**nasg-water-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.172e+01 | – | 7.998e+00 | – | 1.661e+07 | – |
| 200 | 7.561e+00 | 0.63 | 4.284e+00 | 0.90 | 8.915e+06 | 0.90 |
| 400 | 4.922e+00 | 0.62 | 2.294e+00 | 0.90 | 4.874e+06 | 0.87 |

**nasg-water-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.170e+00 | – | 1.034e+01 | – | 2.192e+07 | – |
| 200 | 4.100e+00 | 0.81 | 5.659e+00 | 0.87 | 1.208e+07 | 0.86 |
| 400 | 2.259e+00 | 0.86 | 2.987e+00 | 0.92 | 6.512e+06 | 0.89 |

**noh-noble-abel, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-noble-abel, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar-gamma-7-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-planar-gamma-7-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-stiffened, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.453e-02 | – | 2.031e-02 | – | 5.827e-02 | – |
| 200 | 7.480e-03 | 0.96 | 1.079e-02 | 0.91 | 3.293e-02 | 0.82 |
| 400 | 3.645e-03 | 1.04 | 4.893e-03 | 1.14 | 1.455e-02 | 1.18 |

**noh-stiffened, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.348e-02 | – | 2.546e-02 | – | 8.422e-02 | – |
| 200 | 7.313e-03 | 0.88 | 1.435e-02 | 0.83 | 4.497e-02 | 0.91 |
| 400 | 3.383e-03 | 1.11 | 5.704e-03 | 1.33 | 2.108e-02 | 1.09 |

**peak, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**peak, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**shock-contact-shock, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.503e-02 | – | 1.027e-02 | – | 1.526e-02 | – |
| 200 | 1.421e-02 | 0.82 | 4.662e-03 | 1.14 | 7.525e-03 | 1.02 |
| 400 | 9.533e-03 | 0.58 | 2.717e-03 | 0.78 | 4.130e-03 | 0.87 |

**shock-contact-shock, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.366e-02 | – | 1.718e-02 | – | 3.097e-02 | – |
| 200 | 1.241e-02 | 0.93 | 8.628e-03 | 0.99 | 1.614e-02 | 0.94 |
| 400 | 6.298e-03 | 0.98 | 4.491e-03 | 0.94 | 8.264e-03 | 0.97 |

**shu-osher, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.358e+00 | – | 6.795e-01 | – | 3.249e+00 | – |
| 200 | 1.298e+00 | 0.06 | 4.883e-01 | 0.48 | 2.737e+00 | 0.25 |
| 400 | 9.731e-01 | 0.42 | 2.737e-01 | 0.84 | 1.644e+00 | 0.74 |

**shu-osher, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.022e+00 | – | 4.890e-01 | – | 2.656e+00 | – |
| 200 | 8.971e-01 | 0.19 | 2.899e-01 | 0.75 | 1.640e+00 | 0.70 |
| 400 | 6.716e-01 | 0.42 | 1.586e-01 | 0.87 | 9.661e-01 | 0.76 |

**slow-shock, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.863e-02 | – | 3.146e-02 | – | 8.419e-02 | – |
| 200 | 1.312e-02 | 1.13 | 1.479e-02 | 1.09 | 3.853e-02 | 1.13 |
| 400 | 5.873e-03 | 1.16 | 7.553e-03 | 0.97 | 1.594e-02 | 1.27 |

**slow-shock, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.387e-01 | – | 1.334e-01 | – | 5.466e-01 | – |
| 200 | 5.122e-02 | 1.44 | 3.496e-02 | 1.93 | 1.920e-01 | 1.51 |
| 400 | 7.083e-02 | -0.47 | 7.012e-02 | -1.00 | 2.863e-01 | -0.58 |

**sod, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.577e-02 | – | 2.383e-02 | – | 1.184e-02 | – |
| 200 | 1.044e-02 | 0.60 | 1.267e-02 | 0.91 | 6.581e-03 | 0.85 |
| 400 | 6.705e-03 | 0.64 | 6.656e-03 | 0.93 | 3.629e-03 | 0.86 |

**sod, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.282e-02 | – | 2.909e-02 | – | 1.399e-02 | – |
| 200 | 7.416e-03 | 0.79 | 1.546e-02 | 0.91 | 7.746e-03 | 0.85 |
| 400 | 4.160e-03 | 0.83 | 7.988e-03 | 0.95 | 4.190e-03 | 0.89 |

**sod-galilean, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.504e-02 | – | 2.409e-02 | – | 1.258e-02 | – |
| 200 | 9.834e-03 | 0.61 | 1.315e-02 | 0.87 | 7.248e-03 | 0.80 |
| 400 | 6.160e-03 | 0.67 | 7.085e-03 | 0.89 | 4.081e-03 | 0.83 |

**sod-galilean, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.404e-02 | – | 3.159e-02 | – | 1.591e-02 | – |
| 200 | 8.437e-03 | 0.73 | 1.830e-02 | 0.79 | 9.323e-03 | 0.77 |
| 400 | 4.843e-03 | 0.80 | 9.858e-03 | 0.89 | 5.290e-03 | 0.82 |

**sod-gamma-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.424e-02 | – | 1.916e-02 | – | 1.389e-02 | – |
| 200 | 1.608e-02 | 0.59 | 1.074e-02 | 0.83 | 7.946e-03 | 0.81 |
| 400 | 1.122e-02 | 0.52 | 6.037e-03 | 0.83 | 4.519e-03 | 0.81 |

**sod-gamma-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.359e-02 | – | 2.131e-02 | – | 1.467e-02 | – |
| 200 | 7.704e-03 | 0.82 | 1.190e-02 | 0.84 | 8.490e-03 | 0.79 |
| 400 | 4.433e-03 | 0.80 | 6.315e-03 | 0.91 | 4.760e-03 | 0.83 |

**sod-gamma-5-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.931e-02 | – | 2.184e-02 | – | 1.230e-02 | – |
| 200 | 1.241e-02 | 0.64 | 1.126e-02 | 0.96 | 6.784e-03 | 0.86 |
| 400 | 8.384e-03 | 0.57 | 6.280e-03 | 0.84 | 3.769e-03 | 0.85 |

**sod-gamma-5-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.327e-02 | – | 2.741e-02 | – | 1.435e-02 | – |
| 200 | 7.615e-03 | 0.80 | 1.448e-02 | 0.92 | 7.981e-03 | 0.85 |
| 400 | 4.289e-03 | 0.83 | 7.293e-03 | 0.99 | 4.352e-03 | 0.87 |

**sod-gamma-6-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.206e-02 | – | 2.224e-02 | – | 1.100e-02 | – |
| 200 | 7.144e-03 | 0.76 | 1.254e-02 | 0.83 | 6.102e-03 | 0.85 |
| 400 | 4.461e-03 | 0.68 | 6.369e-03 | 0.98 | 3.444e-03 | 0.83 |

**sod-gamma-6-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.241e-02 | – | 3.023e-02 | – | 1.405e-02 | – |
| 200 | 7.128e-03 | 0.80 | 1.543e-02 | 0.97 | 7.656e-03 | 0.88 |
| 400 | 4.239e-03 | 0.75 | 9.009e-03 | 0.78 | 4.423e-03 | 0.79 |

**stationary-contact, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-contact, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-shock-m2, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.396e-02 | – | 1.937e-02 | – | 3.896e-02 | – |
| 200 | 1.228e-02 | 0.96 | 9.680e-03 | 1.00 | 1.946e-02 | 1.00 |
| 400 | 6.164e-03 | 0.99 | 4.840e-03 | 1.00 | 9.730e-03 | 1.00 |

**stationary-shock-m2, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.683e-02 | – | 1.343e-02 | – | 2.585e-02 | – |
| 200 | 8.520e-03 | 0.98 | 6.763e-03 | 0.99 | 1.315e-02 | 0.98 |
| 400 | 4.260e-03 | 1.00 | 3.371e-03 | 1.00 | 6.524e-03 | 1.01 |

**stationary-shock-m20, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-shock-m20, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-shock-m5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-shock-m5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**titarev-toro, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 9.392e-02 | – | 7.987e-02 | – | 1.256e-01 | – |
| 200 | 1.851e-01 | -0.98 | 6.598e-02 | 0.28 | 1.155e-01 | 0.12 |
| 400 | 2.210e-01 | -0.26 | 5.206e-02 | 0.34 | 9.607e-02 | 0.27 |

**titarev-toro, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.294e-01 | – | 1.202e-01 | – | 2.038e-01 | – |
| 200 | 2.313e-01 | -0.84 | 2.299e-01 | -0.94 | 3.564e-01 | -0.81 |
| 400 | 2.198e-01 | 0.07 | 5.941e-02 | 1.95 | 1.051e-01 | 1.76 |

**toro-1, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.728e-02 | – | 2.256e-02 | – | 1.201e-02 | – |
| 200 | 1.088e-02 | 0.67 | 1.174e-02 | 0.94 | 6.551e-03 | 0.87 |
| 400 | 7.289e-03 | 0.58 | 6.744e-03 | 0.80 | 3.739e-03 | 0.81 |

**toro-1, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.326e-02 | – | 2.963e-02 | – | 1.465e-02 | – |
| 200 | 7.614e-03 | 0.80 | 1.546e-02 | 0.94 | 8.096e-03 | 0.86 |
| 400 | 4.307e-03 | 0.82 | 7.870e-03 | 0.97 | 4.239e-03 | 0.93 |

**toro-2, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.026e-02 | – | 7.060e-02 | – | 1.478e-02 | – |
| 200 | 1.195e-02 | 0.76 | 4.048e-02 | 0.80 | 7.755e-03 | 0.93 |
| 400 | 7.250e-03 | 0.72 | 2.620e-02 | 0.63 | 4.152e-03 | 0.90 |

**toro-2, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.774e-02 | – | 4.123e-02 | – | 1.053e-02 | – |
| 200 | 1.112e-02 | 0.67 | 2.892e-02 | 0.51 | 5.876e-03 | 0.84 |
| 400 | 6.593e-03 | 0.75 | 2.098e-02 | 0.46 | 3.287e-03 | 0.84 |

**toro-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**vacuum-generation, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.947e-02 | – | 7.248e-02 | – | 2.165e-02 | – |
| 200 | 1.512e-02 | 0.37 | 5.400e-02 | 0.42 | 1.130e-02 | 0.94 |
| 400 | 1.348e-02 | 0.17 | 5.012e-02 | 0.11 | 7.467e-03 | 0.60 |

**vacuum-generation, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.767e-02 | – | 8.996e-02 | – | 1.592e-02 | – |
| 200 | 1.351e-02 | 0.39 | 6.207e-02 | 0.54 | 7.772e-03 | 1.03 |
| 400 | 8.954e-03 | 0.59 | 4.554e-02 | 0.45 | 4.052e-03 | 0.94 |

**vdw-bzt, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.146e-03 | – | 9.939e-03 | – | 4.786e-03 | – |
| 200 | 4.462e-03 | 0.68 | 6.092e-03 | 0.71 | 2.924e-03 | 0.71 |
| 400 | 2.736e-03 | 0.71 | 3.744e-03 | 0.70 | 1.795e-03 | 0.70 |

**vdw-bzt, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.917e-03 | – | 1.265e-02 | – | 6.157e-03 | – |
| 200 | 5.094e-03 | 0.64 | 7.977e-03 | 0.67 | 3.893e-03 | 0.66 |
| 400 | 3.118e-03 | 0.71 | 4.844e-03 | 0.72 | 2.361e-03 | 0.72 |

**vdw-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.973e-02 | – | 3.141e-02 | – | 3.500e-02 | – |
| 200 | 1.130e-02 | 0.80 | 1.701e-02 | 0.88 | 1.986e-02 | 0.82 |
| 400 | 6.499e-03 | 0.80 | 8.795e-03 | 0.95 | 1.073e-02 | 0.89 |

**vdw-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.228e-02 | – | 3.704e-02 | – | 4.571e-02 | – |
| 200 | 1.207e-02 | 0.88 | 2.008e-02 | 0.88 | 2.465e-02 | 0.89 |
| 400 | 7.073e-03 | 0.77 | 1.033e-02 | 0.96 | 1.360e-02 | 0.86 |

**water-expansion, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.719e+00 | – | 3.972e+00 | – | 6.031e+06 | – |
| 200 | 1.760e+00 | 0.63 | 2.558e+00 | 0.63 | 3.889e+06 | 0.63 |
| 400 | 1.116e+00 | 0.66 | 1.618e+00 | 0.66 | 2.461e+06 | 0.66 |

**water-expansion, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.138e+00 | – | 5.153e+00 | – | 7.113e+06 | – |
| 200 | 2.102e+00 | 0.58 | 3.220e+00 | 0.68 | 4.823e+06 | 0.56 |
| 400 | 1.301e+00 | 0.69 | 2.090e+00 | 0.62 | 2.998e+06 | 0.69 |

**water-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.155e+01 | – | 8.631e+00 | – | 1.930e+07 | – |
| 200 | 7.613e+00 | 0.60 | 5.172e+00 | 0.74 | 1.141e+07 | 0.76 |
| 400 | 4.718e+00 | 0.69 | 2.847e+00 | 0.86 | 6.318e+06 | 0.85 |

**water-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.707e+00 | – | 1.048e+01 | – | 2.326e+07 | – |
| 200 | 4.037e+00 | 0.73 | 6.260e+00 | 0.74 | 1.382e+07 | 0.75 |
| 400 | 2.454e+00 | 0.72 | 3.458e+00 | 0.86 | 7.733e+06 | 0.84 |

**woodward-colella, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**woodward-colella, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

Data: [euler-riemann-conservative.csv](euler-riemann-conservative.csv); sweep spec `workflows/verification/euler-riemann-conservative.yaml`.
