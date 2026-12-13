# Lie–Poisson compressible Euler: every 1D problem with upwinding on expanding faces

The problems and the scheme of the previous study with `expanding_faces: {width: 0.1}` in the
Lie–Poisson bracket: faces that the velocity expands by more than 0.1 mean sound speeds take
bounded WENO5 face values (the specific entropy as a mixing ratio) in place of the Gibbs–Duhem
ones and no dissipation from the target, with a linear blend below that
([Discrete brackets](../../theory/discrete-brackets.md#upwinding-on-expanding-faces)). Mass and
energy keep their local fluxes; the momentum is conserved up to the defect of the expanding
faces, which `defect_bound: 0.5` bounds face by face. The same 24 problems run as without the
option. With the sensor the density error at 400 cells is about 2% or more below that of the
previous study on 13 problems (22% on the vacuum generation, 13% on Toro's test 2 and on the
contact of density ratio 100, 3 to 8% on the Sod-type and van der Waals tubes) and within 1% on
the other 10; the velocity and pressure errors of Toro's test 2 fall by 46% and 30% (2.62e-2 to
1.41e-2 and 4.15e-3 to 2.90e-3), and those of the gas shock tubes by 4 to 11%. On the vacuum
generation the velocity error rises by 40% while density and pressure fall by 22%. With
`entropy-viscosity` the slow shock converges (2.2e-2, 1.3e-2, 6.4e-3), which it does not without
the option. The fourteen problems that fail in the previous study fail here too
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
| `model.poisson_brackets[0].expanding_faces.width` | `0.1` |
| `model.poisson_brackets[0].expanding_faces.switch_width` | `0.05` (default) |
| `model.poisson_brackets[0].expanding_faces.defect_bound` | `0.5` (default) |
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

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-1.png)

**contact-100**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-2.png)

**jwl-shock-tube**: final rho, u, T, p, e, s (t = 12), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-3.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-4.png)

**mie-gruneisen-shock-tube**: final rho, u, T, p, e, s (t = 6e-05), every resolution; black: exact or reference solution. Failed runs (not shown): mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference, cells = 100; mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference, cells = 200; mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference, cells = 400.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-5.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-6.png)

**nasg-water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-7.png)

**noh-stiffened**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-8.png)

**shock-contact-shock**: final rho, u, T, p, e, s (t = 0.3), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-9.png)

**shu-osher**: final rho, u, T, p, e, s (t = 1.8), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-10.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-11.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-12.png)

**sod-galilean**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-13.png)

**sod-gamma-3**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-14.png)

**sod-gamma-5-3**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-15.png)

**sod-gamma-6-5**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-16.png)

**stationary-shock-m2**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-17.png)

**titarev-toro**: final rho, u, T, p, e, s (t = 5), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-18.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-19.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-20.png)

**vacuum-generation**: final rho, u, T, p, e, s (t = 0.1), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-21.png)

**vdw-bzt**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-22.png)

**vdw-shock-tube**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-23.png)

**water-expansion**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces-solution-24.png)

**water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

No solution figure for contact-10000, jwl-blast, leblanc, noh-noble-abel, noh-planar, noh-planar-gamma-7-5, peak, stationary-contact, stationary-shock-m20, stationary-shock-m5, toro-3, toro-4, toro-5, woodward-colella: every run failed.

## Results

![every 1D problem with upwinding on expanding faces](euler-riemann-expanding-faces.png)


**contact-100, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 4.758e+00 | – | 4.414e-03 | – | 1.346e-02 | – |
| 200 | 3.265e+00 | 0.54 | 7.257e-04 | 2.60 | 5.165e-03 | 1.38 |
| 400 | 2.240e+00 | 0.54 | 2.758e-04 | 1.40 | 1.670e-03 | 1.63 |

**contact-100, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.773e+00 | – | 1.157e-02 | – | 3.172e-02 | – |
| 200 | 2.065e+00 | 0.87 | 1.122e-02 | 0.04 | 1.897e-02 | 0.74 |
| 400 | 1.145e+00 | 0.85 | 1.914e-03 | 2.55 | 5.380e-03 | 1.82 |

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
| 100 | 1.109e+01 | – | 4.527e+00 | – | 1.214e+01 | – |
| 200 | 7.423e+00 | 0.58 | 2.440e+00 | 0.89 | 6.827e+00 | 0.83 |
| 400 | 5.369e+00 | 0.47 | 1.293e+00 | 0.92 | 3.738e+00 | 0.87 |

**jwl-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.301e+00 | – | 4.673e+00 | – | 1.480e+01 | – |
| 200 | 4.204e+00 | 0.58 | 2.973e+00 | 0.65 | 9.372e+00 | 0.66 |
| 400 | 2.632e+00 | 0.68 | 1.602e+00 | 0.89 | 5.011e+00 | 0.90 |

**lax, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.465e-02 | – | 3.956e-02 | – | 4.323e-02 | – |
| 200 | 3.865e-02 | 0.50 | 2.020e-02 | 0.97 | 2.251e-02 | 0.94 |
| 400 | 2.706e-02 | 0.51 | 1.055e-02 | 0.94 | 1.239e-02 | 0.86 |

**lax, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.777e-02 | – | 3.925e-02 | – | 5.463e-02 | – |
| 200 | 1.841e-02 | 0.59 | 2.328e-02 | 0.75 | 3.110e-02 | 0.81 |
| 400 | 1.080e-02 | 0.77 | 1.296e-02 | 0.85 | 1.786e-02 | 0.80 |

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
| 100 | 2.646e+01 | – | 4.602e+01 | – | 9.176e+08 | – |
| 200 | 1.506e+01 | 0.81 | 2.558e+01 | 0.85 | 5.220e+08 | 0.81 |
| 400 | 8.761e+00 | 0.78 | 1.488e+01 | 0.78 | 3.028e+08 | 0.79 |

**modified-sod, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.869e-02 | – | 2.373e-02 | – | 1.088e-02 | – |
| 200 | 1.233e-02 | 0.60 | 1.211e-02 | 0.97 | 5.742e-03 | 0.92 |
| 400 | 8.575e-03 | 0.52 | 6.017e-03 | 1.01 | 2.952e-03 | 0.96 |

**modified-sod, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.339e-02 | – | 2.836e-02 | – | 1.456e-02 | – |
| 200 | 7.370e-03 | 0.86 | 1.474e-02 | 0.94 | 7.781e-03 | 0.90 |
| 400 | 4.334e-03 | 0.77 | 7.558e-03 | 0.96 | 4.068e-03 | 0.94 |

**nasg-water-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.132e+01 | – | 7.689e+00 | – | 1.597e+07 | – |
| 200 | 7.411e+00 | 0.61 | 4.151e+00 | 0.89 | 8.642e+06 | 0.89 |
| 400 | 4.893e+00 | 0.60 | 2.234e+00 | 0.89 | 4.737e+06 | 0.87 |

**nasg-water-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.065e+00 | – | 1.033e+01 | – | 2.160e+07 | – |
| 200 | 4.045e+00 | 0.80 | 5.619e+00 | 0.88 | 1.199e+07 | 0.85 |
| 400 | 2.242e+00 | 0.85 | 2.981e+00 | 0.91 | 6.495e+06 | 0.88 |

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
| 100 | 1.349e-02 | – | 2.557e-02 | – | 8.470e-02 | – |
| 200 | 7.316e-03 | 0.88 | 1.440e-02 | 0.83 | 4.496e-02 | 0.91 |
| 400 | 3.383e-03 | 1.11 | 5.714e-03 | 1.33 | 2.117e-02 | 1.09 |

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
| 400 | 9.594e-03 | 0.57 | 2.717e-03 | 0.78 | 4.130e-03 | 0.87 |

**shock-contact-shock, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.365e-02 | – | 1.716e-02 | – | 3.107e-02 | – |
| 200 | 1.230e-02 | 0.94 | 8.532e-03 | 1.01 | 1.601e-02 | 0.96 |
| 400 | 6.338e-03 | 0.96 | 4.496e-03 | 0.92 | 8.322e-03 | 0.94 |

**shu-osher, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.358e+00 | – | 6.794e-01 | – | 3.248e+00 | – |
| 200 | 1.298e+00 | 0.07 | 4.878e-01 | 0.48 | 2.733e+00 | 0.25 |
| 400 | 9.718e-01 | 0.42 | 2.730e-01 | 0.84 | 1.639e+00 | 0.74 |

**shu-osher, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 9.999e-01 | – | 4.872e-01 | – | 2.656e+00 | – |
| 200 | 8.964e-01 | 0.16 | 2.902e-01 | 0.75 | 1.634e+00 | 0.70 |
| 400 | 6.676e-01 | 0.43 | 1.589e-01 | 0.87 | 9.498e-01 | 0.78 |

**slow-shock, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.863e-02 | – | 3.146e-02 | – | 8.419e-02 | – |
| 200 | 1.312e-02 | 1.13 | 1.479e-02 | 1.09 | 3.853e-02 | 1.13 |
| 400 | 5.874e-03 | 1.16 | 7.553e-03 | 0.97 | 1.594e-02 | 1.27 |

**slow-shock, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.223e-02 | – | 2.290e-02 | – | 6.558e-02 | – |
| 200 | 1.314e-02 | 0.76 | 1.027e-02 | 1.16 | 4.137e-02 | 0.66 |
| 400 | 6.414e-03 | 1.04 | 4.010e-03 | 1.36 | 2.163e-02 | 0.94 |

**sod, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.450e-02 | – | 2.161e-02 | – | 1.041e-02 | – |
| 200 | 9.811e-03 | 0.56 | 1.159e-02 | 0.90 | 5.902e-03 | 0.82 |
| 400 | 6.430e-03 | 0.61 | 6.150e-03 | 0.91 | 3.306e-03 | 0.84 |

**sod, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.238e-02 | – | 2.889e-02 | – | 1.354e-02 | – |
| 200 | 7.260e-03 | 0.77 | 1.502e-02 | 0.94 | 7.462e-03 | 0.86 |
| 400 | 4.133e-03 | 0.81 | 8.050e-03 | 0.90 | 4.138e-03 | 0.85 |

**sod-galilean, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.484e-02 | – | 2.308e-02 | – | 1.214e-02 | – |
| 200 | 9.334e-03 | 0.67 | 1.240e-02 | 0.90 | 6.958e-03 | 0.80 |
| 400 | 5.960e-03 | 0.65 | 6.587e-03 | 0.91 | 3.902e-03 | 0.83 |

**sod-galilean, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.412e-02 | – | 3.229e-02 | – | 1.633e-02 | – |
| 200 | 8.237e-03 | 0.78 | 1.799e-02 | 0.84 | 9.376e-03 | 0.80 |
| 400 | 4.724e-03 | 0.80 | 9.694e-03 | 0.89 | 5.255e-03 | 0.84 |

**sod-gamma-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.202e-02 | – | 1.727e-02 | – | 1.196e-02 | – |
| 200 | 1.541e-02 | 0.52 | 9.771e-03 | 0.82 | 7.018e-03 | 0.77 |
| 400 | 1.084e-02 | 0.51 | 5.490e-03 | 0.83 | 4.058e-03 | 0.79 |

**sod-gamma-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.343e-02 | – | 2.181e-02 | – | 1.467e-02 | – |
| 200 | 7.630e-03 | 0.82 | 1.171e-02 | 0.90 | 8.307e-03 | 0.82 |
| 400 | 4.330e-03 | 0.82 | 6.103e-03 | 0.94 | 4.599e-03 | 0.85 |

**sod-gamma-5-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.784e-02 | – | 1.948e-02 | – | 1.074e-02 | – |
| 200 | 1.187e-02 | 0.59 | 1.048e-02 | 0.89 | 6.032e-03 | 0.83 |
| 400 | 8.082e-03 | 0.55 | 5.850e-03 | 0.84 | 3.450e-03 | 0.81 |

**sod-gamma-5-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.300e-02 | – | 2.718e-02 | – | 1.402e-02 | – |
| 200 | 7.376e-03 | 0.82 | 1.364e-02 | 0.99 | 7.590e-03 | 0.89 |
| 400 | 4.203e-03 | 0.81 | 7.132e-03 | 0.94 | 4.165e-03 | 0.87 |

**sod-gamma-6-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.066e-02 | – | 2.035e-02 | – | 9.398e-03 | – |
| 200 | 6.744e-03 | 0.66 | 1.163e-02 | 0.81 | 5.481e-03 | 0.78 |
| 400 | 4.101e-03 | 0.72 | 5.919e-03 | 0.97 | 3.049e-03 | 0.85 |

**sod-gamma-6-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.148e-02 | – | 2.646e-02 | – | 1.282e-02 | – |
| 200 | 6.679e-03 | 0.78 | 1.449e-02 | 0.87 | 7.028e-03 | 0.87 |
| 400 | 3.872e-03 | 0.79 | 7.608e-03 | 0.93 | 3.954e-03 | 0.83 |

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
| 100 | 1.677e-02 | – | 1.339e-02 | – | 2.567e-02 | – |
| 200 | 8.513e-03 | 0.98 | 6.758e-03 | 0.99 | 1.315e-02 | 0.97 |
| 400 | 4.259e-03 | 1.00 | 3.370e-03 | 1.00 | 6.526e-03 | 1.01 |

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
| 100 | 1.258e-01 | – | 1.166e-01 | – | 1.973e-01 | – |
| 200 | 1.987e-01 | -0.66 | 2.121e-01 | -0.86 | 3.077e-01 | -0.64 |
| 400 | 2.195e-01 | -0.14 | 5.915e-02 | 1.84 | 1.046e-01 | 1.56 |

**toro-1, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.583e-02 | – | 1.986e-02 | – | 1.048e-02 | – |
| 200 | 1.031e-02 | 0.62 | 1.099e-02 | 0.85 | 5.863e-03 | 0.84 |
| 400 | 7.017e-03 | 0.56 | 6.253e-03 | 0.81 | 3.421e-03 | 0.78 |

**toro-1, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.276e-02 | – | 2.793e-02 | – | 1.395e-02 | – |
| 200 | 7.181e-03 | 0.83 | 1.387e-02 | 1.01 | 7.498e-03 | 0.90 |
| 400 | 4.281e-03 | 0.75 | 8.007e-03 | 0.79 | 4.204e-03 | 0.83 |

**toro-2, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.727e-02 | – | 2.734e-02 | – | 8.344e-03 | – |
| 200 | 1.058e-02 | 0.71 | 1.913e-02 | 0.52 | 4.962e-03 | 0.75 |
| 400 | 6.327e-03 | 0.74 | 1.409e-02 | 0.44 | 2.904e-03 | 0.77 |

**toro-2, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.695e-02 | – | 3.399e-02 | – | 8.093e-03 | – |
| 200 | 1.050e-02 | 0.69 | 1.985e-02 | 0.78 | 4.829e-03 | 0.75 |
| 400 | 6.292e-03 | 0.74 | 1.447e-02 | 0.46 | 2.833e-03 | 0.77 |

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
| 100 | 1.685e-02 | – | 1.310e-01 | – | 9.115e-03 | – |
| 200 | 1.301e-02 | 0.37 | 9.759e-02 | 0.43 | 6.468e-03 | 0.49 |
| 400 | 1.053e-02 | 0.31 | 7.008e-02 | 0.48 | 5.718e-03 | 0.18 |

**vacuum-generation, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.496e-02 | – | 1.384e-01 | – | 7.989e-03 | – |
| 200 | 1.075e-02 | 0.48 | 1.012e-01 | 0.45 | 4.775e-03 | 0.74 |
| 400 | 6.877e-03 | 0.64 | 7.128e-02 | 0.51 | 2.871e-03 | 0.73 |

**vdw-bzt, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.466e-03 | – | 9.007e-03 | – | 4.317e-03 | – |
| 200 | 4.052e-03 | 0.67 | 5.665e-03 | 0.67 | 2.709e-03 | 0.67 |
| 400 | 2.599e-03 | 0.64 | 3.567e-03 | 0.67 | 1.708e-03 | 0.67 |

**vdw-bzt, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.560e-03 | – | 1.227e-02 | – | 5.894e-03 | – |
| 200 | 4.843e-03 | 0.64 | 7.614e-03 | 0.69 | 3.736e-03 | 0.66 |
| 400 | 2.997e-03 | 0.69 | 4.683e-03 | 0.70 | 2.274e-03 | 0.72 |

**vdw-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.835e-02 | – | 2.943e-02 | – | 3.202e-02 | – |
| 200 | 1.060e-02 | 0.79 | 1.586e-02 | 0.89 | 1.823e-02 | 0.81 |
| 400 | 6.106e-03 | 0.80 | 8.256e-03 | 0.94 | 9.957e-03 | 0.87 |

**vdw-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.045e-02 | – | 3.353e-02 | – | 4.248e-02 | – |
| 200 | 1.157e-02 | 0.82 | 1.892e-02 | 0.83 | 2.311e-02 | 0.88 |
| 400 | 6.549e-03 | 0.82 | 9.531e-03 | 0.99 | 1.257e-02 | 0.88 |

**water-expansion, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.595e+00 | – | 3.770e+00 | – | 5.743e+06 | – |
| 200 | 1.702e+00 | 0.61 | 2.478e+00 | 0.61 | 3.776e+06 | 0.61 |
| 400 | 1.089e+00 | 0.64 | 1.584e+00 | 0.65 | 2.412e+06 | 0.65 |

**water-expansion, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.133e+00 | – | 5.193e+00 | – | 7.083e+06 | – |
| 200 | 2.113e+00 | 0.57 | 3.208e+00 | 0.69 | 4.849e+06 | 0.55 |
| 400 | 1.303e+00 | 0.70 | 2.086e+00 | 0.62 | 3.009e+06 | 0.69 |

**water-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.140e+01 | – | 8.427e+00 | – | 1.885e+07 | – |
| 200 | 7.577e+00 | 0.59 | 5.080e+00 | 0.73 | 1.120e+07 | 0.75 |
| 400 | 4.678e+00 | 0.70 | 2.804e+00 | 0.86 | 6.222e+06 | 0.85 |

**water-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.643e+00 | – | 1.048e+01 | – | 2.331e+07 | – |
| 200 | 4.010e+00 | 0.73 | 6.261e+00 | 0.74 | 1.381e+07 | 0.76 |
| 400 | 2.446e+00 | 0.71 | 3.458e+00 | 0.86 | 7.733e+06 | 0.84 |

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

Data: [euler-riemann-expanding-faces.csv](euler-riemann-expanding-faces.csv); sweep spec `workflows/verification/euler-riemann-expanding-faces.yaml`.
