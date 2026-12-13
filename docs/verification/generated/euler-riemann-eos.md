# Lie–Poisson compressible Euler: 1D problems with non-ideal equations of state

The problems of `tools/riemann/problems-general.toml` with other equations of state: water as a
stiffened gas (a shock tube, and an expansion whose star pressure is negative) and as a Noble–Abel
stiffened gas, planar Noh problems for a stiffened and a Noble–Abel gas, van der Waals shock tubes
with classical waves and through the BZT region (a rarefaction shock, against a fine-grid
reference), JWL detonation products (a shock tube and the Woodward–Colella blast waves) and
aluminium with the Mie–Grüneisen equation of state. Same configuration as the ideal-gas studies
(Gibbs–Duhem face means, both viscosity coefficients, cfl 0.3, 20 to 400 cells). Every shock tube
runs at every resolution and converges at orders 0.4 to 0.8, as the ideal-gas Sod problem does; the
errors are in the problems' units (SI for water and aluminium), so compare them with the jumps in the
figures. The stiffened-gas Noh problem converges at first order with `wavespeed`. In the BZT problem
the rarefaction shock, the contact and the compression shock appear at the reference positions.
`entropy-viscosity` gives 1.2 to 2.1 times smaller density errors and the oscillations at contacts and
behind shocks seen on the ideal-gas problems. The Noble–Abel Noh problem and the JWL blast waves
(pressure ratio 10^5) fail in the first steps, as their ideal-gas counterparts do.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[20]`, `[50]`, `[100]`, `[200]`, `[400]` |
| `mesh.lengths` | swept: `[1]`, `[100]` |
| `mesh.origin` | `[0]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.boundaries.default` | swept: `slip-wall`, `transmissive` |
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
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | swept: `piecewise`, `riemann` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.038`, `12`, `6e-05`, `0.00012`, `0.6`, `0.15`, `0.2` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-1.png)

**jwl-shock-tube**: final rho, u, T, p, e, s (t = 12), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-2.png)

**mie-gruneisen-shock-tube**: final rho, u, T, p, e, s (t = 6e-05), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-3.png)

**nasg-water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-4.png)

**noh-stiffened**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-5.png)

**vdw-bzt**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-6.png)

**vdw-shock-tube**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-7.png)

**water-expansion**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![1D problems with non-ideal equations of state](euler-riemann-eos-solution-8.png)

**water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

No solution figure for jwl-blast, noh-noble-abel: every run failed.

## Results

![1D problems with non-ideal equations of state](euler-riemann-eos.png)


**jwl-blast, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**jwl-blast, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**jwl-shock-tube, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.507e+01 | – | 2.060e+01 | – | 5.924e+01 | – |
| 50 | 1.882e+01 | 0.31 | 1.314e+01 | 0.49 | 3.767e+01 | 0.49 |
| 100 | 1.332e+01 | 0.50 | 8.257e+00 | 0.67 | 2.377e+01 | 0.66 |
| 200 | 9.568e+00 | 0.48 | 5.210e+00 | 0.66 | 1.543e+01 | 0.62 |
| 400 | 6.701e+00 | 0.51 | 3.052e+00 | 0.77 | 9.188e+00 | 0.75 |

**jwl-shock-tube, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.531e+01 | – | 1.085e+01 | – | 3.343e+01 | – |
| 50 | 7.976e+00 | 0.71 | 5.965e+00 | 0.65 | 2.070e+01 | 0.52 |
| 100 | 6.383e+00 | 0.32 | 4.141e+00 | 0.53 | 1.406e+01 | 0.56 |
| 200 | 4.564e+00 | 0.48 | 2.911e+00 | 0.51 | 9.506e+00 | 0.56 |
| 400 | 3.382e+00 | 0.43 | 1.876e+00 | 0.63 | 6.410e+00 | 0.57 |

**mie-gruneisen-shock-tube, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.211e+02 | – | 1.530e+02 | – | 3.051e+09 | – |
| 50 | 8.023e+01 | 0.45 | 1.020e+02 | 0.44 | 1.999e+09 | 0.46 |
| 100 | 5.660e+01 | 0.50 | 6.985e+01 | 0.55 | 1.368e+09 | 0.55 |
| 200 | 3.837e+01 | 0.56 | 4.518e+01 | 0.63 | 8.900e+08 | 0.62 |
| 400 | 2.554e+01 | 0.59 | 2.855e+01 | 0.66 | 5.697e+08 | 0.64 |

**mie-gruneisen-shock-tube, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 6.994e+01 | – | 1.275e+02 | – | 2.485e+09 | – |
| 50 | 4.405e+01 | 0.50 | 7.859e+01 | 0.53 | 1.650e+09 | 0.45 |
| 100 | 2.936e+01 | 0.59 | 5.352e+01 | 0.55 | 1.087e+09 | 0.60 |
| 200 | 2.037e+01 | 0.53 | 3.628e+01 | 0.56 | 7.557e+08 | 0.52 |
| 400 | 1.421e+01 | 0.52 | 2.533e+01 | 0.52 | 5.241e+08 | 0.53 |

**nasg-water-shock-tube, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 2.990e+01 | – | 3.183e+01 | – | 6.756e+07 | – |
| 50 | 1.994e+01 | 0.44 | 1.945e+01 | 0.54 | 4.170e+07 | 0.53 |
| 100 | 1.538e+01 | 0.37 | 1.378e+01 | 0.50 | 2.892e+07 | 0.53 |
| 200 | 1.025e+01 | 0.58 | 8.534e+00 | 0.69 | 1.796e+07 | 0.69 |
| 400 | 6.735e+00 | 0.61 | 5.091e+00 | 0.75 | 1.073e+07 | 0.74 |

**nasg-water-shock-tube, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.167e+01 | – | 2.992e+01 | – | 5.031e+07 | – |
| 50 | 1.045e+01 | 0.12 | 1.856e+01 | 0.52 | 4.113e+07 | 0.22 |
| 100 | 8.884e+00 | 0.23 | 1.403e+01 | 0.40 | 3.053e+07 | 0.43 |
| 200 | 6.464e+00 | 0.46 | 9.672e+00 | 0.54 | 2.187e+07 | 0.48 |
| 400 | 4.612e+00 | 0.49 | 6.955e+00 | 0.48 | 1.564e+07 | 0.48 |

**noh-noble-abel, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-noble-abel, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | failed | – | failed | – | failed | – |
| 50 | failed | – | failed | – | failed | – |
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**noh-stiffened, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 6.973e-02 | – | 9.414e-02 | – | 3.341e-01 | – |
| 50 | 4.573e-02 | 0.46 | 7.112e-02 | 0.31 | 2.450e-01 | 0.34 |
| 100 | 2.538e-02 | 0.85 | 3.881e-02 | 0.87 | 1.260e-01 | 0.96 |
| 200 | 1.378e-02 | 0.88 | 2.141e-02 | 0.86 | 7.090e-02 | 0.83 |
| 400 | 6.937e-03 | 0.99 | 1.041e-02 | 1.04 | 3.315e-02 | 1.10 |

**noh-stiffened, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.050e-02 | – | 7.414e-02 | – | 3.619e-01 | – |
| 50 | 2.269e-02 | 0.32 | 5.325e-02 | 0.36 | 1.938e-01 | 0.68 |
| 100 | 1.281e-02 | 0.82 | 2.899e-02 | 0.88 | 1.336e-01 | 0.54 |
| 200 | 8.564e-03 | 0.58 | 2.108e-02 | 0.46 | 9.268e-02 | 0.53 |
| 400 | 4.921e-03 | 0.80 | 1.250e-02 | 0.75 | 5.925e-02 | 0.65 |

**vdw-bzt, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.740e-02 | – | 2.927e-02 | – | 1.392e-02 | – |
| 50 | 1.278e-02 | 0.34 | 2.122e-02 | 0.35 | 1.029e-02 | 0.33 |
| 100 | 1.063e-02 | 0.27 | 1.574e-02 | 0.43 | 7.605e-03 | 0.44 |
| 200 | 7.437e-03 | 0.51 | 1.076e-02 | 0.55 | 5.179e-03 | 0.55 |
| 400 | 5.051e-03 | 0.56 | 7.283e-03 | 0.56 | 3.500e-03 | 0.57 |

**vdw-bzt, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.220e-02 | – | 2.361e-02 | – | 9.165e-03 | – |
| 50 | 1.063e-02 | 0.15 | 1.610e-02 | 0.42 | 8.658e-03 | 0.06 |
| 100 | 8.078e-03 | 0.40 | 1.263e-02 | 0.35 | 6.476e-03 | 0.42 |
| 200 | 5.705e-03 | 0.50 | 9.476e-03 | 0.41 | 4.683e-03 | 0.47 |
| 400 | 4.315e-03 | 0.40 | 7.260e-03 | 0.38 | 3.568e-03 | 0.39 |

**vdw-shock-tube, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 9.400e-02 | – | 1.901e-01 | – | 2.029e-01 | – |
| 50 | 6.162e-02 | 0.46 | 1.128e-01 | 0.57 | 1.235e-01 | 0.54 |
| 100 | 4.009e-02 | 0.62 | 6.846e-02 | 0.72 | 7.720e-02 | 0.68 |
| 200 | 2.564e-02 | 0.64 | 4.145e-02 | 0.72 | 4.804e-02 | 0.68 |
| 400 | 1.547e-02 | 0.73 | 2.357e-02 | 0.81 | 2.830e-02 | 0.76 |

**vdw-shock-tube, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 5.022e-02 | – | 1.076e-01 | – | 1.042e-01 | – |
| 50 | 3.091e-02 | 0.53 | 5.709e-02 | 0.69 | 6.481e-02 | 0.52 |
| 100 | 2.280e-02 | 0.44 | 3.901e-02 | 0.55 | 4.394e-02 | 0.56 |
| 200 | 1.495e-02 | 0.61 | 2.575e-02 | 0.60 | 2.797e-02 | 0.65 |
| 400 | 1.012e-02 | 0.56 | 1.686e-02 | 0.61 | 1.780e-02 | 0.65 |

**water-expansion, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 8.542e+00 | – | 1.473e+01 | – | 2.255e+07 | – |
| 50 | 5.750e+00 | 0.43 | 9.183e+00 | 0.52 | 1.399e+07 | 0.52 |
| 100 | 4.273e+00 | 0.43 | 6.502e+00 | 0.50 | 9.903e+06 | 0.50 |
| 200 | 2.994e+00 | 0.51 | 4.465e+00 | 0.54 | 6.803e+06 | 0.54 |
| 400 | 2.063e+00 | 0.54 | 3.043e+00 | 0.55 | 4.633e+06 | 0.55 |

**water-expansion, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 6.628e+00 | – | 1.438e+01 | – | 1.493e+07 | – |
| 50 | 6.147e+00 | 0.08 | 7.245e+00 | 0.75 | 1.363e+07 | 0.10 |
| 100 | 4.166e+00 | 0.56 | 5.354e+00 | 0.44 | 9.211e+06 | 0.57 |
| 200 | 2.461e+00 | 0.76 | 4.232e+00 | 0.34 | 5.418e+06 | 0.77 |
| 400 | 1.541e+00 | 0.68 | 2.596e+00 | 0.71 | 3.363e+06 | 0.69 |

**water-shock-tube, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 3.096e+01 | – | 3.393e+01 | – | 7.418e+07 | – |
| 50 | 2.224e+01 | 0.36 | 2.216e+01 | 0.47 | 4.903e+07 | 0.45 |
| 100 | 1.573e+01 | 0.50 | 1.452e+01 | 0.61 | 3.264e+07 | 0.59 |
| 200 | 1.090e+01 | 0.53 | 9.912e+00 | 0.55 | 2.216e+07 | 0.56 |
| 400 | 7.602e+00 | 0.52 | 6.181e+00 | 0.68 | 1.389e+07 | 0.67 |

**water-shock-tube, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 20 | 1.134e+01 | – | 3.125e+01 | – | 5.158e+07 | – |
| 50 | 9.770e+00 | 0.16 | 1.671e+01 | 0.68 | 3.924e+07 | 0.30 |
| 100 | 7.120e+00 | 0.46 | 1.149e+01 | 0.54 | 2.531e+07 | 0.63 |
| 200 | 5.091e+00 | 0.48 | 7.938e+00 | 0.53 | 1.764e+07 | 0.52 |
| 400 | 3.616e+00 | 0.49 | 5.287e+00 | 0.59 | 1.184e+07 | 0.57 |

Data: [euler-riemann-eos.csv](euler-riemann-eos.csv); sweep spec `workflows/verification/euler-riemann-eos.yaml`.
