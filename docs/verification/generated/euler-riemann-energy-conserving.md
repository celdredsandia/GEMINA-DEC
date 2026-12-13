# Lie–Poisson compressible Euler: every 1D problem with the energy-conserving step and its limited sweeps

The problems and the scheme of `euler-riemann-conservative` with the average vector field step in
place of SSPRK3: `method: energy-conserving` with `solver: sweeps` and three sweeps per step, the
state still (rho, m, s). Every sweep takes the entropy of each cell from the cell's energy
balance and conserves mass, momentum and energy to round-off, and the convex limiter bounds the
step itself ([Time integration](../../theory/time-integration.md#a-bound-preserving-iteration-for-the-energy-conserving-step)).
With the sensor all 38 problems run at every resolution, among them the fourteen that fail in
every run of the two previous studies and the Mie–Grüneisen shock tube. With `entropy-viscosity`
every problem runs except LeBlanc's tube at 200 and 400 cells: there the low-order update of the
step leaves its bounds (`low_order_violations`), and a cell is then left without a state in its
energy balance; it runs at cfl 0.2. With the sensor the density errors at 400 cells are 6.2e-3
(Sod), 2.7e-2 (Lax), 6.7e-3 and 6.8e-3 (Toro's tests 1 and 2), 5.8e-3 (slow shock) and 2.96
(contact of density ratio 100), against 6.7e-3, 2.7e-2, 7.3e-3, 7.3e-3, 5.9e-3 and 2.56 with
SSPRK3. Those of the strong problems are 0.139 (Toro's test 3), 0.132 (test 4), 0.541 (test 5),
3.5e-2 (LeBlanc), 1.9e-2 (planar Noh), 0.264 (Woodward–Colella), 1.1e-2 and 1.4e-2 (stationary
shocks of Mach 5 and 20). `entropy-viscosity` gives lower density errors on most problems (Sod
3.7e-3, Toro's test 3 6.4e-2, Woodward–Colella 0.143) but does not converge on the slow shock
(9.2e-2, 0.122, 9.3e-2), on the Mach 20 stationary shock (0.315, 0.345, 0.222) and on the contact
of density ratio 10^4 (251, 260, 293). The Titarev–Toro density does not converge at these
resolutions. No problem carries an expected order.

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
| `timestepping.method` | `energy-conserving` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.5`, `0.038`, `12`, `0.14`, `6`, `6e-05`, `0.2`, `0.00012`, … |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.solver` | `sweeps` |
| `timestepping.energy-conserving.sweeps` | `3` |
| `timestepping.energy-conserving.quadrature_points` | `5` |
| `timestepping.energy-conserving.stages` | `1` (default) |
| `timestepping.energy-conserving.nodes` | `gauss` (default) |
| `timestepping.energy-conserving.anderson` | `0` (default) |
| `timestepping.energy-conserving.rtol` | `1e-10` (default) |
| `timestepping.energy-conserving.atol` | `1e-14` (default) |
| `timestepping.energy-conserving.max_iterations` | `50` (default) |
| `timestepping.energy-conserving.forcings` | `none` (default) |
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

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-1.png)

**contact-100**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-2.png)

**contact-10000**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-3.png)

**jwl-blast**: final rho, u, T, p, e, s (t = 0.038), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-4.png)

**jwl-shock-tube**: final rho, u, T, p, e, s (t = 12), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-5.png)

**lax**: final rho, u, T, p, e, s (t = 0.14), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-6.png)

**leblanc**: final rho, u, T, p, e, s (t = 6), every resolution; black: exact or reference solution. Failed runs (not shown): leblanc, coefficient=type-entropy-viscosity, cells = 200; leblanc, coefficient=type-entropy-viscosity, cells = 400.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-7.png)

**mie-gruneisen-shock-tube**: final rho, u, T, p, e, s (t = 6e-05), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-8.png)

**modified-sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-9.png)

**nasg-water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-10.png)

**noh-noble-abel**: final rho, u, T, p, e, s (t = 0.6), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-11.png)

**noh-planar**: final rho, u, T, p, e, s (t = 0.6), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-12.png)

**noh-planar-gamma-7-5**: final rho, u, T, p, e, s (t = 0.6), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-13.png)

**noh-stiffened**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-14.png)

**peak**: final rho, u, T, p, e, s (t = 0.0039), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-15.png)

**shock-contact-shock**: final rho, u, T, p, e, s (t = 0.3), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-16.png)

**shu-osher**: final rho, u, T, p, e, s (t = 1.8), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-17.png)

**slow-shock**: final rho, u, T, p, e, s (t = 2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-18.png)

**sod**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-19.png)

**sod-galilean**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-20.png)

**sod-gamma-3**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-21.png)

**sod-gamma-5-3**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-22.png)

**sod-gamma-6-5**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-23.png)

**stationary-contact**: final rho, u, T, p, e, s (t = 0.012), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-24.png)

**stationary-shock-m2**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-25.png)

**stationary-shock-m20**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-26.png)

**stationary-shock-m5**: final rho, u, T, p, e, s (t = 0.5), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-27.png)

**titarev-toro**: final rho, u, T, p, e, s (t = 5), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-28.png)

**toro-1**: final rho, u, T, p, e, s (t = 0.25), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-29.png)

**toro-2**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-30.png)

**toro-3**: final rho, u, T, p, e, s (t = 0.012), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-31.png)

**toro-4**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-32.png)

**toro-5**: final rho, u, T, p, e, s (t = 0.035), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-33.png)

**vacuum-generation**: final rho, u, T, p, e, s (t = 0.1), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-34.png)

**vdw-bzt**: final rho, u, T, p, e, s (t = 0.15), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-35.png)

**vdw-shock-tube**: final rho, u, T, p, e, s (t = 0.2), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-36.png)

**water-expansion**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-37.png)

**water-shock-tube**: final rho, u, T, p, e, s (t = 0.00012), every resolution; black: exact or reference solution.

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving-solution-38.png)

**woodward-colella**: final rho, u, T, p, e, s (t = 0.038), every resolution; black: exact or reference solution.

## Results

![every 1D problem with the energy-conserving step and its limited sweeps](euler-riemann-energy-conserving.png)


**contact-100, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.938e+00 | – | 1.656e-04 | – | 5.582e-04 | – |
| 200 | 4.193e+00 | 0.50 | 1.024e-04 | 0.69 | 2.247e-04 | 1.31 |
| 400 | 2.964e+00 | 0.50 | 4.232e-05 | 1.27 | 1.239e-04 | 0.86 |

**contact-100, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.462e+00 | – | 1.108e-02 | – | 1.822e-02 | – |
| 200 | 2.020e+00 | 0.78 | 4.651e-03 | 1.25 | 1.106e-02 | 0.72 |
| 400 | 1.106e+00 | 0.87 | 1.774e-03 | 1.39 | 5.025e-03 | 1.14 |

**contact-10000, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.349e+02 | – | 1.066e-05 | – | 2.222e-03 | – |
| 200 | 3.753e+02 | 0.51 | 3.230e-05 | -1.60 | 1.264e-03 | 0.81 |
| 400 | 2.641e+02 | 0.51 | 3.011e-05 | 0.10 | 7.725e-04 | 0.71 |

**contact-10000, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.510e+02 | – | 1.135e-01 | – | 3.146e-01 | – |
| 200 | 2.603e+02 | -0.05 | 1.300e-01 | -0.20 | 3.141e-01 | 0.00 |
| 400 | 2.929e+02 | -0.17 | 1.255e-01 | 0.05 | 2.153e-01 | 0.54 |

**jwl-blast, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.874e-01 | – | 9.071e-01 | – | 1.972e+01 | – |
| 200 | 1.380e-01 | 0.44 | 6.998e-01 | 0.37 | 1.127e+01 | 0.81 |
| 400 | 9.468e-02 | 0.54 | 4.795e-01 | 0.55 | 6.497e+00 | 0.80 |

**jwl-blast, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.025e-01 | – | 6.683e-01 | – | 9.106e+00 | – |
| 200 | 6.544e-02 | 0.65 | 4.007e-01 | 0.74 | 5.649e+00 | 0.69 |
| 400 | 3.466e-02 | 0.92 | 2.169e-01 | 0.89 | 3.288e+00 | 0.78 |

**jwl-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.068e+01 | – | 4.387e+00 | – | 1.171e+01 | – |
| 200 | 7.348e+00 | 0.54 | 2.328e+00 | 0.91 | 6.482e+00 | 0.85 |
| 400 | 5.320e+00 | 0.47 | 1.197e+00 | 0.96 | 3.410e+00 | 0.93 |

**jwl-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.275e+00 | – | 3.975e+00 | – | 1.386e+01 | – |
| 200 | 4.301e+00 | 0.55 | 2.634e+00 | 0.59 | 8.970e+00 | 0.63 |
| 400 | 2.764e+00 | 0.64 | 1.423e+00 | 0.89 | 4.873e+00 | 0.88 |

**lax, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.411e-02 | – | 3.901e-02 | – | 4.253e-02 | – |
| 200 | 3.856e-02 | 0.49 | 1.928e-02 | 1.02 | 2.133e-02 | 1.00 |
| 400 | 2.706e-02 | 0.51 | 9.806e-03 | 0.98 | 1.155e-02 | 0.89 |

**lax, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.815e-02 | – | 3.586e-02 | – | 5.326e-02 | – |
| 200 | 1.948e-02 | 0.53 | 2.229e-02 | 0.69 | 3.308e-02 | 0.69 |
| 400 | 1.174e-02 | 0.73 | 1.292e-02 | 0.79 | 1.973e-02 | 0.75 |

**leblanc, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 8.365e-02 | – | 1.998e-01 | – | 6.135e-03 | – |
| 200 | 5.976e-02 | 0.49 | 3.438e-01 | -0.78 | 3.577e-03 | 0.78 |
| 400 | 3.490e-02 | 0.78 | 2.562e-01 | 0.42 | 1.831e-03 | 0.97 |

**leblanc, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.597e-02 | – | 4.297e-01 | – | 5.112e-03 | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**mie-gruneisen-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.732e+01 | – | 3.314e+01 | – | 6.614e+08 | – |
| 200 | 2.423e+01 | 0.62 | 1.855e+01 | 0.84 | 3.721e+08 | 0.83 |
| 400 | 1.622e+01 | 0.58 | 1.132e+01 | 0.71 | 2.305e+08 | 0.69 |

**mie-gruneisen-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.567e+01 | – | 4.505e+01 | – | 9.106e+08 | – |
| 200 | 1.444e+01 | 0.83 | 2.480e+01 | 0.86 | 5.140e+08 | 0.83 |
| 400 | 8.375e+00 | 0.79 | 1.422e+01 | 0.80 | 2.919e+08 | 0.82 |

**modified-sod, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.946e-02 | – | 2.498e-02 | – | 1.234e-02 | – |
| 200 | 1.285e-02 | 0.60 | 1.269e-02 | 0.98 | 6.379e-03 | 0.95 |
| 400 | 8.768e-03 | 0.55 | 6.340e-03 | 1.00 | 3.276e-03 | 0.96 |

**modified-sod, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.334e-02 | – | 2.935e-02 | – | 1.501e-02 | – |
| 200 | 7.472e-03 | 0.84 | 1.574e-02 | 0.90 | 8.202e-03 | 0.87 |
| 400 | 4.455e-03 | 0.75 | 8.359e-03 | 0.91 | 4.488e-03 | 0.87 |

**nasg-water-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.139e+01 | – | 7.225e+00 | – | 1.492e+07 | – |
| 200 | 7.274e+00 | 0.65 | 3.658e+00 | 0.98 | 7.557e+06 | 0.98 |
| 400 | 4.737e+00 | 0.62 | 1.841e+00 | 0.99 | 3.914e+06 | 0.95 |

**nasg-water-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.289e+00 | – | 1.113e+01 | – | 2.371e+07 | – |
| 200 | 4.194e+00 | 0.80 | 5.957e+00 | 0.90 | 1.282e+07 | 0.89 |
| 400 | 2.428e+00 | 0.79 | 3.319e+00 | 0.84 | 7.372e+06 | 0.80 |

**noh-noble-abel, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.842e-02 | – | 8.059e-03 | – | 1.660e-02 | – |
| 200 | 1.059e-02 | 0.80 | 5.304e-03 | 0.60 | 6.346e-03 | 1.39 |
| 400 | 4.584e-03 | 1.21 | 2.003e-03 | 1.40 | 4.146e-03 | 0.61 |

**noh-noble-abel, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.736e-02 | – | 1.401e-02 | – | 3.573e-02 | – |
| 200 | 1.452e-02 | 0.91 | 7.840e-03 | 0.84 | 1.470e-02 | 1.28 |
| 400 | 6.980e-03 | 1.06 | 3.508e-03 | 1.16 | 8.981e-03 | 0.71 |

**noh-planar, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.393e-02 | – | 1.937e-02 | – | 1.829e-02 | – |
| 200 | 3.734e-02 | 0.99 | 9.725e-03 | 0.99 | 9.104e-03 | 1.01 |
| 400 | 1.867e-02 | 1.00 | 4.862e-03 | 1.00 | 4.548e-03 | 1.00 |

**noh-planar, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 9.740e-02 | – | 2.637e-02 | – | 3.274e-02 | – |
| 200 | 5.312e-02 | 0.87 | 1.331e-02 | 0.99 | 1.899e-02 | 0.79 |
| 400 | 2.898e-02 | 0.87 | 7.137e-03 | 0.90 | 1.069e-02 | 0.83 |

**noh-planar-gamma-7-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.058e-01 | – | 1.989e-02 | – | 1.638e-02 | – |
| 200 | 5.274e-02 | 1.00 | 9.912e-03 | 1.00 | 8.144e-03 | 1.01 |
| 400 | 2.638e-02 | 1.00 | 4.957e-03 | 1.00 | 4.068e-03 | 1.00 |

**noh-planar-gamma-7-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.186e-01 | – | 1.945e-02 | – | 2.458e-02 | – |
| 200 | 6.585e-02 | 0.85 | 1.080e-02 | 0.85 | 1.365e-02 | 0.85 |
| 400 | 3.432e-02 | 0.94 | 5.724e-03 | 0.92 | 6.849e-03 | 1.00 |

**noh-stiffened, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.432e-02 | – | 1.998e-02 | – | 5.669e-02 | – |
| 200 | 7.485e-03 | 0.94 | 1.075e-02 | 0.89 | 3.228e-02 | 0.81 |
| 400 | 3.652e-03 | 1.04 | 5.066e-03 | 1.09 | 1.443e-02 | 1.16 |

**noh-stiffened, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.322e-02 | – | 2.274e-02 | – | 8.510e-02 | – |
| 200 | 7.190e-03 | 0.88 | 1.272e-02 | 0.84 | 5.011e-02 | 0.76 |
| 400 | 3.505e-03 | 1.04 | 5.613e-03 | 1.18 | 2.000e-02 | 1.33 |

**peak, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.833e-01 | – | 3.430e-01 | – | 7.005e+00 | – |
| 200 | 3.208e-01 | 0.26 | 2.320e-01 | 0.56 | 4.410e+00 | 0.67 |
| 400 | 2.711e-01 | 0.24 | 1.567e-01 | 0.57 | 2.933e+00 | 0.59 |

**peak, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.227e-01 | – | 3.284e-01 | – | 5.925e+00 | – |
| 200 | 2.012e-01 | 0.68 | 2.004e-01 | 0.71 | 4.037e+00 | 0.55 |
| 400 | 1.373e-01 | 0.55 | 1.308e-01 | 0.62 | 2.074e+00 | 0.96 |

**shock-contact-shock, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.399e-02 | – | 9.844e-03 | – | 1.459e-02 | – |
| 200 | 1.391e-02 | 0.79 | 4.443e-03 | 1.15 | 7.221e-03 | 1.01 |
| 400 | 9.650e-03 | 0.53 | 2.610e-03 | 0.77 | 3.972e-03 | 0.86 |

**shock-contact-shock, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.827e-02 | – | 1.993e-02 | – | 3.902e-02 | – |
| 200 | 1.694e-02 | 0.74 | 1.164e-02 | 0.78 | 2.332e-02 | 0.74 |
| 400 | 8.690e-03 | 0.96 | 6.153e-03 | 0.92 | 1.200e-02 | 0.96 |

**shu-osher, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.348e+00 | – | 6.718e-01 | – | 3.241e+00 | – |
| 200 | 1.292e+00 | 0.06 | 4.839e-01 | 0.47 | 2.724e+00 | 0.25 |
| 400 | 9.697e-01 | 0.41 | 2.714e-01 | 0.83 | 1.633e+00 | 0.74 |

**shu-osher, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 9.667e-01 | – | 4.871e-01 | – | 2.609e+00 | – |
| 200 | 8.689e-01 | 0.15 | 2.775e-01 | 0.81 | 1.568e+00 | 0.73 |
| 400 | 6.528e-01 | 0.41 | 1.624e-01 | 0.77 | 1.001e+00 | 0.65 |

**slow-shock, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.844e-02 | – | 3.114e-02 | – | 8.381e-02 | – |
| 200 | 1.307e-02 | 1.12 | 1.459e-02 | 1.09 | 3.847e-02 | 1.12 |
| 400 | 5.822e-03 | 1.17 | 7.466e-03 | 0.97 | 1.583e-02 | 1.28 |

**slow-shock, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 9.188e-02 | – | 5.253e-02 | – | 3.326e-01 | – |
| 200 | 1.219e-01 | -0.41 | 8.966e-02 | -0.77 | 4.728e-01 | -0.51 |
| 400 | 9.332e-02 | 0.39 | 9.380e-02 | -0.07 | 3.822e-01 | 0.31 |

**sod, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.499e-02 | – | 2.249e-02 | – | 1.079e-02 | – |
| 200 | 9.753e-03 | 0.62 | 1.166e-02 | 0.95 | 5.746e-03 | 0.91 |
| 400 | 6.197e-03 | 0.65 | 5.968e-03 | 0.97 | 3.039e-03 | 0.92 |

**sod, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.162e-02 | – | 2.793e-02 | – | 1.274e-02 | – |
| 200 | 6.813e-03 | 0.77 | 1.525e-02 | 0.87 | 7.066e-03 | 0.85 |
| 400 | 3.685e-03 | 0.89 | 7.449e-03 | 1.03 | 3.607e-03 | 0.97 |

**sod-galilean, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.434e-02 | – | 2.252e-02 | – | 1.153e-02 | – |
| 200 | 8.596e-03 | 0.74 | 1.175e-02 | 0.94 | 6.249e-03 | 0.88 |
| 400 | 5.408e-03 | 0.67 | 6.025e-03 | 0.96 | 3.316e-03 | 0.91 |

**sod-galilean, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.317e-02 | – | 3.116e-02 | – | 1.510e-02 | – |
| 200 | 8.050e-03 | 0.71 | 1.898e-02 | 0.71 | 9.023e-03 | 0.74 |
| 400 | 4.556e-03 | 0.82 | 1.046e-02 | 0.86 | 5.067e-03 | 0.83 |

**sod-gamma-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.340e-02 | – | 1.771e-02 | – | 1.232e-02 | – |
| 200 | 1.549e-02 | 0.59 | 9.509e-03 | 0.90 | 6.680e-03 | 0.88 |
| 400 | 1.082e-02 | 0.52 | 5.130e-03 | 0.89 | 3.623e-03 | 0.88 |

**sod-gamma-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.236e-02 | – | 2.023e-02 | – | 1.286e-02 | – |
| 200 | 6.708e-03 | 0.88 | 1.078e-02 | 0.91 | 7.073e-03 | 0.86 |
| 400 | 3.756e-03 | 0.84 | 4.987e-03 | 1.11 | 3.602e-03 | 0.97 |

**sod-gamma-5-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.839e-02 | – | 2.040e-02 | – | 1.104e-02 | – |
| 200 | 1.174e-02 | 0.65 | 1.014e-02 | 1.01 | 5.806e-03 | 0.93 |
| 400 | 7.887e-03 | 0.57 | 5.482e-03 | 0.89 | 3.083e-03 | 0.91 |

**sod-gamma-5-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.190e-02 | – | 2.580e-02 | – | 1.270e-02 | – |
| 200 | 6.671e-03 | 0.84 | 1.327e-02 | 0.96 | 6.866e-03 | 0.89 |
| 400 | 3.653e-03 | 0.87 | 6.413e-03 | 1.05 | 3.550e-03 | 0.95 |

**sod-gamma-6-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.140e-02 | – | 2.108e-02 | – | 1.009e-02 | – |
| 200 | 6.674e-03 | 0.77 | 1.162e-02 | 0.86 | 5.375e-03 | 0.91 |
| 400 | 4.105e-03 | 0.70 | 5.865e-03 | 0.99 | 2.944e-03 | 0.87 |

**sod-gamma-6-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.188e-02 | – | 3.059e-02 | – | 1.352e-02 | – |
| 200 | 6.989e-03 | 0.77 | 1.706e-02 | 0.84 | 7.636e-03 | 0.82 |
| 400 | 3.921e-03 | 0.83 | 8.776e-03 | 0.96 | 3.963e-03 | 0.95 |

**stationary-contact, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.103e-01 | – | 7.847e-01 | – | 1.619e+01 | – |
| 200 | 1.350e-01 | 0.64 | 4.168e-01 | 0.91 | 8.830e+00 | 0.87 |
| 400 | 8.898e-02 | 0.60 | 2.122e-01 | 0.97 | 4.505e+00 | 0.97 |

**stationary-contact, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.253e-01 | – | 8.762e-01 | – | 1.823e+01 | – |
| 200 | 7.500e-02 | 0.74 | 5.193e-01 | 0.75 | 1.141e+01 | 0.68 |
| 400 | 4.297e-02 | 0.80 | 2.859e-01 | 0.86 | 6.436e+00 | 0.83 |

**stationary-shock-m2, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.366e-02 | – | 1.917e-02 | – | 3.870e-02 | – |
| 200 | 1.212e-02 | 0.96 | 9.580e-03 | 1.00 | 1.933e-02 | 1.00 |
| 400 | 6.088e-03 | 0.99 | 4.790e-03 | 1.00 | 9.665e-03 | 1.00 |

**stationary-shock-m2, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.594e-02 | – | 1.270e-02 | – | 2.506e-02 | – |
| 200 | 8.029e-03 | 0.99 | 6.364e-03 | 1.00 | 1.264e-02 | 0.99 |
| 400 | 4.008e-03 | 1.00 | 3.171e-03 | 1.01 | 6.258e-03 | 1.01 |

**stationary-shock-m20, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.512e-02 | – | 2.851e-01 | – | 4.426e+00 | – |
| 200 | 2.754e-02 | 1.00 | 1.424e-01 | 1.00 | 2.212e+00 | 1.00 |
| 400 | 1.376e-02 | 1.00 | 7.117e-02 | 1.00 | 1.105e+00 | 1.00 |

**stationary-shock-m20, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.153e-01 | – | 1.126e+00 | – | 3.126e+01 | – |
| 200 | 3.445e-01 | -0.13 | 9.650e-01 | 0.22 | 3.406e+01 | -0.12 |
| 400 | 2.217e-01 | 0.64 | 9.442e-01 | 0.03 | 2.403e+01 | 0.50 |

**stationary-shock-m5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 4.513e-02 | – | 6.456e-02 | – | 2.656e-01 | – |
| 200 | 2.235e-02 | 1.01 | 3.228e-02 | 1.00 | 1.328e-01 | 1.00 |
| 400 | 1.097e-02 | 1.03 | 1.614e-02 | 1.00 | 6.641e-02 | 1.00 |

**stationary-shock-m5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 8.665e-02 | – | 8.313e-02 | – | 6.326e-01 | – |
| 200 | 5.081e-02 | 0.77 | 4.562e-02 | 0.87 | 3.750e-01 | 0.75 |
| 400 | 3.805e-02 | 0.42 | 3.004e-02 | 0.60 | 2.902e-01 | 0.37 |

**titarev-toro, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 9.157e-02 | – | 7.714e-02 | – | 1.215e-01 | – |
| 200 | 1.841e-01 | -1.01 | 6.469e-02 | 0.25 | 1.137e-01 | 0.10 |
| 400 | 2.204e-01 | -0.26 | 5.157e-02 | 0.33 | 9.516e-02 | 0.26 |

**titarev-toro, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.629e-01 | – | 1.431e-01 | – | 2.633e-01 | – |
| 200 | 2.235e-01 | -0.46 | 2.262e-01 | -0.66 | 3.531e-01 | -0.42 |
| 400 | 2.187e-01 | 0.03 | 6.410e-02 | 1.82 | 1.254e-01 | 1.49 |

**toro-1, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.629e-02 | – | 2.108e-02 | – | 1.077e-02 | – |
| 200 | 1.010e-02 | 0.69 | 1.054e-02 | 1.00 | 5.623e-03 | 0.94 |
| 400 | 6.725e-03 | 0.59 | 5.994e-03 | 0.81 | 3.088e-03 | 0.86 |

**toro-1, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.205e-02 | – | 2.871e-02 | – | 1.340e-02 | – |
| 200 | 6.750e-03 | 0.84 | 1.458e-02 | 0.98 | 7.112e-03 | 0.91 |
| 400 | 3.786e-03 | 0.83 | 7.230e-03 | 1.01 | 3.602e-03 | 0.98 |

**toro-2, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.048e-02 | – | 7.064e-02 | – | 1.488e-02 | – |
| 200 | 1.181e-02 | 0.79 | 4.012e-02 | 0.82 | 7.667e-03 | 0.96 |
| 400 | 6.810e-03 | 0.79 | 2.544e-02 | 0.66 | 3.879e-03 | 0.98 |

**toro-2, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.683e-02 | – | 4.054e-02 | – | 1.005e-02 | – |
| 200 | 1.000e-02 | 0.75 | 2.754e-02 | 0.56 | 5.255e-03 | 0.93 |
| 400 | 5.590e-03 | 0.84 | 2.222e-02 | 0.31 | 2.866e-03 | 0.87 |

**toro-3, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.399e-01 | – | 7.810e-01 | – | 1.652e+01 | – |
| 200 | 1.944e-01 | 0.30 | 4.318e-01 | 0.85 | 9.048e+00 | 0.87 |
| 400 | 1.394e-01 | 0.48 | 2.211e-01 | 0.97 | 4.610e+00 | 0.97 |

**toro-3, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.341e-01 | – | 5.925e-01 | – | 1.308e+01 | – |
| 200 | 1.006e-01 | 0.41 | 3.452e-01 | 0.78 | 7.372e+00 | 0.83 |
| 400 | 6.421e-02 | 0.65 | 1.925e-01 | 0.84 | 4.688e+00 | 0.65 |

**toro-4, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.327e-01 | – | 2.490e-01 | – | 1.709e+00 | – |
| 200 | 1.843e-01 | 0.34 | 1.378e-01 | 0.85 | 9.355e-01 | 0.87 |
| 400 | 1.324e-01 | 0.48 | 7.094e-02 | 0.96 | 4.785e-01 | 0.97 |

**toro-4, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.409e-01 | – | 1.876e-01 | – | 1.399e+00 | – |
| 200 | 9.524e-02 | 0.56 | 1.110e-01 | 0.76 | 7.731e-01 | 0.86 |
| 400 | 6.104e-02 | 0.64 | 6.247e-02 | 0.83 | 4.655e-01 | 0.73 |

**toro-5, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.083e+00 | – | 2.804e-01 | – | 2.346e+01 | – |
| 200 | 7.542e-01 | 0.52 | 1.237e-01 | 1.18 | 9.040e+00 | 1.38 |
| 400 | 5.414e-01 | 0.48 | 6.918e-02 | 0.84 | 5.561e+00 | 0.70 |

**toro-5, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.792e-01 | – | 2.322e-01 | – | 2.694e+01 | – |
| 200 | 3.743e-01 | 0.63 | 1.170e-01 | 0.99 | 1.501e+01 | 0.84 |
| 400 | 2.374e-01 | 0.66 | 6.896e-02 | 0.76 | 8.100e+00 | 0.89 |

**vacuum-generation, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.984e-02 | – | 7.602e-02 | – | 2.162e-02 | – |
| 200 | 1.531e-02 | 0.37 | 5.535e-02 | 0.46 | 1.133e-02 | 0.93 |
| 400 | 1.360e-02 | 0.17 | 5.041e-02 | 0.13 | 7.518e-03 | 0.59 |

**vacuum-generation, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.806e-02 | – | 8.990e-02 | – | 1.644e-02 | – |
| 200 | 1.327e-02 | 0.44 | 6.321e-02 | 0.51 | 7.586e-03 | 1.12 |
| 400 | 8.476e-03 | 0.65 | 4.555e-02 | 0.47 | 3.773e-03 | 1.01 |

**vdw-bzt, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.701e-03 | – | 9.248e-03 | – | 4.450e-03 | – |
| 200 | 3.974e-03 | 0.75 | 5.343e-03 | 0.79 | 2.564e-03 | 0.80 |
| 400 | 2.303e-03 | 0.79 | 3.062e-03 | 0.80 | 1.470e-03 | 0.80 |

**vdw-bzt, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.554e-03 | – | 1.209e-02 | – | 5.895e-03 | – |
| 200 | 4.683e-03 | 0.69 | 7.452e-03 | 0.70 | 3.628e-03 | 0.70 |
| 400 | 2.699e-03 | 0.79 | 4.199e-03 | 0.83 | 2.047e-03 | 0.83 |

**vdw-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.799e-02 | – | 2.886e-02 | – | 3.086e-02 | – |
| 200 | 1.021e-02 | 0.82 | 1.542e-02 | 0.90 | 1.698e-02 | 0.86 |
| 400 | 5.696e-03 | 0.84 | 7.811e-03 | 0.98 | 8.832e-03 | 0.94 |

**vdw-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.961e-02 | – | 3.342e-02 | – | 4.027e-02 | – |
| 200 | 1.044e-02 | 0.91 | 1.759e-02 | 0.93 | 2.103e-02 | 0.94 |
| 400 | 5.837e-03 | 0.84 | 8.439e-03 | 1.06 | 1.071e-02 | 0.97 |

**water-expansion, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.445e+00 | – | 3.534e+00 | – | 5.345e+06 | – |
| 200 | 1.493e+00 | 0.71 | 2.149e+00 | 0.72 | 3.254e+06 | 0.72 |
| 400 | 8.860e-01 | 0.75 | 1.273e+00 | 0.76 | 1.929e+06 | 0.75 |

**water-expansion, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.300e+00 | – | 5.119e+00 | – | 7.531e+06 | – |
| 200 | 2.113e+00 | 0.64 | 3.385e+00 | 0.60 | 4.756e+06 | 0.66 |
| 400 | 1.244e+00 | 0.77 | 2.045e+00 | 0.73 | 2.817e+06 | 0.76 |

**water-shock-tube, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.133e+01 | – | 7.684e+00 | – | 1.706e+07 | – |
| 200 | 7.272e+00 | 0.64 | 4.376e+00 | 0.81 | 9.523e+06 | 0.84 |
| 400 | 4.434e+00 | 0.71 | 2.271e+00 | 0.95 | 4.962e+06 | 0.94 |

**water-shock-tube, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.767e+00 | – | 1.062e+01 | – | 2.336e+07 | – |
| 200 | 3.953e+00 | 0.78 | 6.128e+00 | 0.79 | 1.359e+07 | 0.78 |
| 400 | 2.404e+00 | 0.72 | 3.372e+00 | 0.86 | 7.579e+06 | 0.84 |

**woodward-colella, coefficient=type-wavespeed-limiter-second-difference**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.592e-01 | – | 7.639e-01 | – | 2.021e+01 | – |
| 200 | 3.254e-01 | 0.14 | 5.897e-01 | 0.37 | 1.492e+01 | 0.44 |
| 400 | 2.640e-01 | 0.30 | 4.580e-01 | 0.36 | 9.417e+00 | 0.66 |

**woodward-colella, coefficient=type-entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.232e-01 | – | 8.002e-01 | – | 1.740e+01 | – |
| 200 | 2.414e-01 | 0.42 | 5.483e-01 | 0.55 | 1.091e+01 | 0.67 |
| 400 | 1.431e-01 | 0.75 | 2.931e-01 | 0.90 | 5.986e+00 | 0.87 |

Data: [euler-riemann-energy-conserving.csv](euler-riemann-energy-conserving.csv); sweep spec `workflows/verification/euler-riemann-energy-conserving.yaml`.
