# Lie–Poisson compressible Euler: convergence with non-ideal equations of state

The entropy wave (density wave at uniform velocity and pressure, exact for any equation of state,
one period on the periodic unit interval) with the stiffened-gas (water), van der Waals, JWL and
Mie–Grüneisen (aluminium, linear Us–up Hugoniot) equations of state of the `eos` block, and the
right-moving isentropic simple wave of an ideal gas (t = 0.6, before it steepens at t = 1.33), with
centered and WENO5 transport and no metric bracket (cfl 0.4, SSPRK3). Values are L1 errors against
the exact solution. Density and pressure converge at second order with every equation of state,
as for the ideal gas; WENO5 lowers the density error of the entropy waves about 20 times but not
the order, and does not change the simple wave. The velocity of an entropy wave should stay
uniform; its error is small (2e-8 on the finest van der Waals grids) and its observed order
erratic, so it is left out of the table.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[32]`, `[64]`, `[128]`, `[256]` |
| `mesh.lengths` | `[1]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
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
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` (only where it applies) |
| `model.hamiltonian.gas_constant` | `1` (default, only where it applies) |
| `model.hamiltonian.eos.type` | swept: `stiffened-gas`, `van-der-waals`, `jwl`, `mie-gruneisen` |
| `model.hamiltonian.eos.gamma` | swept: `4.4`, `1.4` |
| `model.hamiltonian.eos.p_inf` | `6e+08` (only where it applies) |
| `model.hamiltonian.eos.cv` | swept: `1816`, `1`, `900` |
| `model.hamiltonian.eos.q` | `0` (default, only where it applies) |
| `model.hamiltonian.eos.b` | swept: `0`, `0.075` |
| `model.hamiltonian.eos.a` | `1` (only where it applies) |
| `model.hamiltonian.eos.gas_constant` | `1` (default, only where it applies) |
| `model.hamiltonian.eos.A` | `1` (only where it applies) |
| `model.hamiltonian.eos.B` | `-1` (only where it applies) |
| `model.hamiltonian.eos.R1` | `2` (only where it applies) |
| `model.hamiltonian.eos.R2` | `1` (only where it applies) |
| `model.hamiltonian.eos.omega` | `1` (only where it applies) |
| `model.hamiltonian.eos.rho0` | swept: `1`, `2790` |
| `model.hamiltonian.eos.c0` | `5330` (only where it applies) |
| `model.hamiltonian.eos.s` | `1.34` (only where it applies) |
| `model.hamiltonian.eos.Gamma0` | `2` (only where it applies) |
| `model.hamiltonian.eos.table_cells` | `4096` (default, only where it applies) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | swept: `entropy-wave`, `simple-wave` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.4` |
| `timestepping.final_time` | swept: `0.01`, `1`, `0.0001`, `0.6` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![convergence with non-ideal equations of state](euler-eos-smooth-solution-1.png)

**entropy-wave-stiffened-gas**: final rho, p (t = 0.01), every resolution; black: exact or reference solution.

![convergence with non-ideal equations of state](euler-eos-smooth-solution-2.png)

**entropy-wave-van-der-waals**: final rho, p (t = 1), every resolution; black: exact or reference solution.

![convergence with non-ideal equations of state](euler-eos-smooth-solution-3.png)

**entropy-wave-jwl**: final rho, p (t = 1), every resolution; black: exact or reference solution.

![convergence with non-ideal equations of state](euler-eos-smooth-solution-4.png)

**entropy-wave-mie-gruneisen**: final rho, p (t = 0.0001), every resolution; black: exact or reference solution.

![convergence with non-ideal equations of state](euler-eos-smooth-solution-5.png)

**simple-wave**: final rho, p (t = 0.6), every resolution; black: exact or reference solution.

## Results

![convergence with non-ideal equations of state](euler-eos-smooth.png)


**entropy-wave-stiffened-gas, reconstruction=centered**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 5.137e+00 | – | 7.112e+04 | – |
| 64 | 1.263e+00 | 2.02 | 2.082e+04 | 1.77 |
| 128 | 3.146e-01 | 2.01 | 5.401e+03 | 1.95 |
| 256 | 7.858e-02 | 2.00 | 1.363e+03 | 1.99 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.99 (expected ≥ 1.8) ✓

**entropy-wave-stiffened-gas, reconstruction=weno5**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 2.398e-01 | – | 9.366e+04 | – |
| 64 | 5.409e-02 | 2.15 | 2.529e+04 | 1.89 |
| 128 | 1.367e-02 | 1.98 | 7.868e+03 | 1.68 |
| 256 | 3.379e-03 | 2.02 | 1.894e+03 | 2.05 |

`exact:rho`: last observed order 2.02 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.05 (expected ≥ 1.8) ✓

**entropy-wave-van-der-waals, reconstruction=centered**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 5.062e-03 | – | 1.101e-03 | – |
| 64 | 1.265e-03 | 2.00 | 2.642e-04 | 2.06 |
| 128 | 3.164e-04 | 2.00 | 6.523e-05 | 2.02 |
| 256 | 7.912e-05 | 2.00 | 1.624e-05 | 2.01 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.01 (expected ≥ 1.8) ✓

**entropy-wave-van-der-waals, reconstruction=weno5**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 3.021e-04 | – | 6.367e-04 | – |
| 64 | 6.711e-05 | 2.17 | 1.671e-04 | 1.93 |
| 128 | 1.670e-05 | 2.01 | 4.594e-05 | 1.86 |
| 256 | 4.190e-06 | 1.99 | 1.180e-05 | 1.96 |

`exact:rho`: last observed order 1.99 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.96 (expected ≥ 1.8) ✓

**entropy-wave-jwl, reconstruction=centered**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 4.981e-03 | – | 2.388e-04 | – |
| 64 | 1.247e-03 | 2.00 | 6.237e-05 | 1.94 |
| 128 | 3.121e-04 | 2.00 | 1.564e-05 | 2.00 |
| 256 | 7.804e-05 | 2.00 | 3.915e-06 | 2.00 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.00 (expected ≥ 1.8) ✓

**entropy-wave-jwl, reconstruction=weno5**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 2.629e-04 | – | 1.021e-04 | – |
| 64 | 6.079e-05 | 2.11 | 2.371e-05 | 2.11 |
| 128 | 1.496e-05 | 2.02 | 5.797e-06 | 2.03 |
| 256 | 3.731e-06 | 2.00 | 1.443e-06 | 2.01 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.01 (expected ≥ 1.8) ✓

**entropy-wave-mie-gruneisen, reconstruction=centered**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 8.243e+00 | – | 4.059e+07 | – |
| 64 | 2.100e+00 | 1.97 | 9.135e+06 | 2.15 |
| 128 | 5.268e-01 | 1.99 | 2.196e+06 | 2.06 |
| 256 | 1.318e-01 | 2.00 | 5.432e+05 | 2.02 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.02 (expected ≥ 1.8) ✓

**entropy-wave-mie-gruneisen, reconstruction=weno5**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 3.862e-01 | – | 1.178e+07 | – |
| 64 | 8.751e-02 | 2.14 | 2.804e+06 | 2.07 |
| 128 | 2.192e-02 | 2.00 | 6.952e+05 | 2.01 |
| 256 | 5.480e-03 | 2.00 | 1.734e+05 | 2.00 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.00 (expected ≥ 1.8) ✓

**simple-wave, reconstruction=centered**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 2.058e-03 | – | 2.898e-03 | – |
| 64 | 5.105e-04 | 2.01 | 7.174e-04 | 2.01 |
| 128 | 1.277e-04 | 2.00 | 1.794e-04 | 2.00 |
| 256 | 3.197e-05 | 2.00 | 4.490e-05 | 2.00 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.00 (expected ≥ 1.8) ✓

**simple-wave, reconstruction=weno5**

| cells | `exact:rho` | order | `exact:p` | order |
|---|---|---|---|---|
| 32 | 2.040e-03 | – | 2.868e-03 | – |
| 64 | 5.051e-04 | 2.01 | 7.087e-04 | 2.02 |
| 128 | 1.264e-04 | 2.00 | 1.773e-04 | 2.00 |
| 256 | 3.163e-05 | 2.00 | 4.435e-05 | 2.00 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.00 (expected ≥ 1.8) ✓

Data: [euler-eos-smooth.csv](euler-eos-smooth.csv); sweep spec `workflows/verification/euler-eos-smooth.yaml`.
