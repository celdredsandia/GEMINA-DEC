# Lie–Poisson shallow water: steady moist jets

Steady moist jets in exact thermal geostrophic balance for one day: the planar Williamson case 2
on a doubly periodic f-plane (`w2-periodic`), turned 45 degrees (`w2-diagonal`), in a beta-plane
channel with slip walls (`w2-channel`), and the double Galewsky jet without its perturbation
(`galewsky-double`). The free surface is η = H0 - (Φ - mean Φ)/g with the geostrophic stream
function Φ, and s = g(1 + δ H0²/η²) makes the state steady for any δ. Vapour starts saturated
from the discrete cell means (`initial_relative_humidity: 1`), so no cloud forms while the jet
stays steady. The brackets advance by RK4 (two subcycles) and the moist physics by forward Euler
in the `split` integrator; dt is proportional to the cell size (4800 s at 16 cells). Values are
relative L2 errors of the final m, h, S and Qv against the initial state.

Truncation errors that raise the vapour above saturation condense, so a little cloud forms
(it falls with the error); with the jets subsaturated (`initial_relative_humidity: 0.9`) the
errors in m and h are the same, so the error is the dry dynamics'. The doubly periodic jets
converge at second order. The channel converges at about first order and its error has
grid-scale stripes in y, from the slip walls. The double Galewsky jet has about nine cells
across each jet at 64 cells, so 32 to 64 cells is pre-asymptotic; its error grows in time
with the gravity waves the truncation error emits.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | swept: `[2.8306e7, 2.0016e7]`, `[2.8306e7, 2.8306e7]`, `[2.8306e7, 1.0008e7]` |
| `mesh.periodic` | swept: `true`, `[true, false]` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `0.00010313` (only where it applies) |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno3` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.forcings[0].type` | `three-way-physics` |
| `model.forcings[0].tau` | `4800` |
| `model.forcings[0].q0` | swept: `0.007`, `0.0027` |
| `model.forcings[0].H0` | swept: `3059.2`, `10000` |
| `model.forcings[0].L` | `10` |
| `model.forcings[0].initial_relative_humidity` | `1` |
| `model.forcings[0].gamma_r` | `0.001` (default) |
| `model.forcings[0].qprecip` | `0.0001` (default) |
| `model.forcings[0].g` | `9.80616` (default) |
| `initial-conditions.name` | `zonal-flow` |
| `timestepping.method` | `split` |
| `timestepping.dt` | swept: `2400`, `1200`, `600` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | `lie` |
| `timestepping.split.groups[0].terms` | `[model]` |
| `timestepping.split.groups[0].method` | `rk4` |
| `timestepping.split.groups[0].subcycles` | `2` |
| `timestepping.split.groups[1].terms` | `[three-way-physics]` |
| `timestepping.split.groups[1].method` | `euler` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |
| `model.poisson_brackets[0].coriolis.shape` | `linear` (only where it applies) |
| `model.poisson_brackets[0].coriolis.background` | `0.00010313` (only where it applies) |
| `model.poisson_brackets[0].coriolis.gradient` | `[0, 1.6186e-11]` (only where it applies) |
| `model.poisson_brackets[0].coriolis.center` | `[0, 5.004e6]` (only where it applies) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qv.carrier` | `h` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qv.lower` | `0` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qv.upper` | `inf` (default, only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qc.carrier` | `h` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qc.lower` | `0` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qc.upper` | `inf` (default, only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qr.carrier` | `h` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qr.lower` | `0` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.Qr.upper` | `inf` (default, only where it applies) |

## Solutions

![steady moist jets](tswe-steady-jets-solution-1.png)

Final h, S/h, Qv/h (t = 86400); the exact h and the error (run minus exact).

## Results

![steady moist jets](tswe-steady-jets.png)


**w2-periodic**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 1.049e-02 | – | 4.003e-04 | – | 3.980e-04 | – | 3.079e-04 | – |
| 64 | 2.462e-03 | 2.09 | 9.570e-05 | 2.06 | 9.500e-05 | 2.07 | 7.396e-05 | 2.06 |
| 128 | 5.958e-04 | 2.05 | 2.336e-05 | 2.03 | 2.318e-05 | 2.04 | 1.811e-05 | 2.03 |

`error_m`: last observed order 2.05 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.03 (expected ≥ 1.8) ✓

**w2-diagonal**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 9.566e-03 | – | 3.795e-04 | – | 3.851e-04 | – | 3.284e-04 | – |
| 64 | 2.343e-03 | 2.03 | 9.277e-05 | 2.03 | 9.309e-05 | 2.05 | 7.627e-05 | 2.11 |
| 128 | 5.809e-04 | 2.01 | 2.300e-05 | 2.01 | 2.295e-05 | 2.02 | 1.916e-05 | 1.99 |

`error_m`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 1.99 (expected ≥ 1.8) ✓

**w2-channel**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 4.178e-02 | – | 4.040e-03 | – | 4.117e-03 | – | 2.931e-03 | – |
| 64 | 2.262e-02 | 0.89 | 2.532e-03 | 0.67 | 2.614e-03 | 0.66 | 1.883e-03 | 0.64 |
| 128 | 1.137e-02 | 0.99 | 1.308e-03 | 0.95 | 1.350e-03 | 0.95 | 9.846e-04 | 0.94 |

`error_m`: last observed order 0.99 (expected ≥ 0.6) ✓

`error_h`: last observed order 0.95 (expected ≥ 0.6) ✓

`error_S`: last observed order 0.95 (expected ≥ 0.6) ✓

`error_Qv`: last observed order 0.94 (expected ≥ 0.6) ✓

**galewsky-double**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 4.523e-01 | – | 8.372e-03 | – | 8.324e-03 | – | 8.110e-03 | – |
| 64 | 1.291e-01 | 1.81 | 7.895e-03 | 0.08 | 7.865e-03 | 0.08 | 6.906e-03 | 0.23 |
| 128 | 2.438e-02 | 2.40 | 1.411e-03 | 2.48 | 1.407e-03 | 2.48 | 1.244e-03 | 2.47 |

`error_m`: last observed order 2.40 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.48 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.48 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.47 (expected ≥ 1.8) ✓

Data: [tswe-steady-jets.csv](tswe-steady-jets.csv); sweep spec `workflows/verification/tswe-steady-jets.yaml`.
