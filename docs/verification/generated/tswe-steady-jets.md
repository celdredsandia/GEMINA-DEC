# Lie–Poisson shallow water: steady moist jets

Steady moist jets in exact thermal geostrophic balance for one day: the planar Williamson case 2
on a doubly periodic f-plane (`w2-periodic`), turned 45 degrees (`w2-diagonal`), in a beta-plane
channel with slip walls (`w2-channel`), and the double Galewsky jet without its perturbation
(`galewsky-double`). The free surface is η = H0 - (Φ - mean Φ)/g with the geostrophic stream
function Φ, and s = g(1 + δ H0²/η²) makes the state steady for any δ. Vapour starts saturated
from the discrete cell means (`initial_relative_humidity: 1`), so no cloud forms while the jet
stays steady. The brackets advance by RK4 (two subcycles) and the phase changes by saturation
adjustment in the `split` integrator; dt is proportional to the cell size (4800 s at 16 cells). Values are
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
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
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
| `model.hamiltonian.latent_energy` | swept: `1.5e5`, `4.903e5` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | swept: `0.007`, `0.0027` |
| `model.entropy.H0` | swept: `3059.2`, `10000` |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.metric_brackets[0].type` | `phase-change` |
| `model.metric_brackets[0].initial_relative_humidity` | `1` |
| `model.metric_brackets[0].condensation.tau` | `0` |
| `initial-conditions.name` | `zonal-flow` |
| `timestepping.method` | `split` |
| `timestepping.dt` | swept: `2400`, `1200`, `600` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | `lie` |
| `timestepping.split.groups[0].terms` | `[model]` |
| `timestepping.split.groups[0].method` | `rk4` |
| `timestepping.split.groups[0].subcycles` | `2` |
| `timestepping.split.groups[1].terms` | `[phase-change]` |
| `timestepping.split.groups[1].method` | `saturation-adjustment` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |
| `timestepping.split.groups[1].saturation-adjustment.iterations` | `4` (default) |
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
| 32 | 1.050e-02 | – | 4.005e-04 | – | 3.988e-04 | – | 3.082e-04 | – |
| 64 | 2.464e-03 | 2.09 | 9.577e-05 | 2.06 | 9.523e-05 | 2.07 | 7.404e-05 | 2.06 |
| 128 | 5.964e-04 | 2.05 | 2.338e-05 | 2.03 | 2.324e-05 | 2.04 | 1.811e-05 | 2.03 |

`error_m`: last observed order 2.05 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.03 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.03 (expected ≥ 1.8) ✓

**w2-diagonal**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 9.570e-03 | – | 3.796e-04 | – | 3.858e-04 | – | 3.297e-04 | – |
| 64 | 2.345e-03 | 2.03 | 9.282e-05 | 2.03 | 9.329e-05 | 2.05 | 7.601e-05 | 2.12 |
| 128 | 5.815e-04 | 2.01 | 2.302e-05 | 2.01 | 2.300e-05 | 2.02 | 1.911e-05 | 1.99 |

`error_m`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 1.99 (expected ≥ 1.8) ✓

**w2-channel**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 4.177e-02 | – | 4.099e-03 | – | 4.174e-03 | – | 2.466e-03 | – |
| 64 | 2.265e-02 | 0.88 | 2.493e-03 | 0.72 | 2.567e-03 | 0.70 | 1.408e-03 | 0.81 |
| 128 | 1.094e-02 | 1.05 | 1.283e-03 | 0.96 | 1.318e-03 | 0.96 | 7.281e-04 | 0.95 |

`error_m`: last observed order 1.05 (expected ≥ 0.6) ✓

`error_h`: last observed order 0.96 (expected ≥ 0.6) ✓

`error_S`: last observed order 0.96 (expected ≥ 0.6) ✓

`error_Qv`: last observed order 0.95 (expected ≥ 0.6) ✓

**galewsky-double**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 4.525e-01 | – | 8.379e-03 | – | 8.311e-03 | – | 6.761e-03 | – |
| 64 | 1.290e-01 | 1.81 | 7.884e-03 | 0.09 | 7.843e-03 | 0.08 | 6.227e-03 | 0.12 |
| 128 | 2.441e-02 | 2.40 | 1.414e-03 | 2.48 | 1.408e-03 | 2.48 | 1.117e-03 | 2.48 |

`error_m`: last observed order 2.40 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.48 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.48 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.48 (expected ≥ 1.8) ✓

Data: [tswe-steady-jets.csv](tswe-steady-jets.csv); sweep spec `workflows/verification/tswe-steady-jets.yaml`.
