# Shallow water: steady moist jets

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
converge at second order. So does the channel, whose cells beside
the slip walls get the whole pressure force (`wall_cells: corrected`). The double Galewsky jet has about nine cells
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
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `0.00010313` (only where it applies) |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno3` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | swept: `1.5e5`, `4.903e5` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | swept: `0.007`, `0.0027` |
| `model.entropy.H0` | swept: `3059.2`, `10000` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.entropy.family` | `zerroukat-allen` (default) |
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
| 32 | 4.421e-03 | – | 1.783e-04 | – | 1.777e-04 | – | 1.331e-04 | – |
| 64 | 1.093e-03 | 2.02 | 4.332e-05 | 2.04 | 4.312e-05 | 2.04 | 3.320e-05 | 2.00 |
| 128 | 2.733e-04 | 2.00 | 1.077e-05 | 2.01 | 1.072e-05 | 2.01 | 8.334e-06 | 1.99 |

`error_m`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 1.99 (expected ≥ 1.8) ✓

**w2-diagonal**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 1.893e-02 | – | 7.723e-04 | – | 7.608e-04 | – | 7.085e-04 | – |
| 64 | 4.621e-03 | 2.03 | 1.840e-04 | 2.07 | 1.822e-04 | 2.06 | 1.565e-04 | 2.18 |
| 128 | 1.148e-03 | 2.01 | 4.542e-05 | 2.02 | 4.509e-05 | 2.01 | 3.738e-05 | 2.07 |

`error_m`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.07 (expected ≥ 1.8) ✓

**w2-channel**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 4.940e-04 | – | 3.488e-05 | – | 3.447e-05 | – | 1.635e-04 | – |
| 64 | 1.245e-04 | 1.99 | 8.639e-06 | 2.01 | 8.541e-06 | 2.01 | 4.087e-05 | 2.00 |
| 128 | 3.119e-05 | 2.00 | 2.156e-06 | 2.00 | 2.131e-06 | 2.00 | 1.022e-05 | 2.00 |

`error_m`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.00 (expected ≥ 1.8) ✓

**galewsky-double**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 2.738e-01 | – | 2.254e-02 | – | 2.238e-02 | – | 1.614e-02 | – |
| 64 | 5.353e-03 | 5.68 | 6.610e-04 | 5.09 | 6.587e-04 | 5.09 | 4.950e-04 | 5.03 |
| 128 | 9.650e-04 | 2.47 | 1.130e-04 | 2.55 | 1.126e-04 | 2.55 | 6.527e-05 | 2.92 |

`error_m`: last observed order 2.47 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.55 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.55 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.92 (expected ≥ 1.8) ✓

Data: [tswe-steady-jets.csv](tswe-steady-jets.csv); sweep spec `workflows/verification/tswe-steady-jets.yaml`.
