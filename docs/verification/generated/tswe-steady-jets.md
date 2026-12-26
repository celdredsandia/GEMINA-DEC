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
| 32 | 9.321e-03 | – | 3.662e-04 | – | 3.640e-04 | – | 2.835e-04 | – |
| 64 | 2.310e-03 | 2.01 | 9.124e-05 | 2.01 | 9.063e-05 | 2.01 | 7.077e-05 | 2.00 |
| 128 | 5.769e-04 | 2.00 | 2.281e-05 | 2.00 | 2.266e-05 | 2.00 | 1.770e-05 | 2.00 |

`error_m`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.00 (expected ≥ 1.8) ✓

**w2-diagonal**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 9.568e-03 | – | 3.795e-04 | – | 3.856e-04 | – | 3.294e-04 | – |
| 64 | 2.345e-03 | 2.03 | 9.282e-05 | 2.03 | 9.328e-05 | 2.05 | 7.599e-05 | 2.12 |
| 128 | 5.815e-04 | 2.01 | 2.302e-05 | 2.01 | 2.300e-05 | 2.02 | 1.911e-05 | 1.99 |

`error_m`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 1.99 (expected ≥ 1.8) ✓

**w2-channel**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 8.218e-04 | – | 7.572e-05 | – | 7.571e-05 | – | 1.809e-04 | – |
| 64 | 2.522e-04 | 1.70 | 2.464e-05 | 1.62 | 2.505e-05 | 1.60 | 4.650e-05 | 1.96 |
| 128 | 6.701e-05 | 1.91 | 6.670e-06 | 1.89 | 6.828e-06 | 1.88 | 1.177e-05 | 1.98 |

`error_m`: last observed order 1.91 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.89 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.88 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 1.98 (expected ≥ 1.8) ✓

**galewsky-double**

| cells | `error_m` | order | `error_h` | order | `error_S` | order | `error_Qv` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 2.919e-01 | – | 2.036e-02 | – | 2.032e-02 | – | 1.598e-02 | – |
| 64 | 1.099e-02 | 4.73 | 7.088e-04 | 4.84 | 7.067e-04 | 4.85 | 5.223e-04 | 4.94 |
| 128 | 1.527e-03 | 2.85 | 1.984e-04 | 1.84 | 1.974e-04 | 1.84 | 1.269e-04 | 2.04 |

`error_m`: last observed order 2.85 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.84 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.84 (expected ≥ 1.8) ✓

`error_Qv`: last observed order 2.04 (expected ≥ 1.8) ✓

Data: [tswe-steady-jets.csv](tswe-steady-jets.csv); sweep spec `workflows/verification/tswe-steady-jets.yaml`.
