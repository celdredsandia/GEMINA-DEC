# Shallow water: thermal-moist lakes at rest

Three lakes at rest of the thermal shallow water equations with saturated vapour, for six hours:
(a) uniform s and a flat free surface h + b = h0 over a Gaussian mountain; (b) a flat bottom with
h = h0 (1 + 0.1 sin(2πx/L)) and h² s = h0² s0; (c) uniform depth h = h0 over the mountain with
s = s0 exp(-2b/h0). u = 0 is exact for all time in each.
WENO3 transport does not keep any of them exactly, so the error falls with the cells (at
second order in h and S; `error_m` is the absolute L2 norm of the momentum, whose exact value
is zero, and falls faster).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[16, 16]`, `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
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
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.hamiltonian.topography.shape` | `gaussian` (only where it applies) |
| `model.hamiltonian.topography.width` | `5.0e5` (only where it applies) |
| `model.hamiltonian.topography.amplitude` | `150` (only where it applies) |
| `model.hamiltonian.topography.background` | `0` (default, only where it applies) |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.metric_brackets[0].type` | `phase-change` |
| `model.metric_brackets[0].initial_relative_humidity` | `1` |
| `model.metric_brackets[0].condensation.tau` | `0` |
| `initial-conditions.name` | `lake-at-rest` |
| `timestepping.method` | `split` |
| `timestepping.dt` | swept: `1600`, `800`, `400`, `200` |
| `timestepping.final_time` | `21600` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.split.scheme` | `lie` |
| `timestepping.split.groups[0].terms` | `[model]` |
| `timestepping.split.groups[0].method` | `rk4` |
| `timestepping.split.groups[0].subcycles` | `2` |
| `timestepping.split.groups[1].terms` | `[phase-change]` |
| `timestepping.split.groups[1].method` | `saturation-adjustment` |
| `timestepping.split.groups[1].subcycles` | `1` (default) |
| `timestepping.split.groups[1].saturation-adjustment.iterations` | `4` (default) |

## Solutions

![thermal-moist lakes at rest](tswe-lake-at-rest-solution-1.png)

Final h, S/h (t = 21600); the exact h and the error (run minus exact).

## Results

![thermal-moist lakes at rest](tswe-lake-at-rest.png)


**a**

| cells | `error_m` | order | `error_h` | order | `error_S` | order |
|---|---|---|---|---|---|---|
| 16 | 7.379e+13 | – | 6.437e-04 | – | 6.412e-04 | – |
| 32 | 1.034e+13 | 2.83 | 3.365e-04 | 0.94 | 3.353e-04 | 0.94 |
| 64 | 1.308e+12 | 2.98 | 8.534e-05 | 1.98 | 8.499e-05 | 1.98 |
| 128 | 1.638e+11 | 3.00 | 2.134e-05 | 2.00 | 2.125e-05 | 2.00 |

`error_m`: last observed order 3.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.00 (expected ≥ 1.8) ✓

**b**

| cells | `error_m` | order | `error_h` | order | `error_S` | order |
|---|---|---|---|---|---|---|
| 16 | 7.111e+12 | – | 9.129e-05 | – | 8.691e-05 | – |
| 32 | 8.757e+11 | 3.02 | 1.682e-05 | 2.44 | 1.568e-05 | 2.47 |
| 64 | 1.073e+11 | 3.03 | 3.810e-06 | 2.14 | 3.548e-06 | 2.14 |
| 128 | 1.333e+10 | 3.01 | 9.283e-07 | 2.04 | 8.645e-07 | 2.04 |

`error_m`: last observed order 3.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.04 (expected ≥ 1.8) ✓

**c**

| cells | `error_m` | order | `error_h` | order | `error_S` | order |
|---|---|---|---|---|---|---|
| 16 | 5.006e+13 | – | 9.264e-04 | – | 7.688e-04 | – |
| 32 | 1.108e+13 | 2.18 | 2.690e-04 | 1.78 | 2.265e-04 | 1.76 |
| 64 | 1.596e+12 | 2.79 | 7.782e-05 | 1.79 | 6.678e-05 | 1.76 |
| 128 | 1.992e+11 | 3.00 | 2.025e-05 | 1.94 | 1.750e-05 | 1.93 |

`error_m`: last observed order 3.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.94 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.93 (expected ≥ 1.8) ✓

Data: [tswe-lake-at-rest.csv](tswe-lake-at-rest.csv); sweep spec `workflows/verification/tswe-lake-at-rest.yaml`.
