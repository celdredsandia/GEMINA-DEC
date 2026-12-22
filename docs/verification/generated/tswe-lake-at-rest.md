# Lie–Poisson shallow water: thermal-moist lakes at rest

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
| `mesh.cells` | swept: `[16, 16]`, `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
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
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.hamiltonian.topography.shape` | `gaussian` (only where it applies) |
| `model.hamiltonian.topography.width` | `5.0e5` (only where it applies) |
| `model.hamiltonian.topography.amplitude` | `150` (only where it applies) |
| `model.hamiltonian.topography.background` | `0` (default, only where it applies) |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.metric_brackets[0].type` | `phase-change` |
| `model.metric_brackets[0].initial_relative_humidity` | `1` |
| `model.metric_brackets[0].condensation.tau` | `0` |
| `initial-conditions.name` | `lake-at-rest` |
| `timestepping.method` | `split` |
| `timestepping.dt` | swept: `1600`, `800`, `400` |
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
| 16 | 7.390e+13 | – | 6.449e-04 | – | 6.424e-04 | – |
| 32 | 1.035e+13 | 2.84 | 3.364e-04 | 0.94 | 3.352e-04 | 0.94 |
| 64 | 1.308e+12 | 2.98 | 8.534e-05 | 1.98 | 8.498e-05 | 1.98 |

`error_m`: last observed order 2.98 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.98 (expected ≥ 1.8) ✓

**b**

| cells | `error_m` | order | `error_h` | order | `error_S` | order |
|---|---|---|---|---|---|---|
| 16 | 2.541e+12 | – | 7.921e-05 | – | 7.866e-05 | – |
| 32 | 4.067e+11 | 2.64 | 2.041e-05 | 1.96 | 2.016e-05 | 1.96 |
| 64 | 7.441e+10 | 2.45 | 4.389e-06 | 2.22 | 4.220e-06 | 2.26 |

`error_m`: last observed order 2.45 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.22 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.26 (expected ≥ 1.8) ✓

**c**

| cells | `error_m` | order | `error_h` | order | `error_S` | order |
|---|---|---|---|---|---|---|
| 16 | 2.458e+13 | – | 7.047e-04 | – | 6.189e-04 | – |
| 32 | 5.001e+12 | 2.30 | 2.988e-04 | 1.24 | 2.474e-04 | 1.32 |
| 64 | 9.386e+11 | 2.41 | 7.809e-05 | 1.94 | 6.539e-05 | 1.92 |

`error_m`: last observed order 2.41 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.94 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.92 (expected ≥ 1.8) ✓

Data: [tswe-lake-at-rest.csv](tswe-lake-at-rest.csv); sweep spec `workflows/verification/tswe-lake-at-rest.yaml`.
