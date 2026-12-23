# Shallow water: lakes at rest in both forms

The three thermal-moist lakes of the study above, (a) uniform buoyancy over a mountain, (b) uniform pressure on
a flat bottom and (c) uniform depth over the mountain, in curl form with both centred edge
values of the buoyancy and on both grid mappings, and in Lie–Poisson form with centred transport. The curl form keeps
(a), and (b) with `ratio-of-means`, exactly when the cell values are balanced (unit tests). Here they are cell means
of the exact lake, while the mountain enters by its values at the cell centres: that
imbalance is second order and starts gravity waves, whose size is the same in both forms.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | swept: `ratio-of-means`, `mean-of-ratios` |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` (only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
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
| `timestepping.dt` | swept: `800`, `400` |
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

## Results

![lakes at rest in both forms](tswe-lake-at-rest-curl-form.png)


**a-ratio-of-means**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.396e-04 | – | 3.381e-04 | – |
| 64 | 8.525e-05 | 1.99 | 8.489e-05 | 1.99 |

`error_h`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.99 (expected ≥ 1.8) ✓

**a-mean-of-ratios**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.396e-04 | – | 3.381e-04 | – |
| 64 | 8.525e-05 | 1.99 | 8.489e-05 | 1.99 |

`error_h`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.99 (expected ≥ 1.8) ✓

**a-straight**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.396e-04 | – | 3.381e-04 | – |
| 64 | 8.525e-05 | 1.99 | 8.489e-05 | 1.99 |

`error_h`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.99 (expected ≥ 1.8) ✓

**a-lie-poisson**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.375e-04 | – | 3.363e-04 | – |
| 64 | 8.533e-05 | 1.98 | 8.497e-05 | 1.98 |

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.98 (expected ≥ 1.8) ✓

**b-ratio-of-means**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 5.089e-06 | – | 4.732e-06 | – |
| 64 | 1.238e-06 | 2.04 | 1.153e-06 | 2.04 |

`error_h`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.04 (expected ≥ 1.8) ✓

**b-mean-of-ratios**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 7.566e-06 | – | 8.480e-06 | – |
| 64 | 1.877e-06 | 2.01 | 2.105e-06 | 2.01 |

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.01 (expected ≥ 1.8) ✓

**b-straight**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 5.090e-06 | – | 4.732e-06 | – |
| 64 | 1.238e-06 | 2.04 | 1.153e-06 | 2.04 |

`error_h`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.04 (expected ≥ 1.8) ✓

**b-lie-poisson**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 5.465e-06 | – | 5.065e-06 | – |
| 64 | 1.262e-06 | 2.11 | 1.173e-06 | 2.11 |

`error_h`: last observed order 2.11 (expected ≥ 1.8) ✓

`error_S`: last observed order 2.11 (expected ≥ 1.8) ✓

**c-ratio-of-means**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.398e-04 | – | 2.911e-04 | – |
| 64 | 8.603e-05 | 1.98 | 7.398e-05 | 1.98 |

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.98 (expected ≥ 1.8) ✓

**c-mean-of-ratios**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.397e-04 | – | 2.909e-04 | – |
| 64 | 8.602e-05 | 1.98 | 7.397e-05 | 1.98 |

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.98 (expected ≥ 1.8) ✓

**c-straight**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.398e-04 | – | 2.908e-04 | – |
| 64 | 8.603e-05 | 1.98 | 7.398e-05 | 1.97 |

`error_h`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.97 (expected ≥ 1.8) ✓

**c-lie-poisson**

| cells | `error_h` | order | `error_S` | order |
|---|---|---|---|---|
| 32 | 3.162e-04 | – | 2.647e-04 | – |
| 64 | 8.573e-05 | 1.88 | 7.342e-05 | 1.85 |

`error_h`: last observed order 1.88 (expected ≥ 1.8) ✓

`error_S`: last observed order 1.85 (expected ≥ 1.8) ✓

Data: [tswe-lake-at-rest-curl-form.csv](tswe-lake-at-rest-curl-form.csv); sweep spec `workflows/verification/tswe-lake-at-rest-curl-form.yaml`.
