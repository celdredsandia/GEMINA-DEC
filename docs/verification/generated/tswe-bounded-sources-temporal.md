# Shallow water: temporal order of the bounded step with sources

A smooth patch of supersaturated air (32^2 cells, 6 hours) with diffusion and phase changes, with 48 to 192 steps compared with
the same method at 768 steps. With phase changes over 20 minutes, slower than every step (`slow`), three sweeps are second order in every
field. `ssprk3` is third order in the flow and about second in the water, where the limiter and the end of the cloud act.
With phase changes over 60 s (`fast`) the steps of 450 to 112.5 s do not resolve them. The caps then
decide how much condenses, and the water is first order with three sweeps; the flow stays near second. `ssprk3` is between first and
second order in every field, still with the smaller error in the cloud.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[32, 32]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].transport.depth` | `weno5` |
| `model.poisson_brackets[0].transport.buoyancy` | `weno5` |
| `model.poisson_brackets[0].transport.tracers` | `weno5` |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default) |
| `model.poisson_brackets[0].step_limiter.default.bounds` | `positive` |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `3.677e4` |
| `model.entropy.type` | `moist-shallow-water` |
| `model.entropy.q0` | `0.002` |
| `model.entropy.H0` | `750` |
| `model.entropy.g` | `9.80616` (default) |
| `model.entropy.alpha` | `20` (default) |
| `model.entropy.family` | `zerroukat-allen` (default) |
| `model.metric_brackets[0].type` | `moist-diffusion` |
| `model.metric_brackets[0].conductivity` | `1.0e4` |
| `model.metric_brackets[0].vapour_diffusivity` | `1.0e4` |
| `model.metric_brackets[0].cloud_diffusivity` | `0` (default) |
| `model.metric_brackets[0].rain_diffusivity` | `0` (default) |
| `model.metric_brackets[1].type` | `phase-change` |
| `model.metric_brackets[1].condensation.tau` | swept: `1200`, `60` |
| `model.metric_brackets[1].rain_evaporation.tau` | swept: `7200`, `360` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | swept: `energy-conserving`, `ssprk3` |
| `timestepping.num_steps` | swept: `48`, `96`, `192`, `768` |
| `timestepping.dt` | swept: `450`, `225`, `112.5`, `28.125` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.energy-conserving.sweeps` | `3` (only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `3` (only where it applies) |
| `timestepping.energy-conserving.stages` | `1` (default, only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.anderson` | `0` (default, only where it applies) |
| `timestepping.energy-conserving.rtol` | `1e-10` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].step_limiter.equilibrium` | `cap` (default) |
| `timestepping.ssprk3.close_energy` | `velocity` (only where it applies) |

## Results

![temporal order of the bounded step with sources](tswe-bounded-sources-temporal.png)


**slow-3-sweeps** (reference: the finest run, dt = 28.125)

| dt | `Qc` | order | `Qv` | order | `v` | order | `S` | order | `h` | order | `relative_vorticity` | order | `potential_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 2.306e-03 | – | 1.600e-04 | – | 1.850e-03 | – | 1.167e-04 | – | 1.170e-04 | – | 3.720e-04 | – | 1.874e-05 | – |
| 225 | 6.366e-04 | 1.86 | 4.110e-05 | 1.96 | 4.627e-04 | 2.00 | 2.877e-05 | 2.02 | 2.884e-05 | 2.02 | 8.911e-05 | 2.06 | 3.634e-06 | 2.37 |
| 112.5 | 1.606e-04 | 1.99 | 1.002e-05 | 2.04 | 1.108e-04 | 2.06 | 6.813e-06 | 2.08 | 6.832e-06 | 2.08 | 2.089e-05 | 2.09 | 7.933e-07 | 2.20 |

`Qc`: last observed order 1.99 (expected ≥ 1.8) ✓

`Qv`: last observed order 2.04 (expected ≥ 1.8) ✓

`v`: last observed order 2.06 (expected ≥ 1.8) ✓

`S`: last observed order 2.08 (expected ≥ 1.8) ✓

`h`: last observed order 2.08 (expected ≥ 1.8) ✓

`relative_vorticity`: last observed order 2.09 (expected ≥ 1.8) ✓

`potential_vorticity`: last observed order 2.20 (expected ≥ 1.8) ✓

**slow-ssprk3** (reference: the finest run, dt = 28.125)

| dt | `Qc` | order | `Qv` | order | `v` | order | `S` | order | `h` | order | `relative_vorticity` | order | `potential_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 1.437e-04 | – | 4.166e-05 | – | 2.477e-04 | – | 1.417e-05 | – | 1.420e-05 | – | 4.766e-05 | – | 5.418e-06 | – |
| 225 | 3.025e-05 | 2.25 | 7.804e-06 | 2.42 | 3.107e-05 | 3.00 | 1.783e-06 | 2.99 | 1.788e-06 | 2.99 | 6.254e-06 | 2.93 | 9.571e-07 | 2.50 |
| 112.5 | 7.356e-06 | 2.04 | 2.303e-06 | 1.76 | 3.868e-06 | 3.01 | 2.251e-07 | 2.99 | 2.248e-07 | 2.99 | 7.635e-07 | 3.03 | 1.105e-07 | 3.11 |

`Qc`: last observed order 2.04 (expected ≥ 1.8) ✓

`Qv`: last observed order 1.76 (expected ≥ 1.5) ✓

`v`: last observed order 3.01 (expected ≥ 2.8) ✓

`S`: last observed order 2.99 (expected ≥ 2.8) ✓

`h`: last observed order 2.99 (expected ≥ 2.8) ✓

**fast-3-sweeps** (reference: the finest run, dt = 28.125)

| dt | `Qc` | order | `Qv` | order | `v` | order | `S` | order | `h` | order | `relative_vorticity` | order | `potential_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 6.113e-03 | – | 3.863e-04 | – | 2.124e-03 | – | 1.289e-04 | – | 1.297e-04 | – | 4.109e-04 | – | 2.582e-05 | – |
| 225 | 3.006e-03 | 1.02 | 1.878e-04 | 1.04 | 5.692e-04 | 1.90 | 3.382e-05 | 1.93 | 3.419e-05 | 1.92 | 1.047e-04 | 1.97 | 8.363e-06 | 1.63 |
| 112.5 | 1.435e-03 | 1.07 | 8.783e-05 | 1.10 | 1.209e-04 | 2.23 | 7.172e-06 | 2.24 | 7.347e-06 | 2.22 | 2.281e-05 | 2.20 | 1.525e-06 | 2.46 |

`Qc`: last observed order 1.07 (expected ≥ 0.9) ✓

`Qv`: last observed order 1.10 (expected ≥ 0.9) ✓

`v`: last observed order 2.23 (expected ≥ 1.8) ✓

`S`: last observed order 2.24 (expected ≥ 1.8) ✓

`h`: last observed order 2.22 (expected ≥ 1.8) ✓

**fast-ssprk3** (reference: the finest run, dt = 28.125)

| dt | `Qc` | order | `Qv` | order | `v` | order | `S` | order | `h` | order | `relative_vorticity` | order | `potential_vorticity` | order |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 450 | 9.738e-04 | – | 3.407e-04 | – | 1.372e-03 | – | 8.457e-05 | – | 8.491e-05 | – | 2.846e-04 | – | 4.242e-05 | – |
| 225 | 4.593e-04 | 1.08 | 1.522e-04 | 1.16 | 5.932e-04 | 1.21 | 3.694e-05 | 1.19 | 3.706e-05 | 1.20 | 1.186e-04 | 1.26 | 1.884e-05 | 1.17 |
| 112.5 | 1.433e-04 | 1.68 | 5.026e-05 | 1.60 | 2.136e-04 | 1.47 | 1.337e-05 | 1.47 | 1.340e-05 | 1.47 | 4.243e-05 | 1.48 | 6.815e-06 | 1.47 |

`Qc`: last observed order 1.68 (expected ≥ 1) ✓

`Qv`: last observed order 1.60 (expected ≥ 1) ✓

`v`: last observed order 1.47 (expected ≥ 1) ✓

`S`: last observed order 1.47 (expected ≥ 1) ✓

`h`: last observed order 1.47 (expected ≥ 1) ✓

`relative_vorticity`: last observed order 1.48 (expected ≥ 1) ✓

`potential_vorticity`: last observed order 1.47 (expected ≥ 1) ✓

Data: [tswe-bounded-sources-temporal.csv](tswe-bounded-sources-temporal.csv); sweep spec `workflows/verification/tswe-bounded-sources-temporal.yaml`.
