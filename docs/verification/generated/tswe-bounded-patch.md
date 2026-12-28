# Shallow water: bounded energy-conserving steps on a sharp patch

The sharp buoyancy disc of the study above with a square of a passive tracer on nothing, carried once
through the box (453 steps) by `energy-conserving` with `solver: sweeps`: converged (`rtol: 1e-13`, with
`anderson: 5`) or with three sweeps, and with (`local` bounds) or without (`-none`) the bracket's `step_limiter`, in both forms with
WENO5. The exact S/h lies between 9.80616 and 11.767392 m/s² and q/h between 0 and 0.730297 kg/m³. With the
limiter no cell leaves these ranges in any step, for any number of sweeps, and the
errors are those of the unlimited scheme. The energy is at round-off in every energy-conserving run: the converged step
conserves it with the limiter active, and three sweeps close it with a factor on the velocity.
`curl-ssprk3-lie` is the explicit alternative that also keeps the ranges (`transport.scheme: lie` with
`mixing_ratios`): its energy changes by the time error. It has no `step_limiter`, so no `min_ratio_*` columns.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[64, 64]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | swept: `lie`, `trisk` |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default, only where it applies) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default, only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | swept: `sign`, `algebraic` |
| `model.poisson_brackets[0].transport.depth` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.S.carrier` | `h` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.S.lower` | `9.80616` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.S.upper` | `11.7674` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.q.carrier` | `h` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.q.lower` | `0` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.q.upper` | `0.7303` (only where it applies) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `model.variables.tracers[0].name` | `q` |
| `model.variables.tracers[0].degree` | `2` (default) |
| `initial-conditions.name` | `buoyancy-patch` |
| `timestepping.method` | swept: `ssprk3`, `energy-conserving` |
| `timestepping.cfl` | `0.6` |
| `timestepping.final_time` | `125000` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].step_limiter.default.bounds` | swept: `none`, `local` |
| `timestepping.energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.energy-conserving.anderson` | swept: `5`, `0` |
| `timestepping.energy-conserving.rtol` | swept: `1e-13`, `1e-10` |
| `timestepping.energy-conserving.atol` | swept: `1e-30`, `1e-14` |
| `timestepping.energy-conserving.stages` | `1` (default, only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | swept: `auto`, `4` |
| `timestepping.energy-conserving.sweeps` | swept: `converged`, `3` |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].step_limiter.equilibrium` | `cap` (default, only where it applies) |

## Solutions

![bounded energy-conserving steps on a sharp patch](tswe-bounded-patch-solution-1.png)

Final S/h, q/h (t = 125000).

## Results

| Run | `error_S` | `error_q` | `drift:energy` | `min:min_ratio_q` | `max:max_ratio_q` | `min:min_ratio_S` | `max:max_ratio_S` | `solver_iterations` |
|---|---|---|---|---|---|---|---|---|
| curl-ssprk3-lie | 7.203e-03 | 1.932e-01 | 2.466e-07 ✓ | – | – | – | – | – |
| curl-converged-none | 7.345e-03 | 1.976e-01 | 8.172e-14 ✓ | -5.202e-05 | 7.303e-01 | 9.798e+00 | 1.178e+01 | 2.000e+01 |
| curl-converged | 7.340e-03 | 1.977e-01 | 8.106e-14 ✓ | 0 ✓ | 7.303e-01 ✓ | 9.806e+00 ✓ | 1.177e+01 ✓ | 2.200e+01 |
| curl-3-sweeps-none | 7.390e-03 | 1.979e-01 | 1.531e-14 ✓ | -6.080e-05 | 7.303e-01 | 9.796e+00 | 1.178e+01 | 3.000e+00 |
| curl-3-sweeps | 7.371e-03 | 1.979e-01 | 1.481e-14 ✓ | 0 ✓ | 7.303e-01 ✓ | 9.806e+00 ✓ | 1.177e+01 ✓ | 3.000e+00 |
| curl-3-sweeps-straight | 7.189e-03 | 1.975e-01 | 7.989e-15 ✓ | 0 ✓ | 7.303e-01 ✓ | 9.806e+00 ✓ | 1.177e+01 ✓ | 3.000e+00 |
| lie-poisson-converged-none | 8.128e-03 | 1.927e-01 | 1.681e-14 ✓ | -9.633e-03 | 7.505e-01 | 9.763e+00 | 1.183e+01 | 1.500e+01 |
| lie-poisson-converged | 7.898e-03 | 1.919e-01 | 8.488e-15 ✓ | 0 ✓ | 7.303e-01 ✓ | 9.806e+00 ✓ | 1.177e+01 ✓ | 1.600e+01 |
| lie-poisson-3-sweeps | 7.888e-03 | 1.921e-01 | 1.481e-14 ✓ | 0 ✓ | 7.303e-01 ✓ | 9.806e+00 ✓ | 1.177e+01 ✓ | 3.000e+00 |

Limits: `drift:energy` ≤ 1e-06 (curl-ssprk3-lie), 1e-12 (default); `max:max_ratio_q` ≤ 0.730297 (curl-converged), 0.730297 (curl-3-sweeps), 0.730297 (curl-3-sweeps-straight), 0.730297 (lie-poisson-converged), 0.730297 (lie-poisson-3-sweeps); `max:max_ratio_S` ≤ 11.7674 (curl-converged), 11.7674 (curl-3-sweeps), 11.7674 (curl-3-sweeps-straight), 11.7674 (lie-poisson-converged), 11.7674 (lie-poisson-3-sweeps); `min:min_ratio_q` ≥ 0 (curl-converged), 0 (curl-3-sweeps), 0 (curl-3-sweeps-straight), 0 (lie-poisson-converged), 0 (lie-poisson-3-sweeps); `min:min_ratio_S` ≥ 9.80616 (curl-converged), 9.80616 (curl-3-sweeps), 9.80616 (curl-3-sweeps-straight), 9.80616 (lie-poisson-converged), 9.80616 (lie-poisson-3-sweeps).

Data: [tswe-bounded-patch.csv](tswe-bounded-patch.csv); sweep spec `workflows/verification/tswe-bounded-patch.yaml`.
