# Shallow water: bounds for the total water

Overlapping bands of cloud and rain with sharp edges, carried once through a periodic box by a uniform flow, without phase changes. In
`-uniform` the vapour makes up for them, so the total water is 2.667e-3 everywhere; in `-varying` they lie on top of uniform vapour, and
the total is between 2.667e-3 and 4.533e-3. Every density has `local` bounds of its own. That does not bound their sum:
without `sums` the total of the first case leaves its value by 1.3% on both sides. With `sums` (`-sum`) it
stays uniform to round-off, in both forms and with explicit steps, and the energy stays exact. The price in the curl form is an
error of cloud and rain that is 1 to 2% larger in the uniform and 0.3% in the varying total; the vapour gains 1.5%. In Lie–Poisson form
all three errors are smaller with the sum.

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
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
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
| `model.poisson_brackets[0].transport.upwind_switch` | `algebraic` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
| `model.poisson_brackets[0].step_limiter.default.bounds` | `local` |
| `model.poisson_brackets[0].step_limiter.sums.total_water.of` | `[Qv, Qc, Qr]` |
| `model.poisson_brackets[0].step_limiter.sums.total_water.bounds` | swept: `global`, `local` |
| `model.poisson_brackets[0].step_limiter.sums.total_water.lower` | `0` (only where it applies) |
| `model.poisson_brackets[0].step_limiter.sums.total_water.upper` | `1` (only where it applies) |
| `model.hamiltonian.type` | `moist-thermal-shallow-water` |
| `model.hamiltonian.latent_energy` | `0` (default) |
| `initial-conditions.name` | `buoyancy-patch` |
| `timestepping.method` | swept: `energy-conserving`, `ssprk3` |
| `timestepping.cfl` | `0.6` |
| `timestepping.final_time` | `125000` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.solver` | `sweeps` (only where it applies) |
| `timestepping.energy-conserving.sweeps` | `3` (only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `4` (only where it applies) |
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

| Run | `error_Qv` | `error_Qc` | `error_Qr` | `min:min_ratio_Qc` | `min:min_ratio_Qr` | `min:min_ratio_total_water` | `max:max_ratio_total_water` | `drift:energy` |
|---|---|---|---|---|---|---|---|---|
| curl-uniform | 7.374e-02 | 1.743e-01 | 1.745e-01 | 0 ✓ | 0 ✓ | 2.633e-03 | 2.698e-03 | 0 ✓ |
| curl-uniform-sum | 7.262e-02 | 1.759e-01 | 1.782e-01 | 0 ✓ | 0 ✓ | 2.667e-03 ✓ | 2.667e-03 ✓ | 0 ✓ |
| curl-varying | 0 | 1.743e-01 | 1.745e-01 | 0 ✓ | 0 ✓ | 2.667e-03 | 4.533e-03 | 0 ✓ |
| curl-varying-sum | 0 | 1.749e-01 | 1.750e-01 | 0 ✓ | 0 ✓ | 2.667e-03 ✓ | 4.533e-03 ✓ | 0 ✓ |
| curl-uniform-sum-ssprk3 | 7.313e-02 | 1.767e-01 | 1.791e-01 | 0 ✓ | 0 ✓ | 2.667e-03 ✓ | 2.667e-03 ✓ | 0 ✓ |
| lie-poisson-uniform | 6.751e-02 | 1.631e-01 | 1.634e-01 | 0 ✓ | 0 ✓ | 2.632e-03 | 2.701e-03 | 0 ✓ |
| lie-poisson-uniform-sum | 6.673e-02 | 1.620e-01 | 1.609e-01 | 0 ✓ | 0 ✓ | 2.667e-03 ✓ | 2.667e-03 ✓ | 0 ✓ |

Limits: `max:max_ratio_total_water` ≤ 0.00266667 (curl-uniform-sum), 0.00453333 (curl-varying-sum), 0.00266667 (curl-uniform-sum-ssprk3), 0.00266667 (lie-poisson-uniform-sum); `drift:energy` ≤ 1e-12; `min:min_ratio_Qc` ≥ 0; `min:min_ratio_Qr` ≥ 0; `min:min_ratio_total_water` ≥ 0.00266667 (curl-uniform-sum), 0.00266667 (curl-varying-sum), 0.00266667 (curl-uniform-sum-ssprk3), 0.00266667 (lie-poisson-uniform-sum).

Data: [tswe-bounded-total-water.csv](tswe-bounded-total-water.csv); sweep spec `workflows/verification/tswe-bounded-total-water.yaml`.
