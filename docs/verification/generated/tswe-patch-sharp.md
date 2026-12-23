# Shallow water: edge values of the curl form on a sharp front

The same disc with a sharp edge on 64 x 64 cells. The exact buoyancy S/h lies between 9.806 and
11.767 m/s². The centred edge values disperse the edge into grid noise that fills the box and
leaves this range by up to 58% of the jump; both conserve the energy, and `mean-of-ratios`
the buoyancy variance too, up to the time stepping. The upwind values smear the disc. WENO5
keeps the edge within a few cells and exceeds the range by at most 0.5% of the jump;
reconstructing S by its ratio to h (`mixing_ratios`) in the `lie` transport keeps it within
the range. `drift:` is the largest relative change over the run.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[64, 64]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `buoyancy-patch` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `0.8` |
| `timestepping.final_time` | `1.25e5` |
| `timestepping.adaptive` | `false` (default) |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default) |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default) |
| `model.poisson_brackets[0].vorticity.edge` | swept: `centered`, `weno5` |
| `model.poisson_brackets[0].vorticity.weno_upwind` | `smooth` (default) |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default) |
| `model.poisson_brackets[0].transport.scheme` | swept: `trisk`, `lie` |
| `model.poisson_brackets[0].transport.depth` | swept: `centered`, `upwind`, `weno5` |
| `model.poisson_brackets[0].transport.buoyancy` | swept: `ratio-of-means`, `mean-of-ratios`, `upwind`, `weno5` |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` (only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.upwind_switch` | `sign` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.S.carrier` | `h` (only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.S.lower` | `-inf` (default, only where it applies) |
| `model.poisson_brackets[0].mixing_ratios.S.upper` | `inf` (default, only where it applies) |

## Solutions

![edge values of the curl form on a sharp front](tswe-patch-sharp-solution-1.png)

Final S/h, h (t = 125000).

## Results

| Run | `error_h` | `min_buoyancy` | `max_buoyancy` | `drift:buoyancy_variance` | `drift:energy` |
|---|---|---|---|---|---|
| ratio-of-means | 1.475e-02 | 8.961e+00 | 1.291e+01 | 6.011e-06 | 2.692e-08 |
| mean-of-ratios | 1.487e-02 | 8.900e+00 | 1.284e+01 | 2.155e-07 | 1.859e-08 |
| upwind | 1.876e-02 | 9.807e+00 | 1.148e+01 | 3.519e-03 | 1.561e-08 |
| weno5 | 6.905e-03 | 9.802e+00 | 1.178e+01 ✓ | 7.051e-04 | 1.072e-07 |
| lie-weno5-ratio | 6.792e-03 | 9.806e+00 | 1.177e+01 ✓ | 6.424e-04 | 3.346e-08 |

Limits: `max_buoyancy` ≤ 11.8 (weno5), 11.77 (lie-weno5-ratio).

Data: [tswe-patch-sharp.csv](tswe-patch-sharp.csv); sweep spec `workflows/verification/tswe-patch-sharp.yaml`.
