# Shallow water: the viscous Galewsky jet in both models

The perturbed double Galewsky jet with a shear viscosity of $10^5$ m²/s for six days, with the
centred brackets of both models and `total-entropy` of S as the entropy. The viscosity is the only
dissipation. It takes 17% of the kinetic energy in the curl form and 16% in the Lie–Poisson form at
128 cells, and the heat it makes keeps the energy to the time error of RK4. The final kinetic
energies of the two models differ by 1.5% at 64 cells and by 0.4% at 128. `decrease:entropy` is the
largest relative fall of the entropy between two records: it never falls. The figure shows the
depth at the end.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[64, 48]`, `[128, 96]` |
| `mesh.lengths` | `[2.8306e7, 2.0016e7]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `0.00010313` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `S` |
| `model.metric_brackets[0].type` | `shallow-water-viscosity` |
| `model.metric_brackets[0].nu` | `1.0e5` |
| `model.metric_brackets[0].lambda` | `200000` (default) |
| `initial-conditions.name` | `zonal-flow` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `0.8` |
| `timestepping.final_time` | `518400` |
| `timestepping.adaptive` | `false` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` (only where it applies) |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default, only where it applies) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default, only where it applies) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound` | `none` (default, only where it applies) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default, only where it applies) |

## Solutions

![the viscous Galewsky jet in both models](tswe-galewsky-viscous-solution-1.png)

Final h (t = 518400).

## Results

| Run | `drift:mass_h` | `drift:energy` | `decrease:entropy` | `kinetic_energy` |
|---|---|---|---|---|
| curl-form, cells=64x48 | 1.645e-14 ✓ | 3.881e-07 ✓ | 0 ✓ | 1.324e+21 |
| curl-form, cells=128x96 | 2.892e-14 ✓ | 8.660e-09 ✓ | 0 ✓ | 1.313e+21 |
| lie-poisson, cells=64x48 | 1.627e-14 ✓ | 4.785e-08 ✓ | 0 ✓ | 1.312e+21 |
| lie-poisson, cells=128x96 | 2.024e-14 ✓ | 3.897e-09 ✓ | 0 ✓ | 1.311e+21 |

Limits: `drift:mass_h` ≤ 1e-12; `drift:energy` ≤ 1e-06; `decrease:entropy` ≤ 0.

Data: [tswe-galewsky-viscous.csv](tswe-galewsky-viscous.csv); sweep spec `workflows/verification/tswe-galewsky-viscous.yaml`.
