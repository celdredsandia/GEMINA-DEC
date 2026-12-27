# Shallow water: the double vortex in both forms

The double vortex on 32 x 32 cells for one day in both forms with centred edge values: RK4 and the
energy-conserving method with 192 steps of 450 s, and implicit midpoint with 24 steps of one hour, twice
the explicit limit. Mass and buoyancy are exact with every method; the energy is exact to the
solver tolerance with the energy-conserving one and changes by the time error with the others. Without an
exact solution the two forms were compared with each other (RK4, dt proportional to the cells): their
relative difference in h is 20% at 32 cells, 8.8% at 64 and 2.4% at 128, and the change of h from 64 to
128 cells is 3.1% in the curl form and 9.4% in the Lie–Poisson form.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[32, 32]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | swept: `curl-form`, `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default, only where it applies) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default, only where it applies) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default, only where it applies) |
| `model.poisson_brackets[0].transport.buoyancy` | `ratio-of-means` (only where it applies) |
| `model.poisson_brackets[0].transport.scheme` | `trisk` (default, only where it applies) |
| `model.poisson_brackets[0].transport.depth` | `centered` (default, only where it applies) |
| `model.poisson_brackets[0].transport.tracers` | `centered` (default, only where it applies) |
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
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | swept: `rk4`, `implicit-midpoint`, `energy-conserving` |
| `timestepping.energy-conserving` | `–` (only where it applies) |
| `timestepping.dt` | swept: `450`, `3600` |
| `timestepping.final_time` | `86400` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.implicit-midpoint.rtol` | `1e-10` (default, only where it applies) |
| `timestepping.implicit-midpoint.atol` | `1e-12` (default, only where it applies) |
| `timestepping.implicit-midpoint.max_iterations` | `100` (default, only where it applies) |
| `timestepping.implicit-midpoint.jacobian` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.stages` | `1` (only where it applies) |
| `timestepping.energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-30` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | swept: `auto`, `6` |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |

## Solutions

![the double vortex in both forms](tswe-models-vortex-solution-1.png)

Final h, S/h (t = 86400).

## Results

| Run | `drift:energy` | `drift:mass_h` | `drift:mass_S` | `kinetic_energy` |
|---|---|---|---|---|
| curl, energy-conserving=None, method=rk4 | 3.768e-09 | 1.921e-15 ✓ | 3.468e-15 ✓ | 2.614e+17 |
| curl, energy-conserving=None, method=implicit-midpoint | 2.719e-07 | 1.494e-15 ✓ | 3.641e-15 ✓ | 2.687e+17 |
| curl, energy-conserving=stages-1-rtol-1e-13-atol-1e-30, method=energy-conserving | 2.358e-15 | 1.707e-15 ✓ | 3.468e-15 ✓ | 2.616e+17 |
| curl-straight, energy-conserving=None, method=rk4 | 3.768e-09 | 2.134e-15 ✓ | 4.855e-15 ✓ | 2.614e+17 |
| curl-straight, energy-conserving=None, method=implicit-midpoint | 2.719e-07 | 1.921e-15 ✓ | 4.161e-15 ✓ | 2.687e+17 |
| curl-straight, energy-conserving=stages-1-rtol-1e-13-atol-1e-30, method=energy-conserving | 2.358e-15 | 1.707e-15 ✓ | 3.988e-15 ✓ | 2.616e+17 |
| lie-poisson, energy-conserving=None, method=rk4 | 3.050e-09 | 1.707e-15 ✓ | 3.641e-15 ✓ | 2.567e+17 |
| lie-poisson, energy-conserving=None, method=implicit-midpoint | 2.507e-07 | 1.707e-15 ✓ | 5.548e-15 ✓ | 2.623e+17 |
| lie-poisson, energy-conserving=stages-1-quadrature_points-6-rtol-1e-13-atol-1e-30, method=energy-conserving | 1.887e-15 | 2.348e-15 ✓ | 3.815e-15 ✓ | 2.569e+17 |

Limits: `drift:energy` ≤ 1e-12 (energy-conserving), 1e-07 (rk4), 1e-05 (implicit-midpoint); `drift:mass_h` ≤ 1e-12; `drift:mass_S` ≤ 1e-12.

Data: [tswe-models-vortex.csv](tswe-models-vortex.csv); sweep spec `workflows/verification/tswe-models-vortex.yaml`.
