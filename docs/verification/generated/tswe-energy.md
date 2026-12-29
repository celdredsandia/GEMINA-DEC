# Shallow water: energy and mass per scheme

The thermal shallow water double vortex (16^2 cells, 8 steps of 1800 s) for every transport
reconstruction and both momentum advection options. The bracket is skew for every scheme, so the
energy-conserving integrator conserves energy to its Newton tolerance whatever the
reconstruction; SSPRK3 changes the energy by its truncation error. Mass and the entropy density
are conserved to round-off by both.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[16, 16]` |
| `mesh.lengths` | `[5.0e6, 5.0e6]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].coriolis` | `6.147e-05` |
| `model.poisson_brackets[0].momentum_advection` | swept: `adjoint-fiber`, `velocity-gradient` |
| `model.poisson_brackets[0].face_means` | `reconstruction` (default) |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].wall_cells` | `corrected` (default) |
| `model.poisson_brackets[0].coriolis_force` | `balanced` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | swept: `upwind`, `centered`, `weno3`, `weno5` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.poisson_brackets[0].transport.upwind_switch` | swept: `sign`, `algebraic` |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | `measured` (default, only where it applies) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `double-vortex` |
| `timestepping.method` | swept: `ssprk3`, `energy-conserving` |
| `timestepping.energy-conserving` | `–` (only where it applies) |
| `timestepping.dt` | `1800` |
| `timestepping.final_time` | `–` |
| `timestepping.num_steps` | `8` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default, only where it applies) |
| `timestepping.energy-conserving.stages` | `1` (only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `6` (only where it applies) |
| `timestepping.energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-30` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |

## Solutions

![energy and mass per scheme](tswe-energy-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy (floored at 1e-17).

![energy and mass per scheme](tswe-energy-solution-2.png)

Final h, S/h (t = 14400).

## Results

| Run | `drift:energy` | `drift:mass_h` | `drift:mass_S` |
|---|---|---|---|
| ssprk3, reconstruction=upwind, momentum_advection=adjoint-fiber | 1.155e-06 | 1.067e-15 ✓ | 1.560e-15 ✓ |
| ssprk3, reconstruction=upwind, momentum_advection=velocity-gradient | 9.551e-07 | 1.067e-15 ✓ | 1.907e-15 ✓ |
| ssprk3, reconstruction=centered, momentum_advection=adjoint-fiber | 1.261e-06 | 1.067e-15 ✓ | 1.734e-15 ✓ |
| ssprk3, reconstruction=centered, momentum_advection=velocity-gradient | 1.082e-06 | 8.537e-16 ✓ | 2.081e-15 ✓ |
| ssprk3, reconstruction=weno3, momentum_advection=adjoint-fiber | 1.255e-06 | 1.281e-15 ✓ | 1.907e-15 ✓ |
| ssprk3, reconstruction=weno3, momentum_advection=velocity-gradient | 9.971e-07 | 1.281e-15 ✓ | 2.081e-15 ✓ |
| ssprk3, reconstruction=weno5, momentum_advection=adjoint-fiber | 1.310e-06 | 8.537e-16 ✓ | 1.560e-15 ✓ |
| ssprk3, reconstruction=weno5, momentum_advection=velocity-gradient | 1.049e-06 | 1.281e-15 ✓ | 1.734e-15 ✓ |
| energy-conserving, reconstruction=upwind, momentum_advection=adjoint-fiber | 1.062e-15 ✓ | 8.537e-16 ✓ | 1.734e-15 ✓ |
| energy-conserving, reconstruction=upwind, momentum_advection=velocity-gradient | 1.416e-15 ✓ | 1.281e-15 ✓ | 1.040e-15 ✓ |
| energy-conserving, reconstruction=centered, momentum_advection=adjoint-fiber | 1.416e-15 ✓ | 1.067e-15 ✓ | 1.734e-15 ✓ |
| energy-conserving, reconstruction=centered, momentum_advection=velocity-gradient | 1.298e-15 ✓ | 6.403e-16 ✓ | 8.669e-16 ✓ |
| energy-conserving, reconstruction=weno3, momentum_advection=adjoint-fiber | 1.534e-15 ✓ | 6.403e-16 ✓ | 1.214e-15 ✓ |
| energy-conserving, reconstruction=weno3, momentum_advection=velocity-gradient | 1.180e-15 ✓ | 8.537e-16 ✓ | 1.560e-15 ✓ |
| energy-conserving, reconstruction=weno5, momentum_advection=adjoint-fiber | 8.257e-16 ✓ | 8.537e-16 ✓ | 1.040e-15 ✓ |
| energy-conserving, reconstruction=weno5, momentum_advection=velocity-gradient | 1.180e-15 ✓ | 1.281e-15 ✓ | 1.734e-15 ✓ |

Limits: `drift:mass_h` ≤ 1e-12; `drift:mass_S` ≤ 1e-12; `drift:energy` ≤ 1e-12 (energy-conserving).

Data: [tswe-energy.csv](tswe-energy.csv); sweep spec `workflows/verification/tswe-energy.yaml`.
