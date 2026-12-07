# Maxwell: invariants per integrator

The dielectric cavity (conducting walls, a Gaussian dielectric lens and a varying permeability,
16^3 cells, 40 steps at cfl 0.3, inside every method's stability limit). `drift:energy` is the largest relative change of the energy
over the run; `max_divB` and `charge_drift` are the largest |dB| and the change of the interior
charge dD at the last step. Every method keeps dB and the charge at round-off, because each
update of B is d of something and each update of D is d of something away from the walls; only
the energy-conserving methods conserve the energy (to the Newton tolerance).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | `[16, 16, 16]` |
| `mesh.lengths` | `[1, 1, 1]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.epsilon.shape` | `gaussian` |
| `model.hamiltonian.epsilon.center` | `[0.5, 0.5, 0.5]` |
| `model.hamiltonian.epsilon.width` | `0.2` |
| `model.hamiltonian.epsilon.amplitude` | `3` |
| `model.hamiltonian.epsilon.background` | `1` |
| `model.hamiltonian.mu.shape` | `sine` |
| `model.hamiltonian.mu.wavenumbers` | `[1, 0, 1]` |
| `model.hamiltonian.mu.amplitude` | `0.3` |
| `model.hamiltonian.mu.background` | `1.5` |
| `model.hamiltonian.mu.phase` | `0` (default) |
| `initial-conditions.name` | `cavity-mode` |
| `timestepping.method` | swept: `stormer-verlet`, `composition`, `staggered-ab`, `leapfrog-me4`, `energy-conserving`, `rk4` |
| `timestepping.energy-conserving` | `–` (only where it applies) |
| `timestepping.cfl` | `0.3` |
| `timestepping.num_steps` | `40` |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `timestepping.composition.table` | `yoshida4` (only where it applies) |
| `timestepping.composition.base` | `stormer-verlet` (default, only where it applies) |
| `timestepping.staggered-ab.order` | `4` (only where it applies) |
| `timestepping.energy-conserving.stages` | swept: `1`, `2` |
| `timestepping.energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `auto` (default, only where it applies) |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |

## Solutions

![invariants per integrator](maxwell-conservation-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy (floored at 1e-17).

![invariants per integrator](maxwell-conservation-solution-2.png)

Final D, B (t = 0.825483) on the mid-plane of the last axis: for each form the component with the largest values, as stored cochain values (edge or face integrals).

## Results

| Run | `drift:energy` | `max_divB` | `charge_drift` |
|---|---|---|---|
| stormer-verlet | 9.975e-04 | 6.546e-18 ✓ | 6.939e-18 ✓ |
| yoshida4 | 1.332e-06 | 1.068e-17 ✓ | 1.648e-17 ✓ |
| staggered-ab4 | 5.169e-07 | 7.925e-18 ✓ | 1.561e-17 ✓ |
| leapfrog-me4 | 4.540e-07 | 5.821e-18 ✓ | 1.388e-17 ✓ |
| energy-conserving-s1 | 1.686e-14 ✓ | 3.632e-18 ✓ | 7.806e-18 ✓ |
| energy-conserving-s2 | 1.670e-14 ✓ | 5.069e-18 ✓ | 1.475e-17 ✓ |
| rk4 | 8.158e-08 | 7.535e-18 ✓ | 1.475e-17 ✓ |

Limits: `max_divB` ≤ 1e-13; `charge_drift` ≤ 1e-13; `drift:energy` ≤ 1e-11 (energy-conserving-s1), 1e-11 (energy-conserving-s2).

Data: [maxwell-conservation.csv](maxwell-conservation.csv); sweep spec `workflows/verification/maxwell-conservation.yaml`.
