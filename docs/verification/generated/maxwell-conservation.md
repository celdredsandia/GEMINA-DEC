# Maxwell: invariants per integrator

The dielectric cavity (conducting walls, a Gaussian dielectric lens and a varying permeability,
16^3 cells, 200 steps at cfl 0.3, inside every method's stability limit). `drift:energy` is the
largest relative change of the energy over the run; `max_divB` and `charge_drift` are the largest
|dB| and the change of the interior charge dD at the last step. Every method keeps dB and the
charge at round-off, because each update of B is d of something and each update of D is d of
something away from the walls; only the energy-conserving methods conserve the energy (to the
Newton tolerance).

`drift:shadow_energy` is the largest relative change of the quadratic form that a staggered
method conserves exactly on this linear system (see [Shadow energies](../../theory/shadow-energy.md)).
For Störmer–Verlet, the Yee scheme and the modified-equation leapfrog it is the mixed-time-level
energy 1/2 <D^n, ⋆_{1/ε} D^n> + 1/2 <B^{n+1/2}, ⋆_{1/μ} B^{n-1/2}> (with D and B exchanged for
`half_steps: D`); the Yee scheme's `energy` mixes the two time levels of its stored state; for the compositions and the
Blanes–Moan splittings it is a polynomial in Δt² times the curl-curl operator. It stays at
round-off for every symplectic method and the modified-equation leapfrog, while their energy
changes by the truncation error. Runge–Kutta and the
energy-conserving methods have no such form (–).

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
| `timestepping.method` | swept: `stormer-verlet`, `yee`, `composition`, `leapfrog-me4`, `energy-conserving`, `rk4` |
| `timestepping.energy-conserving` | `–` (only where it applies) |
| `timestepping.cfl` | `0.3` |
| `timestepping.num_steps` | `200` |
| `timestepping.stormer-verlet` | `–` (only where it applies) |
| `timestepping.yee` | `–` (only where it applies) |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `timestepping.stormer-verlet.order` | swept: `2`, `4` |
| `timestepping.stormer-verlet.half_steps` | swept: `""`, `D` |
| `timestepping.yee.order` | swept: `2`, `4` |
| `timestepping.yee.half_steps` | swept: `""`, `D` |
| `timestepping.composition.table` | swept: `yoshida4`, `suzuki4`, `blanes-moan-prk4`, `yoshida6`, `kahan-li6`, `blanes-moan-prk6`, `kahan-li8` |
| `timestepping.composition.base` | `stormer-verlet` (default, only where it applies) |
| `timestepping.energy-conserving.stages` | swept: `1`, `2` |
| `timestepping.energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `auto` (default, only where it applies) |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |

## Solutions

![invariants per integrator](maxwell-conservation-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy, shadow_energy (floored at 1e-17).

![invariants per integrator](maxwell-conservation-solution-2.png)

Final D, B (t = 4.12742) on the mid-plane of the last axis: for each form the component with the largest values, as stored cochain values (edge or face integrals).

## Results

| Run | `drift:energy` | `drift:shadow_energy` | `max_divB` | `charge_drift` |
|---|---|---|---|---|
| stormer-verlet | 1.003e-03 | 1.266e-14 ✓ | 1.475e-17 ✓ | 1.561e-17 ✓ |
| stormer-verlet-half-D | 1.004e-03 | 1.946e-14 ✓ | 7.806e-18 ✓ | 4.163e-17 ✓ |
| yee | 3.050e-02 | 1.932e-14 ✓ | 7.481e-18 ✓ | 1.908e-17 ✓ |
| yee-half-D | 3.132e-02 | 1.622e-14 ✓ | 9.378e-18 ✓ | 1.735e-17 ✓ |
| yoshida4 | 1.412e-06 | 8.762e-15 ✓ | 1.762e-17 ✓ | 2.776e-17 ✓ |
| suzuki4 | 1.324e-07 | 1.185e-14 ✓ | 2.200e-17 ✓ | 4.510e-17 ✓ |
| blanes-moan-prk4 | 5.168e-09 | 1.298e-14 ✓ | 2.374e-17 ✓ | 5.898e-17 ✓ |
| yoshida6 | 4.702e-10 | 1.249e-14 ✓ | 2.526e-17 ✓ | 6.418e-17 ✓ |
| kahan-li6 | 5.596e-11 | 1.509e-14 ✓ | 2.797e-17 ✓ | 6.765e-17 ✓ |
| blanes-moan-prk6 | 9.081e-13 | 1.314e-14 ✓ | 2.927e-17 ✓ | 6.072e-17 ✓ |
| kahan-li8 | 2.659e-14 | 1.071e-14 ✓ | 3.339e-17 ✓ | 9.368e-17 ✓ |
| leapfrog-me4 | 4.811e-07 | 1.623e-14 ✓ | 9.148e-18 ✓ | 2.082e-17 ✓ |
| stormer-verlet-4 | 9.634e-08 | 1.591e-14 ✓ | 1.681e-17 ✓ | 1.735e-17 ✓ |
| yee-4 | 3.050e-02 | 1.623e-14 ✓ | 7.806e-18 ✓ | 1.908e-17 ✓ |
| energy-conserving-s1 | 1.686e-14 ✓ | – | 7.969e-18 ✓ | 1.561e-17 ✓ |
| energy-conserving-s2 | 1.832e-14 ✓ | – | 1.106e-17 ✓ | 2.255e-17 ✓ |
| rk4 | 4.077e-07 | – | 2.060e-17 ✓ | 3.643e-17 ✓ |

Limits: `max_divB` ≤ 1e-13; `charge_drift` ≤ 1e-13; `drift:energy` ≤ 1e-11 (energy-conserving-s1), 1e-11 (energy-conserving-s2); `drift:shadow_energy` ≤ 1e-12 (stormer-verlet), 1e-12 (stormer-verlet-half-D), 1e-12 (yee), 1e-12 (yee-half-D), 1e-12 (stormer-verlet-4), 1e-12 (yee-4), 1e-12 (yoshida4), 1e-12 (suzuki4), 1e-12 (blanes-moan-prk4), 1e-12 (yoshida6), 1e-12 (kahan-li6), 1e-12 (blanes-moan-prk6), 1e-12 (kahan-li8), 1e-12 (leapfrog-me4).

Data: [maxwell-conservation.csv](maxwell-conservation.csv); sweep spec `workflows/verification/maxwell-conservation.yaml`.
