# Maxwell: temporal order of the integrators

Every integrator that applies to the plane wave (16^3 cells, one period), with 16 to 64 steps,
compared with the same method at 256 steps (relative L2 difference of the final D and B). The
staggered methods (Störmer–Verlet with half steps of B or of D, the Yee scheme, both also at
fourth order, compositions, modified-equation leapfrog) use the partitioned structure. The Yee
scheme stores B half a step ahead of the run's time, so its final B differs at first order
between step sizes (its D, and Störmer–Verlet's B, are second or fourth order); the Cohen–Hairer energy-conserving methods and the
Runge–Kutta methods treat the bracket as a general skew system.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | `[16, 16, 16]` |
| `mesh.lengths` | `[1, 1, 1]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.epsilon` | `1` |
| `model.hamiltonian.mu` | `1` |
| `initial-conditions.name` | `plane-wave` |
| `timestepping.method` | swept: `stormer-verlet`, `yee`, `composition`, `leapfrog-me4`, `energy-conserving`, `rk4`, `ssprk3` |
| `timestepping.cfl` | `–` |
| `timestepping.final_time` | `–` |
| `timestepping.stormer-verlet` | `–` (only where it applies) |
| `timestepping.yee` | `–` (only where it applies) |
| `timestepping.num_steps` | swept: `16`, `32`, `64`, `256` |
| `timestepping.dt` | swept: `0.0441942`, `0.0220971`, `0.0110485`, `0.00276214` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.stormer-verlet.order` | swept: `2`, `4` |
| `timestepping.stormer-verlet.half_steps` | swept: `""`, `D` |
| `timestepping.yee.order` | swept: `2`, `4` |
| `timestepping.yee.half_steps` | `""` (default, only where it applies) |
| `timestepping.composition.table` | swept: `yoshida4`, `kahan-li6` |
| `timestepping.composition.base` | `stormer-verlet` (default, only where it applies) |
| `timestepping.energy-conserving.stages` | swept: `1`, `2` |
| `timestepping.energy-conserving.rtol` | `1e-14` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | `auto` (default, only where it applies) |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |

## Solutions

![temporal order of the integrators](maxwell-temporal-solution-1.png)

Final D, B (t = 0.707107) on the mid-plane of the last axis: for each form the component with the largest values, as stored cochain values (edge or face integrals); then the exact solution and the difference.

## Results

![temporal order of the integrators](maxwell-temporal.png)


**stormer-verlet** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 3.988e-02 | – | 4.026e-02 | – |
| 0.0220971 | 9.866e-03 | 2.02 | 9.674e-03 | 2.06 |
| 0.0110485 | 2.350e-03 | 2.07 | 2.288e-03 | 2.08 |

`B`: last observed order 2.07 (expected ≥ 1.9) ✓

`D`: last observed order 2.08 (expected ≥ 1.9) ✓

**stormer-verlet-half-D** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 3.988e-02 | – | 4.025e-02 | – |
| 0.0220971 | 9.584e-03 | 2.06 | 9.959e-03 | 2.02 |
| 0.0110485 | 2.266e-03 | 2.08 | 2.372e-03 | 2.07 |

`B`: last observed order 2.08 (expected ≥ 1.9) ✓

`D`: last observed order 2.07 (expected ≥ 1.9) ✓

**yee** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 2.216e-01 | – | 4.026e-02 | – |
| 0.0220971 | 9.467e-02 | 1.23 | 9.674e-03 | 2.06 |
| 0.0110485 | 3.869e-02 | 1.29 | 2.288e-03 | 2.08 |

`B`: last observed order 1.29 (expected ≥ 0.9) ✓

`D`: last observed order 2.08 (expected ≥ 0.9) ✓

**yoshida4** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 1.000e-02 | – | 9.885e-03 | – |
| 0.0220971 | 6.003e-04 | 4.06 | 6.013e-04 | 4.04 |
| 0.0110485 | 3.720e-05 | 4.01 | 3.727e-05 | 4.01 |

`B`: last observed order 4.01 (expected ≥ 3.8) ✓

`D`: last observed order 4.01 (expected ≥ 3.8) ✓

**kahan-li6** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 9.000e-06 | – | 9.015e-06 | – |
| 0.0220971 | 1.401e-07 | 6.01 | 1.403e-07 | 6.01 |
| 0.0110485 | 2.186e-09 | 6.00 | 2.190e-09 | 6.00 |

`B`: last observed order 6.00 (expected ≥ 5.5) ✓

`D`: last observed order 6.00 (expected ≥ 5.5) ✓

**stormer-verlet-4** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 7.874e-05 | – | 7.447e-05 | – |
| 0.0220971 | 4.852e-06 | 4.02 | 4.591e-06 | 4.02 |
| 0.0110485 | 3.011e-07 | 4.01 | 2.849e-07 | 4.01 |

`B`: last observed order 4.01 (expected ≥ 3.8) ✓

`D`: last observed order 4.01 (expected ≥ 3.8) ✓

**yee-4** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 1.814e-01 | – | 7.447e-05 | – |
| 0.0220971 | 8.477e-02 | 1.10 | 4.591e-06 | 4.02 |
| 0.0110485 | 3.634e-02 | 1.22 | 2.849e-07 | 4.01 |

`B`: last observed order 1.22 (expected ≥ 0.9) ✓

`D`: last observed order 4.01 (expected ≥ 0.9) ✓

**leapfrog-me4** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 3.663e-04 | – | 7.447e-05 | – |
| 0.0220971 | 2.300e-05 | 3.99 | 4.591e-06 | 4.02 |
| 0.0110485 | 1.436e-06 | 4.00 | 2.849e-07 | 4.01 |

`B`: last observed order 4.00 (expected ≥ 3.8) ✓

`D`: last observed order 4.01 (expected ≥ 3.8) ✓

**energy-conserving-s1** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 7.662e-02 | – | 7.734e-02 | – |
| 0.0220971 | 1.925e-02 | 1.99 | 1.944e-02 | 1.99 |
| 0.0110485 | 4.604e-03 | 2.06 | 4.647e-03 | 2.06 |

`B`: last observed order 2.06 (expected ≥ 1.9) ✓

`D`: last observed order 2.06 (expected ≥ 1.9) ✓

**energy-conserving-s2** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 1.979e-04 | – | 1.997e-04 | – |
| 0.0220971 | 1.245e-05 | 3.99 | 1.257e-05 | 3.99 |
| 0.0110485 | 7.765e-07 | 4.00 | 7.838e-07 | 4.00 |

`B`: last observed order 4.00 (expected ≥ 3.8) ✓

`D`: last observed order 4.00 (expected ≥ 3.8) ✓

**rk4** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 1.197e-03 | – | 1.207e-03 | – |
| 0.0220971 | 7.485e-05 | 4.00 | 7.553e-05 | 4.00 |
| 0.0110485 | 4.662e-06 | 4.01 | 4.705e-06 | 4.00 |

`B`: last observed order 4.01 (expected ≥ 3.8) ✓

`D`: last observed order 4.00 (expected ≥ 3.8) ✓

**ssprk3** (reference: the finest run, dt = 0.00276214)

| dt | `B` | order | `D` | order |
|---|---|---|---|---|
| 0.0441942 | 1.530e-02 | – | 1.532e-02 | – |
| 0.0220971 | 1.925e-03 | 2.99 | 1.925e-03 | 2.99 |
| 0.0110485 | 2.376e-04 | 3.02 | 2.376e-04 | 3.02 |

`B`: last observed order 3.02 (expected ≥ 2.8) ✓

`D`: last observed order 3.02 (expected ≥ 2.8) ✓

Data: [maxwell-temporal.csv](maxwell-temporal.csv); sweep spec `workflows/verification/maxwell-temporal.yaml`.
