# Maxwell: spatial convergence

The `born-infeld` bracket with the linear `maxwell` Hamiltonian on the Yee grid, against the exact
solutions of an oblique plane wave (periodic box, one period) and a cavity mode (conducting walls,
t = 1), at cfl 0.5. `error_D` and `error_B` are relative L2 errors of the final state. The
discretization is second order in space; Störmer–Verlet is second order and the
modified-equation leapfrog fourth order in time, so both converge at second order overall.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[8, 8, 8]`, `[16, 16, 16]`, `[32, 32, 32]` |
| `mesh.lengths` | `[1, 1, 1]` |
| `mesh.periodic` | swept: `true`, `false` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.epsilon` | `1` |
| `model.hamiltonian.mu` | `1` |
| `initial-conditions.name` | swept: `plane-wave`, `cavity-mode` |
| `timestepping.method` | swept: `stormer-verlet`, `leapfrog-me4` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | swept: `0.707107`, `1` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.stormer-verlet.order` | `2` (default, only where it applies) |
| `timestepping.stormer-verlet.half_steps` | `""` (default, only where it applies) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |

## Solutions

![spatial convergence](maxwell-spatial-solution-1.png)

Final D, B (t = 1) on the mid-plane of the last axis: for each form the component with the largest values, as stored cochain values (edge or face integrals); then the exact solution and the difference.

## Results

![spatial convergence](maxwell-spatial.png)


**plane-wave, method=stormer-verlet**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 9.739e-02 | – | 8.648e-02 | – |
| 16 | 2.130e-02 | 2.19 | 2.064e-02 | 2.07 |
| 32 | 5.238e-03 | 2.02 | 5.197e-03 | 1.99 |

`error_D`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.99 (expected ≥ 1.8) ✓

**plane-wave, method=leapfrog-me4**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 1.644e-01 | – | 1.561e-01 | – |
| 16 | 4.057e-02 | 2.02 | 4.005e-02 | 1.96 |
| 32 | 1.011e-02 | 2.01 | 1.007e-02 | 1.99 |

`error_D`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.99 (expected ≥ 1.8) ✓

**cavity, method=stormer-verlet**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 9.935e-03 | – | 6.634e-03 | – |
| 16 | 2.456e-03 | 2.02 | 1.662e-03 | 2.00 |
| 32 | 6.123e-04 | 2.00 | 4.156e-04 | 2.00 |

`error_D`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.00 (expected ≥ 1.8) ✓

**cavity, method=leapfrog-me4**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 3.972e-02 | – | 3.040e-02 | – |
| 16 | 9.823e-03 | 2.02 | 7.756e-03 | 1.97 |
| 32 | 2.449e-03 | 2.00 | 1.949e-03 | 1.99 |

`error_D`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.99 (expected ≥ 1.8) ✓

Data: [maxwell-spatial.csv](maxwell-spatial.csv); sweep spec `workflows/verification/maxwell-spatial.yaml`.
