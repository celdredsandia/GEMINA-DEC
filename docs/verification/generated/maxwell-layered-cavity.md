# Maxwell: modes of a half-filled cavity

The conducting unit box with eps = 4 for x < 1/2 (n x n x 4 cells, modified-equation leapfrog at
cfl 0.5, t = 1). The TE modes with k_y = π solve a transcendental equation in ω; root 1 is
evanescent in the vacuum half (ω = 2.6245), root 2 oscillates in both (ω = 4.8574). The exact
fields are the continuum mode, so the error is the spatial error across the interface. At
t = 1 the D of root 2 is near a zero of its time factor, so its relative error is large but
still falls at second order.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[8, 8, 4]`, `[16, 16, 4]`, `[32, 32, 4]` |
| `mesh.lengths` | `[1, 1, 1]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.epsilon.shape` | `step` |
| `model.hamiltonian.epsilon.low` | `[0, 0, 0]` |
| `model.hamiltonian.epsilon.high` | `[0.5, 1, 1]` |
| `model.hamiltonian.epsilon.inside` | `4` |
| `model.hamiltonian.epsilon.outside` | `1` |
| `initial-conditions.name` | `layered-cavity` |
| `timestepping.method` | `leapfrog-me4` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | `1` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default) |

## Solutions

![modes of a half-filled cavity](maxwell-layered-cavity-solution-1.png)

Final D, B (t = 1) on the mid-plane of the last axis: for each form the component with the largest values, as stored cochain values (edge or face integrals); then the exact solution and the difference.

## Results

![modes of a half-filled cavity](maxwell-layered-cavity.png)


**root-1**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 7.359e-03 | – | 3.314e-02 | – |
| 16 | 1.896e-03 | 1.96 | 8.101e-03 | 2.03 |
| 32 | 4.796e-04 | 1.98 | 2.011e-03 | 2.01 |

`error_D`: last observed order 1.98 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.01 (expected ≥ 1.8) ✓

**root-2**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 1.506e+00 | – | 7.215e-02 | – |
| 16 | 3.748e-01 | 2.01 | 2.204e-02 | 1.71 |
| 32 | 9.329e-02 | 2.01 | 5.756e-03 | 1.94 |

`error_D`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.94 (expected ≥ 1.8) ✓

Data: [maxwell-layered-cavity.csv](maxwell-layered-cavity.csv); sweep spec `workflows/verification/maxwell-layered-cavity.yaml`.
