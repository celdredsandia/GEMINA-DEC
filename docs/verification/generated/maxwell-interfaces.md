# Maxwell: pulses through discontinuous media

A Gaussian pulse (quasi-1D, N x 4 x 4 cells, Störmer–Verlet at cfl 0.5) crossing a slab of
dielectric: `fresnel-slab` (eps = 4) and `high-contrast-slab` (eps = 100) reflect and transmit by
the Fresnel coefficients, `matched-slab` (eps = mu = 4) and `matched-graded` (eps = mu rising
smoothly from 1 to 100) do not reflect at all in the continuum. The exact solution sums the
multiple reflections (slabs) or follows the travel time (graded medium); `error_D` and `error_B`
are relative L2 errors of the final state.

In a medium with a profile the initial D is the Hodge star ⋆_ε of the edge integrals of E (the
dual-face flux of εE samples ε at the jump and converges at order 1/2 there). The diagonal stars
take ε at the edge midpoints and μ at the face centres. Every interface lies on a vertex plane
and the scheme stays second order across the jump; with the matched slab's interfaces off the
vertex planes (0.4 < x < 0.6) the error is first order with an erratic constant (8.7e-2,
1.3e-2, 2.2e-2 at 256, 512, 1024 cells).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[256, 4, 4]`, `[512, 4, 4]`, `[1024, 4, 4]` |
| `mesh.lengths` | swept: `[4, 0.0625, 0.0625]`, `[4, 0.0078125, 0.0078125]`, `[1, 0.0078125, 0.0078125]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.epsilon.shape` | swept: `step`, `sine` |
| `model.hamiltonian.epsilon.low` | swept: `[1.5, 0, 0]`, `[2, 0, 0]`, `[0.375, 0, 0]` |
| `model.hamiltonian.epsilon.high` | swept: `[2.5, 0.0625, 0.0625]`, `[3, 0.0078125, 0.0078125]`, `[0.625, 0.0078125, 0.0078125]` |
| `model.hamiltonian.epsilon.inside` | swept: `4`, `100` |
| `model.hamiltonian.epsilon.outside` | `1` (only where it applies) |
| `model.hamiltonian.epsilon.wavenumbers` | `[1, 0, 0]` (only where it applies) |
| `model.hamiltonian.epsilon.amplitude` | `49.5` (only where it applies) |
| `model.hamiltonian.epsilon.background` | `50.5` (only where it applies) |
| `model.hamiltonian.epsilon.phase` | `0` (default, only where it applies) |
| `initial-conditions.name` | swept: `layered-pulse`, `matched-pulse` |
| `timestepping.method` | `stormer-verlet` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | swept: `3`, `1.4`, `2` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.stormer-verlet.order` | `2` (default) |
| `timestepping.stormer-verlet.half_steps` | `""` (default) |
| `model.hamiltonian.mu.shape` | swept: `step`, `sine` |
| `model.hamiltonian.mu.low` | `[0.375, 0, 0]` (only where it applies) |
| `model.hamiltonian.mu.high` | `[0.625, 0.0078125, 0.0078125]` (only where it applies) |
| `model.hamiltonian.mu.inside` | `4` (only where it applies) |
| `model.hamiltonian.mu.outside` | `1` (only where it applies) |
| `model.hamiltonian.mu.wavenumbers` | `[1, 0, 0]` (only where it applies) |
| `model.hamiltonian.mu.amplitude` | `49.5` (only where it applies) |
| `model.hamiltonian.mu.background` | `50.5` (only where it applies) |
| `model.hamiltonian.mu.phase` | `0` (default, only where it applies) |

## Solutions

![pulses through discontinuous media](maxwell-interfaces-solution-1.png)

Final D, B (t = 2) along x through the middle of the box: the component with the largest values, as a density (cochain value over its edge length or face area), every resolution; dashed black: the exact solution of the finest run.

## Results

![pulses through discontinuous media](maxwell-interfaces.png)


**fresnel-slab**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 256 | 2.863e-01 | – | 2.780e-01 | – |
| 512 | 8.007e-02 | 1.84 | 7.774e-02 | 1.84 |
| 1024 | 2.015e-02 | 1.99 | 1.949e-02 | 2.00 |

`error_D`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.00 (expected ≥ 1.8) ✓

**high-contrast-slab**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 256 | 5.657e-01 | – | 3.149e-01 | – |
| 512 | 1.889e-01 | 1.58 | 1.089e-01 | 1.53 |
| 1024 | 4.743e-02 | 1.99 | 2.770e-02 | 1.97 |

`error_D`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.97 (expected ≥ 1.8) ✓

**matched-slab**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 256 | 8.051e-02 | – | 8.057e-02 | – |
| 512 | 1.963e-02 | 2.04 | 1.967e-02 | 2.03 |
| 1024 | 4.885e-03 | 2.01 | 4.896e-03 | 2.01 |

`error_D`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.01 (expected ≥ 1.8) ✓

**matched-graded**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 256 | 5.981e-04 | – | 6.025e-04 | – |
| 512 | 1.496e-04 | 2.00 | 1.507e-04 | 2.00 |
| 1024 | 3.740e-05 | 2.00 | 3.767e-05 | 2.00 |

`error_D`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.00 (expected ≥ 1.8) ✓

Data: [maxwell-interfaces.csv](maxwell-interfaces.csv); sweep spec `workflows/verification/maxwell-interfaces.yaml`.
