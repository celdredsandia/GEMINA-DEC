# Shallow water: kinetic energies of the curl form

The options of `hamiltonian.kinetic_energy` on the steady thermal jet, geostrophic adjustment and a
jet along slip walls (`channel`, and `channel-straight` with `straight-on-primal`), 12 hours each. The mass
flux is the exact derivative of each energy. All are second order away from `straight-on-primal`
walls. `blended` is as accurate as the default `combinatorial`; the average across the flow in `hollingsworth`
makes the errors on the jet 8 times larger. Next to `straight-on-primal` walls the
errors of the first two are those of the wall depth, of order 1.5. `hollingsworth` is first order there (1.23
from 128 to 256 cells): its average is scaled by the areas of the edges, which are halved at the wall, so that
a uniform flow does not keep its kinetic energy in the two rows next to it.
Values are relative L2 errors.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | swept: `[2.8306e7, 2.0016e7]`, `[1.0e7, 1.0e7]`, `[2.8306e7, 1.0008e7]` |
| `mesh.periodic` | swept: `true`, `[true, false]` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | swept: `0.00010313`, `0.0001` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `model.hamiltonian.kinetic_energy` | swept: `combinatorial`, `blended`, `hollingsworth` |
| `initial-conditions.name` | swept: `zonal-flow`, `geostrophic-adjustment` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `–` |
| `timestepping.final_time` | `43200` |
| `timestepping.dt` | swept: `600`, `300`, `150` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |

## Results

![kinetic energies of the curl form](tswe-kinetic-energy.png)


**jet, kinetic_energy=combinatorial**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.099e-03 | – | 3.054e-05 | – |
| 64 | 2.699e-04 | 2.03 | 7.426e-06 | 2.04 |
| 128 | 6.716e-05 | 2.01 | 1.844e-06 | 2.01 |

`error_v`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

**jet, kinetic_energy=blended**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.076e-03 | – | 3.011e-05 | – |
| 64 | 2.648e-04 | 2.02 | 7.348e-06 | 2.03 |
| 128 | 6.593e-05 | 2.01 | 1.826e-06 | 2.01 |

`error_v`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

**jet, kinetic_energy=hollingsworth**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 8.656e-03 | – | 2.427e-04 | – |
| 64 | 2.125e-03 | 2.03 | 5.839e-05 | 2.06 |
| 128 | 5.287e-04 | 2.01 | 1.445e-05 | 2.01 |

`error_v`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.01 (expected ≥ 1.8) ✓

**adjustment, kinetic_energy=combinatorial**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.972e-01 | – | 1.148e-04 | – |
| 64 | 5.051e-02 | 1.96 | 2.947e-05 | 1.96 |
| 128 | 1.228e-02 | 2.04 | 7.015e-06 | 2.07 |

`error_v`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.07 (expected ≥ 1.8) ✓

**adjustment, kinetic_energy=blended**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 1.972e-01 | – | 1.148e-04 | – |
| 64 | 5.052e-02 | 1.96 | 2.947e-05 | 1.96 |
| 128 | 1.228e-02 | 2.04 | 7.015e-06 | 2.07 |

`error_v`: last observed order 2.04 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.07 (expected ≥ 1.8) ✓

**adjustment, kinetic_energy=hollingsworth**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 3.553e-01 | – | 2.050e-04 | – |
| 64 | 9.916e-02 | 1.84 | 5.863e-05 | 1.81 |
| 128 | 2.435e-02 | 2.03 | 1.441e-05 | 2.02 |

`error_v`: last observed order 2.03 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.02 (expected ≥ 1.8) ✓

**channel, kinetic_energy=combinatorial**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 3.963e-05 | – | 8.045e-06 | – |
| 64 | 9.284e-06 | 2.09 | 1.543e-06 | 2.38 |
| 128 | 2.281e-06 | 2.02 | 3.028e-07 | 2.35 |

`error_v`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.35 (expected ≥ 1.8) ✓

**channel, kinetic_energy=blended**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 3.572e-05 | – | 4.273e-06 | – |
| 64 | 8.986e-06 | 1.99 | 8.886e-07 | 2.27 |
| 128 | 2.267e-06 | 1.99 | 1.946e-07 | 2.19 |

`error_v`: last observed order 1.99 (expected ≥ 1.8) ✓

`error_h`: last observed order 2.19 (expected ≥ 1.8) ✓

**channel, kinetic_energy=hollingsworth**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 3.682e-05 | – | 2.404e-06 | – |
| 64 | 9.210e-06 | 2.00 | 6.192e-07 | 1.96 |
| 128 | 2.303e-06 | 2.00 | 1.561e-07 | 1.99 |

`error_v`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_h`: last observed order 1.99 (expected ≥ 1.8) ✓

**channel-straight, kinetic_energy=combinatorial**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 2.675e-03 | – | 8.204e-04 | – |
| 64 | 8.015e-04 | 1.74 | 3.037e-04 | 1.43 |
| 128 | 2.567e-04 | 1.64 | 1.079e-04 | 1.49 |

`error_v`: last observed order 1.64 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.49 (expected ≥ 1.3) ✓

**channel-straight, kinetic_energy=blended**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 2.671e-03 | – | 8.207e-04 | – |
| 64 | 8.008e-04 | 1.74 | 3.037e-04 | 1.43 |
| 128 | 2.567e-04 | 1.64 | 1.078e-04 | 1.49 |

`error_v`: last observed order 1.64 (expected ≥ 1.3) ✓

`error_h`: last observed order 1.49 (expected ≥ 1.3) ✓

**channel-straight, kinetic_energy=hollingsworth**

| cells | `error_v` | order | `error_h` | order |
|---|---|---|---|---|
| 32 | 3.326e-03 | – | 9.225e-04 | – |
| 64 | 1.027e-03 | 1.70 | 3.759e-04 | 1.30 |
| 128 | 3.382e-04 | 1.60 | 1.569e-04 | 1.26 |

`error_v`: last observed order 1.60 (expected ≥ 0.9) ✓

`error_h`: last observed order 1.26 (expected ≥ 0.9) ✓

Data: [tswe-kinetic-energy.csv](tswe-kinetic-energy.csv); sweep spec `workflows/verification/tswe-kinetic-energy.yaml`.
