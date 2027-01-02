# Maxwell: radiation of a Gaussian current

A Gaussian blob of current (width 0.2) with a Gaussian pulse in time radiates in a conducting box
[-1, 1]^3, up to t = 2, when the walls have sent the pulse back to the centre. The exact fields are the
retarded potential of the blob, summed over its images in the walls, with the static dipole that the
current leaves behind (`gemina_workflows.maxwell`). `off-centre` has the current along x, off the
centre, in a box that is periodic in y. The errors are relative L2 errors of the last output; the Yee
scheme stores B half a step later than D, so B is compared at that time.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[16, 16, 16]`, `[32, 32, 32]`, `[64, 64, 64]` |
| `mesh.lengths` | `[2, 2, 2]` |
| `mesh.origin` | `[-1, -1, -1]` |
| `mesh.periodic` | swept: `false`, `[false, true, false]` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.layout` | `[uniform-primal, uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `model.forcings[0].type` | `current` |
| `model.forcings[0].amplitude` | `1` |
| `model.forcings[0].direction` | swept: `[0, 0, 1]`, `[1, 0, 0]` |
| `model.forcings[0].profile.shape` | `gaussian` |
| `model.forcings[0].profile.center` | swept: `[0, 0, 0]`, `[0.2, 0.1, -0.15]` |
| `model.forcings[0].profile.width` | `0.2` |
| `model.forcings[0].profile.background` | `0` (default) |
| `model.forcings[0].profile.amplitude` | `1` (default) |
| `model.forcings[0].time.shape` | `gaussian-pulse` |
| `model.forcings[0].time.center` | `0.6` |
| `model.forcings[0].time.width` | `0.2` |
| `initial-conditions.name` | `electrostatic` |
| `timestepping.method` | `yee` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | `2` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `timestepping.yee.order` | `2` (default) |
| `timestepping.yee.half_steps` | `""` (default) |

## Results

![radiation of a Gaussian current](maxwell-dipole.png)


**centre**

| cells | `exact:D` | order | `exact:B` | order |
|---|---|---|---|---|
| 16 | 8.534e-02 | – | 1.994e-01 | – |
| 32 | 2.138e-02 | 2.00 | 4.721e-02 | 2.08 |
| 64 | 5.313e-03 | 2.01 | 1.157e-02 | 2.03 |

`exact:D`: last observed order 2.01 (expected ≥ 1.8) ✓

`exact:B`: last observed order 2.03 (expected ≥ 1.8) ✓

**off-centre**

| cells | `exact:D` | order | `exact:B` | order |
|---|---|---|---|---|
| 16 | 9.861e-02 | – | 1.560e-01 | – |
| 32 | 2.380e-02 | 2.05 | 3.901e-02 | 2.00 |
| 64 | 5.861e-03 | 2.02 | 9.650e-03 | 2.02 |

`exact:D`: last observed order 2.02 (expected ≥ 1.8) ✓

`exact:B`: last observed order 2.02 (expected ≥ 1.8) ✓

Data: [maxwell-dipole.csv](maxwell-dipole.csv); sweep spec `workflows/verification/maxwell-dipole.yaml`.
