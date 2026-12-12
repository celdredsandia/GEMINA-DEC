# Lie–Poisson compressible Euler: Noh's spherical implosion

Noh's spherical implosion (gamma 5/3, t = 0.6, p0 = 1e-2) in the octant [0, 1]^3, with moving
exact inflow on the three outer faces (shock at r = t / 3, density 64 behind it). The maps show
the cell layer on the symmetry plane z = 0. At 32^3 the shocked density reaches about 45 of
64 and the L1 density error is 0.25 (0.30 at 16^3).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[16, 16, 16]`, `[32, 32, 32]` |
| `mesh.lengths` | `[1, 1, 1]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `mesh.boundaries.x-low` | `slip-wall` |
| `mesh.boundaries.y-low` | `slip-wall` |
| `mesh.boundaries.z-low` | `slip-wall` |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `mesh.boundaries.x-high.type` | `inflow` |
| `mesh.boundaries.x-high.moving` | `true` |
| `mesh.boundaries.y-high.type` | `inflow` |
| `mesh.boundaries.y-high.moving` | `true` |
| `mesh.boundaries.z-high.type` | `inflow` |
| `mesh.boundaries.z-high.moving` | `true` |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `gibbs-duhem` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `symmetric` (default) |
| `model.metric_brackets[0].target` | `diffusion` (default) |
| `model.metric_brackets[0].convex_limiter` | `false` (default) |
| `model.metric_brackets[0].low_order_substeps` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.66667` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `noh` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | `0.6` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![Noh's spherical implosion](euler-noh-3d-solution-1.png)

Final rho, p (t = 0.6); the exact rho and the error (run minus exact).

## Results

![Noh's spherical implosion](euler-noh-3d.png)


**all**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 3.031e-01 | – | 1.136e-02 | – | 7.379e-02 | – |
| 32 | 2.501e-01 | 0.28 | 7.180e-03 | 0.66 | 7.070e-02 | 0.06 |

Data: [euler-noh-3d.csv](euler-noh-3d.csv); sweep spec `workflows/verification/euler-noh-3d.yaml`.
