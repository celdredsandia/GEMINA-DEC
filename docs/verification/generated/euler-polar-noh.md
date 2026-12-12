# Lie–Poisson compressible Euler: Noh's implosion on a polar grid

Noh's cylindrical implosion (gamma 5/3, p0 = 1e-2, t = 0.6) on the quarter annulus 0.1 < r < 1,
with the exact solution as moving inflow on both circles and slip walls on the rays. The grid
follows the symmetry of the flow, so the radial plots show how far each run keeps it. Values
are L1 errors against the p0 -> 0 solution (shock at r = t / 3, density 16 behind it). The
entropy-variable dissipation keeps the flow radial and smooth (density error 0.26 at 32^2, 0.21
at 64^2). The viscous regularization (`entropy-viscosity`, Gibbs-Duhem face means) leaves
radial odd-even oscillations on both sides of the shock and errors 0.40 and 0.34, larger than on
the Cartesian quadrant (0.23 and 0.16, `euler-noh`).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.lengths` | `[1, 1]` (default) |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.geometry.type` | `annulus` |
| `mesh.geometry.radii` | `[0.1, 1]` |
| `mesh.geometry.angles` | `[0, 90]` |
| `mesh.boundaries.x-low.type` | `inflow` |
| `mesh.boundaries.x-low.moving` | `true` |
| `mesh.boundaries.x-high.type` | `inflow` |
| `mesh.boundaries.x-high.moving` | `true` |
| `mesh.boundaries.y-low` | `slip-wall` |
| `mesh.boundaries.y-high` | `slip-wall` |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | swept: `gibbs-duhem`, `reconstruction` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.metric_brackets[0].type` | swept: `viscous-regularization`, `entropy-dissipation` |
| `model.metric_brackets[0].stress` | `symmetric` (default, only where it applies) |
| `model.metric_brackets[0].target` | `diffusion` (default, only where it applies) |
| `model.metric_brackets[0].convex_limiter` | `false` (default, only where it applies) |
| `model.metric_brackets[0].low_order_substeps` | `1` (default, only where it applies) |
| `model.metric_brackets[0].reconstruction` | `jump` (only where it applies) |
| `model.metric_brackets[0].coefficient` | `1` (only where it applies) |
| `model.metric_brackets[0].linearization` | `path` (only where it applies) |
| `model.metric_brackets[0].weno_epsilon` | `1e-06` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.type` | `entropy-viscosity` (only where it applies) |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.limiter` | `none` (default, only where it applies) |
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

![Noh's implosion on a polar grid](euler-polar-noh-solution-1.png)

Final rho, p (t = 0.6) of every cell against the distance from the centre, every resolution; black: exact solution where known.

![Noh's implosion on a polar grid](euler-polar-noh-solution-2.png)

Final rho, p (t = 0.6); the exact rho and the error (run minus exact).

## Results

![Noh's implosion on a polar grid](euler-polar-noh.png)


**viscous-regularization**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 3.970e-01 | – | 2.220e-02 | – | 1.411e-01 | – |
| 64 | 3.392e-01 | 0.23 | 1.991e-02 | 0.16 | 1.201e-01 | 0.23 |

**entropy-dissipation**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 2.590e-01 | – | 2.408e-02 | – | 1.255e-01 | – |
| 64 | 2.141e-01 | 0.28 | 1.857e-02 | 0.37 | 1.090e-01 | 0.20 |

Data: [euler-polar-noh.csv](euler-polar-noh.csv); sweep spec `workflows/verification/euler-polar-noh.yaml`.
