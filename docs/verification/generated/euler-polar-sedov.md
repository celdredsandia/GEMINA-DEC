# Lie–Poisson compressible Euler: Sedov's blast wave on a polar grid

Sedov's cylindrical blast (gamma 1.4, energy 1 of the whole blast in r < 0.1, p0 = 1e-2, t = 1)
on the quarter annulus 0.05 < r < 1.25 (48 x 32 cells) with slip walls everywhere. The hole
r < 0.05 takes a quarter of the hot disc, so the domain holds the quarter of a blast of energy
3/4, whose shock follows R(t) = 1.004 (0.75 t^2)^(1/4) = 0.935 at t = 1 (for p0 -> 0). With the
viscous regularization the blast stays round (the density peak varies by 0.8% along the ring)
and the energy changes by 1e-7, but the shock (half-height of the density jump) is at r = 0.86,
8% behind, and the peak density is 3.5 against 6 for a strong shock: the hot disc covers two
radial cells at the start. The pressure inside scatters by about 30%. p0 = 1e-2 because at 1e-5
the Gibbs-Duhem face means find no state in the first step. The entropy-variable dissipation
fails between steps 50 and 100 with the path linearization ("no state on the path") and in the first
step with the mean linearization.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | `[48, 32]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.lengths` | `[1, 1]` (default) |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.geometry.type` | `annulus` |
| `mesh.geometry.radii` | `[0.05, 1.25]` |
| `mesh.geometry.angles` | `[0, 90]` |
| `mesh.boundaries.default` | `slip-wall` |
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
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `sedov` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | `1` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![Sedov's blast wave on a polar grid](euler-polar-sedov-solution-1.png)

Final rho, p (t = 1) of every cell against the distance from the centre; black: exact solution where known. Failed runs (not shown): entropy-dissipation.

![Sedov's blast wave on a polar grid](euler-polar-sedov-solution-2.png)

Final rho, p (t = 1). Failed runs (not shown): entropy-dissipation.

## Results

| Run | `min_rho` | `min_T` | `max_mach` | `drift:energy` |
|---|---|---|---|---|
| viscous-regularization | 9.168e-03 | 1.000e-02 | 1.471e+00 | 8.983e-08 |
| entropy-dissipation | failed | failed | failed | failed |

Data: [euler-polar-sedov.csv](euler-polar-sedov.csv); sweep spec `workflows/verification/euler-polar-sedov.yaml`.
