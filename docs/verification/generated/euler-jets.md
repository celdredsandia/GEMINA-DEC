# Lie–Poisson compressible Euler: astrophysical jets (inflow on part of a face)

Ha et al.'s Mach 80 jet (gamma 5/3, rho 5 and u = 30 into gas of density 0.5 at rest, equal
pressures 0.4127, [0, 2] x [-0.5, 0.5], t = 0.07) and a slower Mach 27 jet (u = 10, t = 0.15),
entering through the inflow segment |y| < 0.05 of the left face, whose state is its own
`uniform` initial condition; the rest of the boundary is transmissive. cfl 0.1 (the time step
counts the jet's speed; at cfl 0.3 the Mach 80 jet fails in its first step). The Mach 80 jet
completes on 80 x 40 cells but fails on 160 x 80 when a cell's temperature goes negative near
t = 0.02 (t = 0.038 at cfl 0.05); the Mach 27 jet completes on 160 x 80. Zhang and Shu's Mach
2000 jet (`configs/compressible-euler/mach-2000-jet.yaml`) fails in its first step at every cfl
tried (0.05 to 0.3) and is left out (see TODO.md).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[80, 40]`, `[160, 80]` |
| `mesh.lengths` | `[2, 1]` |
| `mesh.origin` | `[0, -0.5]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.boundaries.default` | `transmissive` |
| `mesh.boundaries.x-low[0].type` | `inflow` |
| `mesh.boundaries.x-low[0].y` | `[-0.05, 0.05]` |
| `mesh.boundaries.x-low[0].moving` | `false` (default) |
| `mesh.boundaries.x-low[0].state.name` | `uniform` |
| `mesh.boundaries.x-low[0].state.params.rho` | `5` |
| `mesh.boundaries.x-low[0].state.params.u` | swept: `30`, `10` |
| `mesh.boundaries.x-low[0].state.params.p` | `0.4127` |
| `mesh.boundaries.x-low[0].state.params.v` | `0` (default) |
| `mesh.boundaries.x-low[1].type` | `transmissive` |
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
| `initial-conditions.name` | `uniform` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.1` |
| `timestepping.final_time` | swept: `0.07`, `0.15` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![astrophysical jets (inflow on part of a face)](euler-jets-solution-1.png)

Final rho, p, T (t = 0.15). Failed runs (not shown): mach-80-fine.

## Results

| Run | `min_rho` | `min_T` | `max_mach` | `boundary_mass_rate_rho` |
|---|---|---|---|---|
| mach-80 | 6.269e-03 | 1.955e-01 | 5.249e+01 | 1.666e+01 |
| mach-80-fine | failed | failed | failed | failed |
| mach-27 | 5.259e-02 | 7.831e-02 | 2.770e+01 | 3.696e+00 |

Data: [euler-jets.csv](euler-jets.csv); sweep spec `workflows/verification/euler-jets.yaml`.
