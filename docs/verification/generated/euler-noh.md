# Lie–Poisson compressible Euler: Noh's implosion (moving exact inflow)

Noh's cylindrical implosion (gamma 5/3, t = 0.6) in the quadrant [0, 1]^2: slip walls on the
faces through the centre, and on the outer faces a `moving` inflow whose exterior state is the
exact solution at each stage time. With the usual p0 = 1e-6 the temperature goes negative in the
first step (as in 1D), so the runs use p0 = 1e-2 and the exact solution is that of p0 -> 0
(shock at r = t / 3, density 16 behind it). Values are L1 errors against it at cell centres.
The shock is in the right place and the outer flow follows the exact inflow. The density error
falls slowly (from 32^2 to 128^2: 0.23 to 0.14 with `entropy-viscosity`, 0.38 to 0.22 with
`wavespeed`): behind the shock the density stays about 10% below 16 near the walls (wall
heating), and `entropy-viscosity` leaves a checkerboard in the shocked gas.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]`, `[128, 128]` |
| `mesh.lengths` | `[1, 1]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.boundaries.x-low` | `slip-wall` |
| `mesh.boundaries.y-low` | `slip-wall` |
| `mesh.boundaries.default` | `slip-wall` (default) |
| `mesh.boundaries.x-high.type` | `inflow` |
| `mesh.boundaries.x-high.moving` | `true` |
| `mesh.boundaries.y-high.type` | `inflow` |
| `mesh.boundaries.y-high.moving` | `true` |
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
| `model.metric_brackets[0].coefficient.type` | swept: `entropy-viscosity`, `wavespeed` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | `energy` (default, only where it applies) |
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

![Noh's implosion (moving exact inflow)](euler-noh-solution-1.png)

Final rho, p (t = 0.6); the exact rho and the error (run minus exact).

## Results

![Noh's implosion (moving exact inflow)](euler-noh.png)


**type=entropy-viscosity**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 2.336e-01 | – | 1.357e-02 | – | 5.609e-02 | – |
| 64 | 1.599e-01 | 0.55 | 8.778e-03 | 0.63 | 4.072e-02 | 0.46 |
| 128 | 1.402e-01 | 0.19 | 7.224e-03 | 0.28 | 4.008e-02 | 0.02 |

**type=wavespeed**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 32 | 3.817e-01 | – | 3.391e-02 | – | 1.345e-01 | – |
| 64 | 2.970e-01 | 0.36 | 2.073e-02 | 0.71 | 9.433e-02 | 0.51 |
| 128 | 2.197e-01 | 0.43 | 1.335e-02 | 0.63 | 6.773e-02 | 0.48 |

Data: [euler-noh.csv](euler-noh.csv); sweep spec `workflows/verification/euler-noh.yaml`.
