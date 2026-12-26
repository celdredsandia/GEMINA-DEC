# Lie–Poisson compressible Euler: the fourth-order bracket on a vortex at rest and in motion

The isentropic vortex to t = 10 with centered transport, at rest and carried once across the periodic box,
without a metric bracket and with the fourth-order one. The exact flow is smooth and keeps its
entropy (0 here), so everything the bracket does is an error, and `entropy` is what it produced.

The bracket produces the same entropy at rest and in motion within 2%, since its rate does not
depend on the frame. The errors differ between the frames because of the transport, whose
dispersion error dominates in motion. There the bracket changes the errors little; at rest it makes them
three times larger at 64 cells. The entropy falls 7 times from 32 to 64 cells, about third order.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | `[10, 10]` |
| `mesh.origin` | `[-5, -5]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.layout` | `[uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].face_means` | `gibbs-duhem` |
| `model.poisson_brackets[0].point_jacobians` | `cached` (default) |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.stencil` | `pencil` (default) |
| `model.poisson_brackets[0].transport.geometric_carrier` | `false` (default) |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.bound` | `none` (default) |
| `model.poisson_brackets[0].transport.bound_kappa` | `2` (default) |
| `model.poisson_brackets[0].transport.ratio_bounds` | `local` (default) |
| `model.poisson_brackets[0].transport.ratio_neighbourhood` | `axis` (default) |
| `model.poisson_brackets[0].transport.ratio_band` | `1` (default) |
| `model.poisson_brackets[0].transport.ratio_relaxation` | `0.5` (default) |
| `model.metric_brackets` | `[]` (only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `isentropic-vortex` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.4` |
| `timestepping.final_time` | `10` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default) |
| `model.metric_brackets[0].type` | `fourth-order-regularization` (only where it applies) |
| `model.metric_brackets[0].point_jacobians` | `cached` (default, only where it applies) |
| `model.metric_brackets[0].strength` | `0.0625` (default, only where it applies) |
| `model.metric_brackets[0].limiter` | `relaxed` (default, only where it applies) |

## Solutions

![the fourth-order bracket on a vortex at rest and in motion](euler-fourth-order-vortex-solution-1.png)

Final rho (t = 10); the exact rho and the error (run minus exact).

## Results

![the fourth-order bracket on a vortex at rest and in motion](euler-fourth-order-vortex.png)


**rest, metric_brackets=none**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order | `entropy` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 1.000e-01 | – | 2.642e-01 | – | 1.357e-01 | – | -2.000e-31 | – |
| 64 | 2.343e-02 | 2.09 | 6.364e-02 | 2.05 | 3.175e-02 | 2.10 | -7.374e-32 | – |

**rest, metric_brackets=fourth-order-regularization**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order | `entropy` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 3.846e-01 | – | 7.994e-01 | – | 5.365e-01 | – | 3.613e-01 | – |
| 64 | 6.558e-02 | 2.55 | 1.565e-01 | 2.35 | 9.127e-02 | 2.56 | 5.335e-02 | 2.76 |

**moving, metric_brackets=none**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order | `entropy` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 1.125e+00 | – | 4.037e+00 | – | 1.464e+00 | – | 3.303e-30 | – |
| 64 | 2.779e-01 | 2.02 | 1.016e+00 | 1.99 | 3.594e-01 | 2.03 | -5.035e-30 | – |

**moving, metric_brackets=fourth-order-regularization**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order | `entropy` | order |
|---|---|---|---|---|---|---|---|---|
| 32 | 9.905e-01 | – | 3.571e+00 | – | 1.283e+00 | – | 3.668e-01 | – |
| 64 | 2.743e-01 | 1.85 | 9.907e-01 | 1.85 | 3.548e-01 | 1.85 | 5.365e-02 | 2.77 |

Data: [euler-fourth-order-vortex.csv](euler-fourth-order-vortex.csv); sweep spec `workflows/verification/euler-fourth-order-vortex.yaml`.
