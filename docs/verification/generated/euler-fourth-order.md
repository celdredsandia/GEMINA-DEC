# Lie–Poisson compressible Euler: shock problems with the fourth-order bracket

The [fourth-order bracket](../../user-guide/models.md) next to the `wavespeed` viscosity limited by
Jameson's switch or by the second-difference sensor, against the same viscosity alone. Centered transport with
Gibbs–Duhem face means, `ssprk3`, cfl 0.3, 100 to 400 cells. Values are L1 errors.

Next to Jameson's switch the bracket removes much of the oscillation behind the shocks. At 400 cells
the density error falls by 16% on Sod's and 14% on Lax's problem, and the velocity error by 22% and
31%. On the slow shock the density error is 4 times smaller, as small as with the second-difference sensor.
On Shu–Osher the velocity and pressure errors fall by 15% and 19%, but the density error only by 2%.
The Titarev–Toro wave is only a few cells long at 400 cells. There the bracket damps it and the density
error rises from 0.13 to 0.23: it is a filter for waves near the grid scale and cannot tell this one from noise.
Next to the second-difference sensor, which adds more viscosity in smooth regions, it changes
little (the Shu–Osher density error rises by 7% at 400 cells).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[100]`, `[200]`, `[400]` |
| `mesh.lengths` | swept: `[10]`, `[1]` |
| `mesh.origin` | swept: `[-5]`, `[0]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.layout` | `[uniform-primal]` (default) |
| `mesh.boundaries.x-low` | `inflow` (only where it applies) |
| `mesh.boundaries.x-high` | `transmissive` (only where it applies) |
| `mesh.boundaries.default` | swept: `slip-wall`, `transmissive` |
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
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].point_jacobians` | `cached` (default) |
| `model.metric_brackets[0].stress` | `symmetric` (default) |
| `model.metric_brackets[0].target` | `diffusion` (default) |
| `model.metric_brackets[0].convex_limiter` | `false` (default) |
| `model.metric_brackets[0].low_order_substeps` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | `wavespeed` |
| `model.metric_brackets[0].coefficient.limiter` | swept: `jameson`, `second-difference` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.face` | `mean` (default) |
| `model.metric_brackets[0].coefficient.switch_scale` | `4` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.limiter_variable` | `pressure` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.speed` | `absolute` (default) |
| `model.metric_brackets[0].coefficient.derivatives` | `exact` (default) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | `1.4` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | swept: `piecewise`, `riemann` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `1.8`, `5`, `0.2`, `0.14`, `2` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.ssprk3.close_energy` | `none` (default) |
| `model.metric_brackets[1].type` | `fourth-order-regularization` (only where it applies) |
| `model.metric_brackets[1].point_jacobians` | `cached` (default, only where it applies) |
| `model.metric_brackets[1].strength` | `0.0625` (default, only where it applies) |
| `model.metric_brackets[1].limiter` | `relaxed` (default, only where it applies) |

## Solutions

![shock problems with the fourth-order bracket](euler-fourth-order-solution-1.png)

**shu-osher**: final rho, u, p, s (t = 1.8), every resolution; black: exact or reference solution.

![shock problems with the fourth-order bracket](euler-fourth-order-solution-2.png)

**titarev-toro**: final rho, u, p, s (t = 5), every resolution; black: exact or reference solution.

![shock problems with the fourth-order bracket](euler-fourth-order-solution-3.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact or reference solution.

![shock problems with the fourth-order bracket](euler-fourth-order-solution-4.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact or reference solution.

![shock problems with the fourth-order bracket](euler-fourth-order-solution-5.png)

**slow-shock**: final rho, u, p, s (t = 2), every resolution; black: exact or reference solution.

## Results

**`riemann:rho` at cells = 400** (score: geometric mean of the error over the best error of each column, over shu-osher, titarev-toro, sod, lax, slow-shock; bold: the best of a column)

| metric_brackets | score | shu-osher | titarev-toro | sod | lax | slow-shock |
|---|---|---|---|---|---|---|
| viscous-regularization wavespeed jameson+fourth-order-regularization | 1.13 | **7.221e-01** | 2.324e-01 | **3.072e-03** | **1.071e-02** | **5.035e-03** |
| viscous-regularization wavespeed jameson | 1.44 | 7.327e-01 | **1.256e-01** | 3.644e-03 | 1.255e-02 | 2.190e-02 |
| viscous-regularization wavespeed second-difference | 1.65 | 9.613e-01 | 2.201e-01 | 5.863e-03 | 2.698e-02 | 5.522e-03 |
| viscous-regularization wavespeed second-difference+fourth-order-regularization | 1.68 | 1.029e+00 | 2.203e-01 | 5.895e-03 | 2.695e-02 | 5.526e-03 |

**`riemann:u` at cells = 400** (score: geometric mean of the error over the best error of each column, over shu-osher, titarev-toro, sod, lax, slow-shock; bold: the best of a column)

| metric_brackets | score | shu-osher | titarev-toro | sod | lax | slow-shock |
|---|---|---|---|---|---|---|
| viscous-regularization wavespeed jameson+fourth-order-regularization | 1.19 | **1.099e-01** | 1.168e-01 | **4.784e-03** | 8.250e-03 | **4.766e-03** |
| viscous-regularization wavespeed second-difference | 1.31 | 2.577e-01 | 5.111e-02 | 5.165e-03 | 8.085e-03 | 7.172e-03 |
| viscous-regularization wavespeed second-difference+fourth-order-regularization | 1.32 | 2.733e-01 | **5.099e-02** | 5.172e-03 | **7.994e-03** | 7.109e-03 |
| viscous-regularization wavespeed jameson | 1.58 | 1.293e-01 | 8.414e-02 | 6.106e-03 | 1.199e-02 | 1.258e-02 |

**`riemann:p` at cells = 400** (score: geometric mean of the error over the best error of each column, over shu-osher, titarev-toro, sod, lax, slow-shock; bold: the best of a column)

| metric_brackets | score | shu-osher | titarev-toro | sod | lax | slow-shock |
|---|---|---|---|---|---|---|
| viscous-regularization wavespeed jameson+fourth-order-regularization | 1.23 | **6.396e-01** | 1.888e-01 | **2.194e-03** | 1.197e-02 | 1.606e-02 |
| viscous-regularization wavespeed second-difference | 1.23 | 1.589e+00 | 9.450e-02 | 2.508e-03 | 9.382e-03 | 1.491e-02 |
| viscous-regularization wavespeed second-difference+fourth-order-regularization | 1.25 | 1.731e+00 | **9.419e-02** | 2.516e-03 | **9.322e-03** | **1.488e-02** |
| viscous-regularization wavespeed jameson | 1.51 | 7.878e-01 | 1.472e-01 | 2.627e-03 | 1.839e-02 | 2.567e-02 |

**`riemann:rho` at cells = 200** (score: geometric mean of the error over the best error of each column, over shu-osher, titarev-toro, sod, lax, slow-shock; bold: the best of a column)

| metric_brackets | score | shu-osher | titarev-toro | sod | lax | slow-shock |
|---|---|---|---|---|---|---|
| viscous-regularization wavespeed jameson+fourth-order-regularization | 1.02 | **8.334e-01** | 2.007e-01 | **5.588e-03** | **1.793e-02** | **1.045e-02** |
| viscous-regularization wavespeed jameson | 1.33 | 8.590e-01 | 2.048e-01 | 6.207e-03 | 1.984e-02 | 3.072e-02 |
| viscous-regularization wavespeed second-difference | 1.45 | 1.283e+00 | **1.834e-01** | 9.362e-03 | 3.844e-02 | 1.227e-02 |
| viscous-regularization wavespeed second-difference+fourth-order-regularization | 1.47 | 1.317e+00 | 1.836e-01 | 9.446e-03 | 3.838e-02 | 1.235e-02 |

**`riemann:rho` at cells = 100** (score: geometric mean of the error over the best error of each column, over shu-osher, titarev-toro, sod, lax, slow-shock; bold: the best of a column)

| metric_brackets | score | shu-osher | titarev-toro | sod | lax | slow-shock |
|---|---|---|---|---|---|---|
| viscous-regularization wavespeed jameson+fourth-order-regularization | 1.09 | 9.534e-01 | 1.355e-01 | **9.763e-03** | **2.681e-02** | **2.205e-02** |
| viscous-regularization wavespeed second-difference | 1.39 | 1.340e+00 | 9.017e-02 | 1.450e-02 | 5.341e-02 | 2.688e-02 |
| viscous-regularization wavespeed second-difference+fourth-order-regularization | 1.39 | 1.355e+00 | **8.992e-02** | 1.472e-02 | 5.264e-02 | 2.687e-02 |
| viscous-regularization wavespeed jameson | 1.59 | **9.379e-01** | 2.039e-01 | 1.040e-02 | 2.866e-02 | 8.590e-02 |

Data: [euler-fourth-order.csv](euler-fourth-order.csv); sweep spec `workflows/verification/euler-fourth-order.yaml`.
