# Lie–Poisson compressible Euler: 1D Riemann problems, WENO5 upwind switch width

WENO5 transport with the sign upwind switch and with the tanh switch at widths 0.01, 0.03, 0.1, 0.3 and 1 (velocity
units), for five viscous regularizations from the [WENO5 viscosity comparison](euler-riemann-viscosity-weno5.md):
plain `wavespeed`, `wavespeed` with per-channel van Leer, `wavespeed` with Jameson's pressure switch, entropy viscosity
with the energy residual, and entropy viscosity with the larger of the energy and entropy-function residuals and the
compression switch; eleven 1D Riemann problems at 20 to 400 cells, transmissive ends, cfl 0.3. The figures show
density, velocity, pressure and specific entropy at 100 cells for per-channel van Leer and for entropy viscosity with
the energy residual, one line per switch.

- The switch width hardly matters. From 0.01 to 0.3 the density scores change by at most 2% (single errors by up to
  9%, modified Sod with entropy viscosity), and the errors at 0.01 and 0.03 agree to three or four digits: the tanh switch differs from the sign switch only where |u| is below the
  width, which in these problems is a few cells around stagnation points. Width 1, which blends the upwind and
  downwind stencils over most of Sod's flow (|u| <= 0.93), changes the errors by up to 8% either way (entropy
  viscosity on Sod: 2.26e-3 against 2.42e-3 at width 0.01; slow shock with plain `wavespeed`: 0.29 against 0.28).
- Any tanh width beats the sign switch slightly with entropy viscosity: the density error of the double rarefaction
  (Toro test 2, whose centre is a stagnation point) is 3.60e-3 against 3.74e-3, and the velocity scores at 50 and 100
  cells improve by 5 to 15% (compression-switch combination at 50 cells: 1.07 against 1.24). With `wavespeed` the
  sign and tanh switches agree to 0.4%.
- The ranking of the regularizations is the same for every switch: entropy viscosity with the compression switch and
  `wavespeed` with Jameson's switch lead (density scores 1.1 to 1.2 at 400 cells), entropy viscosity with the energy
  residual follows (1.2 to 1.3), per-channel van Leer scores 1.8 and plain `wavespeed` 5.8.
- The slow shock's failures do not depend on the switch: the same 7 of its 25 runs finish for the sign switch and
  every width up to 0.3 (6 at width 1), none at 50 cells, against 22 of 25 for these regularizations with centered
  transport. Toro test 5 fails in the same 5 of 25 runs for every switch (none with centered transport). The cause lies in the WENO5 reconstruction or
  its interplay with the viscosity, not in the switch.
- Toro tests 3 and 4, the stationary contact and LeBlanc's tube fail for every switch, as before.


These pages come from the earlier Guermond–Popov channels (mass, momentum and entropy, with per-channel
indicators); the sweep spec now uses the Abgrall–Busto–Dumbser bracket (density indicators in place of the
per-channel ones), so a new run will differ. [euler-riemann-weno-bounds](euler-riemann-weno-bounds.md) compares
WENO transport with the new bracket.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `1` |
| `mesh.cells` | swept: `[20]`, `[50]`, `[100]`, `[200]`, `[400]` |
| `mesh.lengths` | swept: `[1]`, `[9]` |
| `mesh.origin` | `[0]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.boundaries.default` | `transmissive` |
| `model.poisson_brackets[0].type` | `lie-poisson` |
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default, only where it applies) |
| `model.poisson_brackets[0].density` | `""` (default, only where it applies) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` |
| `model.poisson_brackets[0].transport.upwind_switch` | swept: `sign`, `tanh` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default, only where it applies) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default, only where it applies) |
| `model.poisson_brackets[0].transport.switch_width` | swept: `0.01`, `0.03`, `0.1`, `0.3`, `1` |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `velocity-jump` (default, only where it applies) |
| `model.metric_brackets[0].mass` | `1` (default, only where it applies) |
| `model.metric_brackets[0].momentum` | `1` (default, only where it applies) |
| `model.metric_brackets[0].entropy` | `1` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.type` | swept: `wavespeed`, `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.face` | `mean` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.limiter` | swept: `none`, `van-leer`, `jameson`, `compression` |
| `model.metric_brackets[0].coefficient.limiter_variable` | swept: `channel`, `pressure` |
| `model.metric_brackets[0].coefficient.switch_scale` | `4` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | swept: `energy`, `[energy, entropy-function]` |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.compression_threshold` | `0.01` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | swept: `1.4`, `1.66667` |
| `model.hamiltonian.gas_constant` | `1` (default, only where it applies) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default, only where it applies) |
| `initial-conditions.name` | `riemann` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.14`, `6`, `0.2`, `2`, `0.012`, `0.25`, `0.15`, `0.035` |

## Solutions

![1D Riemann problems, WENO5 upwind switch width](euler-riemann-switch-width-solution-1.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, WENO5 upwind switch width](euler-riemann-switch-width-solution-2.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, WENO5 upwind switch width](euler-riemann-switch-width-solution-3.png)

**toro-2**: final rho, u, p, s (t = 0.15), every resolution; black: exact solution.

No solution figure for slow-shock: every run failed.

![1D Riemann problems, WENO5 upwind switch width](euler-riemann-switch-width-solution-4.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, WENO5 upwind switch width](euler-riemann-switch-width-solution-5.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, WENO5 upwind switch width](euler-riemann-switch-width-solution-6.png)

**toro-2**: final rho, u, p, s (t = 0.15), every resolution; black: exact solution.

No solution figure for slow-shock: every run failed.

## Results

**`riemann:rho` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2, toro-5; bold: the best of a column)

| coefficient | transport | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.3 | 1.10 | 9.693e-03 | failed | 4.050e-03 | 7.610e-01 | 2.058e-03 | failed | 2.081e-03 | 3.030e-03 | failed | failed | **1.811e+00** |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.1 | 1.11 | 9.979e-03 | failed | 4.362e-03 | 7.649e-01 | 2.003e-03 | failed | 2.030e-03 | 3.030e-03 | failed | failed | 1.812e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.01 | 1.11 | 1.001e-02 | failed | 4.386e-03 | 7.649e-01 | **2.000e-03** | failed | **2.029e-03** | 3.029e-03 | failed | failed | 1.811e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.03 | 1.11 | 1.000e-02 | failed | 4.385e-03 | 7.649e-01 | 2.001e-03 | failed | 2.030e-03 | 3.032e-03 | failed | failed | 1.812e+00 |
| wavespeed mean jameson pressure | weno5 tanh 1 | 1.11 | 8.438e-03 | failed | **3.066e-03** | failed | 2.333e-03 | failed | 2.405e-03 | 3.743e-03 | failed | failed | 1.835e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 sign | 1.12 | 1.001e-02 | failed | 4.386e-03 | 7.649e-01 | 2.128e-03 | failed | 2.143e-03 | **2.977e-03** | failed | failed | 1.812e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.01 | 1.13 | **7.945e-03** | failed | 3.404e-03 | failed | 2.391e-03 | failed | 2.467e-03 | 3.731e-03 | failed | failed | 1.832e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.03 | 1.13 | 7.946e-03 | failed | 3.403e-03 | failed | 2.392e-03 | failed | 2.468e-03 | 3.731e-03 | failed | failed | 1.832e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.1 | 1.13 | 7.961e-03 | failed | 3.390e-03 | failed | 2.401e-03 | failed | 2.480e-03 | 3.731e-03 | failed | failed | 1.833e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 1 | 1.13 | 1.013e-02 | failed | 4.611e-03 | 7.888e-01 | 2.024e-03 | failed | 2.095e-03 | 3.094e-03 | failed | failed | 1.815e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.3 | 1.13 | 8.164e-03 | failed | 3.174e-03 | failed | 2.475e-03 | failed | 2.569e-03 | 3.731e-03 | failed | failed | 1.832e+00 |
| wavespeed mean jameson pressure | weno5 sign | 1.14 | 7.945e-03 | failed | 3.404e-03 | failed | 2.411e-03 | failed | 2.486e-03 | 3.864e-03 | failed | failed | 1.832e+00 |
| entropy-viscosity energy | weno5 tanh 1 | 1.19 | 1.072e-02 | failed | 3.994e-03 | failed | 2.259e-03 | failed | 2.298e-03 | 3.593e-03 | failed | failed | 1.941e+00 |
| entropy-viscosity energy | weno5 tanh 0.3 | 1.22 | 1.026e-02 | failed | 3.596e-03 | failed | 2.557e-03 | failed | 2.649e-03 | 3.597e-03 | failed | failed | 1.934e+00 |
| entropy-viscosity energy | weno5 tanh 0.01 | 1.22 | 1.063e-02 | failed | 3.963e-03 | failed | 2.423e-03 | failed | 2.491e-03 | 3.596e-03 | failed | failed | 1.933e+00 |
| entropy-viscosity energy | weno5 tanh 0.03 | 1.22 | 1.063e-02 | failed | 3.962e-03 | failed | 2.424e-03 | failed | 2.492e-03 | 3.596e-03 | failed | failed | 1.933e+00 |
| entropy-viscosity energy | weno5 tanh 0.1 | 1.22 | 1.061e-02 | failed | 3.941e-03 | failed | 2.438e-03 | failed | 2.510e-03 | 3.596e-03 | failed | failed | 1.934e+00 |
| entropy-viscosity energy | weno5 sign | 1.24 | 1.063e-02 | failed | 3.963e-03 | failed | 2.500e-03 | failed | 2.572e-03 | 3.738e-03 | failed | failed | 1.933e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.3 | 1.68 | 1.482e-02 | failed | 5.456e-03 | 8.213e-01 | 3.452e-03 | failed | 3.625e-03 | 5.146e-03 | failed | failed | 2.287e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.1 | 1.69 | 1.495e-02 | failed | 5.567e-03 | 8.197e-01 | 3.476e-03 | failed | 3.668e-03 | 5.146e-03 | failed | failed | 2.284e+00 |
| wavespeed mean van-leer channel | weno5 sign | 1.69 | 1.496e-02 | failed | 5.578e-03 | 8.197e-01 | 3.475e-03 | failed | 3.666e-03 | 5.138e-03 | failed | failed | 2.284e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.03 | 1.69 | 1.496e-02 | failed | 5.578e-03 | 8.197e-01 | 3.479e-03 | failed | 3.674e-03 | 5.146e-03 | failed | failed | 2.284e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.01 | 1.69 | 1.496e-02 | failed | 5.578e-03 | 8.197e-01 | 3.479e-03 | failed | 3.674e-03 | 5.146e-03 | failed | failed | 2.284e+00 |
| wavespeed mean van-leer channel | weno5 tanh 1 | 1.70 | 1.474e-02 | failed | 5.499e-03 | 8.806e-01 | 3.523e-03 | failed | 3.749e-03 | 5.151e-03 | failed | failed | 2.297e+00 |
| wavespeed mean | weno5 sign | 4.34 | 4.105e-02 | failed | 1.710e-02 | 2.778e-01 | 1.178e-02 | failed | 1.298e-02 | 1.762e-02 | failed | failed | 1.887e+00 |
| wavespeed mean | weno5 tanh 0.3 | 4.34 | 4.102e-02 | failed | 1.708e-02 | 2.784e-01 | 1.178e-02 | failed | 1.299e-02 | 1.769e-02 | failed | failed | 1.889e+00 |
| wavespeed mean | weno5 tanh 0.1 | 4.35 | 4.105e-02 | failed | 1.710e-02 | 2.778e-01 | 1.178e-02 | failed | 1.300e-02 | 1.769e-02 | failed | failed | 1.888e+00 |
| wavespeed mean | weno5 tanh 0.01 | 4.35 | 4.105e-02 | failed | 1.710e-02 | 2.778e-01 | 1.179e-02 | failed | 1.300e-02 | 1.769e-02 | failed | failed | 1.888e+00 |
| wavespeed mean | weno5 tanh 0.03 | 4.35 | 4.105e-02 | failed | 1.710e-02 | 2.778e-01 | 1.179e-02 | failed | 1.300e-02 | 1.769e-02 | failed | failed | 1.888e+00 |
| wavespeed mean | weno5 tanh 1 | 4.35 | 4.104e-02 | failed | 1.714e-02 | 2.904e-01 | 1.182e-02 | failed | 1.307e-02 | 1.766e-02 | failed | failed | 1.895e+00 |

**`riemann:u` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2, toro-5; bold: the best of a column)

| coefficient | transport | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed mean jameson pressure | weno5 tanh 1 | 1.41 | 1.881e-02 | failed | **4.979e-03** | failed | 4.921e-03 | failed | 5.133e-03 | 1.978e-02 | failed | failed | 2.505e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.3 | 1.43 | 2.588e-02 | failed | 8.797e-03 | 9.850e-01 | 4.472e-03 | failed | 4.443e-03 | 1.263e-02 | failed | failed | 2.303e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.1 | 1.43 | 2.680e-02 | failed | 9.967e-03 | 9.891e-01 | 4.150e-03 | failed | 4.103e-03 | 1.260e-02 | failed | failed | 2.301e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.01 | 1.44 | 2.688e-02 | failed | 1.007e-02 | 9.891e-01 | 4.122e-03 | failed | 4.077e-03 | 1.266e-02 | failed | failed | 2.296e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.03 | 1.44 | 2.688e-02 | failed | 1.006e-02 | 9.891e-01 | 4.124e-03 | failed | 4.080e-03 | 1.265e-02 | failed | failed | 2.299e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 1 | 1.47 | 2.739e-02 | failed | 1.105e-02 | 1.012e+00 | **3.990e-03** | failed | **4.019e-03** | 1.344e-02 | failed | failed | 2.299e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 sign | 1.50 | 2.688e-02 | failed | 1.007e-02 | 9.891e-01 | 4.807e-03 | failed | 4.737e-03 | **1.195e-02** | failed | failed | 2.298e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.01 | 1.50 | 1.857e-02 | failed | 5.949e-03 | failed | 5.437e-03 | failed | 5.706e-03 | 1.996e-02 | failed | failed | 2.501e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.03 | 1.50 | 1.857e-02 | failed | 5.946e-03 | failed | 5.441e-03 | failed | 5.712e-03 | 1.996e-02 | failed | failed | 2.502e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.1 | 1.50 | **1.856e-02** | failed | 5.891e-03 | failed | 5.515e-03 | failed | 5.809e-03 | 1.996e-02 | failed | failed | 2.503e+00 |
| wavespeed mean jameson pressure | weno5 sign | 1.51 | 1.857e-02 | failed | 5.949e-03 | failed | 5.565e-03 | failed | 5.847e-03 | 2.004e-02 | failed | failed | 2.502e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.3 | 1.52 | 1.879e-02 | failed | 5.286e-03 | failed | 5.968e-03 | failed | 6.385e-03 | 1.996e-02 | failed | failed | 2.501e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.3 | 1.61 | 2.108e-02 | failed | 9.123e-03 | 6.287e-01 | 5.694e-03 | failed | 5.772e-03 | 2.666e-02 | failed | failed | 1.554e+00 |
| wavespeed mean van-leer channel | weno5 tanh 1 | 1.62 | 2.091e-02 | failed | 9.310e-03 | 6.975e-01 | 5.732e-03 | failed | 5.976e-03 | 2.656e-02 | failed | failed | 1.562e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.1 | 1.63 | 2.152e-02 | failed | 9.642e-03 | 6.278e-01 | 5.726e-03 | failed | 5.863e-03 | 2.666e-02 | failed | failed | 1.554e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.03 | 1.64 | 2.157e-02 | failed | 9.694e-03 | 6.278e-01 | 5.720e-03 | failed | 5.867e-03 | 2.666e-02 | failed | failed | 1.552e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.01 | 1.64 | 2.157e-02 | failed | 9.696e-03 | 6.278e-01 | 5.720e-03 | failed | 5.867e-03 | 2.666e-02 | failed | failed | 1.553e+00 |
| entropy-viscosity energy | weno5 tanh 1 | 1.64 | 2.595e-02 | failed | 8.952e-03 | failed | 4.427e-03 | failed | 4.385e-03 | 2.751e-02 | failed | failed | 2.373e+00 |
| wavespeed mean van-leer channel | weno5 sign | 1.64 | 2.157e-02 | failed | 9.695e-03 | 6.278e-01 | 5.759e-03 | failed | 5.891e-03 | 2.699e-02 | failed | failed | 1.553e+00 |
| entropy-viscosity energy | weno5 tanh 0.01 | 1.75 | 2.534e-02 | failed | 8.444e-03 | failed | 5.518e-03 | failed | 5.726e-03 | 2.756e-02 | failed | failed | 2.360e+00 |
| entropy-viscosity energy | weno5 tanh 0.03 | 1.75 | 2.533e-02 | failed | 8.439e-03 | failed | 5.523e-03 | failed | 5.733e-03 | 2.756e-02 | failed | failed | 2.360e+00 |
| entropy-viscosity energy | weno5 tanh 0.1 | 1.76 | 2.525e-02 | failed | 8.355e-03 | failed | 5.613e-03 | failed | 5.842e-03 | 2.756e-02 | failed | failed | 2.361e+00 |
| entropy-viscosity energy | weno5 tanh 0.3 | 1.78 | 2.424e-02 | failed | 7.136e-03 | failed | 6.352e-03 | failed | 6.762e-03 | 2.756e-02 | failed | failed | 2.362e+00 |
| entropy-viscosity energy | weno5 sign | 1.81 | 2.534e-02 | failed | 8.444e-03 | failed | 5.952e-03 | failed | 6.166e-03 | 2.900e-02 | failed | failed | 2.361e+00 |
| wavespeed mean | weno5 tanh 0.3 | 3.37 | 4.614e-02 | failed | 3.166e-02 | 2.086e-01 | 1.824e-02 | failed | 2.027e-02 | 4.820e-02 | failed | failed | 8.558e-01 |
| wavespeed mean | weno5 sign | 3.37 | 4.626e-02 | failed | 3.180e-02 | 2.079e-01 | 1.824e-02 | failed | 2.027e-02 | 4.803e-02 | failed | failed | 8.547e-01 |
| wavespeed mean | weno5 tanh 0.1 | 3.38 | 4.624e-02 | failed | 3.177e-02 | 2.079e-01 | 1.826e-02 | failed | 2.031e-02 | 4.820e-02 | failed | failed | 8.551e-01 |
| wavespeed mean | weno5 tanh 0.01 | 3.38 | 4.626e-02 | failed | 3.180e-02 | 2.079e-01 | 1.827e-02 | failed | 2.033e-02 | 4.820e-02 | failed | failed | **8.545e-01** |
| wavespeed mean | weno5 tanh 0.03 | 3.38 | 4.626e-02 | failed | 3.180e-02 | 2.079e-01 | 1.827e-02 | failed | 2.033e-02 | 4.820e-02 | failed | failed | 8.552e-01 |
| wavespeed mean | weno5 tanh 1 | 3.40 | 4.626e-02 | failed | 3.199e-02 | 2.233e-01 | 1.840e-02 | failed | 2.060e-02 | 4.814e-02 | failed | failed | 8.611e-01 |

**`riemann:rho` at cells = 100** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | transport | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity energy+entropy-function compression | weno5 tanh 1 | 1.07 | 3.427e-02 | failed | 1.037e-02 | failed | **7.037e-03** | failed | **7.307e-03** | 1.150e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.01 | 1.08 | 3.424e-02 | failed | 1.027e-02 | failed | 7.226e-03 | failed | 7.626e-03 | 1.134e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.03 | 1.08 | 3.424e-02 | failed | 1.027e-02 | failed | 7.228e-03 | failed | 7.628e-03 | 1.134e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.1 | 1.08 | 3.426e-02 | failed | 1.026e-02 | failed | 7.234e-03 | failed | 7.644e-03 | 1.134e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.3 | 1.08 | 3.463e-02 | failed | 1.012e-02 | failed | 7.247e-03 | failed | 7.724e-03 | 1.134e-02 | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 tanh 1 | 1.08 | 3.218e-02 | failed | **9.394e-03** | failed | 8.302e-03 | failed | 8.414e-03 | **1.061e-02** | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 tanh 0.01 | 1.08 | 3.125e-02 | failed | 9.516e-03 | failed | 8.272e-03 | failed | 8.573e-03 | 1.063e-02 | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 tanh 0.03 | 1.08 | 3.125e-02 | failed | 9.516e-03 | failed | 8.273e-03 | failed | 8.574e-03 | 1.063e-02 | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 tanh 0.1 | 1.08 | 3.127e-02 | failed | 9.514e-03 | failed | 8.273e-03 | failed | 8.593e-03 | 1.063e-02 | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 tanh 0.3 | 1.09 | 3.184e-02 | failed | 9.474e-03 | failed | 8.291e-03 | failed | 8.675e-03 | 1.063e-02 | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 sign | 1.09 | 3.125e-02 | failed | 9.516e-03 | failed | 8.289e-03 | failed | 8.657e-03 | 1.102e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 sign | 1.09 | 3.424e-02 | failed | 1.027e-02 | failed | 7.623e-03 | failed | 8.125e-03 | 1.087e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 1 | 1.10 | **2.966e-02** | failed | 9.660e-03 | failed | 8.153e-03 | failed | 8.425e-03 | 1.247e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.01 | 1.11 | 2.974e-02 | failed | 9.654e-03 | failed | 8.313e-03 | failed | 8.713e-03 | 1.253e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.03 | 1.11 | 2.974e-02 | failed | 9.654e-03 | failed | 8.313e-03 | failed | 8.714e-03 | 1.253e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.1 | 1.11 | 2.976e-02 | failed | 9.650e-03 | failed | 8.328e-03 | failed | 8.730e-03 | 1.253e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.3 | 1.13 | 3.060e-02 | failed | 9.562e-03 | failed | 8.435e-03 | failed | 8.885e-03 | 1.253e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 sign | 1.13 | 2.974e-02 | failed | 9.654e-03 | failed | 8.640e-03 | failed | 9.029e-03 | 1.273e-02 | failed | failed | failed |
| wavespeed mean van-leer channel | weno5 tanh 0.01 | 1.50 | 3.921e-02 | failed | 1.350e-02 | failed | 1.110e-02 | failed | 1.149e-02 | 1.717e-02 | failed | failed | 3.139e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.03 | 1.50 | 3.921e-02 | failed | 1.350e-02 | failed | 1.110e-02 | failed | 1.149e-02 | 1.717e-02 | failed | failed | 3.140e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.1 | 1.50 | 3.923e-02 | failed | 1.350e-02 | failed | 1.110e-02 | failed | 1.150e-02 | 1.717e-02 | failed | failed | 3.143e+00 |
| wavespeed mean van-leer channel | weno5 sign | 1.50 | 3.921e-02 | failed | 1.350e-02 | failed | 1.110e-02 | failed | 1.152e-02 | 1.720e-02 | failed | failed | 3.139e+00 |
| wavespeed mean van-leer channel | weno5 tanh 1 | 1.51 | 4.007e-02 | failed | 1.351e-02 | failed | 1.109e-02 | failed | 1.144e-02 | 1.713e-02 | failed | failed | 3.161e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.3 | 1.51 | 3.966e-02 | failed | 1.347e-02 | failed | 1.112e-02 | failed | 1.154e-02 | 1.717e-02 | failed | failed | 3.141e+00 |
| wavespeed mean | weno5 sign | 3.63 | 8.276e-02 | failed | 2.955e-02 | 9.644e-01 | 2.637e-02 | failed | 2.917e-02 | 5.068e-02 | failed | failed | 2.963e+00 |
| wavespeed mean | weno5 tanh 0.01 | 3.63 | 8.276e-02 | failed | 2.955e-02 | 9.644e-01 | 2.635e-02 | failed | 2.916e-02 | 5.084e-02 | failed | failed | 2.968e+00 |
| wavespeed mean | weno5 tanh 0.03 | 3.63 | 8.276e-02 | failed | 2.955e-02 | 9.644e-01 | 2.635e-02 | failed | 2.916e-02 | 5.084e-02 | failed | failed | 2.965e+00 |
| wavespeed mean | weno5 tanh 0.1 | 3.63 | 8.278e-02 | failed | 2.955e-02 | 9.644e-01 | 2.635e-02 | failed | 2.916e-02 | 5.084e-02 | failed | failed | 2.965e+00 |
| wavespeed mean | weno5 tanh 1 | 3.63 | 8.299e-02 | failed | 2.956e-02 | 9.350e-01 | 2.634e-02 | failed | 2.917e-02 | 5.077e-02 | failed | failed | 2.970e+00 |
| wavespeed mean | weno5 tanh 0.3 | 3.63 | 8.305e-02 | failed | 2.953e-02 | 9.618e-01 | 2.635e-02 | failed | 2.915e-02 | 5.084e-02 | failed | failed | 2.967e+00 |

**`riemann:rho` at cells = 50** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | transport | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed mean jameson pressure | weno5 tanh 0.01 | 1.06 | 5.421e-02 | failed | 1.563e-02 | failed | 1.478e-02 | failed | 1.579e-02 | 1.941e-02 | failed | failed | 3.650e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.03 | 1.06 | 5.421e-02 | failed | 1.563e-02 | failed | 1.478e-02 | failed | 1.579e-02 | 1.941e-02 | failed | failed | 3.652e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.1 | 1.06 | 5.423e-02 | failed | 1.563e-02 | failed | 1.481e-02 | failed | 1.578e-02 | 1.941e-02 | failed | failed | 3.651e+00 |
| wavespeed mean jameson pressure | weno5 tanh 1 | 1.06 | 5.559e-02 | failed | **1.547e-02** | failed | 1.455e-02 | failed | 1.591e-02 | **1.939e-02** | failed | failed | 3.645e+00 |
| wavespeed mean jameson pressure | weno5 tanh 0.3 | 1.06 | 5.505e-02 | failed | 1.554e-02 | failed | 1.488e-02 | failed | 1.581e-02 | 1.941e-02 | failed | failed | 3.644e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 1 | 1.07 | 6.042e-02 | failed | 1.712e-02 | failed | **1.326e-02** | failed | **1.352e-02** | 2.155e-02 | failed | failed | failed |
| wavespeed mean jameson pressure | weno5 sign | 1.07 | 5.421e-02 | failed | 1.563e-02 | failed | 1.497e-02 | failed | 1.584e-02 | 2.023e-02 | failed | failed | 3.650e+00 |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.01 | 1.08 | 5.989e-02 | failed | 1.706e-02 | failed | 1.363e-02 | failed | 1.392e-02 | 2.138e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.03 | 1.08 | 5.989e-02 | failed | 1.706e-02 | failed | 1.363e-02 | failed | 1.392e-02 | 2.138e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.1 | 1.08 | 5.991e-02 | failed | 1.705e-02 | failed | 1.364e-02 | failed | 1.395e-02 | 2.138e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 tanh 0.3 | 1.08 | 6.028e-02 | failed | 1.687e-02 | failed | 1.376e-02 | failed | 1.402e-02 | 2.138e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function compression | weno5 sign | 1.09 | 5.989e-02 | failed | 1.706e-02 | failed | 1.473e-02 | failed | 1.480e-02 | 2.030e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 1 | 1.11 | **5.354e-02** | failed | 1.558e-02 | failed | 1.504e-02 | failed | 1.571e-02 | 2.444e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.01 | 1.12 | 5.364e-02 | failed | 1.561e-02 | failed | 1.534e-02 | failed | 1.600e-02 | 2.461e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.03 | 1.12 | 5.364e-02 | failed | 1.561e-02 | failed | 1.534e-02 | failed | 1.600e-02 | 2.461e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.1 | 1.12 | 5.367e-02 | failed | 1.561e-02 | failed | 1.536e-02 | failed | 1.602e-02 | 2.461e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 tanh 0.3 | 1.13 | 5.502e-02 | failed | 1.559e-02 | failed | 1.553e-02 | failed | 1.619e-02 | 2.461e-02 | failed | failed | failed |
| entropy-viscosity energy | weno5 sign | 1.15 | 5.364e-02 | failed | 1.561e-02 | failed | 1.598e-02 | failed | 1.668e-02 | 2.570e-02 | failed | failed | failed |
| wavespeed mean van-leer channel | weno5 tanh 0.01 | 1.48 | 6.451e-02 | failed | 2.275e-02 | failed | 2.081e-02 | failed | 2.156e-02 | 3.109e-02 | failed | failed | 3.589e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.03 | 1.48 | 6.451e-02 | failed | 2.275e-02 | failed | 2.081e-02 | failed | 2.156e-02 | 3.109e-02 | failed | failed | 3.590e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.1 | 1.48 | 6.453e-02 | failed | 2.275e-02 | failed | 2.083e-02 | failed | 2.155e-02 | 3.109e-02 | failed | failed | 3.589e+00 |
| wavespeed mean van-leer channel | weno5 tanh 0.3 | 1.48 | 6.521e-02 | failed | 2.269e-02 | failed | 2.087e-02 | failed | 2.155e-02 | 3.109e-02 | failed | failed | 3.586e+00 |
| wavespeed mean van-leer channel | weno5 sign | 1.48 | 6.451e-02 | failed | 2.275e-02 | failed | 2.088e-02 | failed | 2.154e-02 | 3.146e-02 | failed | failed | 3.589e+00 |
| wavespeed mean van-leer channel | weno5 tanh 1 | 1.48 | 6.575e-02 | failed | 2.275e-02 | failed | 2.068e-02 | failed | 2.171e-02 | 3.095e-02 | failed | failed | 3.584e+00 |
| wavespeed mean | weno5 tanh 1 | 2.77 | 1.093e-01 | failed | 3.532e-02 | failed | 3.532e-02 | failed | 4.069e-02 | 8.463e-02 | failed | failed | 3.287e+00 |
| wavespeed mean | weno5 tanh 0.01 | 2.77 | 1.090e-01 | failed | 3.531e-02 | failed | 3.555e-02 | failed | 4.076e-02 | 8.471e-02 | failed | failed | 3.283e+00 |
| wavespeed mean | weno5 tanh 0.03 | 2.77 | 1.090e-01 | failed | 3.531e-02 | failed | 3.555e-02 | failed | 4.076e-02 | 8.471e-02 | failed | failed | 3.297e+00 |
| wavespeed mean | weno5 tanh 0.1 | 2.77 | 1.090e-01 | failed | 3.531e-02 | failed | 3.557e-02 | failed | 4.077e-02 | 8.471e-02 | failed | failed | 3.288e+00 |
| wavespeed mean | weno5 sign | 2.78 | 1.090e-01 | failed | 3.531e-02 | failed | 3.572e-02 | failed | 4.085e-02 | 8.443e-02 | failed | failed | 3.287e+00 |
| wavespeed mean | weno5 tanh 0.3 | 2.78 | 1.094e-01 | failed | 3.530e-02 | failed | 3.560e-02 | failed | 4.078e-02 | 8.471e-02 | failed | failed | 3.281e+00 |

Data: [euler-riemann-switch-width.csv](euler-riemann-switch-width.csv); sweep spec `workflows/verification/euler-riemann-switch-width.yaml`.
