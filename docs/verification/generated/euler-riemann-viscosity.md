# Lie–Poisson compressible Euler: 1D Riemann problems, every viscosity coefficient and limiter

Every combination of the viscous regularization's coefficient and limiter, 70 in all, on the eleven 1D Riemann
problems at 20 to 400 cells (centered transport, transmissive ends, cfl 0.3). Coefficients: `wavespeed` with
`face: mean` or `max`; `entropy-viscosity` with the `energy`, `specific-entropy` or `entropy-function` residual, or
the larger of `energy` and either entropy residual. Limiters: `none`; `minbee`, `van-leer` and `van-albada` with the
total-energy (`energy`) or per-channel (`channel`) indicators; `jameson` on the pressure or per channel;
`compression` (`limiter_variable` reads `energy` for `none` and `compression`, which do not use it). Each table
ranks the combinations by a score, the geometric mean of the error divided by the best error of each problem, over
the problems where every combination ran (Sod, Toro test 1, modified Sod, Lax); the other columns show where
combinations differ or fail. The figures show density, velocity, pressure and specific entropy at 100 cells for
Sod, Lax, Toro test 2 and the slow shock, first for `wavespeed` (face mean) with every limiter, then for every
coefficient without a limiter.

- Limiters lower the `wavespeed` errors by a factor of about 2.5 (score 2.61 without a limiter, 1.02 to 1.5
  with one). Per-channel indicators beat the energy indicator for every limiter (van Leer 1.08 against 1.32,
  minbee 1.24 against 1.47).
- `wavespeed` with Jameson's per-channel switch has the lowest errors on the scored problems in rho, u and p at
  400, 100 and 50 cells, but its profiles oscillate behind shocks (Sod at 100 cells: u overshoots by about 15%).
  `wavespeed` with per-channel van Leer is next (1.08) and its profiles stay close to monotone.
- `face: max` changes the errors by about 1% against `face: mean`, and lowers Toro test 5's errors (Jameson
  per channel: 1.01 against 1.48).
- The compression switch has the lowest error on Sod (3.7e-3) but gives expansions no viscosity: ripples in
  rarefactions, a smeared sonic rarefaction (modified Sod 1.3e-2 against 7.1e-3), and failures on the double
  rarefaction (Toro test 2).
- `entropy-viscosity` with the energy residual scores 1.59; the lists with an entropy residual improve it to
  1.38 to 1.41, mostly on modified Sod and Lax. Limiters add little to entropy viscosity, and Jameson's switch
  makes it worse (2.3).
- The entropy residuals alone under-damp shocks (scores 2.9 to 3.8; Sod 1.24e-2) but give the best results on
  the double rarefaction (3.6e-3 with per-channel van Leer).
- The slow shock prefers the most dissipative choices (`wavespeed` without a limiter, 0.25 to 0.32); limiters
  raise its error to 0.4 to 1.8, and many entropy-viscosity combinations fail on it. Toro test 5 is best with
  `wavespeed` (0.9 to 1.6); entropy viscosity gives errors of 4 to 40 or fails.
- Toro tests 3 and 4, the stationary contact and LeBlanc's tube fail with every combination (the first-step
  overflow of the heat flux, see TODO.md). 21 combinations run every other problem at every resolution: 17 of
  the 20 `wavespeed` ones (all but the compression switch and face-max Jameson per channel) and 4
  entropy-viscosity ones.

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
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `centered` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.metric_brackets[0].type` | `viscous-regularization` |
| `model.metric_brackets[0].stress` | `velocity-jump` (default) |
| `model.metric_brackets[0].mass` | `1` (default) |
| `model.metric_brackets[0].momentum` | `1` (default) |
| `model.metric_brackets[0].entropy` | `1` (default) |
| `model.metric_brackets[0].coefficient.type` | swept: `wavespeed`, `entropy-viscosity` |
| `model.metric_brackets[0].coefficient.face` | swept: `mean`, `max` |
| `model.metric_brackets[0].coefficient.limiter` | swept: `none`, `minbee`, `van-leer`, `van-albada`, `jameson`, `compression` |
| `model.metric_brackets[0].coefficient.limiter_variable` | swept: `energy`, `channel`, `pressure` |
| `model.metric_brackets[0].coefficient.c_max` | `0.5` (default) |
| `model.metric_brackets[0].coefficient.switch_scale` | `4` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.compression_threshold` | `0.01` (default, only where it applies) |
| `model.metric_brackets[0].coefficient.residual` | swept: `energy`, `specific-entropy`, `entropy-function`, `[energy, specific-entropy]`, `[energy, entropy-function]` |
| `model.metric_brackets[0].coefficient.c_E` | `8` (default, only where it applies) |
| `model.hamiltonian.type` | `compressible-euler` |
| `model.hamiltonian.gamma` | swept: `1.4`, `1.66667` |
| `model.hamiltonian.gas_constant` | `1` (default) |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `riemann` |
| `timestepping.method` | `ssprk3` |
| `timestepping.cfl` | `0.3` |
| `timestepping.final_time` | swept: `0.14`, `6`, `0.2`, `2`, `0.012`, `0.25`, `0.15`, `0.035` |

## Solutions

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-1.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-2.png)

**slow-shock**: final rho, u, p, s (t = 2), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-3.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-4.png)

**toro-2**: final rho, u, p, s (t = 0.15), every resolution; black: exact solution. Failed runs (not shown): toro-2, limiter=compression, limiter_variable=energy, cells = 100.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-5.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-6.png)

**slow-shock**: final rho, u, p, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, coefficient=type-entropy-viscosity-residual-energy, cells = 100.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-7.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter](euler-riemann-viscosity-solution-8.png)

**toro-2**: final rho, u, p, s (t = 0.15), every resolution; black: exact solution.

## Results

**`riemann:rho` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed mean | jameson | channel | 1.02 | 2.150e-02 | failed | 7.490e-03 | 1.442e+00 | 3.774e-03 | failed | **4.171e-03** | 4.031e-03 | failed | failed | 1.484e+00 |
| wavespeed max | jameson | channel | 1.02 | **2.127e-02** | failed | 7.577e-03 | 1.585e+00 | 3.794e-03 | failed | 4.205e-03 | 4.004e-03 | failed | failed | 1.010e+00 |
| wavespeed mean | van-leer | channel | 1.08 | 2.314e-02 | failed | **7.103e-03** | 4.451e-01 | 4.164e-03 | failed | 4.698e-03 | 5.160e-03 | failed | failed | 1.434e+00 |
| wavespeed max | van-leer | channel | 1.10 | 2.323e-02 | failed | 7.296e-03 | 8.592e-01 | 4.226e-03 | failed | 4.773e-03 | 5.272e-03 | failed | failed | 1.199e+00 |
| wavespeed mean | van-albada | channel | 1.12 | 2.349e-02 | failed | 7.482e-03 | 8.107e-01 | 4.339e-03 | failed | 4.897e-03 | 5.433e-03 | failed | failed | 1.304e+00 |
| wavespeed mean | jameson | pressure | 1.13 | 2.344e-02 | failed | 8.729e-03 | 7.960e-01 | 4.128e-03 | failed | 4.608e-03 | 4.321e-03 | failed | failed | 1.407e+00 |
| wavespeed max | van-albada | channel | 1.14 | 2.353e-02 | failed | 7.651e-03 | 7.009e-01 | 4.398e-03 | failed | 4.964e-03 | 5.542e-03 | failed | failed | 1.085e+00 |
| wavespeed max | jameson | pressure | 1.14 | 2.343e-02 | failed | 8.842e-03 | 4.013e-01 | 4.153e-03 | failed | 4.659e-03 | 4.276e-03 | failed | failed | 1.215e+00 |
| wavespeed mean | minbee | channel | 1.24 | 2.486e-02 | failed | 8.399e-03 | 7.597e-01 | 4.865e-03 | failed | 5.455e-03 | 6.351e-03 | failed | failed | 1.286e+00 |
| wavespeed max | minbee | channel | 1.25 | 2.487e-02 | failed | 8.553e-03 | 6.475e-01 | 4.922e-03 | failed | 5.521e-03 | 6.441e-03 | failed | failed | 1.069e+00 |
| wavespeed max | compression | energy | 1.26 | 2.786e-02 | failed | 1.317e-02 | 1.754e+00 | 3.741e-03 | failed | 4.329e-03 | failed | failed | failed | 9.055e-01 |
| wavespeed mean | compression | energy | 1.26 | 2.808e-02 | failed | 1.310e-02 | 1.784e+00 | **3.739e-03** | failed | 4.345e-03 | failed | failed | failed | 1.142e+00 |
| wavespeed mean | van-leer | energy | 1.32 | 3.296e-02 | failed | 9.293e-03 | 7.089e-01 | 4.562e-03 | failed | 5.143e-03 | 4.888e-03 | failed | failed | 1.647e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.33 | 2.910e-02 | failed | 8.655e-03 | failed | 5.144e-03 | failed | 5.687e-03 | 3.858e-03 | failed | failed | 1.086e+01 |
| wavespeed max | van-leer | energy | 1.33 | 3.290e-02 | failed | 9.420e-03 | 7.681e-01 | 4.598e-03 | failed | 5.178e-03 | 4.960e-03 | failed | failed | 1.493e+00 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.33 | 2.998e-02 | failed | 8.333e-03 | failed | 5.199e-03 | failed | 5.730e-03 | 3.726e-03 | failed | failed | 4.473e+00 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.34 | 2.547e-02 | failed | 1.040e-02 | failed | 5.074e-03 | failed | 5.604e-03 | 4.479e-03 | failed | failed | 1.585e+01 |
| wavespeed mean | van-albada | energy | 1.36 | 3.302e-02 | failed | 9.696e-03 | 8.650e-01 | 4.752e-03 | failed | 5.376e-03 | 4.961e-03 | failed | failed | 1.504e+00 |
| wavespeed max | van-albada | energy | 1.38 | 3.272e-02 | failed | 9.914e-03 | 7.444e-01 | 4.798e-03 | failed | 5.421e-03 | 5.035e-03 | failed | failed | 1.354e+00 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.38 | 2.724e-02 | failed | 1.081e-02 | 2.436e+00 | 5.094e-03 | failed | 5.640e-03 | 4.550e-03 | failed | failed | 1.133e+01 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.38 | 2.713e-02 | failed | 1.075e-02 | 2.159e+00 | 5.128e-03 | failed | 5.700e-03 | 4.255e-03 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.38 | 3.051e-02 | failed | 9.289e-03 | 2.258e+00 | 5.260e-03 | failed | 5.756e-03 | 3.618e-03 | failed | failed | 4.606e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.40 | 2.533e-02 | failed | 1.231e-02 | 2.521e+00 | 5.116e-03 | failed | 5.627e-03 | 4.606e-03 | failed | failed | 1.651e+01 |
| entropy-viscosity energy+entropy-function | none | energy | 1.41 | 2.604e-02 | failed | 1.212e-02 | 2.015e+00 | 5.187e-03 | failed | 5.723e-03 | 4.640e-03 | failed | failed | 1.797e+01 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.45 | 3.098e-02 | failed | 1.082e-02 | 4.402e+00 | 5.259e-03 | failed | 5.825e-03 | 3.718e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.45 | 3.029e-02 | failed | 1.143e-02 | failed | 5.194e-03 | failed | 5.773e-03 | 3.788e-03 | failed | failed | failed |
| wavespeed mean | minbee | energy | 1.47 | 3.417e-02 | failed | 1.046e-02 | 8.497e-01 | 5.195e-03 | failed | 5.851e-03 | 5.542e-03 | failed | failed | 1.565e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.47 | 2.659e-02 | failed | 1.390e-02 | 1.922e+00 | 5.177e-03 | failed | 5.738e-03 | 4.398e-03 | failed | failed | failed |
| wavespeed max | minbee | energy | 1.48 | 3.417e-02 | failed | 1.064e-02 | 6.942e-01 | 5.265e-03 | failed | 5.928e-03 | 5.611e-03 | failed | failed | 1.413e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.49 | 3.173e-02 | failed | 1.161e-02 | 2.270e+00 | 5.334e-03 | failed | 5.861e-03 | 3.652e-03 | failed | failed | 3.371e+01 |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.49 | 2.644e-02 | failed | 1.445e-02 | 1.804e+00 | 5.260e-03 | failed | 5.805e-03 | 4.525e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.50 | 2.804e-02 | failed | 1.378e-02 | 3.239e+01 | 5.254e-03 | failed | 5.840e-03 | 4.463e-03 | failed | failed | failed |
| entropy-viscosity energy | none | energy | 1.59 | 2.862e-02 | failed | 1.693e-02 | failed | 5.296e-03 | failed | 5.934e-03 | 4.401e-03 | failed | failed | 1.176e+01 |
| entropy-viscosity energy | minbee | energy | 1.62 | 2.822e-02 | failed | 1.674e-02 | failed | 5.563e-03 | failed | 6.141e-03 | 4.634e-03 | failed | failed | 7.702e+00 |
| entropy-viscosity energy | van-leer | energy | 1.63 | 2.807e-02 | failed | 1.656e-02 | 2.364e+00 | 5.721e-03 | failed | 6.295e-03 | 4.757e-03 | failed | failed | 7.591e+00 |
| entropy-viscosity energy | minbee | channel | 1.65 | 3.205e-02 | failed | 1.641e-02 | 2.324e+00 | 5.524e-03 | failed | 6.075e-03 | 4.501e-03 | failed | failed | 8.026e+00 |
| entropy-viscosity energy | van-albada | channel | 1.67 | 3.283e-02 | failed | 1.612e-02 | 3.443e+01 | 5.611e-03 | failed | 6.165e-03 | 4.575e-03 | failed | failed | 4.465e+00 |
| entropy-viscosity energy | van-albada | energy | 1.67 | 3.033e-02 | failed | 1.715e-02 | 1.789e+00 | 5.685e-03 | failed | 6.254e-03 | 4.692e-03 | failed | failed | 7.455e+00 |
| entropy-viscosity energy | van-leer | channel | 1.69 | 3.381e-02 | failed | 1.614e-02 | failed | 5.675e-03 | failed | 6.252e-03 | 4.728e-03 | failed | failed | 4.212e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.80 | 3.400e-02 | failed | 1.902e-02 | 2.545e+00 | 5.883e-03 | failed | 6.558e-03 | failed | failed | failed | 3.936e+01 |
| entropy-viscosity energy+entropy-function | compression | energy | 1.82 | 3.017e-02 | failed | 2.227e-02 | 2.681e+00 | 5.852e-03 | failed | 6.509e-03 | failed | failed | failed | 1.982e+01 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.95 | 4.240e-02 | failed | 1.669e-02 | 2.668e+00 | 6.580e-03 | failed | 7.297e-03 | 4.821e-03 | failed | failed | 1.069e+01 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.96 | 4.282e-02 | failed | 1.664e-02 | 8.471e-01 | 6.634e-03 | failed | 7.373e-03 | 4.991e-03 | failed | failed | failed |
| entropy-viscosity energy | compression | energy | 1.96 | 3.774e-02 | failed | 1.975e-02 | failed | 6.526e-03 | failed | 7.175e-03 | failed | failed | failed | 1.088e+01 |
| entropy-viscosity energy+entropy-function | jameson | channel | 1.98 | 4.125e-02 | failed | 1.675e-02 | 2.545e+00 | 6.844e-03 | failed | 7.655e-03 | 4.279e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | jameson | channel | 2.01 | 4.222e-02 | failed | 1.734e-02 | 8.825e+00 | 6.875e-03 | failed | 7.698e-03 | 4.468e-03 | failed | failed | 7.451e+00 |
| entropy-viscosity energy | jameson | pressure | 2.31 | 5.883e-02 | failed | 2.013e-02 | failed | 7.093e-03 | failed | 7.936e-03 | 5.873e-03 | failed | failed | 9.538e+00 |
| entropy-viscosity energy | jameson | channel | 2.33 | 5.150e-02 | failed | 2.094e-02 | failed | 7.588e-03 | failed | 8.483e-03 | 5.835e-03 | failed | failed | 9.704e+00 |
| wavespeed mean | none | energy | 2.61 | 4.214e-02 | failed | 1.692e-02 | 3.162e-01 | 1.179e-02 | failed | 1.301e-02 | 1.789e-02 | failed | failed | 1.579e+00 |
| wavespeed max | none | energy | 2.63 | 4.218e-02 | failed | 1.702e-02 | 2.463e-01 | 1.190e-02 | failed | 1.310e-02 | 1.802e-02 | failed | failed | 1.436e+00 |
| entropy-viscosity specific-entropy | none | energy | 2.93 | 6.559e-02 | failed | 1.511e-02 | 1.937e+00 | 1.249e-02 | failed | 1.411e-02 | 4.385e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | channel | 3.12 | 6.587e-02 | failed | 1.889e-02 | 2.355e+00 | 1.257e-02 | failed | 1.421e-02 | 3.941e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 3.14 | 6.603e-02 | failed | 1.927e-02 | failed | 1.261e-02 | failed | 1.425e-02 | 3.872e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | energy | 3.20 | 6.647e-02 | failed | 2.115e-02 | 2.537e+00 | 1.241e-02 | failed | 1.407e-02 | 4.609e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | energy | 3.24 | 6.767e-02 | failed | 2.177e-02 | 2.525e+00 | 1.243e-02 | failed | 1.411e-02 | 4.682e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | channel | 3.24 | 6.587e-02 | failed | 2.180e-02 | 4.294e+00 | 1.263e-02 | failed | 1.426e-02 | 3.795e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | energy | 3.31 | 6.706e-02 | failed | 2.406e-02 | 2.466e+00 | 1.240e-02 | failed | 1.408e-02 | 4.745e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | channel | 3.39 | 7.160e-02 | failed | 2.406e-02 | failed | 1.267e-02 | failed | 1.431e-02 | 3.722e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | channel | 3.41 | 7.230e-02 | failed | 2.430e-02 | 7.634e+00 | 1.265e-02 | failed | 1.429e-02 | 3.847e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | compression | energy | 3.42 | 6.850e-02 | failed | 2.562e-02 | 2.076e+01 | 1.268e-02 | failed | 1.447e-02 | failed | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | channel | 3.43 | 7.127e-02 | failed | 2.513e-02 | failed | 1.268e-02 | failed | 1.431e-02 | 3.617e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | energy | 3.44 | 7.253e-02 | failed | 2.600e-02 | 8.621e-01 | 1.239e-02 | failed | 1.410e-02 | 4.559e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | energy | 3.45 | 7.357e-02 | failed | 2.575e-02 | 1.866e+00 | 1.242e-02 | failed | 1.411e-02 | 4.490e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 3.46 | 6.976e-02 | failed | 2.657e-02 | 2.686e+00 | 1.264e-02 | failed | 1.441e-02 | 4.997e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | energy | 3.51 | 7.348e-02 | failed | 2.782e-02 | failed | 1.238e-02 | failed | 1.409e-02 | 4.618e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | none | energy | 3.54 | 7.464e-02 | failed | 2.722e-02 | 1.943e+00 | 1.266e-02 | failed | 1.431e-02 | 4.606e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | channel | 3.57 | 7.122e-02 | failed | 2.967e-02 | failed | 1.260e-02 | failed | 1.439e-02 | 4.472e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | pressure | 3.65 | 7.342e-02 | failed | 3.120e-02 | failed | 1.263e-02 | failed | 1.443e-02 | 4.829e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 3.65 | 7.282e-02 | failed | 3.163e-02 | 2.788e+00 | 1.261e-02 | failed | 1.442e-02 | 4.285e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | compression | energy | 3.77 | 6.995e-02 | failed | 3.719e-02 | 8.342e+00 | 1.264e-02 | failed | 1.444e-02 | failed | failed | failed | failed |

**`riemann:u` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed mean | jameson | channel | 1.03 | 4.653e-02 | failed | **1.429e-02** | 1.222e+00 | **7.555e-03** | failed | **8.491e-03** | 2.678e-02 | failed | failed | 1.091e+00 |
| wavespeed max | jameson | channel | 1.04 | 4.613e-02 | failed | 1.469e-02 | 1.407e+00 | 7.610e-03 | failed | 8.662e-03 | 2.701e-02 | failed | failed | 5.964e-01 |
| wavespeed mean | van-leer | channel | 1.10 | 4.645e-02 | failed | 1.582e-02 | 1.186e+00 | 7.942e-03 | failed | 9.747e-03 | 3.172e-02 | failed | failed | 8.155e-01 |
| wavespeed max | van-leer | channel | 1.14 | 4.689e-02 | failed | 1.666e-02 | 7.436e-01 | 8.165e-03 | failed | 1.002e-02 | 3.182e-02 | failed | failed | 6.647e-01 |
| wavespeed mean | van-leer | energy | 1.15 | **4.189e-02** | failed | 2.010e-02 | 9.139e-01 | 8.097e-03 | failed | 9.915e-03 | 3.951e-02 | failed | failed | 7.603e-01 |
| wavespeed mean | van-albada | channel | 1.16 | 4.663e-02 | failed | 1.721e-02 | 6.957e-01 | 8.396e-03 | failed | 1.027e-02 | 3.236e-02 | failed | failed | 7.443e-01 |
| wavespeed max | van-leer | energy | 1.18 | 4.201e-02 | failed | 2.083e-02 | 6.584e-01 | 8.295e-03 | failed | 1.015e-02 | 3.996e-02 | failed | failed | 6.267e-01 |
| wavespeed max | van-albada | channel | 1.19 | 4.694e-02 | failed | 1.791e-02 | 5.955e-01 | 8.585e-03 | failed | 1.050e-02 | 3.250e-02 | failed | failed | 5.995e-01 |
| wavespeed mean | jameson | pressure | 1.23 | 5.327e-02 | failed | 1.942e-02 | 8.326e-01 | 8.537e-03 | failed | 9.805e-03 | 2.801e-02 | failed | failed | 1.114e+00 |
| wavespeed mean | minbee | channel | 1.23 | 4.553e-02 | failed | 1.911e-02 | 6.494e-01 | 9.121e-03 | failed | 1.107e-02 | 3.314e-02 | failed | failed | 7.239e-01 |
| wavespeed mean | van-albada | energy | 1.24 | 4.686e-02 | failed | 2.143e-02 | 7.421e-01 | 8.547e-03 | failed | 1.044e-02 | 3.980e-02 | failed | failed | 6.775e-01 |
| wavespeed max | jameson | pressure | 1.25 | 5.367e-02 | failed | 1.991e-02 | 3.776e-01 | 8.634e-03 | failed | 1.003e-02 | 2.840e-02 | failed | failed | 9.484e-01 |
| wavespeed max | minbee | channel | 1.25 | 4.572e-02 | failed | 1.975e-02 | 5.472e-01 | 9.299e-03 | failed | 1.128e-02 | 3.341e-02 | failed | failed | 5.778e-01 |
| wavespeed max | van-albada | energy | 1.26 | 4.684e-02 | failed | 2.207e-02 | 6.321e-01 | 8.719e-03 | failed | 1.064e-02 | 4.034e-02 | failed | failed | 5.488e-01 |
| wavespeed mean | minbee | energy | 1.28 | 4.391e-02 | failed | 2.272e-02 | 7.336e-01 | 9.254e-03 | failed | 1.122e-02 | 3.987e-02 | failed | failed | 6.865e-01 |
| wavespeed max | minbee | energy | 1.30 | 4.364e-02 | failed | 2.332e-02 | 5.903e-01 | 9.432e-03 | failed | 1.142e-02 | 4.040e-02 | failed | failed | 5.563e-01 |
| wavespeed mean | compression | energy | 1.45 | 6.710e-02 | failed | 2.714e-02 | 2.165e+00 | 8.891e-03 | failed | 1.036e-02 | failed | failed | failed | 6.264e-01 |
| wavespeed max | compression | energy | 1.45 | 6.649e-02 | failed | 2.734e-02 | 2.151e+00 | 9.055e-03 | failed | 1.039e-02 | failed | failed | failed | 7.076e-01 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.62 | 5.145e-02 | failed | 2.327e-02 | failed | 1.416e-02 | failed | 1.554e-02 | 3.597e-02 | failed | failed | 6.716e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.66 | 5.043e-02 | failed | 2.538e-02 | 2.228e+00 | 1.441e-02 | failed | 1.585e-02 | 3.602e-02 | failed | failed | 6.943e+00 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.68 | 6.139e-02 | failed | 2.396e-02 | 2.538e+00 | 1.379e-02 | failed | 1.525e-02 | 3.460e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.70 | 6.002e-02 | failed | 2.387e-02 | 2.481e+00 | 1.432e-02 | failed | 1.576e-02 | 3.602e-02 | failed | failed | 5.244e+00 |
| entropy-viscosity energy+entropy-function | none | energy | 1.71 | 5.703e-02 | failed | 2.609e-02 | 2.955e+00 | 1.406e-02 | failed | 1.551e-02 | 3.567e-02 | failed | failed | 7.415e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.71 | 6.894e-02 | failed | 2.087e-02 | failed | 1.434e-02 | failed | 1.579e-02 | 3.298e-02 | failed | failed | 5.387e+00 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.73 | 7.203e-02 | failed | 2.037e-02 | failed | 1.454e-02 | failed | 1.601e-02 | 3.254e-02 | failed | failed | 4.738e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.73 | 5.780e-02 | failed | 2.718e-02 | 2.836e+00 | 1.412e-02 | failed | 1.550e-02 | 3.458e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.75 | 5.698e-02 | failed | 2.763e-02 | 2.286e+00 | 1.435e-02 | failed | 1.579e-02 | 3.475e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.77 | 7.412e-02 | failed | 2.121e-02 | 2.612e+00 | 1.481e-02 | failed | 1.610e-02 | 3.186e-02 | failed | failed | 3.781e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.78 | 6.308e-02 | failed | 2.714e-02 | 2.694e+00 | 1.429e-02 | failed | 1.574e-02 | 3.469e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.79 | 7.465e-02 | failed | 2.388e-02 | failed | 1.424e-02 | failed | 1.570e-02 | 3.189e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.81 | 7.726e-02 | failed | 2.303e-02 | 1.860e+00 | 1.445e-02 | failed | 1.592e-02 | 3.144e-02 | failed | failed | failed |
| entropy-viscosity energy | none | energy | 1.82 | 6.733e-02 | failed | 3.100e-02 | failed | 1.358e-02 | failed | 1.501e-02 | 3.217e-02 | failed | failed | 5.417e+00 |
| entropy-viscosity energy | minbee | energy | 1.84 | 6.388e-02 | failed | 3.040e-02 | failed | 1.431e-02 | failed | 1.570e-02 | 3.242e-02 | failed | failed | 3.928e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.85 | 8.059e-02 | failed | 2.372e-02 | 2.715e+00 | 1.476e-02 | failed | 1.604e-02 | 3.083e-02 | failed | failed | 1.048e+01 |
| entropy-viscosity energy | van-leer | energy | 1.86 | 6.286e-02 | failed | 2.991e-02 | 1.891e+00 | 1.512e-02 | failed | 1.634e-02 | 3.256e-02 | failed | failed | 3.899e+00 |
| entropy-viscosity energy | minbee | channel | 1.93 | 8.128e-02 | failed | 2.957e-02 | 2.864e+00 | 1.420e-02 | failed | 1.546e-02 | 2.962e-02 | failed | failed | 3.926e+00 |
| entropy-viscosity energy | van-albada | energy | 1.94 | 7.350e-02 | failed | 3.099e-02 | 9.891e-01 | 1.475e-02 | failed | 1.604e-02 | 3.249e-02 | failed | failed | 3.593e+00 |
| wavespeed mean | none | energy | 1.95 | 4.961e-02 | failed | 3.065e-02 | 2.611e-01 | 1.813e-02 | failed | 2.018e-02 | 4.980e-02 | failed | failed | 6.235e-01 |
| entropy-viscosity energy | van-albada | channel | 1.96 | 8.424e-02 | failed | 2.907e-02 | 2.581e+00 | 1.460e-02 | failed | 1.581e-02 | 2.936e-02 | failed | failed | 2.573e+00 |
| wavespeed max | none | energy | 1.97 | 4.953e-02 | failed | 3.091e-02 | 2.041e-01 | 1.843e-02 | failed | 2.046e-02 | 5.076e-02 | failed | failed | 4.916e-01 |
| entropy-viscosity energy | van-leer | channel | 1.99 | 8.787e-02 | failed | 2.872e-02 | failed | 1.490e-02 | failed | 1.612e-02 | 2.868e-02 | failed | failed | 2.666e+00 |
| entropy-viscosity energy+entropy-function | compression | energy | 2.12 | 6.457e-02 | failed | 3.971e-02 | 2.221e+00 | 1.651e-02 | failed | 1.819e-02 | failed | failed | failed | 8.696e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 2.17 | 8.145e-02 | failed | 3.540e-02 | 2.201e+00 | 1.640e-02 | failed | 1.813e-02 | failed | failed | failed | 1.213e+01 |
| entropy-viscosity energy | compression | energy | 2.32 | 9.401e-02 | failed | 3.607e-02 | failed | 1.740e-02 | failed | 1.894e-02 | failed | failed | failed | 5.884e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 2.61 | 1.075e-01 | failed | 3.493e-02 | 2.276e+00 | 2.075e-02 | failed | 2.285e-02 | 2.824e-02 | failed | failed | 5.382e+00 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 2.62 | 1.108e-01 | failed | 3.473e-02 | 1.388e+00 | 2.065e-02 | failed | 2.277e-02 | 2.849e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | jameson | channel | 2.67 | 1.015e-01 | failed | 3.345e-02 | 2.539e+00 | 2.275e-02 | failed | 2.539e-02 | 2.710e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | jameson | channel | 2.72 | 1.084e-01 | failed | 3.388e-02 | 2.891e+00 | 2.271e-02 | failed | 2.536e-02 | 2.732e-02 | failed | failed | 4.410e+00 |
| entropy-viscosity energy | jameson | pressure | 3.03 | 1.628e-01 | failed | 3.877e-02 | failed | 2.152e-02 | failed | 2.384e-02 | 2.807e-02 | failed | failed | 4.844e+00 |
| entropy-viscosity energy | jameson | channel | 3.06 | 1.367e-01 | failed | 3.867e-02 | failed | 2.388e-02 | failed | 2.670e-02 | 2.801e-02 | failed | failed | 5.021e+00 |
| entropy-viscosity specific-entropy | none | energy | 4.84 | 1.485e-01 | failed | 4.238e-02 | 2.798e+00 | 5.463e-02 | failed | 6.149e-02 | 3.475e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | energy | 5.25 | 1.502e-01 | failed | 5.832e-02 | 1.813e+00 | 5.432e-02 | failed | 6.147e-02 | 3.470e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | channel | 5.25 | 1.506e-01 | failed | 5.700e-02 | 2.248e+00 | 5.509e-02 | failed | 6.187e-02 | 3.189e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 5.35 | 1.515e-01 | failed | 6.095e-02 | failed | 5.518e-02 | failed | 6.195e-02 | 3.142e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | energy | 5.39 | 1.557e-01 | failed | 6.205e-02 | 1.942e+00 | 5.430e-02 | failed | 6.156e-02 | 3.477e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | energy | 5.51 | 1.510e-01 | failed | 7.014e-02 | 2.102e+00 | 5.426e-02 | failed | 6.150e-02 | 3.480e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | channel | 5.54 | 1.501e-01 | failed | 7.038e-02 | 2.584e+00 | 5.524e-02 | failed | 6.200e-02 | 3.076e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | compression | energy | 5.61 | 1.710e-01 | failed | 6.610e-02 | 5.251e+00 | 5.421e-02 | failed | 6.203e-02 | failed | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 6.06 | 1.844e-01 | failed | 8.220e-02 | 1.973e+00 | 5.466e-02 | failed | 6.250e-02 | 2.847e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | channel | 6.20 | 1.651e-01 | failed | 9.792e-02 | failed | 5.579e-02 | failed | 6.274e-02 | 3.182e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | channel | 6.21 | 1.686e-01 | failed | 9.668e-02 | failed | 5.575e-02 | failed | 6.269e-02 | 3.247e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | channel | 6.23 | 1.705e-01 | failed | 9.703e-02 | 2.730e+00 | 5.572e-02 | failed | 6.260e-02 | 3.290e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | energy | 6.27 | 1.761e-01 | failed | 9.886e-02 | 3.088e+00 | 5.485e-02 | failed | 6.200e-02 | 3.585e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | channel | 6.27 | 1.826e-01 | failed | 9.457e-02 | failed | 5.481e-02 | failed | 6.261e-02 | 2.733e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | energy | 6.27 | 1.765e-01 | failed | 9.917e-02 | 2.401e+00 | 5.479e-02 | failed | 6.198e-02 | 3.590e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | energy | 6.30 | 1.760e-01 | failed | 1.012e-01 | failed | 5.481e-02 | failed | 6.199e-02 | 3.590e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | compression | energy | 6.32 | 1.609e-01 | failed | 1.127e-01 | 2.211e+00 | 5.423e-02 | failed | 6.216e-02 | failed | failed | failed | failed |
| entropy-viscosity entropy-function | none | energy | 6.36 | 1.814e-01 | failed | 1.001e-01 | 1.332e+00 | 5.544e-02 | failed | 6.233e-02 | 3.564e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 6.49 | 1.857e-01 | failed | 1.063e-01 | 2.087e+00 | 5.498e-02 | failed | 6.285e-02 | 2.712e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | pressure | 6.51 | 1.892e-01 | failed | 1.058e-01 | failed | 5.487e-02 | failed | 6.275e-02 | 2.824e-02 | failed | failed | failed |

**`riemann:p` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed mean | jameson | channel | 1.07 | 5.949e-02 | failed | **8.126e-03** | 4.076e+00 | **3.341e-03** | failed | **3.652e-03** | 2.469e-03 | failed | failed | 1.132e+02 |
| wavespeed max | jameson | channel | 1.08 | 5.864e-02 | failed | 8.263e-03 | 4.666e+00 | 3.368e-03 | failed | 3.692e-03 | 2.489e-03 | failed | failed | 7.247e+01 |
| wavespeed mean | van-leer | channel | 1.15 | 5.235e-02 | failed | 8.358e-03 | 1.152e+00 | 3.919e-03 | failed | 4.499e-03 | 3.827e-03 | failed | failed | 1.044e+02 |
| wavespeed mean | van-leer | energy | 1.17 | **4.489e-02** | failed | 1.073e-02 | 2.062e+00 | 3.876e-03 | failed | 4.452e-03 | 4.278e-03 | failed | failed | 9.915e+01 |
| wavespeed max | van-leer | channel | 1.18 | 5.290e-02 | failed | 8.742e-03 | 2.588e+00 | 4.004e-03 | failed | 4.597e-03 | 3.865e-03 | failed | failed | 8.656e+01 |
| wavespeed max | van-leer | energy | 1.19 | 4.518e-02 | failed | 1.105e-02 | 2.300e+00 | 3.951e-03 | failed | 4.536e-03 | 4.337e-03 | failed | failed | 8.316e+01 |
| wavespeed mean | van-albada | channel | 1.20 | 5.267e-02 | failed | 9.013e-03 | 2.432e+00 | 4.108e-03 | failed | 4.722e-03 | 4.011e-03 | failed | failed | 9.535e+01 |
| wavespeed mean | jameson | pressure | 1.20 | 6.349e-02 | failed | 9.998e-03 | 2.606e+00 | 3.634e-03 | failed | 4.062e-03 | 2.494e-03 | failed | failed | 1.063e+02 |
| wavespeed max | jameson | pressure | 1.22 | 6.347e-02 | failed | 1.022e-02 | 1.681e+00 | 3.677e-03 | failed | 4.132e-03 | 2.518e-03 | failed | failed | 8.979e+01 |
| wavespeed max | van-albada | channel | 1.22 | 5.306e-02 | failed | 9.321e-03 | 2.088e+00 | 4.183e-03 | failed | 4.811e-03 | 4.053e-03 | failed | failed | 7.798e+01 |
| wavespeed mean | van-albada | energy | 1.25 | 5.077e-02 | failed | 1.140e-02 | 2.603e+00 | 4.053e-03 | failed | 4.665e-03 | 4.410e-03 | failed | failed | 8.877e+01 |
| wavespeed max | van-albada | energy | 1.27 | 5.064e-02 | failed | 1.169e-02 | 2.217e+00 | 4.119e-03 | failed | 4.745e-03 | 4.472e-03 | failed | failed | 7.327e+01 |
| wavespeed mean | minbee | channel | 1.28 | 5.177e-02 | failed | 9.999e-03 | 2.273e+00 | 4.529e-03 | failed | 5.168e-03 | 4.620e-03 | failed | failed | 9.261e+01 |
| wavespeed max | minbee | channel | 1.31 | 5.201e-02 | failed | 1.030e-02 | 1.922e+00 | 4.605e-03 | failed | 5.252e-03 | 4.670e-03 | failed | failed | 7.497e+01 |
| wavespeed mean | minbee | energy | 1.31 | 4.745e-02 | failed | 1.217e-02 | 2.556e+00 | 4.467e-03 | failed | 5.105e-03 | 5.014e-03 | failed | failed | 9.001e+01 |
| wavespeed max | minbee | energy | 1.33 | 4.724e-02 | failed | 1.246e-02 | 2.067e+00 | 4.543e-03 | failed | 5.188e-03 | 5.083e-03 | failed | failed | 7.407e+01 |
| wavespeed mean | compression | energy | 1.43 | 7.665e-02 | failed | 1.641e-02 | 5.798e+00 | 3.539e-03 | failed | 4.207e-03 | failed | failed | failed | 8.069e+01 |
| wavespeed max | compression | energy | 1.44 | 7.684e-02 | failed | 1.649e-02 | 5.741e+00 | 3.567e-03 | failed | 4.219e-03 | failed | failed | failed | 6.395e+01 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.59 | 7.120e-02 | failed | 1.295e-02 | failed | 5.263e-03 | failed | 5.828e-03 | 3.053e-03 | failed | failed | 2.138e+03 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.63 | 9.230e-02 | failed | 1.060e-02 | failed | 5.398e-03 | failed | 5.972e-03 | 2.885e-03 | failed | failed | 1.416e+03 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.64 | 9.600e-02 | failed | 1.014e-02 | failed | 5.466e-03 | failed | 6.008e-03 | 2.810e-03 | failed | failed | 5.492e+02 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.66 | 7.052e-02 | failed | 1.558e-02 | 8.331e+00 | 5.315e-03 | failed | 5.858e-03 | 2.984e-03 | failed | failed | 2.231e+03 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.67 | 8.382e-02 | failed | 1.335e-02 | 6.430e+00 | 5.301e-03 | failed | 5.835e-03 | 2.946e-03 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.67 | 8.307e-02 | failed | 1.355e-02 | 6.904e+00 | 5.291e-03 | failed | 5.878e-03 | 3.011e-03 | failed | failed | 1.415e+03 |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.71 | 9.864e-02 | failed | 1.150e-02 | 6.502e+00 | 5.526e-03 | failed | 6.022e-03 | 2.730e-03 | failed | failed | 5.287e+02 |
| entropy-viscosity energy+entropy-function | none | energy | 1.73 | 7.832e-02 | failed | 1.546e-02 | 6.238e+00 | 5.459e-03 | failed | 5.978e-03 | 3.307e-03 | failed | failed | 2.523e+03 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.76 | 8.000e-02 | failed | 1.752e-02 | 6.083e+00 | 5.254e-03 | failed | 5.814e-03 | 2.812e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.78 | 1.026e-01 | failed | 1.334e-02 | 5.744e+00 | 5.422e-03 | failed | 5.962e-03 | 2.598e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.78 | 9.891e-02 | failed | 1.418e-02 | failed | 5.340e-03 | failed | 5.912e-03 | 2.650e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.78 | 7.910e-02 | failed | 1.823e-02 | 5.794e+00 | 5.301e-03 | failed | 5.842e-03 | 2.771e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.80 | 8.690e-02 | failed | 1.739e-02 | 9.390e+01 | 5.290e-03 | failed | 5.871e-03 | 2.789e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.84 | 1.069e-01 | failed | 1.442e-02 | 6.548e+00 | 5.498e-03 | failed | 5.990e-03 | 2.536e-03 | failed | failed | 5.860e+03 |
| entropy-viscosity energy | none | energy | 1.88 | 8.966e-02 | failed | 2.165e-02 | failed | 5.096e-03 | failed | 5.654e-03 | 2.607e-03 | failed | failed | 1.510e+03 |
| entropy-viscosity energy | minbee | energy | 1.89 | 8.637e-02 | failed | 2.122e-02 | failed | 5.305e-03 | failed | 5.819e-03 | 2.563e-03 | failed | failed | 8.921e+02 |
| entropy-viscosity energy | van-leer | energy | 1.92 | 8.611e-02 | failed | 2.092e-02 | 1.142e+01 | 5.556e-03 | failed | 5.988e-03 | 2.554e-03 | failed | failed | 8.814e+02 |
| entropy-viscosity energy | minbee | channel | 1.97 | 1.068e-01 | failed | 2.071e-02 | 6.444e+00 | 5.269e-03 | failed | 5.737e-03 | 2.401e-03 | failed | failed | 9.626e+02 |
| entropy-viscosity energy | van-albada | energy | 1.99 | 9.807e-02 | failed | 2.177e-02 | 5.929e+00 | 5.457e-03 | failed | 5.933e-03 | 2.558e-03 | failed | failed | 8.697e+02 |
| entropy-viscosity energy | van-albada | channel | 1.99 | 1.103e-01 | failed | 2.031e-02 | 1.747e+02 | 5.393e-03 | failed | 5.820e-03 | 2.385e-03 | failed | failed | 4.913e+02 |
| entropy-viscosity energy | van-leer | channel | 2.03 | 1.150e-01 | failed | 2.034e-02 | failed | 5.471e-03 | failed | 5.884e-03 | 2.348e-03 | failed | failed | 4.612e+02 |
| entropy-viscosity energy+entropy-function | compression | energy | 2.18 | 8.751e-02 | failed | 2.887e-02 | 7.232e+00 | 6.009e-03 | failed | 6.648e-03 | failed | failed | failed | 2.925e+03 |
| entropy-viscosity energy+specific-entropy | compression | energy | 2.20 | 1.077e-01 | failed | 2.468e-02 | 7.096e+00 | 5.976e-03 | failed | 6.618e-03 | failed | failed | failed | 6.735e+03 |
| wavespeed mean | none | energy | 2.28 | 5.298e-02 | failed | 1.760e-02 | 9.184e-01 | 1.075e-02 | failed | 1.192e-02 | 1.435e-02 | failed | failed | 8.182e+01 |
| wavespeed max | none | energy | 2.29 | 5.277e-02 | failed | 1.777e-02 | 7.135e-01 | 1.087e-02 | failed | 1.203e-02 | 1.449e-02 | failed | failed | 6.524e+01 |
| entropy-viscosity energy | compression | energy | 2.36 | 1.242e-01 | failed | 2.561e-02 | failed | 6.322e-03 | failed | 6.895e-03 | failed | failed | failed | 1.469e+03 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 2.53 | 1.449e-01 | failed | 2.224e-02 | 7.277e+00 | 7.144e-03 | failed | 7.890e-03 | 2.268e-03 | failed | failed | 1.346e+03 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 2.53 | 1.480e-01 | failed | 2.208e-02 | 4.933e+00 | 7.110e-03 | failed | 7.861e-03 | 2.275e-03 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | jameson | channel | 2.60 | 1.388e-01 | failed | 2.210e-02 | 7.046e+00 | 7.708e-03 | failed | 8.654e-03 | 2.241e-03 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | jameson | channel | 2.65 | 1.451e-01 | failed | 2.272e-02 | 5.451e+01 | 7.695e-03 | failed | 8.640e-03 | 2.243e-03 | failed | failed | 9.189e+02 |
| entropy-viscosity energy | jameson | pressure | 2.96 | 2.126e-01 | failed | 2.653e-02 | failed | 7.424e-03 | failed | 8.212e-03 | 2.215e-03 | failed | failed | 1.178e+03 |
| entropy-viscosity energy | jameson | channel | 3.01 | 1.803e-01 | failed | 2.741e-02 | failed | 8.159e-03 | failed | 9.091e-03 | 2.211e-03 | failed | failed | 1.252e+03 |
| entropy-viscosity specific-entropy | none | energy | 4.21 | 2.190e-01 | failed | 2.068e-02 | 6.010e+00 | 1.642e-02 | failed | 1.881e-02 | 2.942e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | channel | 4.50 | 2.192e-01 | failed | 2.684e-02 | 6.681e+00 | 1.647e-02 | failed | 1.881e-02 | 2.642e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 4.58 | 2.238e-01 | failed | 2.812e-02 | failed | 1.650e-02 | failed | 1.883e-02 | 2.589e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | energy | 4.60 | 2.225e-01 | failed | 2.965e-02 | 6.932e+00 | 1.625e-02 | failed | 1.860e-02 | 2.818e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | energy | 4.66 | 2.247e-01 | failed | 3.105e-02 | 7.025e+00 | 1.625e-02 | failed | 1.858e-02 | 2.795e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | channel | 4.74 | 2.240e-01 | failed | 3.223e-02 | 9.206e+00 | 1.651e-02 | failed | 1.883e-02 | 2.526e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | energy | 4.80 | 2.243e-01 | failed | 3.514e-02 | 6.956e+00 | 1.621e-02 | failed | 1.854e-02 | 2.777e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | compression | energy | 4.97 | 2.470e-01 | failed | 3.598e-02 | 1.064e+02 | 1.632e-02 | failed | 1.870e-02 | failed | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | channel | 5.01 | 2.407e-01 | failed | 3.688e-02 | failed | 1.668e-02 | failed | 1.899e-02 | 2.796e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | channel | 5.03 | 2.406e-01 | failed | 3.727e-02 | 2.978e+01 | 1.667e-02 | failed | 1.899e-02 | 2.868e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | channel | 5.04 | 2.358e-01 | failed | 3.839e-02 | failed | 1.668e-02 | failed | 1.899e-02 | 2.718e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | energy | 5.07 | 2.436e-01 | failed | 3.924e-02 | 6.022e+00 | 1.639e-02 | failed | 1.871e-02 | 3.039e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | energy | 5.07 | 2.433e-01 | failed | 3.960e-02 | 2.734e+00 | 1.637e-02 | failed | 1.868e-02 | 2.999e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | energy | 5.15 | 2.430e-01 | failed | 4.211e-02 | failed | 1.636e-02 | failed | 1.867e-02 | 2.971e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 5.18 | 2.649e-01 | failed | 3.893e-02 | 6.990e+00 | 1.647e-02 | failed | 1.886e-02 | 2.275e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | none | energy | 5.23 | 2.516e-01 | failed | 4.152e-02 | 6.733e+00 | 1.672e-02 | failed | 1.906e-02 | 3.279e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | channel | 5.36 | 2.656e-01 | failed | 4.428e-02 | failed | 1.651e-02 | failed | 1.890e-02 | 2.243e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 5.37 | 2.513e-01 | failed | 4.707e-02 | 7.451e+00 | 1.654e-02 | failed | 1.898e-02 | 2.241e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | pressure | 5.42 | 2.641e-01 | failed | 4.639e-02 | failed | 1.651e-02 | failed | 1.895e-02 | 2.268e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | compression | energy | 5.42 | 2.322e-01 | failed | 5.405e-02 | 3.539e+01 | 1.636e-02 | failed | 1.877e-02 | failed | failed | failed | failed |

**`riemann:rho` at cells = 100** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed max | jameson | channel | 1.08 | 3.853e-02 | failed | 1.543e-02 | 1.588e+00 | 1.029e-02 | failed | 1.059e-02 | 1.348e-02 | failed | failed | 1.831e+00 |
| wavespeed max | jameson | pressure | 1.09 | **3.793e-02** | failed | 1.566e-02 | 9.802e-01 | 1.044e-02 | failed | 1.091e-02 | 1.339e-02 | failed | failed | 1.420e+00 |
| wavespeed mean | jameson | channel | 1.09 | 3.990e-02 | failed | 1.557e-02 | 1.582e+00 | 1.030e-02 | failed | 1.060e-02 | 1.337e-02 | failed | failed | 1.649e+00 |
| wavespeed mean | jameson | pressure | 1.10 | 3.921e-02 | failed | 1.576e-02 | 1.560e+00 | 1.042e-02 | failed | 1.087e-02 | 1.336e-02 | failed | failed | 1.555e+00 |
| wavespeed mean | van-leer | channel | 1.10 | 3.879e-02 | failed | **1.388e-02** | 7.097e-01 | 1.127e-02 | failed | 1.162e-02 | 2.074e-02 | failed | failed | 1.546e+00 |
| wavespeed max | van-leer | channel | 1.12 | 3.861e-02 | failed | 1.403e-02 | 4.874e-01 | 1.147e-02 | failed | 1.181e-02 | 2.091e-02 | failed | failed | 1.367e+00 |
| wavespeed mean | van-albada | channel | 1.15 | 3.943e-02 | failed | 1.444e-02 | 6.604e-01 | 1.190e-02 | failed | 1.219e-02 | 2.122e-02 | failed | failed | 1.457e+00 |
| wavespeed max | van-albada | channel | 1.16 | 3.932e-02 | failed | 1.465e-02 | 6.970e-01 | 1.212e-02 | failed | 1.239e-02 | 2.140e-02 | failed | failed | 1.297e+00 |
| wavespeed mean | compression | energy | 1.18 | 4.896e-02 | failed | 2.067e-02 | 1.315e+00 | **9.300e-03** | failed | **9.673e-03** | failed | failed | failed | 1.644e+00 |
| wavespeed max | compression | energy | 1.19 | 4.960e-02 | failed | 2.093e-02 | 1.757e+00 | 9.370e-03 | failed | 9.740e-03 | failed | failed | failed | 1.415e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.23 | 4.160e-02 | failed | 1.658e-02 | 2.150e+00 | 1.202e-02 | failed | 1.298e-02 | 1.746e-02 | failed | failed | 1.004e+01 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.23 | 4.259e-02 | failed | 1.635e-02 | 1.879e+00 | 1.206e-02 | failed | 1.304e-02 | 1.762e-02 | failed | failed | 1.032e+01 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.24 | 4.119e-02 | failed | 1.878e-02 | 2.005e+00 | 1.164e-02 | failed | 1.253e-02 | 1.585e-02 | failed | failed | 1.155e+01 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.25 | 4.206e-02 | failed | 1.807e-02 | 2.065e+00 | 1.199e-02 | failed | 1.289e-02 | 1.553e-02 | failed | failed | 8.189e+00 |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.26 | 4.341e-02 | failed | 1.734e-02 | 1.349e+00 | 1.207e-02 | failed | 1.307e-02 | 1.761e-02 | failed | failed | 9.885e+00 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.26 | 4.367e-02 | failed | 1.915e-02 | 9.800e-01 | 1.155e-02 | failed | 1.246e-02 | 1.547e-02 | failed | failed | 9.753e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.27 | 4.160e-02 | failed | 2.051e-02 | failed | 1.161e-02 | failed | 1.253e-02 | 1.541e-02 | failed | failed | 1.178e+01 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.28 | 4.466e-02 | failed | 1.864e-02 | 2.279e+00 | 1.194e-02 | failed | 1.284e-02 | 1.614e-02 | failed | failed | 9.294e+00 |
| wavespeed mean | minbee | channel | 1.28 | 4.236e-02 | failed | 1.634e-02 | 7.424e-01 | 1.346e-02 | failed | 1.373e-02 | 2.242e-02 | failed | failed | 1.483e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.28 | 4.543e-02 | failed | 1.812e-02 | 1.774e+00 | 1.204e-02 | failed | 1.295e-02 | 1.638e-02 | failed | failed | 8.445e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.29 | 4.293e-02 | failed | 2.114e-02 | 2.284e+00 | 1.158e-02 | failed | 1.250e-02 | 1.497e-02 | failed | failed | 8.568e+00 |
| wavespeed max | minbee | channel | 1.30 | 4.232e-02 | failed | 1.657e-02 | 6.452e-01 | 1.369e-02 | failed | 1.394e-02 | 2.261e-02 | failed | failed | 1.332e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.31 | 4.628e-02 | failed | 1.910e-02 | 1.086e+00 | 1.207e-02 | failed | 1.301e-02 | 1.643e-02 | failed | failed | 8.066e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.31 | 4.322e-02 | failed | 2.210e-02 | 2.060e+00 | 1.161e-02 | failed | 1.256e-02 | 1.496e-02 | failed | failed | 8.717e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.31 | 4.507e-02 | failed | 2.127e-02 | 2.067e+00 | 1.165e-02 | failed | 1.261e-02 | 1.496e-02 | failed | failed | 8.580e+00 |
| entropy-viscosity energy+entropy-function | none | energy | 1.32 | 3.950e-02 | failed | 2.130e-02 | 1.954e+00 | 1.261e-02 | failed | 1.350e-02 | 1.740e-02 | failed | failed | 1.107e+01 |
| entropy-viscosity energy | none | energy | 1.34 | 4.387e-02 | failed | 2.415e-02 | failed | 1.166e-02 | failed | 1.253e-02 | 1.426e-02 | failed | failed | 6.698e+00 |
| wavespeed mean | van-leer | energy | 1.37 | 5.868e-02 | failed | 1.824e-02 | 5.628e-01 | 1.228e-02 | failed | 1.278e-02 | 1.868e-02 | failed | failed | 2.101e+00 |
| wavespeed max | van-albada | energy | 1.37 | 5.805e-02 | failed | 1.800e-02 | 7.053e-01 | 1.244e-02 | failed | 1.297e-02 | 1.967e-02 | failed | failed | 1.828e+00 |
| wavespeed mean | van-albada | energy | 1.37 | 5.840e-02 | failed | 1.790e-02 | 7.580e-01 | 1.245e-02 | failed | 1.297e-02 | 1.939e-02 | failed | failed | 1.903e+00 |
| wavespeed max | van-leer | energy | 1.38 | 5.891e-02 | failed | 1.822e-02 | 7.221e-01 | 1.239e-02 | failed | 1.281e-02 | 1.892e-02 | failed | failed | 2.032e+00 |
| entropy-viscosity energy | minbee | channel | 1.39 | 4.610e-02 | failed | 2.435e-02 | failed | 1.206e-02 | failed | 1.293e-02 | 1.491e-02 | failed | failed | 6.679e+00 |
| entropy-viscosity energy | minbee | energy | 1.39 | 4.542e-02 | failed | 2.456e-02 | failed | 1.221e-02 | failed | 1.307e-02 | 1.456e-02 | failed | failed | 7.429e+00 |
| entropy-viscosity energy | van-albada | channel | 1.40 | 4.687e-02 | failed | 2.425e-02 | failed | 1.217e-02 | failed | 1.310e-02 | 1.512e-02 | failed | failed | 5.786e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.42 | 4.562e-02 | failed | 2.642e-02 | 1.784e+00 | 1.218e-02 | failed | 1.297e-02 | failed | failed | failed | 1.045e+01 |
| entropy-viscosity energy | van-leer | energy | 1.42 | 4.601e-02 | failed | 2.478e-02 | failed | 1.248e-02 | failed | 1.342e-02 | 1.475e-02 | failed | failed | 8.450e+00 |
| entropy-viscosity energy | van-leer | channel | 1.42 | 4.793e-02 | failed | 2.461e-02 | 2.310e+00 | 1.228e-02 | failed | 1.321e-02 | 1.551e-02 | failed | failed | 6.461e+00 |
| entropy-viscosity energy | van-albada | energy | 1.42 | 4.701e-02 | failed | 2.511e-02 | 1.738e+01 | 1.242e-02 | failed | 1.332e-02 | 1.466e-02 | failed | failed | 6.238e+00 |
| entropy-viscosity energy+entropy-function | compression | energy | 1.44 | 4.366e-02 | failed | 2.947e-02 | 2.160e+00 | 1.194e-02 | failed | 1.308e-02 | failed | failed | failed | 1.268e+01 |
| wavespeed mean | minbee | energy | 1.47 | 6.083e-02 | failed | 1.887e-02 | 5.014e-01 | 1.357e-02 | failed | 1.421e-02 | 2.203e-02 | failed | failed | 2.067e+00 |
| wavespeed max | minbee | energy | 1.49 | 6.141e-02 | failed | 1.904e-02 | 6.941e-01 | 1.378e-02 | failed | 1.439e-02 | 2.235e-02 | failed | failed | 1.979e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.51 | 5.209e-02 | failed | 2.476e-02 | 2.718e+00 | 1.309e-02 | failed | 1.445e-02 | 1.370e-02 | failed | failed | 1.077e+01 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.53 | 5.452e-02 | failed | 2.481e-02 | 2.529e+00 | 1.313e-02 | failed | 1.451e-02 | 1.389e-02 | failed | failed | 9.278e+00 |
| entropy-viscosity energy | compression | energy | 1.54 | 4.752e-02 | failed | 2.776e-02 | failed | 1.364e-02 | failed | 1.475e-02 | failed | failed | failed | 8.349e+00 |
| entropy-viscosity energy+entropy-function | jameson | channel | 1.54 | 5.355e-02 | failed | 2.543e-02 | 8.832e+00 | 1.331e-02 | failed | 1.479e-02 | 1.428e-02 | failed | failed | 8.404e+00 |
| entropy-viscosity energy+specific-entropy | jameson | channel | 1.58 | 5.626e-02 | failed | 2.628e-02 | 2.411e+00 | 1.332e-02 | failed | 1.485e-02 | 1.443e-02 | failed | failed | 7.815e+00 |
| entropy-viscosity energy | jameson | pressure | 1.65 | 5.906e-02 | failed | 2.853e-02 | failed | 1.364e-02 | failed | 1.540e-02 | 1.623e-02 | failed | failed | 7.053e+00 |
| entropy-viscosity energy | jameson | channel | 1.71 | 5.923e-02 | failed | 3.035e-02 | failed | 1.413e-02 | failed | 1.610e-02 | 1.579e-02 | failed | failed | 7.976e+00 |
| entropy-viscosity specific-entropy | none | energy | 1.77 | 6.829e-02 | failed | 2.359e-02 | 2.783e+00 | 1.532e-02 | failed | 1.874e-02 | 1.524e-02 | failed | failed | 6.108e+00 |
| entropy-viscosity entropy-function | van-albada | channel | 1.80 | 6.354e-02 | failed | 2.593e-02 | 1.868e+00 | 1.548e-02 | failed | 1.941e-02 | 1.744e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | channel | 1.80 | 6.355e-02 | failed | 2.620e-02 | 1.399e+00 | 1.552e-02 | failed | 1.936e-02 | 1.727e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | energy | 1.81 | 6.391e-02 | failed | 2.821e-02 | 1.339e+00 | 1.508e-02 | failed | 1.861e-02 | 1.574e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | energy | 1.81 | 6.470e-02 | failed | 2.850e-02 | 4.653e+00 | 1.492e-02 | failed | 1.850e-02 | 1.540e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | channel | 1.82 | 6.376e-02 | failed | 2.706e-02 | 2.083e+00 | 1.542e-02 | failed | 1.940e-02 | 1.744e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | energy | 1.83 | 6.946e-02 | failed | 2.825e-02 | 2.138e+00 | 1.478e-02 | failed | 1.835e-02 | 1.480e-02 | failed | failed | 6.387e+00 |
| entropy-viscosity entropy-function | van-leer | energy | 1.83 | 6.430e-02 | failed | 3.002e-02 | 1.263e+00 | 1.490e-02 | failed | 1.853e-02 | 1.534e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | channel | 1.84 | 7.258e-02 | failed | 2.571e-02 | 1.404e+00 | 1.525e-02 | failed | 1.896e-02 | 1.590e-02 | failed | failed | 8.031e+00 |
| entropy-viscosity specific-entropy | van-albada | channel | 1.84 | 7.308e-02 | failed | 2.547e-02 | 3.860e+00 | 1.529e-02 | failed | 1.908e-02 | 1.616e-02 | failed | failed | 7.707e+00 |
| entropy-viscosity specific-entropy | van-leer | energy | 1.85 | 6.994e-02 | failed | 2.976e-02 | 9.813e-01 | 1.469e-02 | failed | 1.829e-02 | 1.477e-02 | failed | failed | 5.605e+00 |
| entropy-viscosity specific-entropy | van-albada | energy | 1.86 | 7.237e-02 | failed | 2.867e-02 | 1.155e+00 | 1.479e-02 | failed | 1.841e-02 | 1.477e-02 | failed | failed | 6.816e+00 |
| entropy-viscosity specific-entropy | van-leer | channel | 1.86 | 7.319e-02 | failed | 2.674e-02 | 1.452e+00 | 1.528e-02 | failed | 1.912e-02 | 1.626e-02 | failed | failed | 6.615e+00 |
| entropy-viscosity entropy-function | none | energy | 1.89 | 6.234e-02 | failed | 3.075e-02 | 1.737e+00 | 1.607e-02 | failed | 1.951e-02 | 1.714e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | compression | energy | 1.94 | 6.379e-02 | failed | 3.837e-02 | 1.955e+00 | 1.497e-02 | failed | 1.850e-02 | failed | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | pressure | 1.97 | 6.891e-02 | failed | 3.398e-02 | 5.184e+00 | 1.553e-02 | failed | 1.944e-02 | 1.371e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 1.98 | 7.033e-02 | failed | 3.452e-02 | 2.610e+00 | 1.555e-02 | failed | 1.941e-02 | 1.427e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | compression | energy | 1.99 | 7.402e-02 | failed | 3.555e-02 | 2.239e+00 | 1.514e-02 | failed | 1.850e-02 | failed | failed | failed | 5.743e+00 |
| entropy-viscosity specific-entropy | jameson | pressure | 2.00 | 7.745e-02 | failed | 3.257e-02 | 2.534e+00 | 1.545e-02 | failed | 1.931e-02 | 1.389e-02 | failed | failed | 6.184e+00 |
| entropy-viscosity specific-entropy | jameson | channel | 2.02 | 7.660e-02 | failed | 3.435e-02 | 2.561e+00 | 1.548e-02 | failed | 1.929e-02 | 1.443e-02 | failed | failed | 5.343e+00 |
| wavespeed mean | none | energy | 2.46 | 7.632e-02 | failed | 2.965e-02 | 3.188e-01 | 2.630e-02 | failed | 2.917e-02 | 5.125e-02 | failed | failed | 2.177e+00 |
| wavespeed max | none | energy | 2.49 | 7.768e-02 | failed | 2.993e-02 | 2.490e-01 | 2.667e-02 | failed | 2.956e-02 | 5.204e-02 | failed | failed | 2.092e+00 |

**`riemann:rho` at cells = 50** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| wavespeed max | jameson | channel | 1.06 | 5.209e-02 | failed | **2.081e-02** | 1.612e+00 | 1.544e-02 | failed | 1.849e-02 | 2.433e-02 | failed | failed | 1.632e+00 |
| wavespeed max | jameson | pressure | 1.07 | 5.185e-02 | failed | 2.102e-02 | 7.560e-01 | 1.578e-02 | failed | 1.847e-02 | 2.423e-02 | failed | failed | 1.480e+00 |
| wavespeed mean | jameson | channel | 1.07 | 5.429e-02 | failed | 2.096e-02 | 1.176e+00 | 1.535e-02 | failed | 1.851e-02 | 2.417e-02 | failed | failed | 1.646e+00 |
| wavespeed mean | jameson | pressure | 1.08 | 5.396e-02 | failed | 2.109e-02 | 5.679e-01 | 1.572e-02 | failed | 1.844e-02 | 2.408e-02 | failed | failed | 1.560e+00 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.12 | 5.340e-02 | failed | 2.148e-02 | 2.166e+00 | 1.672e-02 | failed | 2.020e-02 | 2.956e-02 | failed | failed | 3.445e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.12 | 5.237e-02 | failed | 2.195e-02 | 2.103e+00 | 1.683e-02 | failed | 2.020e-02 | 2.933e-02 | failed | failed | 3.382e+00 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.13 | 5.511e-02 | failed | 2.358e-02 | 1.235e+00 | 1.602e-02 | failed | 1.942e-02 | 3.016e-02 | failed | failed | 3.187e+00 |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.14 | 5.472e-02 | failed | 2.231e-02 | 2.159e+00 | 1.658e-02 | failed | 2.019e-02 | 2.953e-02 | failed | failed | 3.531e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.14 | 5.591e-02 | failed | 2.481e-02 | 1.971e+00 | 1.555e-02 | failed | 1.924e-02 | 2.960e-02 | failed | failed | 3.250e+00 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.14 | 5.840e-02 | failed | 2.347e-02 | 1.951e+00 | 1.578e-02 | failed | 1.920e-02 | 2.980e-02 | failed | failed | 3.157e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.14 | 5.869e-02 | failed | 2.143e-02 | 2.240e+00 | 1.637e-02 | failed | 2.031e-02 | 2.941e-02 | failed | failed | 3.304e+00 |
| wavespeed mean | compression | energy | 1.14 | 7.414e-02 | failed | 2.485e-02 | 1.550e+00 | **1.412e-02** | failed | **1.619e-02** | failed | failed | failed | 1.853e+00 |
| entropy-viscosity energy | none | energy | 1.14 | 5.620e-02 | failed | 2.530e-02 | 1.288e+00 | 1.466e-02 | failed | 2.022e-02 | 2.830e-02 | failed | failed | 3.142e+00 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.15 | 5.750e-02 | failed | 2.214e-02 | 2.069e+00 | 1.640e-02 | failed | 2.024e-02 | 2.895e-02 | failed | failed | 3.274e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.15 | 5.602e-02 | failed | 2.425e-02 | 1.475e+00 | 1.599e-02 | failed | 1.956e-02 | 2.848e-02 | failed | failed | 3.046e+00 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.15 | 5.428e-02 | failed | 2.252e-02 | 1.827e+00 | 1.731e-02 | failed | 2.045e-02 | 3.007e-02 | failed | failed | 2.919e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.15 | 5.756e-02 | failed | 2.412e-02 | 1.816e+00 | 1.603e-02 | failed | 1.963e-02 | 2.844e-02 | failed | failed | 2.980e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.16 | 5.671e-02 | failed | 2.501e-02 | 1.835e+00 | 1.582e-02 | failed | 1.952e-02 | 2.841e-02 | failed | failed | 3.091e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.16 | 5.982e-02 | failed | 2.232e-02 | 2.012e+00 | 1.632e-02 | failed | 2.030e-02 | 2.941e-02 | failed | failed | 3.392e+00 |
| entropy-viscosity energy | minbee | channel | 1.17 | 5.939e-02 | failed | 2.473e-02 | 1.675e+00 | 1.491e-02 | failed | 2.081e-02 | 2.793e-02 | failed | failed | 3.197e+00 |
| entropy-viscosity energy | minbee | energy | 1.17 | 5.878e-02 | failed | 2.546e-02 | 1.439e+00 | 1.449e-02 | failed | 2.125e-02 | 2.826e-02 | failed | failed | 3.333e+00 |
| wavespeed max | compression | energy | 1.17 | 7.723e-02 | failed | 2.563e-02 | 1.395e+00 | 1.428e-02 | failed | 1.632e-02 | failed | failed | failed | 1.823e+00 |
| entropy-viscosity energy | van-albada | channel | 1.17 | 6.061e-02 | failed | 2.454e-02 | 1.724e+00 | 1.492e-02 | failed | 2.101e-02 | 2.808e-02 | failed | failed | 3.214e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.17 | 5.633e-02 | failed | 2.883e-02 | 1.422e+00 | 1.507e-02 | failed | 1.909e-02 | failed | failed | failed | 3.018e+00 |
| entropy-viscosity energy+entropy-function | compression | energy | 1.18 | **5.168e-02** | failed | 3.228e-02 | 9.154e-01 | 1.520e-02 | failed | 1.855e-02 | failed | failed | failed | 3.130e+00 |
| entropy-viscosity energy | van-leer | channel | 1.19 | 6.178e-02 | failed | 2.481e-02 | 1.765e+00 | 1.507e-02 | failed | 2.103e-02 | 2.816e-02 | failed | failed | 3.238e+00 |
| entropy-viscosity energy | van-leer | energy | 1.19 | 5.977e-02 | failed | 2.555e-02 | 1.449e+00 | 1.473e-02 | failed | 2.171e-02 | 2.827e-02 | failed | failed | 3.361e+00 |
| entropy-viscosity energy | van-albada | energy | 1.19 | 6.079e-02 | failed | 2.568e-02 | 1.967e+00 | 1.456e-02 | failed | 2.157e-02 | 2.827e-02 | failed | failed | 3.270e+00 |
| entropy-viscosity energy | compression | energy | 1.23 | 5.855e-02 | failed | 2.747e-02 | failed | 1.494e-02 | failed | 2.329e-02 | failed | failed | failed | failed |
| wavespeed mean | van-leer | channel | 1.25 | 5.277e-02 | failed | 2.438e-02 | 1.215e+00 | 2.100e-02 | failed | 2.215e-02 | 3.504e-02 | failed | failed | 1.808e+00 |
| entropy-viscosity energy+entropy-function | none | energy | 1.26 | 5.206e-02 | failed | 2.830e-02 | 1.523e+00 | 1.911e-02 | failed | 2.177e-02 | 3.621e-02 | failed | failed | 3.036e+00 |
| wavespeed max | van-leer | channel | 1.26 | 5.219e-02 | failed | 2.458e-02 | 7.635e-01 | 2.137e-02 | failed | 2.260e-02 | 3.548e-02 | failed | failed | 1.679e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.26 | 6.282e-02 | failed | 2.672e-02 | 2.534e+00 | 1.742e-02 | failed | 2.125e-02 | 2.561e-02 | failed | failed | 3.189e+00 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.28 | 6.752e-02 | failed | 2.596e-02 | 2.396e+00 | 1.730e-02 | failed | 2.152e-02 | 2.611e-02 | failed | failed | 3.015e+00 |
| entropy-viscosity energy+entropy-function | jameson | channel | 1.29 | 6.612e-02 | failed | 2.704e-02 | 2.441e+00 | 1.743e-02 | failed | 2.158e-02 | 2.460e-02 | failed | failed | 3.217e+00 |
| wavespeed mean | van-albada | channel | 1.29 | 5.385e-02 | failed | 2.505e-02 | 6.685e-01 | 2.187e-02 | failed | 2.336e-02 | 3.646e-02 | failed | failed | 1.740e+00 |
| entropy-viscosity energy | jameson | pressure | 1.29 | 6.846e-02 | failed | 2.758e-02 | 1.630e+00 | 1.578e-02 | failed | 2.314e-02 | 2.830e-02 | failed | failed | 3.290e+00 |
| entropy-viscosity energy+specific-entropy | jameson | channel | 1.30 | 6.852e-02 | failed | 2.722e-02 | 1.277e+00 | 1.728e-02 | failed | 2.182e-02 | 2.522e-02 | failed | failed | 3.045e+00 |
| entropy-viscosity entropy-function | van-albada | energy | 1.31 | 6.586e-02 | failed | 2.851e-02 | 8.901e-01 | 1.756e-02 | failed | 2.174e-02 | 2.955e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | minbee | channel | 1.31 | 6.148e-02 | failed | 2.724e-02 | 4.495e+00 | 1.865e-02 | failed | 2.297e-02 | 2.903e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | channel | 1.31 | 6.269e-02 | failed | 2.703e-02 | 2.670e+00 | 1.853e-02 | failed | 2.288e-02 | 2.938e-02 | failed | failed | failed |
| wavespeed max | van-albada | channel | 1.31 | 5.355e-02 | failed | 2.538e-02 | 5.531e-01 | 2.224e-02 | failed | 2.381e-02 | 3.707e-02 | failed | failed | 1.655e+00 |
| entropy-viscosity entropy-function | minbee | energy | 1.31 | 6.462e-02 | failed | 2.865e-02 | 2.527e+00 | 1.779e-02 | failed | 2.206e-02 | 2.991e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | energy | 1.31 | 6.567e-02 | failed | 2.956e-02 | 2.599e+00 | 1.726e-02 | failed | 2.171e-02 | 2.936e-02 | failed | failed | failed |
| entropy-viscosity energy | jameson | channel | 1.32 | 6.923e-02 | failed | 2.905e-02 | 2.035e+00 | 1.570e-02 | failed | 2.351e-02 | 2.797e-02 | failed | failed | 3.340e+00 |
| entropy-viscosity entropy-function | van-leer | channel | 1.32 | 6.432e-02 | failed | 2.774e-02 | 1.522e+00 | 1.836e-02 | failed | 2.279e-02 | 2.937e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | compression | energy | 1.36 | 6.203e-02 | failed | 3.777e-02 | 6.184e+00 | 1.715e-02 | failed | 2.091e-02 | failed | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 1.37 | 7.874e-02 | failed | 2.650e-02 | 1.949e+00 | 1.810e-02 | failed | 2.276e-02 | 2.909e-02 | failed | failed | 3.944e+00 |
| entropy-viscosity specific-entropy | van-leer | channel | 1.37 | 7.811e-02 | failed | 2.731e-02 | 2.154e+00 | 1.801e-02 | failed | 2.272e-02 | 2.916e-02 | failed | failed | 3.980e+00 |
| wavespeed mean | van-albada | energy | 1.38 | 7.450e-02 | failed | 2.614e-02 | 7.320e-01 | 2.013e-02 | failed | 2.248e-02 | 4.094e-02 | failed | failed | 2.075e+00 |
| entropy-viscosity specific-entropy | minbee | channel | 1.38 | 7.894e-02 | failed | 2.712e-02 | 8.679e-01 | 1.814e-02 | failed | 2.272e-02 | 2.862e-02 | failed | failed | 3.863e+00 |
| entropy-viscosity specific-entropy | van-albada | energy | 1.39 | 8.168e-02 | failed | 2.880e-02 | 2.081e+00 | 1.760e-02 | failed | 2.195e-02 | 2.811e-02 | failed | failed | 3.831e+00 |
| entropy-viscosity specific-entropy | minbee | energy | 1.39 | 8.172e-02 | failed | 2.887e-02 | 8.718e-01 | 1.758e-02 | failed | 2.192e-02 | 2.813e-02 | failed | failed | 3.575e+00 |
| wavespeed max | van-albada | energy | 1.39 | 7.549e-02 | failed | 2.628e-02 | 5.269e-01 | 2.036e-02 | failed | 2.260e-02 | 4.214e-02 | failed | failed | 1.979e+00 |
| entropy-viscosity specific-entropy | van-leer | energy | 1.39 | 8.260e-02 | failed | 2.940e-02 | 1.180e+00 | 1.732e-02 | failed | 2.178e-02 | 2.809e-02 | failed | failed | 3.648e+00 |
| wavespeed mean | minbee | channel | 1.39 | 5.790e-02 | failed | 2.679e-02 | 4.256e-01 | 2.338e-02 | failed | 2.555e-02 | 4.134e-02 | failed | failed | 1.771e+00 |
| wavespeed mean | van-leer | energy | 1.40 | 7.679e-02 | failed | 2.722e-02 | 1.148e+00 | 2.047e-02 | failed | 2.222e-02 | 3.880e-02 | failed | failed | 2.389e+00 |
| entropy-viscosity entropy-function | jameson | pressure | 1.40 | 7.089e-02 | failed | 3.117e-02 | 2.699e+00 | 1.875e-02 | failed | 2.308e-02 | 2.563e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | none | energy | 1.41 | 7.996e-02 | failed | 2.770e-02 | 2.633e+00 | 1.893e-02 | failed | 2.289e-02 | 2.942e-02 | failed | failed | 3.417e+00 |
| wavespeed max | minbee | channel | 1.41 | 5.859e-02 | failed | 2.709e-02 | 6.627e-01 | 2.379e-02 | failed | 2.600e-02 | 4.197e-02 | failed | failed | 1.714e+00 |
| entropy-viscosity entropy-function | jameson | channel | 1.42 | 7.363e-02 | failed | 3.113e-02 | 2.787e+00 | 1.859e-02 | failed | 2.323e-02 | 2.462e-02 | failed | failed | failed |
| wavespeed max | van-leer | energy | 1.42 | 7.777e-02 | failed | 2.724e-02 | 7.002e-01 | 2.066e-02 | failed | 2.269e-02 | 3.995e-02 | failed | failed | 2.312e+00 |
| entropy-viscosity specific-entropy | compression | energy | 1.42 | 8.052e-02 | failed | 3.431e-02 | 2.482e+00 | 1.685e-02 | failed | 2.141e-02 | failed | failed | failed | 4.054e+00 |
| entropy-viscosity entropy-function | none | energy | 1.43 | 6.143e-02 | failed | 3.330e-02 | 2.432e+00 | 2.064e-02 | failed | 2.448e-02 | 3.551e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 1.44 | 8.271e-02 | failed | 2.960e-02 | 2.776e+00 | 1.843e-02 | failed | 2.318e-02 | 2.612e-02 | failed | failed | 3.595e+00 |
| entropy-viscosity specific-entropy | jameson | channel | 1.45 | 8.232e-02 | failed | 3.055e-02 | 2.647e+00 | 1.829e-02 | failed | 2.331e-02 | 2.523e-02 | failed | failed | 3.666e+00 |
| wavespeed mean | minbee | energy | 1.46 | 8.107e-02 | failed | 2.654e-02 | 9.766e-01 | 2.175e-02 | failed | 2.417e-02 | 4.609e-02 | failed | failed | 2.346e+00 |
| wavespeed max | minbee | energy | 1.48 | 8.220e-02 | failed | 2.672e-02 | 5.512e-01 | 2.194e-02 | failed | 2.440e-02 | 4.738e-02 | failed | failed | 2.301e+00 |
| wavespeed mean | none | energy | 2.12 | 9.979e-02 | failed | 3.532e-02 | 3.296e-01 | 3.491e-02 | failed | 4.050e-02 | 8.501e-02 | failed | failed | 2.454e+00 |
| wavespeed max | none | energy | 2.15 | 1.021e-01 | failed | 3.565e-02 | 2.583e-01 | 3.542e-02 | failed | 4.106e-02 | 8.677e-02 | failed | failed | 2.412e+00 |

Data: [euler-riemann-viscosity.csv](euler-riemann-viscosity.csv); sweep spec `workflows/verification/euler-riemann-viscosity.yaml`.
