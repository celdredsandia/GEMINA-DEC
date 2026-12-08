# Lie–Poisson compressible Euler: 1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport

The same 70 combinations of the viscous regularization's coefficient and limiter as the centered study
[euler-riemann-viscosity](euler-riemann-viscosity.md), on the eleven 1D Riemann problems at 20 to 400 cells, with
WENO5 transport and the tanh upwind switch (`switch_width: 0.1` in velocity units, about a tenth of Sod's sound speed;
transmissive ends, cfl 0.3). Tables and figures are laid out as in the centered study; the score here also covers
Toro test 2, since every combination ran it.

- WENO5 lowers the best errors at 400 cells by a factor of 1.9 to 3 on the scored problems (density: Sod 2.0e-3
  against 3.7e-3, Lax 7.2e-3 against 2.1e-2, modified Sod 2.7e-3 against 7.1e-3, Toro test 1 2.0e-3 against 4.2e-3).
  Over the 70 combinations the density error falls by a median factor of 2.3.
- The gain depends on the coefficient. `wavespeed` without a limiter is unchanged (Sod 1.18e-2 with either transport):
  its viscosity dominates the reconstruction error. `wavespeed` with minbee, van Leer, van Albada or the compression
  switch gains 13 to 33% (per-channel van Leer: Sod 3.5e-3 against 4.2e-3, Lax 1.5e-2 against 2.3e-2), and with
  Jameson's switch a factor of 1.5 to 2.2. Entropy viscosity gains a factor of 1.6 to 7.6, median 2.6 (energy
  residual: Sod 2.4e-3 against 5.3e-3, modified Sod 3.9e-3 against 1.7e-2). A likely cause is that the residuals
  and the pressure switch respond to the centered transport's own oscillations, which WENO5 removes.
- The ranking changes. Entropy viscosity with the compression switch now leads (scores 1.12 to 1.19 in density at
  400 cells), followed by `wavespeed` with Jameson's pressure switch (1.20) and entropy viscosity with minbee or van
  Albada per channel (1.22 to 1.26); entropy viscosity without a limiter scores 1.31. The entropy-function residual
  alone is no longer under-damped (1.12 with the compression switch, against 3.8 centered); the specific-entropy
  residual still is (2.6 to 5.2). `wavespeed` with per-channel van Leer, the centered study's pick, scores 1.87, and
  plain `wavespeed` 6.0. The same order holds at 100 and 50 cells.
- The leading combinations oscillate. Entropy viscosity without a limiter overshoots u behind Sod's shock by 5 to 15%
  at 100 cells (the specific-entropy residual most), and Jameson's switch on `wavespeed` by about 8%. `wavespeed`
  with minbee, van Leer or van Albada stays close to monotone, as with centered transport, and per-channel indicators
  still beat the energy indicator (van Leer 1.87 against 2.25).
- WENO5 runs the double rarefaction (Toro test 2) with every combination, including the compression switch, which
  failed on it with centered transport (best: 3.0e-3 against 3.6e-3).
- WENO5 is much less robust on the slow shock: 49 of 350 runs finish, against 308 centered, and none at 50 cells. At
  400 cells only plain `wavespeed` matches its centered error (0.25 with `face: max`); limiters raise it to 0.5 to
  0.8. Toro test 5 fails in 76 runs (71 centered) and its best error is 1.12 against 0.91.
- Toro tests 3 and 4, the stationary contact and LeBlanc's tube fail with every combination, as with centered
  transport. Leaving out the slow shock, 18 combinations run every other problem at every resolution: the 16
  `wavespeed` ones without Jameson's switch, and entropy viscosity with Jameson per channel and the
  `[energy, specific-entropy]` or `entropy-function` residual.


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
| `model.poisson_brackets[0].momentum_advection` | `adjoint-fiber` (default) |
| `model.poisson_brackets[0].density` | `""` (default) |
| `model.poisson_brackets[0].transport.reconstruction` | `weno5` |
| `model.poisson_brackets[0].transport.upwind_switch` | `tanh` |
| `model.poisson_brackets[0].transport.switch_width` | `0.1` |
| `model.poisson_brackets[0].transport.velocity_order` | `2` (default) |
| `model.poisson_brackets[0].transport.weno_epsilon` | `1` (default) |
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

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-1.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-2.png)

**slow-shock**: final rho, u, p, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, limiter=minbee, limiter_variable=energy, cells = 100; slow-shock, limiter=minbee, limiter_variable=channel, cells = 100; slow-shock, limiter=van-leer, limiter_variable=energy, cells = 100; slow-shock, limiter=van-leer, limiter_variable=channel, cells = 100; slow-shock, limiter=van-albada, limiter_variable=energy, cells = 100; slow-shock, limiter=van-albada, limiter_variable=channel, cells = 100; slow-shock, limiter=jameson, limiter_variable=pressure, cells = 100; slow-shock, limiter=jameson, limiter_variable=channel, cells = 100; slow-shock, limiter=compression, limiter_variable=energy, cells = 100.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-3.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-4.png)

**toro-2**: final rho, u, p, s (t = 0.15), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-5.png)

**lax**: final rho, u, p, s (t = 0.14), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-6.png)

**slow-shock**: final rho, u, p, s (t = 2), every resolution; black: exact solution. Failed runs (not shown): slow-shock, coefficient=type-entropy-viscosity-residual-energy, cells = 100; slow-shock, coefficient=type-entropy-viscosity-residual-specific-entropy, cells = 100; slow-shock, coefficient=type-entropy-viscosity-residual-entropy-function, cells = 100; slow-shock, coefficient=type-entropy-viscosity-residual-energyxspecific-entropy, cells = 100; slow-shock, coefficient=type-entropy-viscosity-residual-energyxentropy-function, cells = 100.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-7.png)

**sod**: final rho, u, p, s (t = 0.2), every resolution; black: exact solution.

![1D Riemann problems, every viscosity coefficient and limiter, WENO5 transport](euler-riemann-viscosity-weno5-solution-8.png)

**toro-2**: final rho, u, p, s (t = 0.15), every resolution; black: exact solution.

## Results

**`riemann:rho` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity entropy-function | compression | energy | 1.12 | 8.361e-03 | failed | 4.012e-03 | 9.041e-01 | 2.044e-03 | failed | 2.062e-03 | 3.024e-03 | failed | failed | 2.714e+00 |
| entropy-viscosity energy+entropy-function | compression | energy | 1.18 | 9.979e-03 | failed | 4.362e-03 | 7.649e-01 | **2.003e-03** | failed | **2.030e-03** | 3.030e-03 | failed | failed | 1.812e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.18 | 9.549e-03 | failed | 4.097e-03 | 1.086e+00 | 2.132e-03 | failed | 2.177e-03 | 3.032e-03 | failed | failed | 1.919e+00 |
| entropy-viscosity energy | compression | energy | 1.19 | 9.284e-03 | failed | 3.690e-03 | failed | 2.250e-03 | failed | 2.301e-03 | 3.179e-03 | failed | failed | 1.987e+00 |
| wavespeed max | jameson | pressure | 1.20 | 7.672e-03 | failed | 3.917e-03 | failed | 2.276e-03 | failed | 2.321e-03 | 3.734e-03 | failed | failed | 1.476e+00 |
| wavespeed mean | jameson | pressure | 1.20 | 7.961e-03 | failed | 3.390e-03 | failed | 2.401e-03 | failed | 2.480e-03 | 3.731e-03 | failed | failed | 1.833e+00 |
| entropy-viscosity energy | minbee | channel | 1.22 | 7.553e-03 | failed | 2.926e-03 | failed | 2.947e-03 | failed | 3.118e-03 | 3.213e-03 | failed | failed | 2.289e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.23 | **7.178e-03** | failed | 2.987e-03 | failed | 3.037e-03 | failed | 3.230e-03 | 3.242e-03 | failed | failed | 2.348e+00 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.25 | 7.635e-03 | failed | 3.076e-03 | failed | 2.950e-03 | failed | 3.118e-03 | 3.308e-03 | failed | failed | 2.277e+00 |
| entropy-viscosity energy | van-albada | channel | 1.26 | 7.317e-03 | failed | 3.170e-03 | failed | 3.084e-03 | failed | 3.289e-03 | 3.160e-03 | failed | failed | 2.350e+00 |
| entropy-viscosity energy | minbee | energy | 1.26 | 9.012e-03 | failed | 2.972e-03 | failed | 2.835e-03 | failed | 2.992e-03 | 3.323e-03 | failed | failed | 2.180e+00 |
| entropy-viscosity energy | van-albada | energy | 1.28 | 9.277e-03 | failed | 2.904e-03 | failed | 2.940e-03 | failed | 3.123e-03 | 3.297e-03 | failed | failed | 2.213e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.29 | 9.182e-03 | failed | 3.267e-03 | failed | 2.799e-03 | failed | 2.959e-03 | 3.394e-03 | failed | failed | 2.126e+00 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.29 | 8.352e-03 | failed | 3.148e-03 | failed | 2.903e-03 | failed | 3.063e-03 | 3.644e-03 | failed | failed | 2.293e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.30 | 9.828e-03 | failed | 3.033e-03 | failed | 2.864e-03 | failed | 3.043e-03 | 3.353e-03 | failed | failed | 2.174e+00 |
| entropy-viscosity energy | none | energy | 1.31 | 1.061e-02 | failed | 3.941e-03 | failed | 2.438e-03 | failed | 2.510e-03 | 3.596e-03 | failed | failed | 1.934e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.32 | 8.033e-03 | failed | 3.434e-03 | failed | 3.158e-03 | failed | 3.386e-03 | 3.170e-03 | failed | failed | 2.529e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.32 | 9.127e-03 | failed | 3.331e-03 | 1.578e+00 | 2.813e-03 | failed | 2.947e-03 | 3.718e-03 | failed | failed | 2.196e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.33 | 9.690e-03 | failed | 3.055e-03 | failed | 3.026e-03 | failed | 3.246e-03 | 3.338e-03 | failed | failed | 2.331e+00 |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.33 | 7.930e-03 | failed | 3.525e-03 | failed | 3.036e-03 | failed | 3.220e-03 | 3.580e-03 | failed | failed | 2.540e+00 |
| entropy-viscosity entropy-function | minbee | channel | 1.33 | 9.681e-03 | failed | 3.203e-03 | failed | 2.907e-03 | failed | 3.063e-03 | 3.560e-03 | failed | failed | 3.197e+00 |
| entropy-viscosity energy | van-leer | energy | 1.35 | 9.340e-03 | failed | 3.236e-03 | failed | 3.143e-03 | failed | 3.374e-03 | 3.289e-03 | failed | failed | 2.334e+00 |
| entropy-viscosity entropy-function | van-albada | channel | 1.36 | 9.967e-03 | failed | 3.325e-03 | failed | 3.010e-03 | failed | 3.186e-03 | 3.488e-03 | failed | failed | 3.208e+00 |
| entropy-viscosity energy | van-leer | channel | 1.37 | 8.282e-03 | failed | 3.804e-03 | failed | 3.289e-03 | failed | 3.541e-03 | 3.095e-03 | failed | failed | 2.507e+00 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.37 | 1.165e-02 | failed | 3.432e-03 | 1.712e+00 | 2.694e-03 | failed | 2.822e-03 | 3.779e-03 | failed | failed | 2.009e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.38 | 1.133e-02 | failed | 3.082e-03 | failed | 2.913e-03 | failed | 3.092e-03 | 3.744e-03 | failed | failed | 2.271e+00 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.39 | 1.319e-02 | failed | 3.143e-03 | failed | 2.758e-03 | failed | 2.905e-03 | 3.737e-03 | failed | failed | 2.059e+00 |
| entropy-viscosity entropy-function | minbee | energy | 1.40 | 1.363e-02 | failed | 3.161e-03 | failed | 2.775e-03 | failed | 2.924e-03 | 3.639e-03 | failed | failed | 3.109e+00 |
| wavespeed max | jameson | channel | 1.41 | 1.202e-02 | failed | 3.224e-03 | failed | 2.920e-03 | failed | 3.113e-03 | 3.728e-03 | failed | failed | 1.721e+00 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.43 | 1.061e-02 | failed | 4.766e-03 | 1.075e+00 | 2.706e-03 | failed | 2.791e-03 | 3.706e-03 | failed | failed | 1.817e+00 |
| entropy-viscosity entropy-function | van-albada | energy | 1.44 | 1.574e-02 | failed | 3.043e-03 | failed | 2.856e-03 | failed | 3.022e-03 | 3.592e-03 | failed | failed | 3.127e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.46 | 9.345e-03 | failed | 3.390e-03 | failed | 3.682e-03 | failed | 4.061e-03 | 3.303e-03 | failed | failed | 2.208e+00 |
| entropy-viscosity entropy-function | van-leer | channel | 1.46 | 1.106e-02 | failed | 3.844e-03 | failed | 3.176e-03 | failed | 3.390e-03 | 3.432e-03 | failed | failed | 3.317e+00 |
| entropy-viscosity entropy-function | none | energy | 1.46 | 1.065e-02 | failed | 5.069e-03 | 8.971e-01 | 2.672e-03 | failed | 2.740e-03 | 3.985e-03 | failed | failed | 3.033e+00 |
| entropy-viscosity entropy-function | van-leer | energy | 1.49 | 1.482e-02 | failed | 3.383e-03 | failed | 3.036e-03 | failed | 3.237e-03 | 3.583e-03 | failed | failed | 3.172e+00 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.51 | 1.010e-02 | failed | 3.379e-03 | failed | 3.882e-03 | failed | 4.323e-03 | 3.219e-03 | failed | failed | 2.286e+00 |
| wavespeed mean | jameson | channel | 1.54 | 1.389e-02 | failed | 3.736e-03 | failed | 3.136e-03 | failed | 3.380e-03 | 3.708e-03 | failed | failed | 2.139e+00 |
| entropy-viscosity energy+entropy-function | none | energy | 1.55 | 1.249e-02 | failed | 5.399e-03 | 7.566e-01 | 2.727e-03 | failed | 2.802e-03 | 4.117e-03 | failed | failed | 1.686e+00 |
| entropy-viscosity energy | jameson | pressure | 1.58 | 1.075e-02 | failed | 3.877e-03 | failed | 3.995e-03 | failed | 4.439e-03 | 3.185e-03 | failed | failed | 2.303e+00 |
| entropy-viscosity entropy-function | jameson | pressure | 1.62 | 1.356e-02 | failed | 3.763e-03 | failed | 3.812e-03 | failed | 4.216e-03 | 3.279e-03 | failed | failed | 3.357e+00 |
| entropy-viscosity energy+entropy-function | jameson | channel | 1.84 | 1.363e-02 | failed | 5.370e-03 | failed | 4.335e-03 | failed | 4.854e-03 | 3.285e-03 | failed | failed | 2.401e+00 |
| wavespeed mean | van-leer | channel | 1.87 | 1.495e-02 | failed | 5.567e-03 | 8.197e-01 | 3.476e-03 | failed | 3.668e-03 | 5.146e-03 | failed | failed | 2.284e+00 |
| wavespeed mean | compression | energy | 1.88 | 1.890e-02 | failed | 8.569e-03 | 5.766e-01 | 3.171e-03 | failed | 3.668e-03 | 2.999e-03 | failed | failed | 1.608e+00 |
| wavespeed max | compression | energy | 1.91 | 1.921e-02 | failed | 8.754e-03 | 5.124e-01 | 3.211e-03 | failed | 3.696e-03 | **2.999e-03** | failed | failed | 1.119e+00 |
| entropy-viscosity energy+specific-entropy | jameson | channel | 1.91 | 1.506e-02 | failed | 5.454e-03 | failed | 4.512e-03 | failed | 5.086e-03 | 3.180e-03 | failed | failed | 2.431e+00 |
| wavespeed max | van-leer | channel | 1.96 | 1.597e-02 | failed | 6.080e-03 | 7.525e-01 | 3.552e-03 | failed | 3.773e-03 | 5.221e-03 | failed | failed | 1.611e+00 |
| entropy-viscosity energy | jameson | channel | 1.96 | 1.553e-02 | failed | 5.883e-03 | failed | 4.619e-03 | failed | 5.221e-03 | 3.145e-03 | failed | failed | 2.477e+00 |
| wavespeed mean | van-albada | channel | 2.03 | 1.653e-02 | failed | 6.299e-03 | 6.898e-01 | 3.699e-03 | failed | 3.916e-03 | 5.382e-03 | failed | failed | 1.957e+00 |
| entropy-viscosity entropy-function | jameson | channel | 2.03 | 1.883e-02 | failed | 5.909e-03 | failed | 4.486e-03 | failed | 5.030e-03 | 3.272e-03 | failed | failed | 3.428e+00 |
| wavespeed max | van-albada | channel | 2.11 | 1.749e-02 | failed | 6.710e-03 | 6.309e-01 | 3.801e-03 | failed | 4.035e-03 | 5.456e-03 | failed | failed | 1.344e+00 |
| entropy-viscosity specific-entropy | compression | energy | 2.19 | 5.062e-02 | failed | **2.714e-03** | failed | 4.840e-03 | failed | 5.888e-03 | 3.048e-03 | failed | failed | failed |
| wavespeed mean | van-leer | energy | 2.25 | 2.975e-02 | failed | 6.543e-03 | 8.054e-01 | 3.826e-03 | failed | 4.095e-03 | 4.492e-03 | failed | failed | 2.397e+00 |
| wavespeed max | van-leer | energy | 2.30 | 2.837e-02 | failed | 6.949e-03 | 7.705e-01 | 3.972e-03 | failed | 4.279e-03 | 4.603e-03 | failed | failed | 1.910e+00 |
| wavespeed mean | minbee | channel | 2.41 | 1.946e-02 | failed | 7.649e-03 | 6.144e-01 | 4.390e-03 | failed | 4.738e-03 | 6.223e-03 | failed | failed | 1.880e+00 |
| entropy-viscosity specific-entropy | none | energy | 2.43 | 4.986e-02 | failed | 3.534e-03 | failed | 5.229e-03 | failed | 6.201e-03 | 3.517e-03 | failed | failed | 6.731e+00 |
| wavespeed mean | van-albada | energy | 2.43 | 3.193e-02 | failed | 7.387e-03 | 7.671e-01 | 4.131e-03 | failed | 4.491e-03 | 4.631e-03 | failed | failed | 2.208e+00 |
| wavespeed max | minbee | channel | 2.48 | 2.031e-02 | failed | 8.019e-03 | 5.601e-01 | 4.466e-03 | failed | 4.823e-03 | 6.290e-03 | failed | failed | 1.277e+00 |
| wavespeed max | van-albada | energy | 2.51 | 3.243e-02 | failed | 7.875e-03 | 7.514e-01 | 4.227e-03 | failed | 4.651e-03 | 4.739e-03 | failed | failed | 1.752e+00 |
| entropy-viscosity specific-entropy | minbee | channel | 2.66 | 5.777e-02 | failed | 4.484e-03 | failed | 5.614e-03 | failed | 6.753e-03 | 3.209e-03 | failed | failed | failed |
| wavespeed mean | minbee | energy | 2.66 | 2.836e-02 | failed | 8.768e-03 | 7.638e-01 | 4.645e-03 | failed | 5.124e-03 | 5.368e-03 | failed | failed | 2.165e+00 |
| entropy-viscosity specific-entropy | minbee | energy | 2.68 | 5.674e-02 | failed | 4.618e-03 | failed | 5.518e-03 | failed | 6.670e-03 | 3.386e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 2.71 | 5.934e-02 | failed | 4.715e-03 | failed | 5.697e-03 | failed | 6.903e-03 | 3.160e-03 | failed | failed | failed |
| wavespeed max | minbee | energy | 2.71 | 2.814e-02 | failed | 9.222e-03 | 7.451e-01 | 4.704e-03 | failed | 5.230e-03 | 5.469e-03 | failed | failed | 1.702e+00 |
| entropy-viscosity specific-entropy | van-albada | energy | 2.79 | 6.092e-02 | failed | 4.891e-03 | failed | 5.737e-03 | failed | 6.998e-03 | 3.366e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | channel | 2.83 | 6.145e-02 | failed | 5.495e-03 | failed | 5.819e-03 | failed | 7.072e-03 | 3.103e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | energy | 2.89 | 6.071e-02 | failed | 5.702e-03 | failed | 5.796e-03 | failed | 7.071e-03 | 3.354e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 3.49 | 6.064e-02 | failed | 6.590e-03 | failed | 8.789e-03 | failed | 1.098e-02 | 3.181e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | channel | 3.75 | 6.566e-02 | failed | 8.398e-03 | failed | 9.031e-03 | failed | 1.124e-02 | 3.158e-03 | failed | failed | failed |
| wavespeed mean | none | energy | 6.03 | 4.105e-02 | failed | 1.710e-02 | 2.778e-01 | 1.178e-02 | failed | 1.300e-02 | 1.769e-02 | failed | failed | 1.888e+00 |
| wavespeed max | none | energy | 6.08 | 4.143e-02 | failed | 1.722e-02 | 2.483e-01 | 1.189e-02 | failed | 1.310e-02 | 1.784e-02 | failed | failed | 1.428e+00 |

**`riemann:u` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity entropy-function | compression | energy | 1.24 | 1.957e-02 | failed | 8.393e-03 | 1.231e+00 | 4.305e-03 | failed | 4.248e-03 | 1.264e-02 | failed | failed | 4.662e+00 |
| entropy-viscosity energy+entropy-function | compression | energy | 1.34 | 2.680e-02 | failed | 9.967e-03 | 9.891e-01 | **4.150e-03** | failed | **4.103e-03** | 1.260e-02 | failed | failed | 2.301e+00 |
| wavespeed max | jameson | pressure | 1.39 | 1.886e-02 | failed | 8.062e-03 | failed | 4.668e-03 | failed | 4.678e-03 | 2.036e-02 | failed | failed | 1.931e+00 |
| wavespeed mean | jameson | pressure | 1.40 | 1.856e-02 | failed | 5.891e-03 | failed | 5.515e-03 | failed | 5.809e-03 | 1.996e-02 | failed | failed | 2.503e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.46 | 2.592e-02 | failed | 9.662e-03 | 1.583e+00 | 5.086e-03 | failed | 5.277e-03 | 1.290e-02 | failed | failed | 2.430e+00 |
| entropy-viscosity entropy-function | none | energy | 1.50 | 1.815e-02 | failed | 9.258e-03 | 1.220e+00 | 4.639e-03 | failed | 4.576e-03 | 2.769e-02 | failed | failed | 4.271e+00 |
| entropy-viscosity energy | compression | energy | 1.52 | 2.642e-02 | failed | 8.102e-03 | failed | 5.566e-03 | failed | 5.814e-03 | 1.543e-02 | failed | failed | 2.536e+00 |
| entropy-viscosity entropy-function | minbee | channel | 1.53 | 1.844e-02 | failed | 4.108e-03 | failed | 7.326e-03 | failed | 7.981e-03 | 2.491e-02 | failed | failed | 4.543e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.57 | 2.059e-02 | failed | 4.597e-03 | 2.695e+00 | 6.736e-03 | failed | 7.256e-03 | 2.676e-02 | failed | failed | 2.675e+00 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.58 | 1.895e-02 | failed | 4.237e-03 | failed | 7.506e-03 | failed | 8.204e-03 | 2.607e-02 | failed | failed | 2.828e+00 |
| wavespeed max | jameson | channel | 1.59 | 1.900e-02 | failed | 5.299e-03 | failed | 7.627e-03 | failed | 8.478e-03 | 2.016e-02 | failed | failed | 2.197e+00 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.60 | 1.828e-02 | failed | 4.390e-03 | failed | 7.897e-03 | failed | 8.766e-03 | 2.488e-02 | failed | failed | 2.943e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.62 | 1.698e-02 | failed | 4.276e-03 | failed | 8.563e-03 | failed | 9.591e-03 | 2.436e-02 | failed | failed | 3.105e+00 |
| entropy-viscosity entropy-function | minbee | energy | 1.62 | 2.462e-02 | failed | 4.085e-03 | failed | 6.922e-03 | failed | 7.532e-03 | 2.799e-02 | failed | failed | 4.329e+00 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.64 | 2.478e-02 | failed | 4.822e-03 | 3.434e+00 | 6.359e-03 | failed | 6.831e-03 | 2.991e-02 | failed | failed | 2.425e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.65 | 2.014e-02 | failed | 4.773e-03 | failed | 7.385e-03 | failed | 8.189e-03 | 2.747e-02 | failed | failed | 2.704e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.67 | 2.031e-02 | failed | 4.327e-03 | failed | 7.968e-03 | failed | 8.911e-03 | 2.737e-02 | failed | failed | 2.761e+00 |
| entropy-viscosity energy | minbee | channel | 1.68 | 1.867e-02 | failed | 4.633e-03 | failed | 8.632e-03 | failed | 9.608e-03 | 2.463e-02 | failed | failed | 3.173e+00 |
| entropy-viscosity entropy-function | van-albada | channel | 1.69 | 2.020e-02 | failed | 4.958e-03 | failed | 8.131e-03 | failed | 8.982e-03 | 2.433e-02 | failed | failed | 4.564e+00 |
| entropy-viscosity energy+entropy-function | none | energy | 1.69 | 2.581e-02 | failed | 1.087e-02 | 9.757e-01 | 4.659e-03 | failed | 4.608e-03 | 2.981e-02 | failed | failed | 2.054e+00 |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.69 | 1.727e-02 | failed | 5.447e-03 | failed | 8.348e-03 | failed | 9.259e-03 | 2.504e-02 | failed | failed | 3.120e+00 |
| wavespeed mean | van-leer | channel | 1.70 | 2.152e-02 | failed | 9.642e-03 | 6.278e-01 | 5.726e-03 | failed | 5.863e-03 | 2.666e-02 | failed | failed | 1.554e+00 |
| entropy-viscosity energy | none | energy | 1.71 | 2.525e-02 | failed | 8.355e-03 | failed | 5.613e-03 | failed | 5.842e-03 | 2.756e-02 | failed | failed | 2.361e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.72 | 1.924e-02 | failed | 4.166e-03 | failed | 8.867e-03 | failed | 1.005e-02 | 2.727e-02 | failed | failed | 3.072e+00 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.73 | 2.877e-02 | failed | 4.337e-03 | failed | 7.042e-03 | failed | 7.685e-03 | 2.988e-02 | failed | failed | 2.500e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.73 | 2.426e-02 | failed | 4.014e-03 | failed | 7.918e-03 | failed | 8.803e-03 | 2.986e-02 | failed | failed | 2.770e+00 |
| entropy-viscosity energy | minbee | energy | 1.73 | 2.184e-02 | failed | 4.676e-03 | failed | 8.119e-03 | failed | 9.004e-03 | 2.719e-02 | failed | failed | 2.923e+00 |
| entropy-viscosity entropy-function | van-albada | energy | 1.74 | 2.985e-02 | failed | **3.883e-03** | failed | 7.630e-03 | failed | 8.437e-03 | 2.798e-02 | failed | failed | 4.385e+00 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.74 | 2.492e-02 | failed | 1.014e-02 | 1.563e+00 | 5.365e-03 | failed | 5.533e-03 | 2.788e-02 | failed | failed | 2.247e+00 |
| entropy-viscosity energy | van-albada | energy | 1.76 | 2.129e-02 | failed | 4.515e-03 | failed | 8.750e-03 | failed | 9.792e-03 | 2.712e-02 | failed | failed | 2.970e+00 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.77 | **1.695e-02** | failed | 5.742e-03 | failed | 9.307e-03 | failed | 1.054e-02 | 2.345e-02 | failed | failed | 3.452e+00 |
| entropy-viscosity energy | van-albada | channel | 1.77 | 1.772e-02 | failed | 5.366e-03 | failed | 9.374e-03 | failed | 1.056e-02 | 2.413e-02 | failed | failed | 3.344e+00 |
| wavespeed max | van-leer | channel | 1.87 | 2.481e-02 | failed | 1.195e-02 | 5.833e-01 | 5.998e-03 | failed | 6.224e-03 | 2.701e-02 | failed | failed | 1.071e+00 |
| entropy-viscosity energy | van-leer | energy | 1.89 | 1.992e-02 | failed | 5.433e-03 | failed | 9.741e-03 | failed | 1.105e-02 | 2.703e-02 | failed | failed | 3.334e+00 |
| wavespeed mean | jameson | channel | 1.89 | 2.420e-02 | failed | 7.649e-03 | failed | 8.767e-03 | failed | 9.901e-03 | 1.978e-02 | failed | failed | 2.865e+00 |
| wavespeed mean | van-leer | energy | 1.93 | 2.802e-02 | failed | 1.200e-02 | 6.615e-01 | 5.251e-03 | failed | 5.594e-03 | 3.549e-02 | failed | failed | 1.495e+00 |
| entropy-viscosity entropy-function | van-leer | channel | 1.96 | 2.356e-02 | failed | 7.286e-03 | failed | 9.137e-03 | failed | 1.021e-02 | 2.334e-02 | failed | failed | 4.830e+00 |
| entropy-viscosity entropy-function | van-leer | energy | 1.96 | 2.898e-02 | failed | 5.623e-03 | failed | 8.627e-03 | failed | 9.646e-03 | 2.795e-02 | failed | failed | 4.499e+00 |
| wavespeed mean | van-albada | channel | 1.96 | 2.598e-02 | failed | 1.250e-02 | 5.369e-01 | 6.367e-03 | failed | 6.615e-03 | 2.780e-02 | failed | failed | 1.314e+00 |
| entropy-viscosity energy | van-leer | channel | 1.98 | 1.779e-02 | failed | 7.834e-03 | failed | 1.038e-02 | failed | 1.183e-02 | 2.318e-02 | failed | failed | 3.663e+00 |
| wavespeed max | van-leer | energy | 2.04 | 2.509e-02 | failed | 1.437e-02 | 6.408e-01 | 5.705e-03 | failed | 6.200e-03 | 3.613e-02 | failed | failed | 1.059e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 2.05 | 2.173e-02 | failed | 6.917e-03 | failed | 1.240e-02 | failed | 1.448e-02 | 1.748e-02 | failed | failed | 3.286e+00 |
| wavespeed max | van-albada | channel | 2.10 | 2.876e-02 | failed | 1.418e-02 | 4.946e-01 | 6.647e-03 | failed | 6.942e-03 | 2.816e-02 | failed | failed | 8.525e-01 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 2.15 | 2.407e-02 | failed | 6.775e-03 | failed | 1.339e-02 | failed | 1.579e-02 | 1.731e-02 | failed | failed | 3.448e+00 |
| entropy-viscosity energy | jameson | pressure | 2.27 | 2.575e-02 | failed | 8.538e-03 | failed | 1.376e-02 | failed | 1.616e-02 | 1.610e-02 | failed | failed | 3.516e+00 |
| wavespeed mean | minbee | channel | 2.31 | 2.951e-02 | failed | 1.624e-02 | 4.783e-01 | 7.519e-03 | failed | 8.174e-03 | 2.933e-02 | failed | failed | 1.237e+00 |
| wavespeed mean | van-albada | energy | 2.34 | 4.316e-02 | failed | 1.534e-02 | 6.391e-01 | 5.930e-03 | failed | 6.449e-03 | 3.604e-02 | failed | failed | 1.358e+00 |
| wavespeed mean | compression | energy | 2.35 | 3.449e-02 | failed | 2.379e-02 | 6.773e-01 | 9.227e-03 | failed | 1.054e-02 | 1.167e-02 | failed | failed | 1.602e+00 |
| wavespeed mean | minbee | energy | 2.36 | 2.441e-02 | failed | 1.847e-02 | 6.379e-01 | 7.188e-03 | failed | 8.050e-03 | 3.645e-02 | failed | failed | 1.273e+00 |
| entropy-viscosity entropy-function | jameson | pressure | 2.36 | 3.341e-02 | failed | 8.538e-03 | failed | 1.293e-02 | failed | 1.514e-02 | 1.710e-02 | failed | failed | 6.953e+00 |
| wavespeed max | compression | energy | 2.38 | 3.484e-02 | failed | 2.417e-02 | 5.905e-01 | 9.421e-03 | failed | 1.071e-02 | **1.166e-02** | failed | failed | 9.682e-01 |
| wavespeed max | minbee | channel | 2.44 | 3.189e-02 | failed | 1.789e-02 | 4.385e-01 | 7.816e-03 | failed | 8.515e-03 | 2.981e-02 | failed | failed | 7.637e-01 |
| wavespeed max | minbee | energy | 2.47 | 2.386e-02 | failed | 2.018e-02 | 6.313e-01 | 7.686e-03 | failed | 8.787e-03 | 3.718e-02 | failed | failed | 8.441e-01 |
| wavespeed max | van-albada | energy | 2.47 | 4.335e-02 | failed | 1.721e-02 | 6.335e-01 | 6.333e-03 | failed | 6.984e-03 | 3.666e-02 | failed | failed | 9.315e-01 |
| entropy-viscosity energy+entropy-function | jameson | channel | 2.82 | 3.125e-02 | failed | 1.537e-02 | failed | 1.552e-02 | failed | 1.832e-02 | 1.705e-02 | failed | failed | 3.660e+00 |
| entropy-viscosity energy+specific-entropy | jameson | channel | 2.96 | 3.568e-02 | failed | 1.559e-02 | failed | 1.636e-02 | failed | 1.940e-02 | 1.686e-02 | failed | failed | 3.799e+00 |
| entropy-viscosity energy | jameson | channel | 3.02 | 3.723e-02 | failed | 1.695e-02 | failed | 1.672e-02 | failed | 1.980e-02 | 1.559e-02 | failed | failed | 4.035e+00 |
| entropy-viscosity specific-entropy | compression | energy | 3.08 | 1.376e-01 | failed | 4.110e-03 | failed | 1.957e-02 | failed | 2.518e-02 | 1.306e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 3.15 | 4.587e-02 | failed | 1.754e-02 | failed | 1.611e-02 | failed | 1.900e-02 | 1.655e-02 | failed | failed | 7.023e+00 |
| entropy-viscosity specific-entropy | none | energy | 3.61 | 1.350e-01 | failed | 4.847e-03 | failed | 1.958e-02 | failed | 2.488e-02 | 2.515e-02 | failed | failed | 1.098e+01 |
| entropy-viscosity specific-entropy | minbee | channel | 4.53 | 1.604e-01 | failed | 1.095e-02 | failed | 2.220e-02 | failed | 2.832e-02 | 2.250e-02 | failed | failed | failed |
| wavespeed mean | none | energy | 4.58 | 4.624e-02 | failed | 3.177e-02 | 2.079e-01 | 1.826e-02 | failed | 2.031e-02 | 4.820e-02 | failed | failed | 8.551e-01 |
| wavespeed max | none | energy | 4.66 | 4.717e-02 | failed | 3.214e-02 | 1.856e-01 | 1.858e-02 | failed | 2.062e-02 | 4.932e-02 | failed | failed | 4.313e-01 |
| entropy-viscosity specific-entropy | minbee | energy | 4.66 | 1.568e-01 | failed | 1.171e-02 | failed | 2.213e-02 | failed | 2.830e-02 | 2.494e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 4.69 | 1.652e-01 | failed | 1.235e-02 | failed | 2.275e-02 | failed | 2.911e-02 | 2.203e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | channel | 4.95 | 1.721e-01 | failed | 1.525e-02 | failed | 2.341e-02 | failed | 2.980e-02 | 2.118e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | energy | 4.96 | 1.687e-01 | failed | 1.328e-02 | failed | 2.347e-02 | failed | 2.995e-02 | 2.488e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | energy | 5.20 | 1.690e-01 | failed | 1.646e-02 | failed | 2.373e-02 | failed | 3.019e-02 | 2.480e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 6.07 | 1.699e-01 | failed | 2.050e-02 | failed | 3.833e-02 | failed | 4.893e-02 | 1.654e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | channel | 6.58 | 1.844e-01 | failed | 2.761e-02 | failed | 3.928e-02 | failed | 4.993e-02 | 1.610e-02 | failed | failed | failed |

**`riemann:p` at cells = 400** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity entropy-function | compression | energy | 1.21 | 2.613e-02 | failed | 4.742e-03 | 3.292e+00 | 1.766e-03 | failed | **1.774e-03** | 1.181e-03 | failed | failed | 2.655e+02 |
| entropy-viscosity energy+entropy-function | compression | energy | 1.31 | 3.338e-02 | failed | 5.420e-03 | 2.789e+00 | **1.756e-03** | failed | 1.774e-03 | 1.180e-03 | failed | failed | 1.516e+02 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.36 | 3.230e-02 | failed | 5.354e-03 | 3.931e+00 | 1.948e-03 | failed | 2.019e-03 | 1.183e-03 | failed | failed | 1.606e+02 |
| entropy-viscosity energy | compression | energy | 1.38 | 3.362e-02 | failed | 4.707e-03 | failed | 2.106e-03 | failed | 2.195e-03 | 1.204e-03 | failed | failed | 1.663e+02 |
| wavespeed mean | jameson | pressure | 1.41 | 2.443e-02 | failed | 3.771e-03 | failed | 2.259e-03 | failed | 2.361e-03 | 1.975e-03 | failed | failed | 1.617e+02 |
| wavespeed max | jameson | pressure | 1.42 | 2.466e-02 | failed | 4.758e-03 | failed | 2.048e-03 | failed | 2.058e-03 | 2.001e-03 | failed | failed | 1.314e+02 |
| entropy-viscosity entropy-function | minbee | channel | 1.46 | 2.543e-02 | failed | 2.453e-03 | failed | 2.825e-03 | failed | 3.046e-03 | 2.171e-03 | failed | failed | 2.859e+02 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.47 | **2.155e-02** | failed | 2.433e-03 | failed | 3.186e-03 | failed | 3.527e-03 | 2.044e-03 | failed | failed | 1.984e+02 |
| wavespeed max | jameson | channel | 1.48 | 2.636e-02 | failed | 2.572e-03 | failed | 2.873e-03 | failed | 3.147e-03 | 2.004e-03 | failed | failed | 1.438e+02 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.49 | 2.429e-02 | failed | 2.527e-03 | failed | 2.884e-03 | failed | 3.119e-03 | 2.280e-03 | failed | failed | 1.930e+02 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.50 | 2.340e-02 | failed | 2.707e-03 | failed | 3.003e-03 | failed | 3.279e-03 | 2.109e-03 | failed | failed | 1.907e+02 |
| entropy-viscosity entropy-function | none | energy | 1.51 | 2.329e-02 | failed | 5.364e-03 | 3.268e+00 | 2.075e-03 | failed | 2.076e-03 | 2.562e-03 | failed | failed | 2.682e+02 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.52 | 2.610e-02 | failed | 3.009e-03 | 5.475e+00 | 2.669e-03 | failed | 2.844e-03 | 2.364e-03 | failed | failed | 1.842e+02 |
| entropy-viscosity energy | minbee | channel | 1.52 | 2.417e-02 | failed | 2.591e-03 | failed | 3.160e-03 | failed | 3.487e-03 | 2.068e-03 | failed | failed | 1.947e+02 |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.53 | 2.508e-02 | failed | 2.253e-03 | failed | 3.205e-03 | failed | 3.596e-03 | 2.209e-03 | failed | failed | 1.982e+02 |
| entropy-viscosity entropy-function | minbee | energy | 1.53 | 3.315e-02 | failed | 2.514e-03 | failed | 2.632e-03 | failed | 2.840e-03 | 2.343e-03 | failed | failed | 2.734e+02 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.53 | 2.588e-02 | failed | 2.671e-03 | failed | 2.943e-03 | failed | 3.251e-03 | 2.235e-03 | failed | failed | 1.799e+02 |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.54 | 2.217e-02 | failed | 2.870e-03 | failed | 3.129e-03 | failed | 3.422e-03 | 2.188e-03 | failed | failed | 2.149e+02 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.55 | 2.553e-02 | failed | 3.178e-03 | failed | 2.786e-03 | failed | 3.043e-03 | 2.276e-03 | failed | failed | 1.773e+02 |
| entropy-viscosity energy | van-albada | channel | 1.55 | 2.258e-02 | failed | 2.721e-03 | failed | 3.386e-03 | failed | 3.770e-03 | 2.008e-03 | failed | failed | 2.022e+02 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.55 | 2.989e-02 | failed | 2.229e-03 | failed | 2.935e-03 | failed | 3.219e-03 | 2.515e-03 | failed | failed | 1.922e+02 |
| entropy-viscosity entropy-function | van-albada | channel | 1.56 | 2.800e-02 | failed | 2.649e-03 | failed | 3.055e-03 | failed | 3.329e-03 | 2.105e-03 | failed | failed | 2.866e+02 |
| entropy-viscosity energy | van-albada | energy | 1.56 | 2.626e-02 | failed | 2.558e-03 | failed | 3.164e-03 | failed | 3.511e-03 | 2.190e-03 | failed | failed | 1.838e+02 |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.57 | 2.224e-02 | failed | 2.909e-03 | failed | 3.403e-03 | failed | 3.813e-03 | 1.964e-03 | failed | failed | 2.185e+02 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.57 | 2.980e-02 | failed | 3.253e-03 | 5.991e+00 | 2.490e-03 | failed | 2.651e-03 | 2.579e-03 | failed | failed | 1.682e+02 |
| entropy-viscosity energy | minbee | energy | 1.57 | 2.725e-02 | failed | 2.848e-03 | failed | 2.986e-03 | failed | 3.274e-03 | 2.226e-03 | failed | failed | 1.827e+02 |
| entropy-viscosity entropy-function | van-albada | energy | 1.60 | 4.049e-02 | failed | **2.210e-03** | failed | 2.830e-03 | failed | 3.089e-03 | 2.304e-03 | failed | failed | 2.758e+02 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.61 | 3.488e-02 | failed | 2.775e-03 | failed | 2.674e-03 | failed | 2.890e-03 | 2.533e-03 | failed | failed | 1.723e+02 |
| entropy-viscosity energy | none | energy | 1.64 | 3.186e-02 | failed | 4.840e-03 | failed | 2.275e-03 | failed | 2.362e-03 | 2.467e-03 | failed | failed | 1.564e+02 |
| entropy-viscosity energy | van-leer | energy | 1.65 | 2.645e-02 | failed | 2.748e-03 | failed | 3.474e-03 | failed | 3.892e-03 | 2.165e-03 | failed | failed | 2.025e+02 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.69 | 3.133e-02 | failed | 5.654e-03 | 3.911e+00 | 2.277e-03 | failed | 2.342e-03 | 2.525e-03 | failed | failed | 1.482e+02 |
| entropy-viscosity energy+entropy-function | none | energy | 1.72 | 3.227e-02 | failed | 6.056e-03 | 2.756e+00 | 2.161e-03 | failed | 2.174e-03 | 2.847e-03 | failed | failed | 1.390e+02 |
| entropy-viscosity energy | van-leer | channel | 1.72 | 2.370e-02 | failed | 3.778e-03 | failed | 3.695e-03 | failed | 4.153e-03 | 1.929e-03 | failed | failed | 2.207e+02 |
| wavespeed mean | jameson | channel | 1.73 | 3.375e-02 | failed | 3.527e-03 | failed | 3.215e-03 | failed | 3.589e-03 | 1.974e-03 | failed | failed | 1.828e+02 |
| entropy-viscosity entropy-function | van-leer | energy | 1.74 | 3.936e-02 | failed | 2.818e-03 | failed | 3.124e-03 | failed | 3.469e-03 | 2.284e-03 | failed | failed | 2.849e+02 |
| entropy-viscosity entropy-function | van-leer | channel | 1.76 | 3.235e-02 | failed | 3.629e-03 | failed | 3.345e-03 | failed | 3.711e-03 | 2.025e-03 | failed | failed | 3.050e+02 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.82 | 3.089e-02 | failed | 3.378e-03 | failed | 4.306e-03 | failed | 4.973e-03 | 1.567e-03 | failed | failed | 2.044e+02 |
| wavespeed mean | van-leer | channel | 1.88 | 2.517e-02 | failed | 5.668e-03 | 2.518e+00 | 2.833e-03 | failed | 2.961e-03 | 3.422e-03 | failed | failed | 1.762e+02 |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.90 | 3.390e-02 | failed | 3.342e-03 | failed | 4.634e-03 | failed | 5.365e-03 | 1.532e-03 | failed | failed | 2.127e+02 |
| entropy-viscosity energy | jameson | pressure | 2.01 | 3.633e-02 | failed | 4.125e-03 | failed | 4.743e-03 | failed | 5.475e-03 | 1.484e-03 | failed | failed | 2.169e+02 |
| wavespeed max | van-leer | channel | 2.05 | 2.917e-02 | failed | 6.713e-03 | 2.336e+00 | 2.977e-03 | failed | 3.146e-03 | 3.469e-03 | failed | failed | 1.244e+02 |
| entropy-viscosity entropy-function | jameson | pressure | 2.08 | 4.754e-02 | failed | 4.077e-03 | failed | 4.475e-03 | failed | 5.161e-03 | 1.531e-03 | failed | failed | 4.472e+02 |
| wavespeed mean | van-albada | channel | 2.15 | 3.060e-02 | failed | 7.015e-03 | 2.154e+00 | 3.125e-03 | failed | 3.299e-03 | 3.628e-03 | failed | failed | 1.514e+02 |
| wavespeed mean | van-leer | energy | 2.15 | 3.675e-02 | failed | 6.795e-03 | 2.586e+00 | 2.768e-03 | failed | 2.967e-03 | 3.925e-03 | failed | failed | 1.689e+02 |
| wavespeed mean | compression | energy | 2.22 | 4.234e-02 | failed | 1.172e-02 | 2.085e+00 | 3.709e-03 | failed | 4.353e-03 | 1.175e-03 | failed | failed | 1.191e+02 |
| wavespeed max | compression | energy | 2.24 | 4.269e-02 | failed | 1.194e-02 | 1.854e+00 | 3.752e-03 | failed | 4.379e-03 | **1.175e-03** | failed | failed | 7.273e+01 |
| wavespeed max | van-leer | energy | 2.24 | 3.235e-02 | failed | 7.839e-03 | 2.499e+00 | 2.981e-03 | failed | 3.273e-03 | 4.005e-03 | failed | failed | 1.212e+02 |
| wavespeed max | van-albada | channel | 2.29 | 3.385e-02 | failed | 7.786e-03 | 1.984e+00 | 3.256e-03 | failed | 3.449e-03 | 3.679e-03 | failed | failed | 1.010e+02 |
| entropy-viscosity energy+entropy-function | jameson | channel | 2.44 | 4.301e-02 | failed | 6.898e-03 | failed | 5.247e-03 | failed | 6.094e-03 | 1.580e-03 | failed | failed | 2.204e+02 |
| entropy-viscosity energy+specific-entropy | jameson | channel | 2.54 | 4.868e-02 | failed | 7.012e-03 | failed | 5.503e-03 | failed | 6.412e-03 | 1.538e-03 | failed | failed | 2.250e+02 |
| wavespeed mean | minbee | channel | 2.60 | 3.462e-02 | failed | 8.784e-03 | 1.927e+00 | 3.819e-03 | failed | 4.173e-03 | 4.269e-03 | failed | failed | 1.434e+02 |
| entropy-viscosity energy | jameson | channel | 2.61 | 5.079e-02 | failed | 7.640e-03 | failed | 5.607e-03 | failed | 6.522e-03 | 1.477e-03 | failed | failed | 2.348e+02 |
| wavespeed mean | van-albada | energy | 2.62 | 6.013e-02 | failed | 8.346e-03 | 2.491e+00 | 3.090e-03 | failed | 3.415e-03 | 4.073e-03 | failed | failed | 1.539e+02 |
| wavespeed mean | minbee | energy | 2.64 | 3.055e-02 | failed | 1.001e-02 | 2.484e+00 | 3.719e-03 | failed | 4.191e-03 | 4.708e-03 | failed | failed | 1.452e+02 |
| entropy-viscosity specific-entropy | compression | energy | 2.67 | 1.778e-01 | failed | 2.265e-03 | failed | 6.283e-03 | failed | 7.875e-03 | 1.185e-03 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 2.72 | 6.268e-02 | failed | 7.855e-03 | failed | 5.415e-03 | failed | 6.289e-03 | 1.545e-03 | failed | failed | 4.447e+02 |
| wavespeed max | minbee | channel | 2.72 | 3.728e-02 | failed | 9.536e-03 | 1.767e+00 | 3.941e-03 | failed | 4.310e-03 | 4.330e-03 | failed | failed | 9.151e+01 |
| wavespeed max | van-albada | energy | 2.73 | 5.778e-02 | failed | 9.183e-03 | 2.458e+00 | 3.262e-03 | failed | 3.656e-03 | 4.154e-03 | failed | failed | 1.066e+02 |
| wavespeed max | minbee | energy | 2.73 | 2.945e-02 | failed | 1.078e-02 | 2.445e+00 | 3.917e-03 | failed | 4.445e-03 | 4.795e-03 | failed | failed | 9.724e+01 |
| entropy-viscosity specific-entropy | none | energy | 3.11 | 1.729e-01 | failed | 2.685e-03 | failed | 6.527e-03 | failed | 8.036e-03 | 2.081e-03 | failed | failed | 4.226e+02 |
| entropy-viscosity specific-entropy | minbee | channel | 3.73 | 2.058e-01 | failed | 5.108e-03 | failed | 7.225e-03 | failed | 8.995e-03 | 1.832e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | energy | 3.78 | 1.986e-01 | failed | 5.388e-03 | failed | 7.135e-03 | failed | 8.926e-03 | 1.975e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | channel | 3.85 | 2.126e-01 | failed | 5.704e-03 | failed | 7.362e-03 | failed | 9.216e-03 | 1.792e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-albada | energy | 4.01 | 2.171e-01 | failed | 6.041e-03 | failed | 7.490e-03 | failed | 9.413e-03 | 1.954e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | channel | 4.04 | 2.206e-01 | failed | 6.951e-03 | failed | 7.523e-03 | failed | 9.416e-03 | 1.735e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | van-leer | energy | 4.17 | 2.137e-01 | failed | 7.420e-03 | failed | 7.546e-03 | failed | 9.472e-03 | 1.937e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | pressure | 4.95 | 2.226e-01 | failed | 9.315e-03 | failed | 1.173e-02 | failed | 1.464e-02 | 1.458e-03 | failed | failed | failed |
| entropy-viscosity specific-entropy | jameson | channel | 5.36 | 2.417e-01 | failed | 1.214e-02 | failed | 1.200e-02 | failed | 1.493e-02 | 1.462e-03 | failed | failed | failed |
| wavespeed mean | none | energy | 6.21 | 4.818e-02 | failed | 1.808e-02 | 8.912e-01 | 1.081e-02 | failed | 1.199e-02 | 1.420e-02 | failed | failed | 1.059e+02 |
| wavespeed max | none | energy | 6.29 | 4.938e-02 | failed | 1.831e-02 | 7.989e-01 | 1.094e-02 | failed | 1.211e-02 | 1.435e-02 | failed | failed | 5.430e+01 |

**`riemann:rho` at cells = 100** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity energy | compression | energy | 1.07 | 3.092e-02 | failed | **8.831e-03** | failed | 7.325e-03 | failed | 7.914e-03 | 1.137e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.08 | 3.226e-02 | failed | 9.058e-03 | failed | **7.215e-03** | failed | 7.737e-03 | 1.133e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | compression | energy | 1.11 | 3.259e-02 | failed | 1.004e-02 | failed | 7.290e-03 | failed | 7.734e-03 | 1.134e-02 | failed | failed | failed |
| wavespeed max | jameson | pressure | 1.11 | 2.916e-02 | failed | 9.768e-03 | failed | 8.343e-03 | failed | 8.490e-03 | 1.076e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | compression | energy | 1.12 | 3.426e-02 | failed | 1.026e-02 | failed | 7.234e-03 | failed | **7.644e-03** | 1.134e-02 | failed | failed | failed |
| wavespeed mean | jameson | pressure | 1.12 | 3.127e-02 | failed | 9.514e-03 | failed | 8.273e-03 | failed | 8.593e-03 | 1.063e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.14 | 3.110e-02 | failed | 9.056e-03 | failed | 9.053e-03 | failed | 9.925e-03 | 9.569e-03 | failed | failed | 5.349e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.15 | 3.129e-02 | failed | 9.185e-03 | failed | 8.912e-03 | failed | 9.716e-03 | 9.991e-03 | failed | failed | 5.012e+00 |
| entropy-viscosity energy | minbee | channel | 1.15 | 2.881e-02 | failed | 9.002e-03 | failed | 8.577e-03 | failed | 9.156e-03 | 1.224e-02 | failed | failed | failed |
| entropy-viscosity energy | van-albada | channel | 1.15 | 2.908e-02 | failed | 9.108e-03 | failed | 8.642e-03 | failed | 9.275e-03 | 1.216e-02 | failed | failed | failed |
| entropy-viscosity energy | none | energy | 1.16 | 2.976e-02 | failed | 9.650e-03 | failed | 8.328e-03 | failed | 8.730e-03 | 1.253e-02 | failed | failed | failed |
| entropy-viscosity energy | jameson | pressure | 1.16 | 3.339e-02 | failed | 9.262e-03 | failed | 9.210e-03 | failed | 1.017e-02 | 9.321e-03 | failed | failed | 5.611e+00 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.16 | **2.780e-02** | failed | 9.332e-03 | failed | 8.835e-03 | failed | 9.350e-03 | 1.262e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.17 | 2.801e-02 | failed | 9.301e-03 | failed | 8.873e-03 | failed | 9.407e-03 | 1.247e-02 | failed | failed | failed |
| entropy-viscosity energy | van-leer | energy | 1.17 | 3.393e-02 | failed | 9.160e-03 | failed | 8.588e-03 | failed | 9.295e-03 | 1.103e-02 | failed | failed | failed |
| entropy-viscosity energy | minbee | energy | 1.17 | 3.623e-02 | failed | 9.119e-03 | failed | 8.396e-03 | failed | 8.958e-03 | 1.127e-02 | failed | failed | failed |
| entropy-viscosity energy | van-albada | energy | 1.17 | 3.725e-02 | failed | 8.999e-03 | failed | 8.362e-03 | failed | 9.007e-03 | 1.111e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.18 | 2.947e-02 | failed | 9.495e-03 | failed | 8.925e-03 | failed | 9.532e-03 | 1.223e-02 | failed | failed | failed |
| entropy-viscosity energy | van-leer | channel | 1.18 | 3.046e-02 | failed | 9.527e-03 | failed | 8.849e-03 | failed | 9.546e-03 | 1.197e-02 | failed | failed | failed |
| wavespeed max | jameson | channel | 1.18 | 3.606e-02 | failed | 9.573e-03 | failed | 8.493e-03 | failed | 9.087e-03 | 1.102e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | pressure | 1.19 | 3.567e-02 | failed | 9.437e-03 | failed | 9.112e-03 | failed | 9.915e-03 | 9.891e-03 | failed | failed | 6.207e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.19 | 3.459e-02 | failed | 9.538e-03 | failed | 8.489e-03 | failed | 9.033e-03 | 1.208e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.19 | 3.649e-02 | failed | 9.379e-03 | failed | 8.413e-03 | failed | 8.977e-03 | 1.186e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.20 | 3.637e-02 | failed | 9.359e-03 | failed | 8.523e-03 | failed | 9.149e-03 | 1.176e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.20 | 2.811e-02 | failed | 9.996e-03 | failed | 8.831e-03 | failed | 9.305e-03 | 1.378e-02 | failed | failed | failed |
| wavespeed mean | jameson | channel | 1.21 | 3.887e-02 | failed | 9.690e-03 | failed | 8.606e-03 | failed | 9.296e-03 | 1.087e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.21 | 2.903e-02 | failed | 1.012e-02 | failed | 8.888e-03 | failed | 9.417e-03 | 1.350e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.22 | 2.847e-02 | failed | 1.023e-02 | failed | 8.830e-03 | failed | 9.305e-03 | 1.400e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | channel | 1.22 | 3.174e-02 | failed | 1.007e-02 | failed | 8.840e-03 | failed | 9.356e-03 | 1.288e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | jameson | channel | 1.22 | 3.539e-02 | failed | 9.958e-03 | failed | 9.335e-03 | failed | 1.033e-02 | 1.020e-02 | failed | failed | 5.025e+00 |
| entropy-viscosity entropy-function | minbee | channel | 1.23 | 3.200e-02 | failed | 1.025e-02 | failed | 8.812e-03 | failed | 9.320e-03 | 1.307e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | jameson | channel | 1.23 | 3.582e-02 | failed | 1.002e-02 | failed | 9.508e-03 | failed | 1.056e-02 | 9.755e-03 | failed | failed | 5.285e+00 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.23 | 2.878e-02 | failed | 1.094e-02 | failed | 9.077e-03 | failed | 9.494e-03 | 1.320e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-leer | channel | 1.24 | 3.270e-02 | failed | 1.035e-02 | failed | 8.944e-03 | failed | 9.523e-03 | 1.265e-02 | failed | failed | failed |
| entropy-viscosity energy | jameson | channel | 1.25 | 3.752e-02 | failed | 1.047e-02 | failed | 9.656e-03 | failed | 1.079e-02 | **9.317e-03** | failed | failed | 5.524e+00 |
| entropy-viscosity entropy-function | van-leer | energy | 1.26 | 3.937e-02 | failed | 9.991e-03 | failed | 8.598e-03 | failed | 9.256e-03 | 1.277e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | compression | energy | 1.26 | 4.765e-02 | failed | 8.882e-03 | failed | 8.607e-03 | failed | 9.809e-03 | 1.133e-02 | failed | failed | 5.759e+00 |
| entropy-viscosity entropy-function | minbee | energy | 1.27 | 4.228e-02 | failed | 1.014e-02 | failed | 8.419e-03 | failed | 8.954e-03 | 1.303e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.29 | 4.418e-02 | failed | 9.829e-03 | failed | 8.430e-03 | failed | 8.943e-03 | 1.360e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | jameson | channel | 1.29 | 4.060e-02 | failed | 1.069e-02 | failed | 9.572e-03 | failed | 1.062e-02 | 1.013e-02 | failed | failed | 5.945e+00 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.29 | 4.182e-02 | failed | 1.019e-02 | failed | 8.500e-03 | failed | 8.968e-03 | 1.382e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | van-albada | energy | 1.29 | 4.642e-02 | failed | 9.925e-03 | failed | 8.450e-03 | failed | 9.028e-03 | 1.282e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.29 | 4.342e-02 | failed | 9.795e-03 | failed | 8.583e-03 | failed | 9.166e-03 | 1.356e-02 | failed | failed | failed |
| entropy-viscosity entropy-function | none | energy | 1.37 | 3.610e-02 | failed | 1.345e-02 | failed | 9.234e-03 | failed | 9.562e-03 | 1.421e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | none | energy | 1.38 | 3.292e-02 | failed | 1.362e-02 | failed | 9.456e-03 | failed | 9.755e-03 | 1.512e-02 | failed | failed | 2.370e+00 |
| entropy-viscosity specific-entropy | minbee | energy | 1.42 | 5.365e-02 | failed | 1.063e-02 | failed | 9.794e-03 | failed | 1.122e-02 | 1.157e-02 | failed | failed | 5.472e+00 |
| wavespeed mean | compression | energy | 1.42 | 5.474e-02 | failed | 1.477e-02 | failed | 8.864e-03 | failed | 8.962e-03 | 1.134e-02 | failed | failed | 2.485e+00 |
| entropy-viscosity specific-entropy | none | energy | 1.43 | 5.110e-02 | failed | 1.047e-02 | failed | 1.029e-02 | failed | 1.144e-02 | 1.212e-02 | failed | failed | 5.422e+00 |
| wavespeed max | compression | energy | 1.44 | 5.495e-02 | failed | 1.528e-02 | failed | 9.018e-03 | failed | 9.114e-03 | 1.134e-02 | failed | failed | 2.023e+00 |
| entropy-viscosity specific-entropy | minbee | channel | 1.44 | 5.467e-02 | failed | 1.057e-02 | failed | 1.024e-02 | failed | 1.164e-02 | 1.139e-02 | failed | failed | 5.703e+00 |
| entropy-viscosity specific-entropy | van-albada | energy | 1.44 | 6.090e-02 | failed | 1.041e-02 | failed | 9.723e-03 | failed | 1.126e-02 | 1.143e-02 | failed | failed | 5.698e+00 |
| entropy-viscosity specific-entropy | van-albada | channel | 1.45 | 5.540e-02 | failed | 1.064e-02 | failed | 1.027e-02 | failed | 1.173e-02 | 1.124e-02 | failed | failed | 5.833e+00 |
| entropy-viscosity specific-entropy | van-leer | energy | 1.45 | 5.590e-02 | failed | 1.117e-02 | failed | 9.892e-03 | failed | 1.143e-02 | 1.133e-02 | failed | failed | 5.560e+00 |
| entropy-viscosity specific-entropy | jameson | pressure | 1.46 | 5.534e-02 | failed | 1.114e-02 | failed | 1.097e-02 | failed | 1.318e-02 | 9.435e-03 | failed | failed | 6.970e+00 |
| entropy-viscosity specific-entropy | van-leer | channel | 1.46 | 5.636e-02 | failed | 1.115e-02 | failed | 1.034e-02 | failed | 1.184e-02 | 1.106e-02 | failed | failed | 5.875e+00 |
| entropy-viscosity specific-entropy | jameson | channel | 1.56 | 6.070e-02 | failed | 1.255e-02 | failed | 1.142e-02 | failed | 1.375e-02 | 9.619e-03 | failed | failed | 6.653e+00 |
| wavespeed mean | van-leer | channel | 1.56 | 3.923e-02 | failed | 1.350e-02 | failed | 1.110e-02 | failed | 1.150e-02 | 1.717e-02 | failed | failed | 3.143e+00 |
| wavespeed max | van-leer | channel | 1.56 | 3.766e-02 | failed | 1.374e-02 | failed | 1.126e-02 | failed | 1.162e-02 | 1.734e-02 | failed | failed | 2.517e+00 |
| wavespeed mean | van-albada | channel | 1.62 | 3.941e-02 | failed | 1.425e-02 | failed | 1.168e-02 | failed | 1.188e-02 | 1.789e-02 | failed | failed | 2.870e+00 |
| wavespeed max | van-albada | channel | 1.63 | 3.814e-02 | failed | 1.451e-02 | failed | 1.191e-02 | failed | 1.210e-02 | 1.809e-02 | failed | failed | 2.283e+00 |
| wavespeed mean | van-leer | energy | 1.77 | 6.992e-02 | failed | 1.351e-02 | failed | 1.140e-02 | failed | 1.162e-02 | 1.758e-02 | failed | failed | 3.202e+00 |
| wavespeed max | van-leer | energy | 1.78 | 6.724e-02 | failed | 1.389e-02 | failed | 1.149e-02 | failed | 1.173e-02 | 1.801e-02 | failed | failed | 2.805e+00 |
| wavespeed mean | van-albada | energy | 1.79 | 6.133e-02 | failed | 1.454e-02 | failed | 1.159e-02 | failed | 1.202e-02 | 1.844e-02 | failed | failed | 3.078e+00 |
| wavespeed max | van-albada | energy | 1.80 | 5.920e-02 | failed | 1.490e-02 | failed | 1.174e-02 | failed | 1.218e-02 | 1.888e-02 | failed | failed | 2.658e+00 |
| wavespeed mean | minbee | channel | 1.80 | 4.310e-02 | failed | 1.613e-02 | failed | 1.319e-02 | failed | 1.333e-02 | 1.969e-02 | failed | failed | 2.819e+00 |
| wavespeed max | minbee | channel | 1.82 | 4.200e-02 | failed | 1.640e-02 | failed | 1.342e-02 | failed | 1.357e-02 | 1.992e-02 | failed | failed | 2.230e+00 |
| wavespeed mean | minbee | energy | 1.99 | 6.740e-02 | failed | 1.618e-02 | failed | 1.276e-02 | failed | 1.333e-02 | 2.132e-02 | failed | failed | 3.105e+00 |
| wavespeed max | minbee | energy | 2.02 | 6.767e-02 | failed | 1.656e-02 | failed | 1.290e-02 | failed | 1.338e-02 | 2.179e-02 | failed | failed | 2.651e+00 |
| wavespeed mean | none | energy | 3.77 | 8.278e-02 | failed | 2.955e-02 | 9.644e-01 | 2.635e-02 | failed | 2.916e-02 | 5.084e-02 | failed | failed | 2.965e+00 |
| wavespeed max | none | energy | 3.80 | 8.242e-02 | failed | 2.987e-02 | 8.298e-01 | 2.672e-02 | failed | 2.956e-02 | 5.170e-02 | failed | failed | 2.499e+00 |

**`riemann:rho` at cells = 50** (score: geometric mean of the error over the best error of each column, over lax, modified-sod, sod, toro-1, toro-2; bold: the best of a column)

| coefficient | limiter | limiter_variable | score | lax | leblanc | modified-sod | slow-shock | sod | stationary-contact | toro-1 | toro-2 | toro-3 | toro-4 | toro-5 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| entropy-viscosity energy+specific-entropy | jameson | pressure | 1.08 | 5.091e-02 | failed | 1.479e-02 | failed | 1.555e-02 | failed | 1.605e-02 | 1.605e-02 | failed | failed | 4.128e+00 |
| entropy-viscosity energy+entropy-function | jameson | pressure | 1.09 | 5.237e-02 | failed | 1.502e-02 | failed | 1.525e-02 | failed | 1.593e-02 | 1.613e-02 | failed | failed | 4.050e+00 |
| entropy-viscosity energy+specific-entropy | compression | energy | 1.09 | 5.301e-02 | failed | 1.470e-02 | failed | **1.346e-02** | failed | **1.376e-02** | 2.137e-02 | failed | failed | 3.699e+00 |
| entropy-viscosity entropy-function | jameson | pressure | 1.11 | 5.494e-02 | failed | 1.546e-02 | failed | 1.544e-02 | failed | 1.605e-02 | 1.589e-02 | failed | failed | 4.999e+00 |
| entropy-viscosity energy | compression | energy | 1.11 | 5.530e-02 | failed | **1.429e-02** | failed | 1.414e-02 | failed | 1.410e-02 | 2.147e-02 | failed | failed | failed |
| entropy-viscosity energy | jameson | pressure | 1.11 | 5.478e-02 | failed | 1.496e-02 | failed | 1.599e-02 | failed | 1.641e-02 | 1.582e-02 | failed | failed | 4.403e+00 |
| entropy-viscosity energy+entropy-function | jameson | channel | 1.11 | 5.461e-02 | failed | 1.532e-02 | failed | 1.551e-02 | failed | 1.613e-02 | 1.635e-02 | failed | failed | 4.266e+00 |
| entropy-viscosity energy+specific-entropy | jameson | channel | 1.12 | 5.377e-02 | failed | 1.545e-02 | failed | 1.592e-02 | failed | 1.645e-02 | 1.617e-02 | failed | failed | 4.286e+00 |
| entropy-viscosity specific-entropy | compression | energy | 1.13 | 5.385e-02 | failed | 1.507e-02 | failed | 1.414e-02 | failed | 1.495e-02 | 2.137e-02 | failed | failed | 5.010e+00 |
| wavespeed max | jameson | pressure | 1.13 | 5.124e-02 | failed | 1.599e-02 | failed | 1.479e-02 | failed | 1.593e-02 | 1.966e-02 | failed | failed | 3.057e+00 |
| entropy-viscosity entropy-function | jameson | channel | 1.13 | 5.683e-02 | failed | 1.604e-02 | failed | 1.576e-02 | failed | 1.648e-02 | 1.611e-02 | failed | failed | 5.116e+00 |
| wavespeed mean | jameson | pressure | 1.14 | 5.423e-02 | failed | 1.563e-02 | failed | 1.481e-02 | failed | 1.578e-02 | 1.941e-02 | failed | failed | 3.651e+00 |
| entropy-viscosity energy | minbee | channel | 1.14 | 5.061e-02 | failed | 1.471e-02 | failed | 1.553e-02 | failed | 1.615e-02 | 2.092e-02 | failed | failed | failed |
| entropy-viscosity energy | van-albada | channel | 1.14 | 5.066e-02 | failed | 1.486e-02 | failed | 1.563e-02 | failed | 1.618e-02 | 2.066e-02 | failed | failed | failed |
| entropy-viscosity energy | jameson | channel | 1.14 | 5.713e-02 | failed | 1.595e-02 | failed | 1.635e-02 | failed | 1.684e-02 | 1.578e-02 | failed | failed | failed |
| wavespeed max | jameson | channel | 1.14 | 5.594e-02 | failed | 1.508e-02 | failed | 1.491e-02 | failed | 1.589e-02 | 1.992e-02 | failed | failed | 3.377e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | channel | 1.15 | 4.886e-02 | failed | 1.502e-02 | failed | 1.560e-02 | failed | 1.675e-02 | 2.083e-02 | failed | failed | 4.348e+00 |
| entropy-viscosity entropy-function | compression | energy | 1.15 | 5.790e-02 | failed | 1.684e-02 | failed | 1.368e-02 | failed | 1.403e-02 | 2.138e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | channel | 1.15 | 5.004e-02 | failed | 1.506e-02 | failed | 1.560e-02 | failed | 1.678e-02 | 2.039e-02 | failed | failed | 4.450e+00 |
| entropy-viscosity energy+specific-entropy | minbee | channel | 1.15 | **4.873e-02** | failed | 1.504e-02 | failed | 1.560e-02 | failed | 1.674e-02 | 2.109e-02 | failed | failed | 4.199e+00 |
| entropy-viscosity energy | van-leer | channel | 1.15 | 5.181e-02 | failed | 1.520e-02 | failed | 1.583e-02 | failed | 1.640e-02 | 2.023e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | compression | energy | 1.15 | 5.991e-02 | failed | 1.705e-02 | failed | 1.364e-02 | failed | 1.395e-02 | 2.138e-02 | failed | failed | failed |
| wavespeed mean | jameson | channel | 1.15 | 5.940e-02 | failed | 1.502e-02 | failed | 1.496e-02 | failed | 1.592e-02 | 1.959e-02 | failed | failed | 3.938e+00 |
| entropy-viscosity entropy-function | van-leer | channel | 1.17 | 5.267e-02 | failed | 1.616e-02 | failed | 1.532e-02 | failed | 1.659e-02 | 2.055e-02 | failed | failed | 5.205e+00 |
| entropy-viscosity specific-entropy | jameson | pressure | 1.17 | 6.055e-02 | failed | 1.660e-02 | failed | 1.620e-02 | failed | 1.740e-02 | **1.573e-02** | failed | failed | 5.623e+00 |
| entropy-viscosity entropy-function | van-albada | channel | 1.17 | 5.166e-02 | failed | 1.612e-02 | failed | 1.526e-02 | failed | 1.650e-02 | 2.127e-02 | failed | failed | 5.017e+00 |
| entropy-viscosity energy | van-leer | energy | 1.17 | 5.848e-02 | failed | 1.526e-02 | failed | 1.532e-02 | failed | 1.601e-02 | 2.070e-02 | failed | failed | failed |
| entropy-viscosity energy+entropy-function | van-leer | channel | 1.18 | 5.079e-02 | failed | 1.609e-02 | failed | 1.542e-02 | failed | 1.663e-02 | 2.199e-02 | failed | failed | 4.614e+00 |
| entropy-viscosity energy | van-albada | energy | 1.18 | 6.262e-02 | failed | 1.486e-02 | failed | 1.513e-02 | failed | 1.572e-02 | 2.090e-02 | failed | failed | failed |
| entropy-viscosity energy+specific-entropy | van-leer | energy | 1.18 | 5.905e-02 | failed | 1.570e-02 | failed | 1.491e-02 | failed | 1.585e-02 | 2.121e-02 | failed | failed | 4.058e+00 |
| entropy-viscosity energy+entropy-function | van-albada | channel | 1.18 | 4.984e-02 | failed | 1.619e-02 | failed | 1.541e-02 | failed | 1.657e-02 | 2.274e-02 | failed | failed | 4.457e+00 |
| entropy-viscosity energy+specific-entropy | van-albada | energy | 1.18 | 6.042e-02 | failed | 1.576e-02 | failed | 1.480e-02 | failed | 1.570e-02 | 2.142e-02 | failed | failed | 4.167e+00 |
| entropy-viscosity energy+specific-entropy | minbee | energy | 1.19 | 5.718e-02 | failed | 1.596e-02 | failed | 1.504e-02 | failed | 1.598e-02 | 2.184e-02 | failed | failed | 3.924e+00 |
| entropy-viscosity specific-entropy | van-albada | energy | 1.19 | 6.339e-02 | failed | 1.651e-02 | failed | 1.516e-02 | failed | 1.641e-02 | 1.858e-02 | failed | failed | 5.255e+00 |
| entropy-viscosity entropy-function | minbee | channel | 1.19 | 5.209e-02 | failed | 1.687e-02 | failed | 1.535e-02 | failed | 1.643e-02 | 2.192e-02 | failed | failed | 4.972e+00 |
| entropy-viscosity energy | minbee | energy | 1.19 | 6.289e-02 | failed | 1.518e-02 | failed | 1.507e-02 | failed | 1.585e-02 | 2.132e-02 | failed | failed | failed |
| entropy-viscosity energy | none | energy | 1.20 | 5.367e-02 | failed | 1.561e-02 | failed | 1.536e-02 | failed | 1.602e-02 | 2.461e-02 | failed | failed | failed |
| entropy-viscosity specific-entropy | minbee | energy | 1.20 | 6.236e-02 | failed | 1.700e-02 | failed | 1.549e-02 | failed | 1.678e-02 | 1.859e-02 | failed | failed | 5.063e+00 |
| entropy-viscosity energy+entropy-function | minbee | channel | 1.20 | 5.019e-02 | failed | 1.708e-02 | failed | 1.553e-02 | failed | 1.656e-02 | 2.329e-02 | failed | failed | 4.322e+00 |
| entropy-viscosity specific-entropy | minbee | channel | 1.21 | 6.001e-02 | failed | 1.667e-02 | failed | 1.623e-02 | failed | 1.764e-02 | 1.851e-02 | failed | failed | 5.361e+00 |
| entropy-viscosity specific-entropy | van-albada | channel | 1.21 | 6.039e-02 | failed | 1.670e-02 | failed | 1.624e-02 | failed | 1.767e-02 | 1.844e-02 | failed | failed | 5.517e+00 |
| entropy-viscosity specific-entropy | van-leer | energy | 1.21 | 6.475e-02 | failed | 1.711e-02 | failed | 1.547e-02 | failed | 1.675e-02 | 1.859e-02 | failed | failed | 5.130e+00 |
| entropy-viscosity specific-entropy | jameson | channel | 1.22 | 6.536e-02 | failed | 1.764e-02 | failed | 1.658e-02 | failed | 1.784e-02 | 1.584e-02 | failed | failed | 5.499e+00 |
| entropy-viscosity specific-entropy | van-leer | channel | 1.22 | 6.203e-02 | failed | 1.706e-02 | failed | 1.627e-02 | failed | 1.774e-02 | 1.822e-02 | failed | failed | 5.537e+00 |
| entropy-viscosity entropy-function | van-leer | energy | 1.23 | 6.306e-02 | failed | 1.702e-02 | failed | 1.496e-02 | failed | 1.583e-02 | 2.241e-02 | failed | failed | 4.697e+00 |
| entropy-viscosity specific-entropy | none | energy | 1.24 | 5.888e-02 | failed | 1.700e-02 | failed | 1.670e-02 | failed | 1.804e-02 | 1.933e-02 | failed | failed | 4.962e+00 |
| entropy-viscosity entropy-function | minbee | energy | 1.24 | 6.168e-02 | failed | 1.738e-02 | failed | 1.482e-02 | failed | 1.571e-02 | 2.375e-02 | failed | failed | 4.655e+00 |
| entropy-viscosity entropy-function | van-albada | energy | 1.24 | 6.746e-02 | failed | 1.698e-02 | failed | 1.480e-02 | failed | 1.569e-02 | 2.280e-02 | failed | failed | 4.664e+00 |
| entropy-viscosity energy+entropy-function | van-albada | energy | 1.26 | 6.922e-02 | failed | 1.647e-02 | failed | 1.488e-02 | failed | 1.579e-02 | 2.445e-02 | failed | failed | 4.188e+00 |
| entropy-viscosity energy+specific-entropy | none | energy | 1.26 | 5.207e-02 | failed | 1.798e-02 | failed | 1.624e-02 | failed | 1.713e-02 | 2.520e-02 | failed | failed | 3.645e+00 |
| entropy-viscosity energy+entropy-function | van-leer | energy | 1.27 | 7.085e-02 | failed | 1.637e-02 | failed | 1.503e-02 | failed | 1.596e-02 | 2.410e-02 | failed | failed | 4.110e+00 |
| entropy-viscosity energy+entropy-function | minbee | energy | 1.29 | 6.854e-02 | failed | 1.715e-02 | failed | 1.508e-02 | failed | 1.600e-02 | 2.523e-02 | failed | failed | 3.952e+00 |
| wavespeed mean | compression | energy | 1.35 | 8.413e-02 | failed | 2.185e-02 | failed | 1.468e-02 | failed | 1.561e-02 | 2.137e-02 | failed | failed | 2.948e+00 |
| wavespeed max | compression | energy | 1.37 | 8.495e-02 | failed | 2.265e-02 | failed | 1.487e-02 | failed | 1.583e-02 | 2.137e-02 | failed | failed | 2.527e+00 |
| entropy-viscosity entropy-function | none | energy | 1.41 | 5.932e-02 | failed | 2.287e-02 | failed | 1.664e-02 | failed | 1.731e-02 | 2.929e-02 | failed | failed | 4.488e+00 |
| entropy-viscosity energy+entropy-function | none | energy | 1.45 | 5.899e-02 | failed | 2.308e-02 | failed | 1.712e-02 | failed | 1.773e-02 | 3.129e-02 | failed | failed | failed |
| wavespeed mean | van-leer | channel | 1.59 | 6.453e-02 | failed | 2.275e-02 | failed | 2.083e-02 | failed | 2.155e-02 | 3.109e-02 | failed | failed | 3.589e+00 |
| wavespeed max | van-leer | channel | 1.60 | 6.291e-02 | failed | 2.313e-02 | failed | 2.118e-02 | failed | 2.198e-02 | 3.166e-02 | failed | failed | 3.200e+00 |
| wavespeed mean | van-albada | channel | 1.66 | 6.538e-02 | failed | 2.382e-02 | failed | 2.172e-02 | failed | 2.271e-02 | 3.357e-02 | failed | failed | 3.454e+00 |
| wavespeed max | van-albada | channel | 1.68 | 6.411e-02 | failed | 2.422e-02 | failed | 2.209e-02 | failed | 2.317e-02 | 3.420e-02 | failed | failed | 3.056e+00 |
| wavespeed mean | van-albada | energy | 1.70 | 8.302e-02 | failed | 2.109e-02 | failed | 1.937e-02 | failed | 2.082e-02 | 4.104e-02 | failed | failed | 3.393e+00 |
| wavespeed mean | van-leer | energy | 1.72 | 9.633e-02 | failed | 1.975e-02 | failed | 1.973e-02 | failed | 2.082e-02 | 3.892e-02 | failed | failed | 3.521e+00 |
| wavespeed max | van-leer | energy | 1.73 | 9.537e-02 | failed | 2.020e-02 | failed | 1.983e-02 | failed | 2.051e-02 | 4.005e-02 | failed | failed | 3.181e+00 |
| wavespeed max | van-albada | energy | 1.74 | 8.689e-02 | failed | 2.159e-02 | failed | 1.950e-02 | failed | 2.108e-02 | 4.220e-02 | failed | failed | 3.079e+00 |
| wavespeed mean | minbee | channel | 1.82 | 7.009e-02 | failed | 2.575e-02 | failed | 2.333e-02 | failed | 2.495e-02 | 3.905e-02 | failed | failed | 3.368e+00 |
| wavespeed max | minbee | channel | 1.84 | 6.918e-02 | failed | 2.612e-02 | failed | 2.372e-02 | failed | 2.542e-02 | 3.980e-02 | failed | failed | 2.965e+00 |
| wavespeed mean | minbee | energy | 1.88 | 9.717e-02 | failed | 2.307e-02 | failed | 2.083e-02 | failed | 2.238e-02 | 4.615e-02 | failed | failed | 3.411e+00 |
| wavespeed max | minbee | energy | 1.91 | 9.616e-02 | failed | 2.355e-02 | failed | 2.118e-02 | failed | 2.296e-02 | 4.745e-02 | failed | failed | 3.070e+00 |
| wavespeed mean | none | energy | 2.98 | 1.090e-01 | failed | 3.531e-02 | failed | 3.557e-02 | failed | 4.077e-02 | 8.471e-02 | failed | failed | 3.288e+00 |
| wavespeed max | none | energy | 3.01 | 1.088e-01 | failed | 3.570e-02 | failed | 3.607e-02 | failed | 4.135e-02 | 8.660e-02 | failed | failed | 2.944e+00 |

Data: [euler-riemann-viscosity-weno5.csv](euler-riemann-viscosity-weno5.csv); sweep spec `workflows/verification/euler-riemann-viscosity-weno5.yaml`.
