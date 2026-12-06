# Lie–Poisson compressible Euler: 1D Riemann problems

Every 1D Riemann problem of the reference data (centered transport, the viscous regularization
with the `wavespeed` or `entropy-viscosity` coefficient, transmissive ends, cfl 0.3). Values are
L1 errors against the exact cell averages. Solutions with shocks and contacts converge at first
order at best; Sod, Toro test 1 and the double rarefaction (Toro test 2) reach order 0.5 to 0.7 in
every variable. Lax's tube and the modified Sod problem (sonic rarefaction) converge slowly
(orders 0.1 to 0.4), Toro test 5 and the slow shock do not converge at these resolutions, and
problems with pressure ratios of 10^5 or more across the initial jump (Toro tests 3 and 4, the
stationary contact, LeBlanc) fail in the first steps. These are listed in TODO.md; only the
converging problems carry an expected order.

![1D Riemann problems](euler-riemann.png)


**lax, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 7.632e-02 | – | 8.210e-02 | – | 7.163e-02 | – |
| 200 | 5.585e-02 | 0.45 | 5.922e-02 | 0.47 | 5.575e-02 | 0.36 |
| 400 | 4.214e-02 | 0.41 | 4.961e-02 | 0.26 | 5.298e-02 | 0.07 |

**lax, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 4.387e-02 | – | 9.564e-02 | – | 1.314e-01 | – |
| 200 | 3.518e-02 | 0.32 | 7.839e-02 | 0.29 | 1.074e-01 | 0.29 |
| 400 | 2.862e-02 | 0.30 | 6.733e-02 | 0.22 | 8.966e-02 | 0.26 |

**leblanc, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**leblanc, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**modified-sod, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.965e-02 | – | 4.885e-02 | – | 2.962e-02 | – |
| 200 | 2.200e-02 | 0.43 | 3.463e-02 | 0.50 | 2.202e-02 | 0.43 |
| 400 | 1.692e-02 | 0.38 | 3.065e-02 | 0.18 | 1.760e-02 | 0.32 |

**modified-sod, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.415e-02 | – | 4.423e-02 | – | 2.816e-02 | – |
| 200 | 1.916e-02 | 0.33 | 3.439e-02 | 0.36 | 2.409e-02 | 0.23 |
| 400 | 1.693e-02 | 0.18 | 3.100e-02 | 0.15 | 2.165e-02 | 0.15 |

**slow-shock, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 3.188e-01 | – | 2.844e-01 | – | 9.361e-01 | – |
| 200 | 3.169e-01 | 0.01 | 2.688e-01 | 0.08 | 9.243e-01 | 0.02 |
| 400 | 3.162e-01 | 0.00 | 2.611e-01 | 0.04 | 9.184e-01 | 0.01 |

**slow-shock, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | 2.195e+00 | – | 1.277e+00 | – | 6.447e+00 | – |
| 400 | failed | – | failed | – | failed | – |

**sod, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.630e-02 | – | 4.464e-02 | – | 2.550e-02 | – |
| 200 | 1.799e-02 | 0.55 | 2.784e-02 | 0.68 | 1.641e-02 | 0.64 |
| 400 | 1.179e-02 | 0.61 | 1.813e-02 | 0.62 | 1.075e-02 | 0.61 |

`riemann:rho`: last observed order 0.61 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.62 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.61 (expected ≥ 0.45) ✓

**sod, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.166e-02 | – | 3.048e-02 | – | 1.168e-02 | – |
| 200 | 7.830e-03 | 0.57 | 1.988e-02 | 0.62 | 7.549e-03 | 0.63 |
| 400 | 5.296e-03 | 0.56 | 1.358e-02 | 0.55 | 5.096e-03 | 0.57 |

`riemann:rho`: last observed order 0.56 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.55 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.57 (expected ≥ 0.45) ✓

**stationary-contact, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**stationary-contact, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-1, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.917e-02 | – | 4.614e-02 | – | 2.741e-02 | – |
| 200 | 1.924e-02 | 0.60 | 2.895e-02 | 0.67 | 1.771e-02 | 0.63 |
| 400 | 1.301e-02 | 0.56 | 2.018e-02 | 0.52 | 1.192e-02 | 0.57 |

`riemann:rho`: last observed order 0.56 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.52 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.57 (expected ≥ 0.45) ✓

**toro-1, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.253e-02 | – | 3.147e-02 | – | 1.258e-02 | – |
| 200 | 8.361e-03 | 0.58 | 2.092e-02 | 0.59 | 8.137e-03 | 0.63 |
| 400 | 5.934e-03 | 0.49 | 1.501e-02 | 0.48 | 5.654e-03 | 0.53 |

`riemann:rho`: last observed order 0.49 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.48 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.53 (expected ≥ 0.45) ✓

**toro-2, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 5.125e-02 | – | 1.151e-01 | – | 3.791e-02 | – |
| 200 | 3.015e-02 | 0.77 | 7.686e-02 | 0.58 | 2.355e-02 | 0.69 |
| 400 | 1.789e-02 | 0.75 | 4.980e-02 | 0.63 | 1.435e-02 | 0.71 |

`riemann:rho`: last observed order 0.75 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.63 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 0.71 (expected ≥ 0.45) ✓

**toro-2, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 1.426e-02 | – | 7.065e-02 | – | 1.131e-02 | – |
| 200 | 6.963e-03 | 1.03 | 4.764e-02 | 0.57 | 5.397e-03 | 1.07 |
| 400 | 4.401e-03 | 0.66 | 3.217e-02 | 0.57 | 2.607e-03 | 1.05 |

`riemann:rho`: last observed order 0.66 (expected ≥ 0.45) ✓

`riemann:u`: last observed order 0.57 (expected ≥ 0.45) ✓

`riemann:p`: last observed order 1.05 (expected ≥ 0.45) ✓

**toro-3, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-3, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-4, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | failed | – | failed | – | failed | – |
| 200 | failed | – | failed | – | failed | – |
| 400 | failed | – | failed | – | failed | – |

**toro-5, type=wavespeed**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 2.177e+00 | – | 7.724e-01 | – | 1.004e+02 | – |
| 200 | 1.876e+00 | 0.21 | 6.687e-01 | 0.21 | 8.876e+01 | 0.18 |
| 400 | 1.579e+00 | 0.25 | 6.235e-01 | 0.10 | 8.182e+01 | 0.12 |

**toro-5, type=entropy-viscosity**

| cells | `riemann:rho` | order | `riemann:u` | order | `riemann:p` | order |
|---|---|---|---|---|---|---|
| 100 | 6.698e+00 | – | 4.469e+00 | – | 7.152e+02 | – |
| 200 | 9.731e+00 | -0.54 | 4.267e+00 | 0.07 | 1.208e+03 | -0.76 |
| 400 | 1.176e+01 | -0.27 | 5.417e+00 | -0.34 | 1.510e+03 | -0.32 |

Data: [euler-riemann.csv](euler-riemann.csv); sweep spec `workflows/verification/euler-riemann.yaml`.
