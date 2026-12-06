# Lie–Poisson compressible Euler: convergence on the isentropic vortex

The isentropic vortex (2D, doubly periodic, advected diagonally to t = 1) without the metric
bracket, against its exact solution.

![convergence on the isentropic vortex](euler-vortex.png)


**reconstruction=centered**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 6.771e-01 | – | 1.569e+00 | – | 8.997e-01 | – |
| 32 | 1.750e-01 | 1.95 | 4.323e-01 | 1.86 | 2.339e-01 | 1.94 |
| 64 | 4.495e-02 | 1.96 | 1.098e-01 | 1.98 | 6.018e-02 | 1.96 |
| 128 | 1.129e-02 | 1.99 | 2.755e-02 | 2.00 | 1.512e-02 | 1.99 |

`exact:rho`: last observed order 1.99 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:p`: last observed order 1.99 (expected ≥ 1.8) ✓

**reconstruction=weno5**

| cells | `exact:rho` | order | `exact:u` | order | `exact:p` | order |
|---|---|---|---|---|---|---|
| 16 | 5.056e-01 | – | 9.153e-01 | – | 6.821e-01 | – |
| 32 | 1.155e-01 | 2.13 | 1.837e-01 | 2.32 | 1.583e-01 | 2.11 |
| 64 | 2.739e-02 | 2.08 | 4.071e-02 | 2.17 | 3.776e-02 | 2.07 |
| 128 | 6.849e-03 | 2.00 | 1.005e-02 | 2.02 | 9.449e-03 | 2.00 |

`exact:rho`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:u`: last observed order 2.02 (expected ≥ 1.8) ✓

`exact:p`: last observed order 2.00 (expected ≥ 1.8) ✓

Data: [euler-vortex.csv](euler-vortex.csv); sweep spec `workflows/verification/euler-vortex.yaml`.
