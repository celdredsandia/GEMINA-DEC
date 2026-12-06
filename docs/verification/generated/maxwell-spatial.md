# Maxwell: spatial convergence

The `born-infeld` bracket with the linear `maxwell` Hamiltonian on the Yee grid, against the exact
solutions of an oblique plane wave (periodic box, one period) and a cavity mode (conducting walls,
t = 1), at cfl 0.5. `error_D` and `error_B` are relative L2 errors of the final state. The
discretization is second order in space; Störmer–Verlet is second order and the
modified-equation leapfrog fourth order in time, so both converge at second order overall.

![spatial convergence](maxwell-spatial.png)


**plane-wave, method=stormer-verlet**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 9.739e-02 | – | 8.648e-02 | – |
| 16 | 2.130e-02 | 2.19 | 2.064e-02 | 2.07 |
| 32 | 5.238e-03 | 2.02 | 5.197e-03 | 1.99 |

`error_D`: last observed order 2.02 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.99 (expected ≥ 1.8) ✓

**plane-wave, method=leapfrog-me4**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 1.644e-01 | – | 1.561e-01 | – |
| 16 | 4.057e-02 | 2.02 | 4.005e-02 | 1.96 |
| 32 | 1.011e-02 | 2.01 | 1.007e-02 | 1.99 |

`error_D`: last observed order 2.01 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.99 (expected ≥ 1.8) ✓

**cavity, method=stormer-verlet**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 9.935e-03 | – | 6.634e-03 | – |
| 16 | 2.456e-03 | 2.02 | 1.662e-03 | 2.00 |
| 32 | 6.123e-04 | 2.00 | 4.156e-04 | 2.00 |

`error_D`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_B`: last observed order 2.00 (expected ≥ 1.8) ✓

**cavity, method=leapfrog-me4**

| cells | `error_D` | order | `error_B` | order |
|---|---|---|---|---|
| 8 | 3.972e-02 | – | 3.040e-02 | – |
| 16 | 9.823e-03 | 2.02 | 7.756e-03 | 1.97 |
| 32 | 2.449e-03 | 2.00 | 1.949e-03 | 1.99 |

`error_D`: last observed order 2.00 (expected ≥ 1.8) ✓

`error_B`: last observed order 1.99 (expected ≥ 1.8) ✓

Data: [maxwell-spatial.csv](maxwell-spatial.csv); sweep spec `workflows/verification/maxwell-spatial.yaml`.
