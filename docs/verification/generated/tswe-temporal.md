# Lie–Poisson shallow water: temporal order of the integrators

The double vortex (32^2 cells, centered transport, 6 hours) with 24 to 96 steps, compared with the
same method at 384 steps. The Kinnmark–Gray methods are second order on nonlinear problems
(their third order holds for linear ones only).

![temporal order of the integrators](tswe-temporal.png)


**ssprk3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 1.020e-04 | – | 1.011e-04 | – | 1.711e-03 | – |
| 450 | 1.299e-05 | 2.97 | 1.288e-05 | 2.97 | 2.193e-04 | 2.96 |
| 225 | 1.603e-06 | 3.02 | 1.590e-06 | 3.02 | 2.721e-05 | 3.01 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.01 (expected ≥ 2.8) ✓

**ssprk43** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 5.187e-05 | – | 5.139e-05 | – | 8.718e-04 | – |
| 450 | 6.510e-06 | 2.99 | 6.453e-06 | 2.99 | 1.102e-04 | 2.98 |
| 225 | 8.016e-07 | 3.02 | 7.947e-07 | 3.02 | 1.362e-05 | 3.02 |

`S`: last observed order 3.02 (expected ≥ 2.8) ✓

`h`: last observed order 3.02 (expected ≥ 2.8) ✓

`m`: last observed order 3.02 (expected ≥ 2.8) ✓

**rk4** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 9.366e-06 | – | 9.319e-06 | – | 1.736e-04 | – |
| 450 | 5.901e-07 | 3.99 | 5.871e-07 | 3.99 | 1.084e-05 | 4.00 |
| 225 | 3.688e-08 | 4.00 | 3.669e-08 | 4.00 | 6.737e-07 | 4.01 |

`S`: last observed order 4.00 (expected ≥ 3.8) ✓

`h`: last observed order 4.00 (expected ≥ 3.8) ✓

`m`: last observed order 4.01 (expected ≥ 3.8) ✓

**kinnmark-gray-s4-p3** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 9.667e-06 | – | 9.617e-06 | – | 1.792e-04 | – |
| 450 | 7.245e-07 | 3.74 | 7.202e-07 | 3.74 | 1.332e-05 | 3.75 |
| 225 | 1.164e-07 | 2.64 | 1.154e-07 | 2.64 | 2.060e-06 | 2.69 |

`S`: last observed order 2.64 (expected ≥ 1.9) ✓

`h`: last observed order 2.64 (expected ≥ 1.9) ✓

`m`: last observed order 2.69 (expected ≥ 1.9) ✓

**energy-conserving-s1** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 4.381e-04 | – | 4.365e-04 | – | 8.016e-03 | – |
| 450 | 1.110e-04 | 1.98 | 1.106e-04 | 1.98 | 2.022e-03 | 1.99 |
| 225 | 2.659e-05 | 2.06 | 2.649e-05 | 2.06 | 4.838e-04 | 2.06 |

`S`: last observed order 2.06 (expected ≥ 1.9) ✓

`h`: last observed order 2.06 (expected ≥ 1.9) ✓

`m`: last observed order 2.06 (expected ≥ 1.9) ✓

**energy-conserving-s2** (reference: the finest run, dt = 56.25)

| dt | `S` | order | `h` | order | `m` | order |
|---|---|---|---|---|---|---|
| 900 | 1.557e-06 | – | 1.549e-06 | – | 2.830e-05 | – |
| 450 | 9.845e-08 | 3.98 | 9.792e-08 | 3.98 | 1.789e-06 | 3.98 |
| 225 | 6.149e-09 | 4.00 | 6.115e-09 | 4.00 | 1.117e-07 | 4.00 |

`S`: last observed order 4.00 (expected ≥ 3.8) ✓

`h`: last observed order 4.00 (expected ≥ 3.8) ✓

`m`: last observed order 4.00 (expected ≥ 3.8) ✓

Data: [tswe-temporal.csv](tswe-temporal.csv); sweep spec `workflows/verification/tswe-temporal.yaml`.
