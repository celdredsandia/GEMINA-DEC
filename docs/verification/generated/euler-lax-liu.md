# Lie–Poisson compressible Euler: 2D Riemann problems (Lax–Liu)

Lax–Liu configurations on the unit square (64^2 cells at level `ci`, 128^2 at `full`;
centered transport, entropy viscosity, transmissive boundaries). The panels show the final
density. There is no exact solution; the CTest gate compares configuration 3 with a 256^2 run.
The centered transport leaves grid-scale ripples behind the waves that the viscous
regularization does not remove at this resolution (see TODO.md).

![2D Riemann problems (Lax–Liu)](euler-lax-liu.png)

| Run | `min_rho` | `max_mach` | `entropy` |
|---|---|---|---|
| config-3 | 1.126e-01 | 3.273e+00 | -4.554e-01 |
| config-4 | 4.996e-01 | 1.202e+00 | -1.132e-01 |
| config-6 | 3.972e-01 | 1.483e+00 | -4.022e+00 |
| config-12 | 5.313e-01 | 9.946e-01 | 1.577e-01 |

Data: [euler-lax-liu.csv](euler-lax-liu.csv); sweep spec `workflows/verification/euler-lax-liu.yaml`.
