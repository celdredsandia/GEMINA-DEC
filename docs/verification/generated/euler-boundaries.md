# Lie–Poisson compressible Euler: boundary budgets

Slip walls close the bracket's fluxes, so mass is conserved to round-off and the entropy never
decreases (Sod reflecting off both walls to t = 0.6, and a 2D quadrant problem at rest in a closed box to t = 0.5).
Sod with transmissive ends conserves mass until a wave reaches an end (not before t = 0.2); the
wall-reflection run takes in mass through its inflow face, which `boundary_mass_rate_rho`
reports.

| Run | `drift:mass_rho` | `decrease:entropy` | `boundary_mass_rate_rho` |
|---|---|---|---|
| sod-walls | 2.605e-14 ✓ | 0 ✓ | – |
| sod-transmissive | 8.882e-15 ✓ | 0 ✓ | 2.173e-14 |
| wall-reflection-inflow | 5.000e-01 | 3.742e-04 | 9.930e-01 |
| quadrant-walls | 9.851e-15 ✓ | 0 ✓ | – |

Limits: `drift:mass_rho` ≤ 1e-13 (sod-walls), 1e-13 (quadrant-walls), 1e-13 (sod-transmissive); `decrease:entropy` ≤ 1e-13 (sod-walls), 1e-13 (quadrant-walls), 1e-13 (sod-transmissive).

Data: [euler-boundaries.csv](euler-boundaries.csv); sweep spec `workflows/verification/euler-boundaries.yaml`.
