# Lie–Poisson shallow water: water budget of the moist model

The moist double vortex (32^2 cells, 20 steps of 400 s) through the `split` integrator, with the
brackets advanced by RK4 or SSPRK3 and the `three-way-physics` forcing by forward Euler. The
forcing moves water between vapour, cloud and rain cell by cell, so total water and depth are
conserved to round-off with either splitting.

| Run | `drift:total_water` | `drift:mass_h` |
|---|---|---|
| rk4, scheme=lie | 1.756e-15 ✓ | 2.134e-15 ✓ |
| rk4, scheme=strang | 1.976e-15 ✓ | 1.921e-15 ✓ |
| ssprk3, scheme=lie | 2.854e-15 ✓ | 4.055e-15 ✓ |
| ssprk3, scheme=strang | 5.049e-15 ✓ | 4.482e-15 ✓ |

Limits: `drift:total_water` ≤ 1e-12; `drift:mass_h` ≤ 1e-12.

Data: [tswe-moist.csv](tswe-moist.csv); sweep spec `workflows/verification/tswe-moist.yaml`.
