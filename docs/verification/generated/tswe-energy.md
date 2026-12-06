# Lie–Poisson shallow water: energy and mass per scheme

The thermal shallow water double vortex (16^2 cells, 8 steps of 1800 s) for every transport
reconstruction and both momentum advection options. The bracket is skew for every scheme, so the
energy-conserving integrator conserves energy to its Newton tolerance whatever the
reconstruction; SSPRK3 changes the energy by its truncation error. Mass and the entropy density
are conserved to round-off by both.

| Run | `drift:energy` | `drift:mass_h` | `drift:mass_S` |
|---|---|---|---|
| ssprk3, reconstruction=upwind, momentum_advection=adjoint-fiber | 2.829e-06 | 1.281e-15 ✓ | 2.254e-15 ✓ |
| ssprk3, reconstruction=upwind, momentum_advection=velocity-gradient | 2.631e-06 | 1.281e-15 ✓ | 1.734e-15 ✓ |
| ssprk3, reconstruction=centered, momentum_advection=adjoint-fiber | 3.482e-06 | 1.067e-15 ✓ | 1.907e-15 ✓ |
| ssprk3, reconstruction=centered, momentum_advection=velocity-gradient | 3.019e-06 | 1.281e-15 ✓ | 1.907e-15 ✓ |
| ssprk3, reconstruction=weno3, momentum_advection=adjoint-fiber | 3.066e-06 | 1.067e-15 ✓ | 1.387e-15 ✓ |
| ssprk3, reconstruction=weno3, momentum_advection=velocity-gradient | 2.697e-06 | 1.281e-15 ✓ | 1.734e-15 ✓ |
| ssprk3, reconstruction=weno5, momentum_advection=adjoint-fiber | 3.433e-06 | 1.281e-15 ✓ | 1.560e-15 ✓ |
| ssprk3, reconstruction=weno5, momentum_advection=velocity-gradient | 3.010e-06 | 1.067e-15 ✓ | 1.907e-15 ✓ |
| energy-conserving, reconstruction=upwind, momentum_advection=adjoint-fiber | 1.534e-15 ✓ | 8.537e-16 ✓ | 1.214e-15 ✓ |
| energy-conserving, reconstruction=upwind, momentum_advection=velocity-gradient | 1.180e-15 ✓ | 8.537e-16 ✓ | 1.040e-15 ✓ |
| energy-conserving, reconstruction=centered, momentum_advection=adjoint-fiber | 1.062e-15 ✓ | 1.281e-15 ✓ | 1.734e-15 ✓ |
| energy-conserving, reconstruction=centered, momentum_advection=velocity-gradient | 1.769e-15 ✓ | 6.403e-16 ✓ | 1.214e-15 ✓ |
| energy-conserving, reconstruction=weno3, momentum_advection=adjoint-fiber | 1.769e-15 ✓ | 1.281e-15 ✓ | 1.214e-15 ✓ |
| energy-conserving, reconstruction=weno3, momentum_advection=velocity-gradient | 1.534e-15 ✓ | 8.537e-16 ✓ | 1.214e-15 ✓ |
| energy-conserving, reconstruction=weno5, momentum_advection=adjoint-fiber | 1.416e-15 ✓ | 8.537e-16 ✓ | 1.387e-15 ✓ |
| energy-conserving, reconstruction=weno5, momentum_advection=velocity-gradient | 1.298e-15 ✓ | 1.281e-15 ✓ | 1.214e-15 ✓ |

Limits: `drift:mass_h` ≤ 1e-12; `drift:mass_S` ≤ 1e-12; `drift:energy` ≤ 1e-12 (energy-conserving).

Data: [tswe-energy.csv](tswe-energy.csv); sweep spec `workflows/verification/tswe-energy.yaml`.
