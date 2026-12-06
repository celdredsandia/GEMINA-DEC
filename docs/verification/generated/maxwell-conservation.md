# Maxwell: invariants per integrator

The dielectric cavity (conducting walls, a Gaussian dielectric lens and a varying permeability,
16^3 cells, 40 steps at cfl 0.3, inside every method's stability limit). `drift:energy` is the largest relative change of the energy
over the run; `max_divB` and `charge_drift` are the largest |dB| and the change of the interior
charge dD at the last step. Every method keeps dB and the charge at round-off, because each
update of B is d of something and each update of D is d of something away from the walls; only
the energy-conserving methods conserve the energy (to the Newton tolerance).

| Run | `drift:energy` | `max_divB` | `charge_drift` |
|---|---|---|---|
| stormer-verlet | 9.975e-04 | 6.546e-18 ✓ | 6.939e-18 ✓ |
| yoshida4 | 1.332e-06 | 1.068e-17 ✓ | 1.648e-17 ✓ |
| staggered-ab4 | 5.169e-07 | 7.925e-18 ✓ | 1.561e-17 ✓ |
| leapfrog-me4 | 4.540e-07 | 5.821e-18 ✓ | 1.388e-17 ✓ |
| energy-conserving-s1 | 1.686e-14 ✓ | 3.632e-18 ✓ | 7.806e-18 ✓ |
| energy-conserving-s2 | 1.670e-14 ✓ | 5.069e-18 ✓ | 1.475e-17 ✓ |
| rk4 | 8.158e-08 | 7.535e-18 ✓ | 1.475e-17 ✓ |

Limits: `max_divB` ≤ 1e-13; `charge_drift` ≤ 1e-13; `drift:energy` ≤ 1e-11 (energy-conserving-s1), 1e-11 (energy-conserving-s2).

Data: [maxwell-conservation.csv](maxwell-conservation.csv); sweep spec `workflows/verification/maxwell-conservation.yaml`.
