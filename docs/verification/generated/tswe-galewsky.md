# Shallow water: the Galewsky jet in curl form

The eastward Galewsky jet (80 m/s) and its mirror image on the periodic f-plane, with a depth
perturbation of 120 m on the eastward jet only, for six days. The perturbed jet rolls up from
the perturbation outward; the westward jet stays zonal. The variants change the edge values
of the potential vorticity. The centred values conserve the potential enstrophy up to the
time stepping, so it collects in grid noise. APVM removes the noise and damps the instability on
coarse grids. WENO5 with the smooth upwinding (`weno5`, the default `weno_upwind`) has the same
vortices on both grids and keeps the westward jet straight, but for faint waves at 64 cells. With the upwind side taken by
the sign of the cross-flow (`weno5-sign`) round-off picks the side on the edges along the jet,
and both jets break up everywhere. The energy changes by the time stepping only.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[64, 48]`, `[128, 96]` |
| `mesh.lengths` | `[2.8306e7, 2.0016e7]` |
| `mesh.periodic` | `true` |
| `mesh.grid_mapping` | `twisted-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.poisson_brackets[0].coriolis` | `0.00010313` |
| `model.poisson_brackets[0].vorticity.edge` | swept: `centered`, `apvm`, `weno5` |
| `model.poisson_brackets[0].vorticity.scheme` | `trisk` (default) |
| `model.poisson_brackets[0].vorticity.wall_circulation` | `advance` (default) |
| `model.poisson_brackets[0].vorticity.weights` | `metric` (default) |
| `model.poisson_brackets[0].vorticity.weno_upwind` | swept: `smooth`, `sign` |
| `model.poisson_brackets[0].vorticity.wall_rule` | `boundary-data` (default) |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `zonal-flow` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `0.8` |
| `timestepping.final_time` | `518400` |
| `timestepping.adaptive` | `false` (default) |

## Solutions

![the Galewsky jet in curl form](tswe-galewsky-solution-1.png)

Final relative_vorticity (t = 518400).

## Results

| Run | `drift:energy` | `drift:potential_enstrophy` |
|---|---|---|
| centered, cells=64x48 | 6.169e-07 ✓ | 9.855e-04 ✓ |
| centered, cells=128x96 | 2.857e-08 ✓ | 2.198e-04 ✓ |
| apvm, cells=64x48 | 6.521e-07 ✓ | 5.313e-03 ✓ |
| apvm, cells=128x96 | 2.995e-08 ✓ | 1.700e-02 ✓ |
| weno5-sign, cells=64x48 | 2.989e-06 ✓ | 5.860e-02 ✓ |
| weno5-sign, cells=128x96 | 3.748e-08 ✓ | 3.793e-02 ✓ |
| weno5, cells=64x48 | 2.884e-07 ✓ | 1.896e-02 ✓ |
| weno5, cells=128x96 | 2.029e-08 ✓ | 1.195e-02 ✓ |

Limits: `drift:energy` ≤ 5e-06 (weno5-sign), 1e-06 (default); `drift:potential_enstrophy` ≤ 0.01 (centered), 0.05 (apvm), 0.1 (weno5-sign), 0.03 (weno5).

Data: [tswe-galewsky.csv](tswe-galewsky.csv); sweep spec `workflows/verification/tswe-galewsky.yaml`.
