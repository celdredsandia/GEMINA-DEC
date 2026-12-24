# Shallow water: waves that leave through open faces

A round hump of 10 m on 1000 m of water at rest spreads and leaves the box through its four faces, with
`transmissive` faces and with `inflow` faces whose exterior state is the water at rest. After 15000 s a wave has
crossed the box one and a half times. The condition is exact for waves normal to a face and sends a part
of oblique ones back: at most 0.3 m are left. The energy of the box changes by the work at the faces alone.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `2` |
| `mesh.cells` | swept: `[32, 32]`, `[64, 64]` |
| `mesh.lengths` | `[1.0e6, 1.0e6]` |
| `mesh.periodic` | `false` |
| `mesh.grid_mapping` | swept: `twisted-on-primal`, `straight-on-primal` |
| `mesh.origin` | `[0, 0]` (default) |
| `mesh.boundaries.default` | `transmissive` (only where it applies) |
| `model.poisson_brackets[0].type` | `curl-form` |
| `model.hamiltonian.type` | `thermal-shallow-water` |
| `initial-conditions.name` | `shallow-water-gaussian` |
| `timestepping.method` | `rk4` |
| `timestepping.cfl` | `0.5` |
| `timestepping.final_time` | `15000` |
| `timestepping.adaptive` | `false` (default) |
| `mesh.boundaries.default.type` | `inflow` (only where it applies) |
| `mesh.boundaries.default.moving` | `false` (default, only where it applies) |
| `mesh.boundaries.default.state.name` | `shallow-water-gaussian` (only where it applies) |
| `mesh.boundaries.default.state.params.H0` | `1000` (only where it applies) |
| `mesh.boundaries.default.state.params.dh` | `0` (only where it applies) |
| `mesh.boundaries.default.state.params.c` | `0` (only where it applies) |
| `mesh.boundaries.default.state.params.g` | `9.80616` (default, only where it applies) |
| `mesh.boundaries.default.state.params.a` | `0.333333` (default, only where it applies) |

## Solutions

![waves that leave through open faces](tswe-open-waves-solution-1.png)

Final h (t = 15000).

![waves that leave through open faces](tswe-open-waves-solution-2.png)

|v(t) − v(0)| / |v(0)| over the run for energy_change, max_h (floored at 1e-17).

## Results

| Run | `min_h` | `max_h` | `energy_change` |
|---|---|---|---|
| transmissive-twisted, cells=32x32 | 9.999e+02 ✓ | 1.000e+03 ✓ | -1.521e-03 |
| transmissive-twisted, cells=64x64 | 9.999e+02 ✓ | 1.000e+03 ✓ | -1.556e-03 |
| transmissive-straight, cells=32x32 | 9.997e+02 ✓ | 1.000e+03 ✓ | -1.664e-03 |
| transmissive-straight, cells=64x64 | 9.998e+02 ✓ | 1.000e+03 ✓ | -1.629e-03 |
| inflow-twisted, cells=32x32 | 1.000e+03 ✓ | 1.000e+03 ✓ | -1.354e-03 |
| inflow-twisted, cells=64x64 | 9.999e+02 ✓ | 1.000e+03 ✓ | -1.353e-03 |
| inflow-straight, cells=32x32 | 9.999e+02 ✓ | 1.000e+03 ✓ | -1.353e-03 |
| inflow-straight, cells=64x64 | 9.999e+02 ✓ | 1.000e+03 ✓ | -1.352e-03 |

Limits: `max_h` ≤ 1000.2; `min_h` ≥ 999.6.

Data: [tswe-open-waves.csv](tswe-open-waves.csv); sweep spec `workflows/verification/tswe-open-waves.yaml`.
