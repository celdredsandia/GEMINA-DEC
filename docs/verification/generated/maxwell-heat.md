# Maxwell: heat conduction and the Seebeck field

Small changes of the temperature (amplitude 1e-3 on a background of 1), for which the equations are
linear up to that size. `thermoelectric` is a temperature wave along x and y in a periodic conductor: the
Seebeck field builds up within eps / C_jj and the wave decays with about C_qq - C_qj^2 / C_jj.
`hot-spot` is a Gaussian spot in a box with adiabatic walls. The exact solutions are in
`gemina_workflows.maxwell`; `exact:T` is relative to the change of the temperature.

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[8, 8, 8]`, `[12, 12, 12]`, `[16, 16, 16]` |
| `mesh.lengths` | `[1, 1, 1]` |
| `mesh.periodic` | swept: `true`, `false` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | `[0, 0, 0]` (default) |
| `mesh.layout` | `[uniform-primal, uniform-primal, uniform-primal]` (default) |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.metric_brackets[0].type` | `dissipative-em` |
| `model.metric_brackets[0].coefficients` | `hat` |
| `model.metric_brackets[0].conductivity` | swept: `1`, `0` |
| `model.metric_brackets[0].heat_conduction` | swept: `0.01`, `0.1` |
| `model.metric_brackets[0].thermoelectric` | swept: `0.05`, `0` |
| `model.metric_brackets[0].heat_law` | `coefficients` (default) |
| `model.metric_brackets[0].temperature` | `edges` (default) |
| `model.metric_brackets[0].magnetization_relaxation` | `0` (default) |
| `model.metric_brackets[0].polarization_relaxation` | `0` (default) |
| `model.hamiltonian.type` | `maxwell` |
| `model.hamiltonian.internal_energy.heat_capacity` | `1` |
| `model.hamiltonian.internal_energy.reference_temperature` | `1` |
| `model.entropy.type` | `total-entropy` |
| `model.entropy.variable` | `s` (default) |
| `initial-conditions.name` | `electrostatic` |
| `timestepping.method` | `energy-conserving` |
| `timestepping.dt` | swept: `0.1`, `0.025` |
| `timestepping.final_time` | swept: `1`, `0.1` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.energy-conserving.stages` | `2` |
| `timestepping.energy-conserving.quadrature_points` | swept: `6`, `4` |
| `timestepping.energy-conserving.rtol` | `1e-13` |
| `timestepping.energy-conserving.nodes` | `gauss` (default) |
| `timestepping.energy-conserving.solver` | `newton` (default) |
| `timestepping.energy-conserving.atol` | `1e-14` (default) |
| `timestepping.energy-conserving.max_iterations` | `50` (default) |
| `timestepping.energy-conserving.forcings` | `none` (default) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |

## Results

![heat conduction and the Seebeck field](maxwell-heat.png)


**thermoelectric**

| cells | `exact:T` | order | `exact:D` | order |
|---|---|---|---|---|
| 8 | 3.493e-02 | – | 3.214e-02 | – |
| 12 | 1.554e-02 | 2.00 | 1.427e-02 | 2.00 |
| 16 | 8.747e-03 | 2.00 | 8.027e-03 | 2.00 |

`exact:T`: last observed order 2.00 (expected ≥ 1.8) ✓

`exact:D`: last observed order 2.00 (expected ≥ 1.8) ✓

**hot-spot**

| cells | `exact:T` | order | `exact:D` | order |
|---|---|---|---|---|
| 8 | 3.723e-02 | – | – | – |
| 12 | 1.669e-02 | 1.98 | – | – |
| 16 | 9.378e-03 | 2.00 | – | – |

`exact:T`: last observed order 2.00 (expected ≥ 1.8) ✓

Data: [maxwell-heat.csv](maxwell-heat.csv); sweep spec `workflows/verification/maxwell-heat.yaml`.
