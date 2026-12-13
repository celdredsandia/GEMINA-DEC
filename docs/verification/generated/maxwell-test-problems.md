# Maxwell: discrete properties of the other problems

One run of each remaining Maxwell problem at its config's size.

- `electrostatic-potential` starts from E = -dφ of a discrete potential, so ⋆_ε E is in the
  kernel of the curl and stays at rest to round-off; `electrostatic-flux` samples the continuous
  field instead and oscillates by the truncation error.
- `yee-dispersion` compares a plane wave with its exact discrete dispersion relation (the error
  is the time integrator's phase error, falling as cfl^2); `yee-dispersion-continuum` compares
  with the continuum wave, so it shows the O(dx^2) phase error of the Yee grid.
- `driven-cavity-resonance` drives a cavity mode at the continuum frequency, so the amplitude
  grows linearly in time and beats slowly against the grid's mode (`error_D` is that beat).
- `hertzian-dipole` radiates from a Gaussian blob of current with a Gaussian pulse in time: the
  charge it moves is balanced by the accumulator to round-off (`charge_balance`), and the work
  it does by `energy_balance` up to the time-level mismatch of the Yee scheme's energy, which
  is why `energy_balance` is 2% for the driven cavity whose energy keeps growing.
- `high-contrast-inclusion` is a plane wave in a periodic box with an eps = 100 cube; dB stays at round-off and the
  energy-conserving method conserves the energy.
- `heat-conduction-box` and `thermoelectric-relaxation` use the dissipative bracket with the
  internal energy: total energy is conserved and entropy never decreases (`decrease:entropy`
  is the largest relative decrease between output rows).

## Solver options

Every option of the runs, from their `run.yaml` and the defaults gemina-run recorded in `run-metadata.yaml` (marked *default*); swept options list their values. The problem data (`initial-conditions.params`) are in the sweep spec, and the fixed parts of the discretization (Hodge stars, grid placement) are described on the [report's front page](../index.md).

| Option | Value |
|---|---|
| `mesh.dim` | `3` |
| `mesh.cells` | swept: `[16, 16, 16]`, `[32, 4, 4]`, `[64, 64, 64]`, `[8, 8, 8]` |
| `mesh.lengths` | swept: `[1, 1, 1]`, `[1, 0.125, 0.125]`, `[2, 2, 2]` |
| `mesh.periodic` | swept: `true`, `false` |
| `mesh.grid_mapping` | `straight-on-primal` |
| `mesh.origin` | swept: `[0, 0, 0]`, `[-1, -1, -1]` |
| `model.poisson_brackets[0].type` | `born-infeld` |
| `model.hamiltonian.type` | `maxwell` |
| `initial-conditions.name` | swept: `electrostatic`, `plane-wave`, `cavity-mode` |
| `timestepping.method` | swept: `yee`, `stormer-verlet`, `energy-conserving` |
| `timestepping.cfl` | swept: `0.5`, `0.1` |
| `timestepping.final_time` | swept: `2`, `1`, `5`, `1.5` |
| `timestepping.adaptive` | `false` (default) |
| `timestepping.num_steps` | `100` (only where it applies) |
| `timestepping.dt` | `0.05` (only where it applies) |
| `timestepping.yee.order` | `2` (default, only where it applies) |
| `timestepping.yee.half_steps` | `""` (default, only where it applies) |
| `timestepping.stormer-verlet.order` | `2` (default, only where it applies) |
| `timestepping.stormer-verlet.half_steps` | `""` (default, only where it applies) |
| `model.forcings[0].type` | `current` (only where it applies) |
| `model.forcings[0].amplitude` | `1` (only where it applies) |
| `model.forcings[0].direction` | `[0, 0, 1]` (only where it applies) |
| `model.forcings[0].profile.shape` | swept: `sine`, `gaussian` |
| `model.forcings[0].profile.wavenumbers` | `[0.5, 0.5, 0]` (only where it applies) |
| `model.forcings[0].profile.phase` | `0` (default, only where it applies) |
| `model.forcings[0].profile.background` | `0` (default, only where it applies) |
| `model.forcings[0].profile.amplitude` | `1` (default, only where it applies) |
| `model.forcings[0].profile.center` | `[0, 0, 0]` (only where it applies) |
| `model.forcings[0].profile.width` | `0.05` (only where it applies) |
| `model.forcings[0].time.shape` | swept: `sine`, `gaussian-pulse` |
| `model.forcings[0].time.frequency` | `0.707107` (only where it applies) |
| `model.forcings[0].time.phase` | `0` (default, only where it applies) |
| `model.forcings[0].time.ramp` | `0` (default, only where it applies) |
| `model.forcings[0].time.center` | `0.3` (only where it applies) |
| `model.forcings[0].time.width` | `0.1` (only where it applies) |
| `mesh.boundaries.default` | `slip-wall` (default, only where it applies) |
| `model.hamiltonian.epsilon.shape` | `step` (only where it applies) |
| `model.hamiltonian.epsilon.low` | `[0.375, 0.375, 0.375]` (only where it applies) |
| `model.hamiltonian.epsilon.high` | `[0.625, 0.625, 0.625]` (only where it applies) |
| `model.hamiltonian.epsilon.inside` | `100` (only where it applies) |
| `model.hamiltonian.epsilon.outside` | `1` (only where it applies) |
| `timestepping.energy-conserving.stages` | swept: `1`, `2` |
| `timestepping.energy-conserving.rtol` | `1e-13` (only where it applies) |
| `timestepping.energy-conserving.nodes` | `gauss` (default, only where it applies) |
| `timestepping.energy-conserving.quadrature_points` | swept: `auto`, `4`, `6` |
| `timestepping.energy-conserving.solver` | `newton` (default, only where it applies) |
| `timestepping.energy-conserving.atol` | `1e-14` (default, only where it applies) |
| `timestepping.energy-conserving.max_iterations` | `50` (default, only where it applies) |
| `timestepping.energy-conserving.forcings` | `none` (default, only where it applies) |
| `model.metric_brackets[0].type` | `dissipative-em` (only where it applies) |
| `model.metric_brackets[0].coefficients` | `hat` (only where it applies) |
| `model.metric_brackets[0].heat_conduction` | swept: `0.1`, `0.01` |
| `model.metric_brackets[0].conductivity` | swept: `0`, `1` |
| `model.metric_brackets[0].magnetization_relaxation` | `0` (default, only where it applies) |
| `model.metric_brackets[0].polarization_relaxation` | `0` (default, only where it applies) |
| `model.metric_brackets[0].thermoelectric` | swept: `0`, `0.05` |
| `model.hamiltonian.internal_energy.heat_capacity` | `1` (only where it applies) |
| `model.hamiltonian.internal_energy.reference_temperature` | `1` (only where it applies) |
| `model.entropy.type` | `total-entropy` (only where it applies) |
| `model.entropy.variable` | `s` (default, only where it applies) |

## Solutions

![discrete properties of the other problems](maxwell-test-problems-solution-1.png)

|v(t) − v(0)| / |v(0)| over the run for energy (floored at 1e-17).

![discrete properties of the other problems](maxwell-test-problems-solution-2.png)

Final D, B (t = 3.125) on the mid-plane of the last axis: for each form the component with the largest values, as stored cochain values (edge or face integrals).

## Results

| Run | `error_D` | `error_B` | `drift:energy` | `decrease:entropy` | `max_divB` | `charge_balance` | `energy_balance` |
|---|---|---|---|---|---|---|---|
| electrostatic-potential | 3.783e-16 ✓ | 1.151e-18 | 1.312e-16 ✓ | – | 8.912e-20 ✓ | – | – |
| electrostatic-flux | 4.934e-02 | 9.711e-05 | 4.597e-04 | – | 7.893e-20 ✓ | – | – |
| yee-dispersion | 5.638e-03 ✓ | 6.336e-03 | 1.073e-06 | – | 0 ✓ | – | – |
| yee-dispersion-continuum | 6.248e-01 | 6.240e-01 | 1.073e-06 | – | 0 ✓ | – | – |
| driven-cavity-resonance | 3.671e-02 | 1.453e-02 | 8.007e-01 | – | 5.638e-18 ✓ | 0 ✓ | -2.186e-02 |
| hertzian-dipole | – | – | 1.474e-06 | – | 1.383e-20 ✓ | 8.809e-20 ✓ | 3.406e-09 ✓ |
| high-contrast-inclusion | – | – | 1.173e-14 ✓ | – | 2.038e-17 ✓ | – | – |
| heat-conduction-box | – | – | 1.787e-14 ✓ | 3.065e-15 ✓ | 0 ✓ | – | – |
| thermoelectric-relaxation | – | – | 2.964e-14 ✓ | 0 ✓ | 0 ✓ | – | – |

Limits: `max_divB` ≤ 1e-13; `error_D` ≤ 1e-12 (electrostatic-potential), 0.01 (yee-dispersion); `drift:energy` ≤ 1e-12 (electrostatic-potential), 1e-12 (high-contrast-inclusion), 1e-12 (heat-conduction-box), 1e-12 (thermoelectric-relaxation); `decrease:entropy` ≤ 1e-12 (heat-conduction-box), 1e-12 (thermoelectric-relaxation); `charge_balance` ≤ 1e-13 (hertzian-dipole), 1e-13 (driven-cavity-resonance); `energy_balance` ≤ 1e-07 (hertzian-dipole).

Data: [maxwell-test-problems.csv](maxwell-test-problems.csv); sweep spec `workflows/verification/maxwell-test-problems.yaml`.
