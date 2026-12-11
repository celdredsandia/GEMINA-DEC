# Configuration

A run is one YAML file with these top-level sections. Unknown keys are
errors, and every error names the dotted path of the offending key (for
example `timestepping.cfl: must be positive`).

| Section | Contents |
|---|---|
| `mesh` | `dim` (1–3), `cells`, `lengths`, `origin`, `periodic` (bool or one per axis), `boundaries` (the type of each face of a non-periodic axis: `slip-wall` (default), `transmissive` or `inflow`, keyed by `default`, `x-low`, `x-high`, ...; a face may instead hold one segment or a list of segments `{type, x/y/z: [lo, hi], state, moving}`; see {ref}`lp-boundaries`), `geometry` (`rectilinear` (default), `{type: annulus, radii, angles, center}` or `{type: perturbed-line, axis, position, amplitude}`; see {ref}`lp-mapped-meshes`), `grid_mapping` (`twisted-on-primal` or `straight-on-primal`), `stencil_width` (default 3) |
| `model` | `type` and that model's own keys (see [Models](models.md)); metriplectic models also take `variables` (passive tracers) and `forcings` |
| `initial-conditions` | `name` and `params` |
| `timestepping` | `method`, a block named after the method, exactly one of `dt` and `cfl`, exactly one of `num_steps` and `final_time`, and `adaptive` (default false) |
| `output` | `directory`, `stats_every` (default 1), `fields_every` (0 writes the first and last steps only), `exact_fields` (default false: also write the exact solution to `exact.h5`), `log_level` |
| `petsc` | `options`: a string or a map of PETSc options; the command line wins |

A null value counts as absent, so a sweep can switch a template from `cfl`
to `dt` by setting `timestepping.cfl: null`. With `final_time`, the step is
shortened so that a whole number of steps ends exactly at that time.

`cfl` fixes the step once, from the wave speeds of the initial state. With
`adaptive: true` (needs `cfl` and `final_time`) the step is recomputed
before every step from the wave speeds of the current state: the rest of
the run is divided into the smallest number of equal steps within `cfl`,
and the next step is one of them, so the run ends exactly at `final_time`.
The Runge–Kutta methods and `energy-conserving` take steps of varying
length; the staggered and composition integrators need equal steps and
refuse the key.

## Command line

`gemina-run CONFIG [--set key.path=value ...] [--output-dir DIR] [--validate]`.
A `--set` value is parsed as YAML, so `--set mesh.cells=[64,64]` sets a list.
Arguments starting with `-` that `gemina-run` does not know are passed to PETSc.
Exit code 2 means a configuration error, 1 any other failure.

## Initial conditions

`tracer-fields` maps each field name (or `default`) to a profile:

| Shape | Keys |
|---|---|
| `constant` | `value` |
| `gaussian` | `center`, `width` (default 0.1 L) or `widths` (one per axis; 0 makes the profile constant along that axis), `amplitude` (1), `background` (0): $\exp(-\sum_a d_a^2/w_a^2)$ |
| `cosine-bell` | `center`, `radius` (default 0.2 L), `amplitude` (1), `background` (0) |
| `cone` | `center`, `radius` (default 0.2 L), `amplitude` (1), `background` (0): `background` + `amplitude` $(1 - r/R)$ inside the radius |
| `linear` | `center` (box centre), `gradient` (one per axis), `background` (0): `background` + $\sum_a g_a (x_a - c_a)$; a nonzero gradient along a periodic axis is an error (the beta plane: `coriolis: {shape: linear, background: f0, gradient: [0, beta], center: [0, y_ref]}`) |
| `sine` | `wavenumbers`, `amplitude` (1), `background` (0), `phase` (0): the product of $\sin(2\pi n_a x_a/L_a)$ over the axes with a nonzero wavenumber; along walls $n_a$ may be a half-integer (`0.5` is one half wave, the shape of a cavity mode), along periodic axes it must be whole |
| `step` | `low`, `high` (box corners), `inside` (1), `outside` (0) |

Distances use the nearest periodic image on periodic axes. A 0-form takes
the profile's vertex values; an n-form takes its cell integrals. The same
profiles describe spatially varying coefficients, such as Maxwell's
`epsilon` and `mu`.

`plane-wave`, `cavity-mode`, `electrostatic`, `current-driven`,
`matched-pulse`, `layered-pulse` and `layered-cavity` give the
electromagnetic fields $E$ and $H$; `double-vortex`, `density-wave`,
`shallow-water-gaussian`, `zonal-flow`, `lake-at-rest` and
`geostrophic-adjustment` give the shallow water fields; `riemann`, `riemann-2d`, `piecewise`, `entropy-wave`,
`acoustic-wave`, `simple-wave` and `isentropic-vortex` give the compressible Euler fields;
see [Models](models.md).
