# Configuration

A run is one YAML file with these top-level sections. Unknown keys are
errors, and every error names the dotted path of the offending key (for
example `timestepping.cfl: must be positive`).

| Section | Contents |
|---|---|
| `mesh` | `dim` (1–3), `cells`, `lengths`, `origin`, `periodic` (bool or one per axis), `boundaries` (the type of each face of a non-periodic axis: `slip-wall` (default), `transmissive` or `inflow`, keyed by `default`, `x-low`, `x-high`, ...; a face may instead hold one segment or a list of segments `{type, x/y/z: [lo, hi], state, moving}`; see {ref}`lp-boundaries`), `geometry` (`rectilinear` (default), `{type: annulus, radii, angles, center}` or `{type: perturbed-line, axis, position, amplitude}`; see {ref}`lp-mapped-meshes`), `grid_mapping` (`twisted-on-primal` or `straight-on-primal`), `stencil_width` (default 3) |
| `model` | `type` and that model's own keys (see [Models](models.md)); metriplectic models also take `variables` (passive tracers) and `forcings` |
| `initial-conditions` | `name` and `params` |
| `timestepping` | `method`, a block named after the method, exactly one of `dt` and `cfl`, and exactly one of `num_steps` and `final_time` |
| `output` | `directory`, `stats_every` (default 1), `fields_every` (0 writes the first and last steps only), `exact_fields` (default false: also write the exact solution to `exact.h5`), `log_level` |
| `petsc` | `options`: a string or a map of PETSc options; the command line wins |

A null value counts as absent, so a sweep can switch a template from `cfl`
to `dt` by setting `timestepping.cfl: null`. With `final_time`, the step is
shortened so that a whole number of steps ends exactly at that time.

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
| `gaussian` | `center`, `width` (default 0.1 L), `amplitude` (1), `background` (0) |
| `cosine-bell` | `center`, `radius` (default 0.2 L), `amplitude` (1), `background` (0) |
| `sine` | `wavenumbers`, `amplitude` (1), `background` (0), `phase` (0): the product of sines over the axes with a nonzero wavenumber |
| `step` | `low`, `high` (box corners), `inside` (1), `outside` (0) |

Distances use the nearest periodic image on periodic axes. A 0-form takes
the profile's vertex values; an n-form takes its cell integrals. The same
profiles describe spatially varying coefficients, such as Maxwell's
`epsilon` and `mu`.

`plane-wave` and `cavity-mode` give the electromagnetic fields $E$ and $H$;
`double-vortex`, `density-wave` and `shallow-water-gaussian` give the
shallow water fields; `riemann`, `riemann-2d`, `piecewise`, `entropy-wave`,
`acoustic-wave`, `simple-wave` and `isentropic-vortex` give the compressible Euler fields;
see [Models](models.md).
