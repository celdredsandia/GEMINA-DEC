# Configuration

A run is one YAML file with these top-level sections. Unknown keys are
errors, and every error names the dotted path of the offending key (for
example `timestepping.cfl: must be positive`).

| Section | Contents |
|---|---|
| `mesh` | `dim` (1–3), `cells`, `lengths`, `origin`, `periodic` (bool or one per axis), `boundaries` (the type of each face of a non-periodic axis: `slip-wall` (default), `transmissive` or `inflow` for the transport models, `essential` or `natural` for `hodge-laplacian` (each model refuses the others), keyed by `default`, `x-low`, `x-high`, ...; a face may instead hold one segment or a list of segments `{type, x/y/z: [lo, hi], state, moving}`, and `default` one segment without ranges such as `{type: inflow, moving: true}`; see {ref}`lp-boundaries`), `geometry` (`rectilinear` (default), `{type: annulus, radii, angles, center}` or `{type: perturbed-line, axis, position, amplitude}`, or one of the maps `stretched`, `wavy`, `sheared` and `rough`; see {ref}`lp-mapped-meshes`), `layout` (where the cells lie between walls: `uniform-primal` (default), `uniform-dual`, `shifted-dual` or `shifted-both`, one name or one per axis), `grid_mapping` (`twisted-on-primal` or `straight-on-primal`), `stencil_width` (default 3) |
| `model` | `type` and that model's own keys (see [Models](models.md)); metriplectic models also take `variables` (passive tracers) and `forcings` |
| `initial-conditions` | `name` and `params` |
| `timestepping` | `method`, a block named after the method, exactly one of `dt` and `cfl`, exactly one of `num_steps` and `final_time`, and `adaptive` (default false) |
| `steady` | instead of `timestepping`: a steady run, `rtol`, `atol`, `max_iterations`, `time`, `cost` (see [Run kinds](run-kinds.md)) |
| `eigen` | instead of `timestepping`: an eigen run, `count` (a number or `all`), `which` (`nearest` (default) or `fastest-growing`), `target`, `tol`, `max_iterations`, `complete_eigenspaces`, `check_multiplicity`, `dense_size`, `time`, `write_modes`, `write_matrix`, `cost` (see [Run kinds](run-kinds.md)) |
| `scales` | optional: `length`, `depth`, `buoyancy`, at most one of `velocity` and `froude`, and `mixing_ratio` for the moist model; for compressible Euler `length`, `density`, `pressure`, at most one of `velocity` and `mach`, and `temperature`; for Maxwell `length`, `electric_field`, `permittivity`, `permeability`, `velocity` and `temperature`; the solver then works in scaled variables, while the configuration and the output keep their units (thermal shallow water, compressible Euler and Maxwell; see {ref}`scaled-variables`) |
| `output` | `directory`, `stats_every` (default 1), `fields_every` (0 writes the first and last steps only), `exact_fields` (default false: also write the exact solution to `exact.h5`), `units` (`physical` (default) or `scaled`, with `scales`), `log_level`, `wall_layer` (default 0, off: with walls, also give the errors of the cells farther from them than this fraction of each axis; below 0.5) |
| `petsc` | `options`: a string or a map of PETSc options; the command line wins |

Exactly one of `timestepping`, `steady` and `eigen` is given.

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
| `sine` | `wavenumbers`, `amplitude` (1), `background` (0), `phase` (0; a number or one per axis): the product of $\sin(2\pi n_a x_a/L_a + \phi_a)$ over the axes with a nonzero wavenumber; along walls $n_a$ may be a half-integer (`0.5` is one half wave, the shape of a cavity mode), along periodic axes it must be whole |
| `step` | `low`, `high` (box corners), `inside` (1), `outside` (0) |
| `critical-sine` | `wavenumbers` (1 per axis), `amplitude` (1), `background` (0): $\sin(\theta - \sin(\theta)/\pi)$ with $\theta = 2\pi \sum_a n_a x_a/L_a$, the test of Henrick, Aslam and Powers (2005) for the order at critical points |
| `checkerboard` | `center` (box centre), `values` (two): the first in the quarter (3D: eighth) above `center` along every axis, and alternating between neighbours |
| `disc` | `center`, `radius` (default 0.2 L), `inside` (1), `outside` (0): a disc, in 3D a ball |
| `slotted-cylinder` | `center`, `radius` (default 0.15 L), `slot_width` (a third of `radius`), `slot_length` (five thirds of `radius`), `inside` (1), `outside` (0): Zalesak's disc in the first two axes, with a slot along the second axis that starts at the rim on the low side |
| `jiang-shu` | `axis` (0, 1, 2 or `x`, `y`, `z`; default 0), `amplitude` (1), `background` (0): the Gaussian, square, triangle and half ellipse of Jiang and Shu (1996), whose interval $[-1, 1]$ is the side of the domain |
| `layers` | `axis` (0, 1, 2 or `x`, `y`, `z`), `interfaces` (increasing positions along it), `values` (one more than `interfaces`): piecewise constant slabs, `values[i]` between interfaces $i-1$ and $i$ |

Distances use the nearest periodic image on periodic axes. On an annulus the
profiles are functions of the physical coordinates, and $L$ is the diameter of
the outer circle. A 0-form takes
the profile's vertex values; an n-form takes its cell integrals. The same
profiles describe spatially varying coefficients, such as Maxwell's
`epsilon` and `mu`.

`form-fields` gives k-forms of any degree and bundle (for
`prescribed-advection`): each field is a profile with the keys above plus
`components`, the constant coefficients $a_I$ of the form
$f(x) \sum_I a_I\, dx^I$ on the basis k-forms in lexicographic order
(default all 1; a 1-form in 2D has two, a 2-form in 3D three), or a block
`fiber` with one such profile per fiber component of a bundle-valued form.
The form takes the de Rham map of these components with sixth-order
quadrature; a 1-form in 2D reads them as a vector proxy.

A block `potential` with such a profile of a $(k-1)$-form $\psi$ inside gives
$d\psi$: the discrete exterior derivative of the de Rham map of $\psi$, which is
closed to round-off. It takes scalar forms and forms in a trivial bundle, of
degree 1 or more. Its exact solution is known like that of any other form,
since the flow map commutes with $d$. Inflow data and an advected density need
values, so there a potential is refused; give the inflow segment a `state` of
its own.

```yaml
initial-conditions:
  name: form-fields
  params:
    alpha: {shape: gaussian, width: 0.1, components: [1, 0]}   # f dx in 2D
    v:                                                          # a vector-valued form
      fiber:
        - {shape: gaussian, center: [0.5, 0.7], width: 0.12}
        - {shape: constant, value: 0}
    closed: {potential: {shape: gaussian, width: 0.1}}          # d of a function
```

An entry without `components` or `fiber` is also a scalar profile, so the
models that read `tracer-fields` read it too.

`plane-wave`, `cavity-mode`, `electrostatic`, `current-driven`,
`matched-pulse`, `layered-pulse`, `layered-cavity` and `annulus-mode` give the
electromagnetic fields $E$ and $H$; `double-vortex`, `density-wave`,
`shallow-water-gaussian`, `buoyancy-patch`, `thermal-vortex`, `zonal-flow`, `lake-at-rest`,
`geostrophic-adjustment`, `kelvin-wave` and `geostrophic-gyre` give the shallow water fields; `riemann`, `riemann-2d`, `piecewise`, `entropy-wave`,
`acoustic-wave`, `simple-wave` and `isentropic-vortex` give the compressible Euler fields;
see [Models](models.md). `hodge-manufactured` gives the manufactured
solutions of `hodge-laplacian`.
