# Models

## `prescribed-advection`

Tracers advected by a prescribed velocity $u$: $\partial_t q + \mathcal{L}_X q = 0$,
where the flux $X$ is the twisted $(n-1)$-form of $u$ and $\mathcal{L}_X$ is
DecLib++'s `LieDerivative` with the extrusion interior product.

```yaml
model:
  type: prescribed-advection
  velocity: {type: uniform, value: [1.0, 0.5]}     # or {type: solid-body, angular_velocity, center} in 2D
  transport:
    reconstruction: weno5      # centered | upwind | weno3 | weno5 (default upwind)
    velocity_order: 2          # 2 | 4 | 6
    upwind_switch: sign        # sign | tanh | algebraic (smooth switches need switch_width > 0)
    switch_width: 0.0
  variables:
    tracers:
      - {name: q}              # degree n (a twisted density) by default; degree 0 is a scalar
```

For a density ($n$-form) $\mathcal{L}_X q = d\, i_X q$ is a flux divergence,
so on periodic grids the total $\sum q$ is conserved to round-off for every
reconstruction and rank count. With a uniform velocity on a fully periodic
grid the exact solution is the translated profile, and the statistics include
the relative $\ell^2$ error `error_<name>`.

Measured convergence for the translated `sine` profile (RK4, CFL 0.2, $t = 1$):

| Reconstruction | Observed order |
|---|---|
| `upwind` | 1 |
| `centered` | 2 |
| `weno3` | ≈ 2.7 |
| `weno5` | 5 |

Statistics: `mass_<q>` (densities only), `min_<q>`, `max_<q>`, `norm2_<q>`.

## Metriplectic models

A model without `type` (or with `type: metriplectic`) is assembled from
brackets and functionals:

$$
x_t = \sum_i J_i(x)\,\nabla H + \sum_j M_j(x; \nabla H)\,\nabla S .
$$

```yaml
model:
  poisson_brackets: [{type: born-infeld}]   # one or more Poisson brackets
  metric_brackets: []                       # optional
  hamiltonian: {type: maxwell}
  entropy: {}                               # required with metric brackets
```

The brackets declare the state variables, the Hamiltonian checks that the
variables it reads exist, and every component binds to the assembled state.
A Hamiltonian may own a boundary constraint (Maxwell's conducting walls); the
system then applies it to the initial state, to every tendency and to every
gradient, so the bracket acts as $P J P$ and stays skew. Statistics:
`energy`, `energy_change` (relative to the initial energy), `entropy` with an
entropy, and those of each component.

## Maxwell's equations

The `born-infeld` bracket with the `maxwell` Hamiltonian:

$$
D_t = d\,\mathsf H,\qquad B_t = -d\,\mathsf E,\qquad
\mathsf E = \frac{\partial H}{\partial D} = P \star_{1/\varepsilon} D,\qquad
\mathsf H = \frac{\partial H}{\partial B} = \star_{1/\mu} B,
$$

with $H = \tfrac12\langle D, P\star_{1/\varepsilon} D\rangle + \tfrac12\langle B, \star_{1/\mu} B\rangle$.
$D$ is a twisted 2-form and $B$ a straight 2-form (3D only); $\mathsf E$ is a
straight 1-form and $\mathsf H$ a twisted 1-form. The stars are DecLib++'s
diagonal material Hodge stars.

```yaml
mesh: {dim: 3, cells: [16, 16, 16], lengths: [1, 1, 1], periodic: false, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian:
    type: maxwell
    epsilon: 1.0                    # a number or a scalar profile (see Configuration)
    mu: {shape: sine, wavenumbers: [1, 0, 1], amplitude: 0.3, background: 1.5}
```

- `grid_mapping: straight-on-primal` is the Yee layout: $\mathsf E$ on primal
  edges, $B$ on primal faces, $D$ on the dual faces of the primal edges.
- Every non-periodic axis has perfectly conducting walls: $P$ zeroes
  $\mathsf E$ on the wall edges (tangential $\mathsf E = 0$) and the
  constraint keeps $D$ zero there. Walls need the Yee layout.
- Since $dd = 0$, $dB$ and the free charge $dD$ do not change. At walls the
  surface charge does change (as it physically should), so `charge_drift` is
  measured away from the walls.
- The bracket is skew and the system is linear and partitioned ($B$ is
  kicked, $D$ drifts), so all the staggered and energy-conserving methods
  apply.

Initial conditions (exact solutions in a uniform medium, so the statistics
include `error_D` and `error_B`; in an inhomogeneous medium they only start
the run):

- `plane-wave` (periodic box): `wavenumbers` (integers, default `[1, 0, 0]`),
  `polarization` (projected perpendicular to $k$), `amplitude` (1), `phase`
  (0), `epsilon` (1), `mu` (1).
- `cavity-mode` (walls on every axis): `modes` (default `[1, 1, 0]`, at least
  two nonzero), `polarization` (projected perpendicular to $k$), `amplitude`,
  `epsilon`, `mu`.

The initial fields are the face fluxes of $\varepsilon E$ and $\mu H$.
Statistics: `electric_energy`, `magnetic_energy`, `max_divB` (largest
$|dB|$), `charge_drift` (largest change of $dD$).

Measured spatial convergence (`kahan-li8`, CFL 0.2, $t = 0.2$; the temporal
error is negligible):

| Cells | plane wave `error_D` | cavity `error_D` |
|---|---|---|
| $8^3$ | 5.61e-2 | 1.33e-2 |
| $16^3$ | 1.41e-2 | 3.33e-3 |
| $32^3$ | 3.53e-3 | 8.34e-4 |

Both converge at second order. Examples: `configs/maxwell/plane-wave.yaml`
(Störmer–Verlet), `cavity.yaml` (`leapfrog-me4`) and
`dielectric-cavity.yaml` (fourth-order energy-conserving in an inhomogeneous
medium).
