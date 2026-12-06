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

## Thermal shallow water (Lie–Poisson)

The `lie-poisson` bracket with the `thermal-shallow-water` Hamiltonian
(1D or 2D):

$$
H = \int \frac{|m|^2}{2h} + \frac{hS}{2} + S\,b,\qquad
u = \frac{m}{h},\quad
B_h = -\frac{|u|^2}{2} + \frac{S}{2},\quad
B_S = \frac h2 + b,
$$

with the momentum density $m$, the depth $h$, the entropy density
$S = h s$ ($s$ the buoyancy) and the topography $b$. Under
`grid_mapping: twisted-on-primal`, $h$, $S$ and $m$ are twisted $n$-forms on
the primal cells ($m$ with straight cotangent fibers), and $u$, $B_h$, $B_S$
are point values at the cell centres. For a gradient $(w, B_a)$ the bracket
gives

$$
m_t = -A w + \sum_a T_a^\dagger B_a - \rho f\times w,\qquad
a_t = -T_a w,
$$

where $T_a w = L_w a$ and $A w = L_w m$ are DecLib++'s Lie derivatives
(`declib::LieDerivative`) linearized in the direction $w$
(`LieDerivative::vector_field_jacobian`), and $^\dagger$ is DecLib++'s
pairing adjoint. Every linearization freezes its upwind sides and WENO
weights at the current state and $u$, so every block appears with its exact
negative adjoint: the bracket is skew for every reconstruction, energy is
conserved by the spatial discretization exactly, and the diamond terms
$T_a^\dagger B_a$ cancel the transport in the energy budget to round-off. At
$w = u$ the blocks are exactly the Lie derivatives $L_u a$ and $L_u m$ that
DecLib++ applies. Every scalar form of the model other than $m$ is
advected: $h$, $S$, the water densities of the moist model, and passive
tracers from `model.variables.tracers`. Densities conserve mass to round-off.

```yaml
mesh: {dim: 2, cells: [64, 64], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets:
    - type: lie-poisson
      transport: {reconstruction: weno3}      # default upwind; same keys as prescribed-advection
      per_variable: {S: {reconstruction: weno5}}  # optional: a scheme per variable (m included)
      momentum_advection: adjoint-fiber        # adjoint-fiber (default) | velocity-gradient
      coriolis: 6.147e-5                        # 2D: f, a number or a scalar profile; 3D: the vector 2 Omega
      density: h                                # the density in the Coriolis force (default h, else rho)
  hamiltonian:
    type: thermal-shallow-water                 # or moist-thermal-shallow-water
    topography: 0.0                             # a number or a scalar profile
  variables:
    tracers: [{name: q}]                        # optional passive densities
```

Momentum advection:

- `adjoint-fiber` (default): DecLib++'s `LieFiber::Adjoint`,
  $A = K_m - K_m^\dagger$ with $K_m w = d\,i_w m$ (fiber by fiber). In the
  continuum $K_m^\dagger = -(\nabla w)^T m$, so this replaces the fiber term
  of the covector Lie derivative by the adjoint of the transport. $A$ is
  skew already.
- `velocity-gradient`: DecLib++'s `LieFiber::Gradient`,
  $A = K_m + (\nabla w)^T m$ with the velocity gradient at the cell centres,
  applied as its skew part $\tfrac12(A - A^\dagger)$.

On smooth fields the two differ by a second-order amount (the measured
ratio of their difference from $16^2$ to $32^2$ cells is 4.25).

Bounded meshes work too, with the forms on the primal cells
(`twisted-on-primal`) and, for `adjoint-fiber`, `velocity_order: 2`. No
boundary data are set yet, so the exterior acts as empty (zero depth and
pressure): the bracket stays exactly skew and conserves energy, but the
fluid drains through the boundary. Walls and inflow/outflow data are future
work, so physical runs use periodic meshes for now.

`moist-thermal-shallow-water` adds the passive densities `Qv`, `Qc` and `Qr`
(vapour, cloud and rain water, $Q = h q$). The `three-way-physics` forcing
exchanges water between them and heats $S$, cell by cell (DIMSWE's
ThreeWayPhysics):

$$
\begin{aligned}
q_{sat} &= \frac{q_0 H_0}{h + b}\, e^{20(1 - s/g)}, \qquad
\gamma_v = \Big(1 + \frac{20\, q_{sat}\, \beta_2}{g}\Big)^{-1},\qquad \beta_2 = gL,\\
D_{qv} &= \max\Big(0, \frac{\gamma_v (q_v - q_{sat})}{\tau}\Big),\qquad
D_{qc} = \min\Big(\frac{q_c}{\tau}, \max\Big(0, \frac{\gamma_v (q_{sat} - q_v)}{\tau}\Big)\Big),\\
D_{qr} &= \min\Big(\max\Big(0, \frac{\gamma_r (q_c - q_{precip})}{\tau}\Big), \max\Big(0, \frac{q_c}{\tau} - D_{qc}\Big)\Big),\\
(Q_v)_t &= h(D_{qc} - D_{qv}),\quad (Q_c)_t = h(D_{qv} - D_{qc} - D_{qr}),\quad (Q_r)_t = h D_{qr},\quad S_t = \beta_2 (Q_v)_t .
\end{aligned}
$$

The water tendencies cancel cell by cell, so total water is conserved to
round-off.

```yaml
model:
  hamiltonian: {type: moist-thermal-shallow-water}
  forcings:
    - type: three-way-physics
      tau: 400.0          # required: relaxation time (DIMSWE uses the time step)
      gamma_r: 1.0e-3     # rain conversion rate
      qprecip: 1.0e-4     # precipitation threshold
      L: 10.0             # latent heat scaling, beta2 = g L
      g: 9.80616
      q0: 0.002
      H0: 750.0
```

Forcings sit outside the brackets, so a model with forcings is advanced with
the `split` integrator (see [Time integration](time-integration.md)), with
the brackets in one group and each forcing in another.

Initial conditions supply the scalars `h`, `S` (and `Qv`, `Qc`, `Qr`) and the
velocity `u`; the Hamiltonian forms $m = h u$ as cell integrals:

- `double-vortex` (2D): two balanced vortices (DIMSWE's double vortex, on any
  box): `f` (6.147e-5, must match `coriolis`), `g`, `H0` (750), `dh` (75),
  `ox`, `oy` (0.1), `sigma` (3/40 of $L_x$), `c` (0.05), `a` (1/3), and for
  the moist model `zeta` (0: saturated; negative supersaturates) and `q0`.
- `density-wave` (2D): $h = 1 + \frac{f}{4\pi g}\sin(4\pi y/L_y)$,
  $u = (0, \sin(2\pi x/L_x))$, $S = g h$: `f` (5), `g` (5).
- `shallow-water-gaussian` (1D or 2D): a fluid at rest with a Gaussian bump
  in depth and buoyancy: `g`, `H0`, `dh`, `sigma`, `c`, `a`.

Each also takes `tracers`, a map from extra field names to scalar profiles.

Statistics: `kinetic_energy`, `potential_energy`, `min_h`, `max_h`,
`mass_<a>` for every advected density, and `total_water` with the moist
physics.

The bracket is skew but not partitioned, so the staggered methods do not
apply. With the energy-conserving integrator, energy is conserved to the
quadrature error of the rational kinetic energy: the double vortex
(`configs/shallow-water/double-vortex-ec.yaml`, 6 quadrature points)
changes its energy by $8\times10^{-16}$ in one day; in the test suite
($16^2$ cells, four steps of 1800 s) SSPRK3 changes it by $1.7\times10^{-6}$
and the energy-conserving method by $8\times10^{-16}$. Examples:
`configs/shallow-water/double-vortex.yaml`, `double-vortex-ec.yaml`,
`double-vortex-moist.yaml` (split), `density-wave.yaml`
(`velocity-gradient`, WENO5) and `gaussian-1d.yaml`.
