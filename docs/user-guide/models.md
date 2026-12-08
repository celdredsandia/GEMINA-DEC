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
(`twisted-on-primal`) and, for `adjoint-fiber`, `velocity_order: 2`; see
{ref}`lp-boundaries` for the boundary types.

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

(lp-boundaries)=
## Boundaries of the Lie–Poisson bracket

`mesh.boundaries` sets the type of every face of a non-periodic axis:

```yaml
mesh:
  periodic: [false, true]
  boundaries: {default: slip-wall, x-low: inflow, x-high: transmissive}
```

Keys are `default` and the faces `x-low`, `x-high`, `y-low`, `y-high`,
`z-low`, `z-high`; naming a face of a periodic axis is an error. Types:

- `slip-wall` (default): no flux through the face. The bracket closes its
  transport at the boundary: densities use $T_a = d\,P\,K_a$ with
  $K_a w = i_w a$ and $P$ DecLib++'s boundary projection (no flux through
  boundary faces), and the momentum blocks are closed the same way. Every
  block keeps its exact negative adjoint, so the bracket stays skew, energy
  and mass are conserved to round-off, and the wall pressure acts on the
  momentum.
- `transmissive`: the exterior state is a copy of the boundary cell.
- `inflow`: the exterior state is the initial condition evaluated one cell
  beyond the face (fixed in time).

Open faces (`transmissive`, `inflow`) add a boundary term outside the
bracket, $x_t = J\nabla H + M\nabla S + \beta(x)$: with the ghost state $g$,
the face velocity $u_f = \tfrac12(u_c + u_g)\cdot n$ and first-order upwind
values $\hat{\cdot}$,

$$
\begin{aligned}
a_c &\mathrel{-}= |f|\,\hat a\,u_f,\\
m_c &\mathrel{-}= |f|\,\hat m\,u_f + \tfrac{|f|}{2} n \sum_a \hat a\,(B_{a,c} - B_{a,g})
      + w\,\tfrac{|f|}{2} n \sum_k \hat m_k\,(u_{c,k} - u_{g,k}),
\end{aligned}
$$

with $w = 1$ for `adjoint-fiber` and $\tfrac12$ for `velocity-gradient`. For a
copied ghost only the advective fluxes remain. The energy and mass budgets
close exactly: $dH/dt = \langle \nabla H, \beta\rangle$, reported as the
statistics `boundary_energy_rate` and `boundary_mass_rate_<a>` (one per
advected density). Open faces need every advected quantity to be a density.
Metric brackets carry no diffusive flux through any boundary face.

## Compressible Euler (Lie–Poisson with a viscous regularization)

The `lie-poisson` bracket with the `compressible-euler` Hamiltonian (1D, 2D
or 3D) evolves the mass density $\rho$, the momentum density $m$ and the
entropy density $s$ of an ideal gas:

$$
H = \int \frac{|m|^2}{2\rho} + U(\rho, s),\qquad
p = \rho^\gamma e^{s/(\rho c_v)},\quad U = \frac{p}{\gamma - 1},\quad
c_v = \frac{R}{\gamma - 1},
$$

so $T = \partial U/\partial s = p/(\rho R)$, $B_\rho = -|u|^2/2 + (c_p - \eta)T$
($\eta = s/\rho$) and $B_s = T$. The entropy functional is
`total-entropy`, $S = \int s$.

```yaml
mesh: {dim: 1, cells: [400], lengths: [1.0], periodic: false, boundaries: {default: transmissive}}
model:
  poisson_brackets:
    - type: lie-poisson
      transport: {reconstruction: centered}
      face_means: gibbs-duhem                  # momentum-conserving face values (default reconstruction)
  metric_brackets:
    - type: viscous-regularization
      coefficient: {type: entropy-viscosity}   # wavespeed (default) | entropy-viscosity | constant
                                               # optional: residual, face, limiter, limiter_variable
      stress: symmetric                        # default (eps rho grad^s u); or full (eps rho grad u)
      heat_flux: {type: none}                  # none (default) | scaled | prandtl | constant
  hamiltonian: {type: compressible-euler, gamma: 1.4, gas_constant: 1.0}
  entropy: {type: total-entropy}
```

### Viscous regularization

`viscous-regularization` is the thermodynamically compatible parabolic
regularization of Abgrall, Busto and Dumbser, written as the metric bracket

$$
(F, G) = \int \epsilon T \sum_j (D_j F)^T A^{-1} (D_j G)\,dx,\qquad
D_j F = \partial_j F_q - \frac{F_s}{T}\partial_j \nabla H ,
$$

with $q = (\rho, m, s)$ and $A$ the Hessian of the energy density. In the
conservative variables $U = (\rho, m, E)$ it is common diffusion
$\partial_t U = \nabla\cdot(\epsilon\nabla U)$, Svärd's Eulerian model, and it
uses the full velocity gradient as the stress. By default GEMINA replaces that
stress with the symmetric one, $\tau = \epsilon\rho\nabla^s u$, Guermond and
Popov's stress, so that the regularization is rotation invariant. In 1D the
two are the same.

The discrete bracket is in Onsager form,
$(A, G) = \sum_k \sum \Phi_k(\nabla A)\cdot W_k\,\Phi_k(\nabla G)$, so it is
symmetric and positive, energy is conserved exactly and the entropy
production $(S, S)$ is nonnegative whatever the coefficients. Every channel
reads the cell values of the conservative-variable gradient
$\phi = (a_\rho - r a_s/T,\ a_m - u a_s/T,\ a_s/T)$ of a test gradient
$(a_\rho, a_m, a_s)$, with $r = \partial H/\partial\rho$. On $\nabla H$,
$\phi = (0, 0, 1)$ in every cell, so the jumps of $\phi$ vanish and the
bracket is degenerate cell by cell. On $\nabla S$, $\phi$ is the vector of
entropy variables $(-r/T, -u/T, 1/T)$. $[\cdot]$ is a jump across a face and
$\bar\cdot$ the mean of its two cells.

| Channel | Force $\Phi$ | Weight | Effect |
|---|---|---|---|
| mass and internal energy (`symmetric`) | $X_\rho = [\phi_\rho] + \bar u\cdot[\phi_m] + K[\phi_E]$, $X_E = [\phi_E]$ per face | $\tfrac{|f|}{h}\epsilon L$, $L$ the $2\times 2$ secant mobility | fluxes exactly $\epsilon[\rho]/h$ and $\epsilon[\rho e]/h$, carrying $\bar u$ and $K$ |
| stress (`symmetric`) | row $b$ of $\mathrm{sym}\,G(a_m) - \tfrac{\bar a_s}{\bar T}\mathrm{sym}\,G(u)$ per face normal to $b$ | $|c|\,\epsilon\bar\rho\bar T$ (times `stress_factor`) | $\nabla\cdot(\epsilon\rho\nabla^s u)$ |
| all of $U$ (`full`) | $[\phi]$ per face | $\tfrac{|f|}{h}\epsilon L$, $L$ the $(n+2)^2$ secant mobility | exactly $\epsilon\Delta_h(\rho, m, E)$ |
| heat (`heat_flux`) | $T_g[a_s/T]$ per face, $T_g = \sqrt{T_1T_2}$ | $\tfrac{|f|}{h}\kappa$ | Svärd's $\nabla\cdot(\kappa\nabla T)$, energy flux exactly $\kappa[T]/h$ |

The discretization choices, in detail:

- **Secant mobilities.** The continuous bracket uses the inverse entropy
  Hessian $K^{-1} = -\partial U/\partial v$. On a face GEMINA takes the mean
  $L_0$ of the two cells' $K^{-1}$ and applies the BFGS update
  $L = L_0 - L_0 zz^TL_0/(z^TL_0z) + dd^T/(z^Td)$, with $z$ the jump of the
  entropy variables and $d$ the jump of the matching conservative variables,
  so that $Lz = d$ exactly. $L$ stays symmetric positive definite because
  the entropy is strictly concave ($z^Td > 0$). The fluxes on $\nabla S$ are
  then exactly the discrete common-diffusion fluxes, so the mass flux is
  exactly $\epsilon[\rho]/h$ (the density minimum principle of
  Guermond–Popov). Where the jump is too small to resolve $z^Td$, $L = L_0$.
  $L_0$ only affects gradients other than $\nabla S$, so the tendency doesn't
  depend on it.
- **Kinetic energy on the face.** $K = |\bar u|^2 - \overline{|u|^2}/2$ makes
  $X(\nabla S)$ exactly the jump of the entropy variables $(-g/T, 1/T)$ of
  $(\rho, \rho e)$, $g = r + |u|^2/2$, by the product rule for arithmetic
  means. With the symmetric stress, the total energy flux therefore differs
  from $\epsilon[E]/h$ by $-\epsilon|[u]|^2[\rho]/(4h)$, which is third order
  in the jumps. Total energy is still conserved exactly.
- **Face gradient.** On a face normal to axis $b$, the face gradient
  $G(w)$ of a cell vector field takes the normal derivatives
  $\partial_b w_k$ from the compact jump $[w_k]/h_b$ and the tangential
  derivatives $\partial_k w_b$ from the face mean of DecLib++'s
  `VelocityGradient` (centered, one-sided at non-periodic boundaries). Each
  face carries row $b$ of $\mathrm{sym}\,G$, so summing the faces of every
  axis counts each entry of $\nabla^s u$ once. The compact normal jumps damp
  every odd–even velocity mode, and a rigid rotation produces no stress
  (both are unit tests). `stress_factor` (default 1) scales the stress:
  2 gives $2\epsilon\rho\nabla^s u$, whose $\partial_j(\epsilon\rho\partial_j u_i)$
  part equals that of the full-gradient stress.
- **Heat flux.** `heat_flux.type` is `scaled` ($\kappa = $ `coefficient`
  $\epsilon\rho c_v$), `prandtl` ($\kappa = \epsilon\rho c_p(1 - \Pr)/\Pr$,
  Svärd's choice with $\mu = \rho\epsilon$; `prandtl` in $(0, 1]$, default
  0.72) or `constant` (`value`).

Boundary faces carry no diffusive flux.

One viscosity $\nu = \epsilon$ per cell, shared by every channel. The coefficients
are computed once per stage and frozen, so the bracket properties hold
exactly. `coefficient.type`:

- `wavespeed`: $\nu = c_{max} h (|u| + c)$, `c_max` (0.5). First order.
- `entropy-viscosity`: $\nu = \min(c_{max} h(|u| + c), c_E h^2 R/n)$ with a
  residual $R$ per cell and $n = \max|q - \bar q|$ for the quantity $q$ whose
  residual it is; `c_E` (8, chosen on Sod's problem). Time derivatives come
  from the Poisson tendency, fluxes from a centered divergence. `residual`:
  - `energy` (default): $q = E$, $R = |\partial_t E + \nabla\cdot((E+p)u)|$.
    Because $s$ is a prognostic variable, the residual of $s$ itself
    vanishes identically (the bracket advances $s$ by its own flux
    divergence), and $E(\rho, m, s)$ plays the part of Guermond–Pasquetti–Popov's
    entropy.
  - `specific-entropy`: $q = \sigma = s/\rho$,
    $R = |\partial_t\sigma + u\cdot\nabla\sigma|$ with
    $u\cdot\nabla\sigma = \nabla\cdot(\sigma u) - \sigma\nabla\cdot u$.
  - `entropy-function`: $q = \eta = \rho(\sigma - \sigma_0)^2$, $\sigma_0$ the
    mean specific entropy, $R = |\partial_t\eta + \nabla\cdot(\eta u)|$.
  - a list, such as `[energy, specific-entropy]`: the largest normalized
    residual $R/n$ of the list, so that shocks (energy) and contacts
    (entropy) both switch the viscosity on.

  Both entropy residuals are large at contacts and small in smooth flow, but
  at shocks they grow only with the entropy jump, which is third order in the
  shock strength, so shocks get less viscosity than with `energy`.
- `constant`: $\nu = $ `value`.

`coefficient.face` sets the face viscosity: the `mean` of $\nu$ over the two
cells (default) or the larger value, `max` (Rusanov's local maximum).

`coefficient.limiter` (default `none`) multiplies the face viscosity by a
factor in $[0, 1]$ to reduce the dissipation where the flow is
smooth, as the `minbee` flux of DecLib's AdvDen does. The factor is frozen with
$\nu$, so the bracket stays symmetric and dissipative.

- `minbee`, `van-leer`, `van-albada`: $1 - \min(L(j_-/j), L(j_+/j))$ with $j$
  the jump of an indicator $q$ across the face, $j_-$, $j_+$ its jumps across
  the faces before and after it along the same axis, and $L$ the limiter
  clipped to $[0, 1]$: $r$ (minbee), $2r/(1+r)$ (van Leer),
  $(r^2+r)/(r^2+1)$ (van Albada). Smooth monotone data is barely diffused;
  local extrema, discontinuities and faces next to a boundary keep the full
  viscosity.
- `jameson`: $\min(1, k\max(\psi_1, \psi_2))$ over the two cells with
  $\psi = |q_- - 2q + q_+|/(q_- + 2q + q_+)$ along the face's axis (one-sided
  next to a boundary); $k$ = `switch_scale` (4, the best of 1, 4, 10 and 30 on
  Sod's problem).
- `compression`: $\max(\psi_1, \psi_2)$ with
  $\psi = (\nabla\cdot u)^2/((\nabla\cdot u)^2 + |\nabla\times u|^2 + (t(|u|+c)/h)^2)$
  where $\nabla\cdot u < 0$ and 0 elsewhere, from the centered velocity
  gradient; $t$ = `compression_threshold` (0.01). Shocks keep the viscosity,
  expansions (rarefactions) get none.

`coefficient.limiter_variable` is the indicator $q$ of the ratio limiters and
of `jameson`: `energy` (the total energy density, default of the ratio
limiters, AdvDen's choice), `density` or `pressure` (default of `jameson`).
`configs/compressible-euler/riemann-sod-minbee.yaml` is Sod's problem with
the minbee-limited `wavespeed` coefficient.

```yaml
metric_brackets:
  - type: viscous-regularization
    coefficient: {type: wavespeed, face: mean, limiter: van-leer}
```

Statistics: `max_viscosity`, with a limiter `mean_limiter_factor` (the mean
factor over the interior faces); from the Hamiltonian `kinetic_energy`,
`internal_energy`, `min_rho`, `min_T`, `max_mach` and `momentum_x/y/z`; from
the system `mass_rho`, `mass_s` and, with open faces, the boundary rates.

### Gibbs–Duhem face means

With centered transport, the diamond terms $T_\rho^\dagger B_\rho + T_s^\dagger T$
and the fiber term of the Lie–Poisson bracket are a pressure gradient only
up to a defect cubic in the face jumps, so total momentum drifts at shocks
and the scheme converges to slightly wrong shock states (see
[Shocks and weak solutions](../theory/weak-solutions.md)).
`face_means: gibbs-duhem` replaces the face values of $\rho$, $s$ and $m$
by values with $\hat\rho_f[\mu]_f + \hat s_f[T]_f = [p]_f$ and
$\hat m_f = \hat\rho_f\bar u_f$: line integrals of $\rho$ and $s$ along the
straight path between the $(\mu, T)$ of the two cells
([Discrete brackets](../theory/discrete-brackets.md#gibbs-duhem-face-means)).
Then the momentum update is a difference of face fluxes and total momentum
is conserved to round-off on periodic meshes, as are mass,
entropy (up to the production) and energy. It needs the
`compressible-euler` Hamiltonian and `centered` transport for $\rho$, $s$
and $m$ (other reconstructions are refused). The generated
`configs/compressible-euler/` examples use it.

### Entropy-variable dissipation

The `entropy-dissipation` metric bracket is the dissipation of a Rusanov
flux written in the entropy variables of the conservative system, applied
to WENO3-reconstructed jumps. It conserves mass, momentum and energy and
produces entropy for any coefficient, and its dissipation is third order
where the solution is smooth and first order at discontinuities (TeCNO
style; [Discrete brackets](../theory/discrete-brackets.md#entropy-variable-dissipation)).
Use it for oscillation control next to, or instead of, the viscous
regularization, with the Gibbs–Duhem face means, which have no upwinding
of their own:

```yaml
metric_brackets:
  - type: entropy-dissipation
    reconstruction: weno3     # weno3 (default) | jump (first-order Rusanov)
    coefficient: 0.5          # multiplies lambda / 2 (default 1)
    weno_epsilon: 1.0e-6      # relative to the largest squared jump of each component
  - type: viscous-regularization
    coefficient: {type: entropy-viscosity}
```

With `coefficient: 1` alone it needs `cfl` of about 0.1; with 0.5 next to
an `entropy-viscosity` regularization `cfl` 0.3 runs. Boundary faces carry
no dissipation.

Explicit stepping with viscosity needs `cfl` up to about 0.3 (0.4 fails with
`upwind` transport). Measured L1 errors at 400 cells with centered transport,
Gibbs–Duhem face means and `entropy-viscosity`
(`configs/compressible-euler/riemann-*.yaml`), and with
`entropy-dissipation` (coefficient 0.5) added (`riemann-sod-entropy-dissipation.yaml`
for Sod; CFL 0.1 for Toro 2 and Lax):

| Problem | $\rho$ | $u$ | $p$ | $\rho$, with ED | $u$, with ED | $p$, with ED |
|---|---|---|---|---|---|---|
| `sod` | 5.6e-3 | 1.3e-2 | 5.1e-3 | 3.1e-3 | 5.3e-3 | 2.4e-3 |
| `toro-1` | 6.2e-3 | 1.4e-2 | 5.5e-3 | 3.3e-3 | 5.2e-3 | 2.4e-3 |
| `toro-2` | 4.7e-3 | 3.1e-2 | 3.0e-3 | 4.4e-3 | 3.1e-2 | 2.9e-3 |
| `lax` | 1.8e-2 | 3.6e-2 | 5.4e-2 | 1.0e-2 | 7.6e-3 | 1.2e-2 |
| `modified-sod` | 1.0e-2 | 1.6e-2 | 1.1e-2 | 7.6e-3 | 1.6e-2 | 5.9e-3 |

[Shocks and weak solutions](../theory/weak-solutions.md#numerical-check)
compares these with centered face values and other brackets.

On Sod's problem the error in $\rho$ falls from 0.027 (100 cells) to 0.0077
(800 cells) with `wavespeed`, and to 0.0037 (800 cells) with
`entropy-viscosity` (Gibbs–Duhem face means). Problems with temperature ratios of $10^3$ or more across
a discontinuity (`toro-3`, `toro-4`, `stationary-contact`, `leblanc`) fail in
the first step: heat conducted into the cold cell changes its entropy density
by an amount whose exponential overflows. `toro-5` runs with large errors.
`slow-shock` needs the Gibbs–Duhem means: with them and `wavespeed` its
$\rho$ error is 9.8e-3, twenty times smaller than with centered face values,
while with `entropy-viscosity` it is large (2.4). Smooth problems
converge at second order without the metric bracket: the entropy wave's
$\rho$ error falls by 4.0 per refinement (`entropy-wave.yaml`), and the
isentropic vortex's by 4.3 from $16^2$ to $32^2$ (`isentropic-vortex.yaml`).

Initial conditions supply `rho`, `p` and the velocity `u` (exact ones also
at later times):

- `riemann`: `axis` (0), `x0` (the domain centre), `left` and `right`
  states `{rho, u, p}`.
- `riemann-2d`: `center`, and the states `ne`, `nw`, `sw`, `se`
  `{rho, u, v, p}` of the four quadrants (`ne` is $x \ge x_c, y \ge y_c$).
  The 19 configurations of Lax and Liu are `configs/compressible-euler/lax-liu-<n>.yaml`.
- `entropy-wave` (exact): `rho0`, `p0`, `amplitude` (0.2), `velocity`,
  `wavenumber` (one per axis; periodic axes along the wave).
- `acoustic-wave` (exact solution of the linearization): `axis`, `rho0`,
  `p0`, `gamma`, `amplitude` (1e-4), `wavenumber`.
- `isentropic-vortex` (exact, 2D doubly periodic): `gamma`, `beta` (5),
  `center`, `velocity` ((1, 1)).

Examples: `riemann-<problem>.yaml` (every problem of
[Reference solutions](reference-solutions.md)), `lax-liu-<n>.yaml`,
`entropy-wave.yaml`, `isentropic-vortex.yaml` and `wall-reflection.yaml`
(inflow at one end, a slip wall at the other).
