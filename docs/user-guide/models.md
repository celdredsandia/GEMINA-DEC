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
    bound: none                # none | positive: 0 <= face value <= bound_kappa * upwind density
    bound_kappa: 2.0
    ratio_bounds: local        # local | global | relaxed (mixing ratios, see lie-poisson)
    ratio_band: 1.0
    ratio_relaxation: 0.5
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

Initial conditions. Most are exact solutions in a uniform medium, so the
statistics include `error_D` and `error_B`; in an inhomogeneous medium they
only start the run. `matched-pulse`, `layered-pulse` and `layered-cavity`
are exact in their varying medium.

- `plane-wave` (periodic box): `wavenumbers` (integers, default `[1, 0, 0]`),
  `polarization` (projected perpendicular to $k$), `amplitude` (1), `phase`
  (0), `epsilon` (1), `mu` (1), the damping keys (see the next section) and
  `discrete_wavenumber` (below).
- `cavity-mode` (walls on every axis): `modes` (default `[1, 1, 0]`, at least
  two nonzero), `polarization` (projected perpendicular to $k$), `amplitude`,
  `epsilon`, `mu`, the damping keys, `temperature`, `discrete_wavenumber`
  and `current`: the block of a `current` forcing whose profile times
  direction has the mode's shape (checked at $24^3$ points; for the
  $(1, 1, 0)$ mode `profile: {shape: sine, wavenumbers: [0.5, 0.5, 0]}`,
  `direction: [0, 0, 1]`). The mode amplitude $(e, \eta)$ then follows the
  modal equations $\varepsilon e' = k^2\eta - a e - c\,g(t)$,
  $\mu\eta' = -e - b\eta$ ($a = \hat C_{jj} + \hat C_{HH}k^2$,
  $b = \hat C_{EE}k^2$), solved exactly: a closed-form matrix exponential and
  Duhamel's integral by 8-point Gauss–Legendre quadrature.
- `electrostatic`: the field of the charge
  $\rho_0\prod_a \sin(k_a x_a)$ ($k_a = 2\pi n_a/L_a$ periodic,
  $\pi n_a/L_a$ between walls), $E = -\nabla\varphi$, $\mathsf H = 0$, decaying
  as $e^{-\sigma t/\varepsilon}$ in a conductor: `wavenumbers` (`[1, 1, 1]`),
  `amplitude` $\rho_0$ (1; 0 starts a field-free run without an exact
  solution), `epsilon`, `conductivity`, `temperature` and `discretization`:
  `potential` (default) sets $\mathsf E = -d\varphi$ on the primal edges and
  $D = \star_\varepsilon \mathsf E$, so $d\mathsf E = 0$ exactly and the state is
  static to round-off (every edge decays exactly with Ohmic conduction);
  `flux` takes the face flux of $\varepsilon E$, which is not curl-free on the
  grid (an $O(\Delta x^2)$ $B$ appears and oscillates).
- `current-driven` (periodic box): the fields a current
  $J = g(t)P(x_a)\,d$ drives from rest, $d$ normal to the axis `axis`. $P$ is
  expanded in `modes` (512) Fourier terms, each solved with the modal
  equations; the constant term is the uniform current of a conductor. Keys:
  `current` (the forcing's block, through a YAML alias), `axis`, `epsilon`,
  `mu`, the damping keys, `modes`, `temperature`, `discrete_wavenumber`.
- `matched-pulse`: a Gaussian pulse in an impedance-matched medium
  $\varepsilon = \mu = n(x_a)$, which does not reflect: in the travel time
  $\tau = \int n\,dx$ it is the vacuum pulse. Keys: `index` (a number or a
  profile, the Hamiltonian's again), `axis`, `polarization`, `center`, `width`
  (in travel time), `amplitude`, `direction` (±1).
- `layered-pulse`: a Gaussian pulse in a periodic two-layer dielectric (a
  `step` profile given again as `epsilon`), with every reflection and
  transmission summed exactly by the method of images (Fresnel coefficients
  $(Z_2 - Z_1)/(Z_2 + Z_1)$ and $2Z_2/(Z_2 + Z_1)$ for $E$). Keys: `epsilon`,
  `mu`, `axis`, `polarization`, `center`, `width`, `amplitude`, `direction`;
  the pulse must start 7 widths from the interfaces.
- `layered-cavity`: a conducting box half filled with a dielectric (a `step`
  profile touching one $x$ wall), $E_z = X(x)\sin(k_y y)\cos\omega t$ with
  $X'' + (\varepsilon\omega^2 - k_y^2)X = 0$ in each layer, $X$ and $X'$
  continuous. `root` (1) picks the frequency in increasing order (root 1 is
  the fundamental, evanescent in the low-$\varepsilon$ layer when the contrast
  is large), `mode_y` (1), `amplitude`.

With `discrete_wavenumber: true` (polarization along a coordinate axis) a
single mode's $k^2$ becomes the Yee grid's
$K_h^2 = \sum_a (2/\Delta x_a)^2 \sin^2(k_a\Delta x_a/2)$ and $\mathsf H$ is
scaled by $\prod_{a\ne c}\mathrm{sinc}(k_a\Delta x_a/2)$: the fields are then
the exact solution of the semi-discrete equations and only the time error
remains.

The initial fields are the face fluxes of $\varepsilon E$ and $\mu H$ in a
uniform medium. Where `epsilon` (or `mu`) is a profile, $D$ is
$\star_\varepsilon$ applied to the edge integrals of $E$ (and
$B = \star_\mu \mathsf H_h$), so that $\star_\varepsilon^{-1} D$ returns those
integrals: the flux of $\varepsilon E$ over a dual face that straddles a jump
samples $\varepsilon$ at the jump and converged at order 1/2 on the layered
cavity; this converges at order 2 (`error_D` 1.9e-3, 4.8e-4, 1.2e-4 on
$n^2\times4$ cells, $n$ = 16, 32, 64).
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

The test problems X1 to X19 (see the
[plan](../developer/test-problems-plan.md) for setups and references) have
one config each in `configs/maxwell/`. Measured errors of the inviscid ones
at the configs' resolutions:

| Config | Problem | Measured |
|---|---|---|
| `electrostatic-equilibrium.yaml` | static charge, potential IC | `error_D` 4e-16 at $t = 2$ (`flux`: 7e-2) |
| `yee-dispersion.yaml` | plane wave, discrete wavenumber | 5.6e-3 and 1.4e-3 at CFL 0.1 and 0.05 (the time error); 0.62 against the continuum wave (8 cells per wavelength) |
| `fresnel-slab.yaml` | pulse through an $\varepsilon = 4$ slab | 0.285, 0.080, 0.020 at 256, 512, 1024 cells |
| `high-contrast-slab.yaml` | the same with $\varepsilon = 100$ | 1.2e-2 at 2048 cells, $t = 3$ |
| `matched-graded.yaml` | $\varepsilon = \mu$ from 1 to 100 | 2.2e-3 at $t = 10$ |
| `matched-slab.yaml` | matched slab, $n = 4$ | 2.0e-2 at $t = 1.4$ (512 cells) |
| `layered-cavity.yaml` | half-filled cavity, $\varepsilon = 4$ | second order (above) |
| `high-contrast-inclusion.yaml` | dielectric cube, $\varepsilon = 100$ | energy to the solver tolerance, $dB$ 2e-17 |
| `current-sheet.yaml` | radiating current sheet | 2.6e-2 and 6.4e-3 at 256 and 512 cells |
| `driven-cavity-resonance.yaml` | cavity driven at resonance (Yee) | 3.7e-2 at $t = 5$, $16^3$: the phase error $(\omega - \omega_h)t$ |
| `hertzian-dipole.yaml` | Gaussian dipole pulse in a PEC box | no exact solution; `charge_balance` 1e-19 |

## Dissipative electrodynamics

The `dissipative-em` metric bracket adds Ohmic conduction, heat conduction,
the thermoelectric cross effect, and magnetization and polarization
relaxation to Maxwell's equations. The state gains the entropy density $s$, which the `maxwell`
Hamiltonian declares when it has an `internal_energy`:

```yaml
mesh: {dim: 3, cells: [16, 16, 16], lengths: [1, 1, 1], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  metric_brackets:
    - type: dissipative-em
      coefficients: hat               # or ottinger
      conductivity: 2.0               # C_jj
      heat_conduction: 0.1            # C_qq
      thermoelectric: 0.0             # C_qj, needs C_qj^2 <= C_qq C_jj
      magnetization_relaxation: 0.005 # C_HH
      polarization_relaxation: 0.005  # C_EE
  hamiltonian:
    type: maxwell
    internal_energy: {heat_capacity: 1.0, reference_temperature: 1.0}
  entropy: {type: total-entropy}
```

The equations, with $\mathsf E = \partial H/\partial D$, $\mathsf H = \partial H/\partial B$
and $T = \partial H/\partial s$, are

$$
\begin{aligned}
B_t &= -d\mathsf E - d\mathsf E^*, &
\mathsf E^* &= \hat C_{EE}\star d\mathsf H,\\
D_t &= d\mathsf H + d\mathsf H^* - J^*, &
\mathsf H^* &= -\hat C_{HH}\star d\mathsf E, &
J^* &= \hat C_{jj}\star\mathsf E + \hat C_{qj}\star dT,\\
s_t &= -d\,\mathcal S + \Pi, &
\mathcal S &= -\hat C_{qq}\star dT - \hat C_{qj}\star\mathsf E,
\end{aligned}
$$

with the entropy production
$T\Pi = (dT, \mathsf E)\cdot\hat C\,(dT, \mathsf E) + d\mathsf E\cdot\hat C_{HH}\,d\mathsf E
+ d\mathsf H\cdot\hat C_{EE}\,d\mathsf H \ge 0$.
The total energy is conserved exactly and the entropy never decreases, for
any coefficients and any state (see
[Discrete brackets](../theory/discrete-brackets.md#dissipative-electrodynamics)).

- **Internal energy.** $U = \sum_i V_i\,u(s_i/V_i)$ over the dual cells
  (one per primal vertex on the Yee grid), with
  $u(s) = c\,T_0 e^{s/c}$: a medium of constant volumetric heat capacity $c$
  (`heat_capacity`, default 1), so $T = T_0 e^{s/c} > 0$ for any $s$, and
  $s = 0$ at $T = T_0$ (`reference_temperature`, default 1). The initial
  temperature is the initial condition's scalar `T`, or $T_0$.
- **Coefficients** (default 0, which switches a process off). `hat` uses
  them as the $\hat C$ above. `ottinger` takes Öttinger's $C$ and uses
  $\hat C_{qq} = C_{qq}/T^3$, $\hat C_{qj} = -C_{qj}/T^2$,
  $\hat C_{jj} = C_{jj}/T$, $\hat C_{HH} = C_{HH}/T$,
  $\hat C_{EE} = C_{EE}/T$ with the local
  temperature. The thermoelectric coefficient must satisfy
  $C_{qj}^2 \le C_{qq}C_{jj}$.
- **Walls.** Non-periodic axes have perfectly conducting, adiabatic walls:
  no heat leaves the domain, and the Ohmic, thermoelectric and polarization
  fluxes are off on the wall edges (tangential $\mathsf E + \mathsf E^*$
  stays zero).
- **Time stepping.** The energy-conserving methods keep $H$ to the solver
  tolerance and treat a stiff conductivity implicitly; $H$ is not a
  polynomial, so give `quadrature_points` (4 is ample). Explicit Runge–Kutta
  methods work while $\hat C_{jj}\,dt/\varepsilon$ and the diffusion numbers
  are small. The staggered methods do not take metric brackets.
- **Polarization relaxation** multiplies $T$ (at the primal vertices) by
  the twisted 2-form $d\mathsf H$ (on the dual faces). DecLib++ has no
  straight-by-twisted wedge, so each dual face is identified with its
  primal edge, as the Yee grid allows, and $T$ is averaged over the edge's
  two end vertices.

Statistics: `entropy_production` $(S, S)$, and from the Hamiltonian
`internal_energy`, `min_T`, `max_T`.

**External current.** The `current` forcing adds the current density of
Ampère's law, $D_t \mathrel{+}= -J$, with or without the metric bracket:

```yaml
model:
  forcings:
    - type: current
      amplitude: 20.0
      direction: [0, 0, 1]
      profile: {shape: gaussian, amplitude: 1.0, background: 0.0, width: 0.15}
      time: {shape: sine, frequency: 3.0, phase: 0.4}   # constant | sine | gaussian-pulse | ricker
```

The time shapes: `constant` ($g = 1$); `sine`,
$g = \sin(2\pi f t + \phi)$ (`frequency`, `phase`), times the smooth turn-on
$1 - e^{-(t/\tau)^2}$ with `ramp` $\tau > 0$; `gaussian-pulse`,
$g = e^{-z^2}$; and `ricker`, $g = -2z e^{-z^2}$, the time derivative of a
Gaussian, whose integral vanishes, so a non-solenoidal current leaves no
charge behind ($z = (t - \text{center})/\text{width}$). Each provides
$g'$ and $g''$ for the fourth-order staggered methods.

$J(x, t) = \text{amplitude}\; g(t)\, \text{profile}(x)\, \text{direction}$ is
discretized as fluxes through the dual faces, like $D$, and is zero on the
edges of conducting walls. It changes the energy at the rate
$-\langle J, \mathsf E\rangle$ and the free charge at the rate $-dJ$. To
keep the budgets, the forcing adds two accumulators to the state (twisted
2-forms, zero at the start, written to the field files but read by
nothing): $Q_J' = J$, the charge the current has carried, and
$W_J' = \sigma J\mathsf E$ dof by dof, so $\sum W_J$ is its work. The
integrator advances them with the same stages as $D$, so $d(D + Q_J)$ does
not change to round-off and $H + \sum W_J$ keeps its initial value to the
integrator's accuracy (to the solver tolerance with the average vector
field method and `forcings: midpoint`). Statistics: `current_power`,
`current_work` ($\sum W_J$), `energy_balance`
($(H + \sum W_J - H_0)/|H_0|$), `current_charge` ($\max|dQ_J|$) and
`charge_balance` ($\max|d(D + Q_J) - dD_0|$ away from walls). Ohmic and
thermoelectric conduction move charge too, so `charge_balance` is zero only
without them. Integrators: any Runge–Kutta method, `split`, the
energy-conserving methods with `forcings: midpoint`, and every staggered
method: Yee and Störmer–Verlet, their compositions, and the fourth-order
`yee`, `stormer-verlet` and `leapfrog-me4`, which also use $J'$ and $J''$ (see
[Time integration](time-integration.md)). Example:
`configs/maxwell/driven-cavity.yaml`.

**Damped plane wave.** With constant `hat` coefficients the fields do not
depend on $T$ (unless $\hat C_{qj} \ne 0$ and $T$ varies), and
`plane-wave` gives the exact decaying mode when its `conductivity`,
`magnetization_relaxation` and `polarization_relaxation` match the
bracket's: $E, \mathsf H \propto e^{i k\cdot x + \lambda t}$ with
$(\varepsilon\lambda + \hat C_{jj} + \hat C_{HH}|k|^2)(\mu\lambda + \hat C_{EE}|k|^2) + |k|^2 = 0$.
Its `temperature` (a number or a profile) sets `T`. Measured spatial
convergence for `configs/maxwell/dissipative-plane-wave.yaml` on
$n \times n \times 4$ cells (RK4, $dt = 5\cdot 10^{-4}$, $t = 0.2$):

| Cells | `error_D` | `error_B` |
|---|---|---|
| $8^2\times 4$ | 5.85e-2 | 5.19e-2 |
| $16^2\times 4$ | 1.47e-2 | 1.29e-2 |
| $32^2\times 4$ | 3.67e-3 | 3.22e-3 |

Second order, as for Maxwell without dissipation. The example itself runs
the energy-conserving method, whose `energy_change` stays at round-off.

The damping keys (`conductivity`, `magnetization_relaxation`,
`polarization_relaxation`) of `plane-wave`, `cavity-mode`, `electrostatic`
and `current-driven` must match the bracket's. Measured errors of the
dissipative test problems (energy-conserving method, configs in
`configs/maxwell/`):

| Config | Problem | Measured |
|---|---|---|
| `charge-relaxation.yaml` | charge decaying in a conductor (potential IC) | `error_D` 6.9e-7 at $t = 0.5$: time error only |
| `overdamped-plane-wave.yaml` | magnetic diffusion (slow real root) | 3.7e-3 (D), 1.0e-2 (B) at $t = 1$ |
| `thermoelectric-relaxation.yaml` | Seebeck relaxation from a temperature wave | budgets (no exact solution in C++) |
| `damped-cavity.yaml` | damped cavity mode, discrete wavenumber | 7.5e-9 (D), 1.4e-6 (B) at $t = 2$ |
| `heat-conduction-box.yaml` | heat conduction between adiabatic walls | $T$ reaches the mean of its initial profile (1.044) |
| `uniform-current-conductor.yaml` | uniform current charging a conductor | 1.0e-8; `energy_balance` 5e-15 |
| `skin-effect.yaml` | oscillating current sheet in a conductor | 3.7e-2 and 9.0e-3 at 256 and 512 cells |
| `driven-damped-cavity.yaml` | cavity driven with Ohmic loss, discrete wavenumber | 6e-6 at $t = 10$ |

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
      mixing_ratios: {S: {carrier: h, lower: 0.0}}  # optional: S transported as S/h by h's mass flux
  hamiltonian:
    type: thermal-shallow-water                 # or moist-thermal-shallow-water
    topography: 0.0                             # a number or a scalar profile
  variables:
    tracers: [{name: q}]                        # optional passive densities
```

The `bound`, `bound_kappa` and `ratio_*` keys of a transport block are
DecLib++'s bound-preserving limiters of the upwind-biased reconstructions
(`FaceBound`, `RatioBounds`; see DecLib++'s user guide, "Bound-preserving
limiters"). With `bound: positive` every face value lies in
$[0, \kappa a_u]$, $a_u$ the sign-upwind density, so forward Euler (and SSP
Runge–Kutta) keeps densities nonnegative under $\kappa$ times the upwind
CFL condition. `mixing_ratios` maps a density $a$ to its carrier density
$\rho$ and optional global bounds `lower`, `upper` of $\sigma = a/\rho$:
$a$ is then transported as $\sigma$ by $\rho$'s mass flux (DecLib++'s
`MixingRatio`), each face ratio clipped into the local (`ratio_bounds:
local`), global or relaxed bounds, so that forward Euler also keeps
`lower` $\le \sigma \le$ `upper` and, with local bounds, the minimum and
maximum principle of $\sigma$, under $(1 + c)\kappa$ times the CFL condition
($c$ = `ratio_band`). For compressible Euler, `mixing_ratios: {s: {carrier:
rho}}` makes the transport keep the invariant domain $\rho > 0$,
$s \ge \sigma_{\min}\rho$. Where nothing is clipped the face value is the
density's own reconstruction, and a uniform ratio is carried exactly. The
carrier and the carried density need the same scheme apart from the
`ratio_*` keys. The limiter sits in the frozen face values, so $J$ stays
exactly skew and energy-exact. Measured: on the inviscid LeBlanc shock tube
(400 cells, WENO5, CFL 0.2, $t = 6$) plain WENO5 takes $s/\rho$ from its
initial range $[-17.88, -4.06]$ to $[-17.90, -3.79]$, while with
`bound: positive` and `mixing_ratios: {s: {carrier: rho}}` it stays in
$[-17.88, -4.06]$ to round-off. The bounds cover the transport only: the
viscous regularization's own updates are not limited (with it, both plain
and limited WENO5 fail on LeBlanc within 20 steps on this branch).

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
- `zonal-flow` (2D): a jet $u(\zeta)$ in exact thermal geostrophic balance,
  the planar analogue of Williamson's cases 2 and 5 and of the Galewsky jet.
  $\zeta = y - y_0$ (or, with `diagonal: true` on a square doubly periodic
  box, $\zeta = (x - x_0 + y - y_0)/\sqrt2$ and the flow along
  $(1, -1)/\sqrt2$). With $f = f_0 + \beta(y - y_{ref})$ and
  $\Phi = \int_0^\zeta f u$, the free surface
  $\eta = H_0 - (\Phi - \bar\Phi)/g$ and the buoyancy
  $s = g(1 + \delta H_0^2/\eta^2)$ give $(\eta^2 s)' = -2\eta\Phi'$, a steady
  state for any $\delta$; $h = \eta - b$. `profile`: `uniform` ($U_0$),
  `sine` ($U_0\sin(2\pi\zeta/P)$, $P$ the cross-stream period), `galewsky`
  ($U_0\exp[(4 + 1/(e(e - 1)))/D^2]$ for $0 < e < 1$,
  $e = (\zeta - \text{lower})/(\text{upper} - \text{lower})$,
  $D = (\text{upper} - \text{lower})/\text{radius}$) or `double-galewsky`
  (the jet minus its mirror image, so that $\Phi$ is periodic on an
  f-plane). Keys: `profile`, `U0` (20, or 80 for the jets), `f0`
  (1.0313e-4), `beta` (0; needs walls in $y$), `y_ref` (the middle in $y$),
  `g` (9.80616), `H0` (the mean free surface, $3\times10^4/g$), `delta` (0),
  `diagonal`, `radius` (6.37122e6), `lower` ($\pi a/7$), `upper`
  ($5\pi a/14$), `topography` (the Hamiltonian's, through a YAML alias),
  `perturbation` (`amplitude` 120, `center`, `widths` along and across the
  flow, default $[a\cos45°/3, a/15]$: Galewsky's bump, added to $h$ with $s$
  and the relative humidity kept) and `moisture`. Without topography and
  perturbation it is an exact steady state. The bracket's `coriolis` must be
  $f$ (the beta plane through a `linear` profile).
- `lake-at-rest` (1D or 2D): three thermal states at rest, exact for all
  time: `variant: a` ($s = s_0$, $h + b = h_0$), `b` (no topography,
  $h = h_0(1 + A\sin(k\cdot x))$, $h^2 s = h_0^2 s_0$) and `c` ($h = h_0$,
  $s = s_0 e^{-2b/h_0}$). Each satisfies $s\nabla(h + b) + \tfrac h2\nabla s = 0$.
  Keys: `variant`, `h0` (750), `s0` (9.80616), `topography`, `amplitude`
  (0.1) and `wavenumbers` (`[1, 0]`) for variant b, `moisture`.
- `geostrophic-adjustment` (2D, doubly periodic): a Gaussian height anomaly
  $\epsilon H_0 e^{-r^2/R^2}$ (summed over periodic images) released from
  rest. With uniform buoyancy and no moisture the initial condition carries
  the exact solution of the equations linearized about rest (to
  $O(\epsilon^2)$): per Fourier mode, with $\omega^2 = f^2 + s_0 H_0 K^2$,
  $\hat h(t) = \hat h(0)[1 - s_0 H_0 K^2(1 - \cos\omega t)/\omega^2]$, the
  divergence $s_0K^2\hat h(0)\sin(\omega t)/\omega$ and the vorticity
  $-f s_0 K^2 \hat h(0)(1 - \cos\omega t)/\omega^2$. Keys: `f` (1e-4), `s0`,
  `H0` (750), `epsilon` (0.01), `radius` (the deformation radius
  $\sqrt{s_0H_0}/f$, at most an eighth of the box), `center`,
  `buoyancy_amplitude` (0; a thermal anomaly, no exact solution) and
  `moisture`.

`zonal-flow`, `lake-at-rest` and `geostrophic-adjustment` take a `moisture`
block: $Q_v = h(1 - \xi)\,q_{sat}(h + b, s)$, $Q_c = Q_r = 0$, with `xi` (0)
and $q_0$, $H_0$, $g$ either as keys or from `physics`, the forcing's block
through a YAML alias (`moisture: {xi: 0.0, physics: *moist}`), so the
initial condition and the physics use the same saturation. Without the block
the water densities are zero. Each initial condition also takes `tracers`,
a map from extra field names to scalar profiles.

When an initial condition has an exact solution (the steady states and the
linear adjustment), the Hamiltonian discretizes every scalar from it at
later times too, and the statistics include `error_m`, `error_h`, `error_S`
and the water densities' errors.

`three-way-physics` takes `initial_relative_humidity` $r$: it then sets the
initial vapour from the discrete cell means,
$Q_{v,i} = r\,h_i\,q_{sat}(h_i/|V_i| + b_i, S_i/h_i)$, in place of the cell
integral of the initial condition's $h q_v$. With $r = 1$ no cell starts
supersaturated by truncation error, so nothing condenses in the first step
(the cell integral leaves about half the cells supersaturated by
$O(\Delta x^2)$).

Statistics: `kinetic_energy`, `potential_energy`, `min_h`, `max_h`,
`mass_<a>` for every advected density, and with the moist physics
`total_water`, `equivalent_buoyancy` $= \sum(S - \beta_2 Q_v)$ (the physics
changes $S$ by $\beta_2$ times its change of $Q_v$ in every cell and the
brackets conserve both totals, so it is conserved to round-off),
`total_cloud` and `total_rain`.

The test problems M1 to M5 (see the
[plan](../developer/test-problems-plan.md)) have configs in
`configs/shallow-water/`. Measured (WENO3, split RK4 sub-cycles and Euler
physics):

| Config | Problem | Measured |
|---|---|---|
| `moist-w2-periodic.yaml` | M1a, saturated sine jet, f-plane | `error_m` at 12 h: 1.56e-3 ($64^2$), 3.83e-4 ($128^2$), order 2.0 |
| `moist-w2-channel.yaml` | M1b, uniform jet, beta channel with walls | 4.31e-2 ($64\times32$), 2.23e-2 ($128\times64$), order 1.0 |
| `moist-w2-diagonal.yaml` | M1c, M1a turned 45° | 1.53e-3 at $64^2$ |
| `moist-w5-mountain.yaml` | M2, flow over a cone | budgets: `total_water`, `equivalent_buoyancy` to 1e-14 |
| `moist-galewsky-channel.yaml`, `-double.yaml`, `-diagonal.yaml` | M3, Galewsky jet | budgets; without the bump an exact steady state |
| `thermal-lake-at-rest-{a,b,c}.yaml` | M4, rest over a mountain | `error_h` at 6 h, $32^2$: 3.4e-4, 2.0e-5, 3.0e-4 |
| `geostrophic-adjustment.yaml` | M5, dry linear adjustment | `error_m` at 12 h: 1.22e-1 ($64^2$), 3.02e-2 ($128^2$), order 2.0 |
| `geostrophic-adjustment-moist.yaml` | M5, nonlinear moist bump | budgets |

The walls of the channel cost one order (M1b); none of the lakes at rest
balances exactly with WENO3 transport.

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
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets:
    - type: viscous-regularization
      coefficient: {type: entropy-viscosity}   # wavespeed (default) | entropy-viscosity | constant
                                               # optional: residual, face, limiter, limiter_variable
      stress: velocity-jump                    # default; or symmetric-gradient
      mass: 1.0                                # channel multipliers (0 switches a channel off)
      momentum: 1.0
      entropy: 1.0
  hamiltonian: {type: compressible-euler, gamma: 1.4, gas_constant: 1.0}
  entropy: {type: total-entropy}
```

### Viscous regularization

`viscous-regularization` is a metric bracket in Onsager form,
$(A, G) = \sum_k \sum \Phi_k(\nabla A)\,W_k\,\Phi_k(\nabla G)$, with
forces $\Phi_k$ that vanish on $\nabla H$ and weights $W_k \ge 0$, so the
bracket is symmetric and positive, energy is conserved exactly and the
entropy production $(S, S)$ is nonnegative whatever the coefficients. With
$[\cdot]$ a jump across a face, $\bar\cdot$ the mean of its two cells, and the
test gradient $(a_\rho, a_m, a_s)$:

| Channel | Force $\Phi$ | Weight | Effect |
|---|---|---|---|
| mass | $[a_\rho + u\cdot a_m - \tfrac{|u|^2}{2T}a_s] - \tfrac{\bar a_s}{\bar T}[\mu]$ per face | $\tfrac{|f|}{h}\kappa\,\theta$ | Guermond–Popov's mass flux $-\kappa\nabla\rho$, carrying $u$ |
| momentum (`velocity-jump`) | $[a_{m,k}] - \tfrac{\bar a_s}{\bar T}[u_k]$ per face and component | $\tfrac{|f|}{h}\rho\nu\bar T$ | $\nabla\cdot(\rho\nu\nabla u)$ |
| momentum (`symmetric-gradient`) | $\nabla^s a_m - \tfrac{a_s}{T}\nabla^s u$ per cell | $|c|\rho\nu T$ | $\nabla\cdot(\rho\nu\nabla^s u)$ |
| entropy | $T_g[a_s/T]$ per face, $T_g = \sqrt{T_1T_2}$ | $\tfrac{|f|}{h}\epsilon\rho c_v$ | heat conduction $\nabla\cdot(\epsilon\rho c_v\nabla T)$ |

Here $\mu = B_\rho + |u|^2 - |u|^2/2$ is the mass-channel potential at
$\nabla H$, and $\theta = \min(\rho T/c^2, \max(0, -[\rho]/\Phi(\nabla S)))$
makes the mass flux exactly $-\kappa[\rho]/h$ (capped at the weight that gives
this flux for isentropic variations). The mean $\bar a_s/\bar T$ of $a_s/T$
and the geometric mean $T_g$ keep the fluxes bounded across strong
temperature jumps. `velocity-jump` has a compact stencil and damps the
odd–even modes of centered transport; `symmetric-gradient` uses DecLib++'s
`VelocityGradient`, which is rotation invariant but centered, and leaves
odd–even velocity modes undamped (on Toro's test 5 they grow until the run
fails). Boundary faces carry no diffusive flux.

One viscosity $\nu$ per cell sets $\kappa = $ `mass` $\nu$, the momentum
viscosity `momentum` $\nu$ and $\epsilon = $ `entropy` $\nu$. The coefficients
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

`coefficient.limiter` (default `none`) multiplies the face viscosity of each
channel by a factor in $[0, 1]$ to reduce the dissipation where the flow is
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
limiters, AdvDen's choice), `density`, `pressure` (default of `jameson`), or
`channel`, one per channel: density for mass, each velocity component (the
largest factor; pressure with `jameson`) for momentum, and temperature for
entropy. `face: max` and the limiters need `stress: velocity-jump` (the
`symmetric-gradient` stress is cell based).
`configs/compressible-euler/riemann-sod-minbee.yaml` is Sod's problem with
the minbee-limited `wavespeed` coefficient. The verification report compares
every combination of coefficient and limiter on the 1D Riemann problems: with
`wavespeed`, per-channel indicators beat the energy indicator for every
limiter; Jameson's per-channel switch has the lowest L1 errors but oscillates
behind shocks, and per-channel van Leer is close behind (within 6% on Sod,
Toro test 1, modified Sod and Lax) with near-monotone profiles. The slow
shock is most accurate without a limiter. A second comparison repeats this
with WENO5 transport and the tanh upwind switch: errors fall by a median
factor of 2.3, most for entropy viscosity and Jameson's switch (plain
`wavespeed` is unchanged), so entropy viscosity with the compression switch
ranks first, but those profiles oscillate behind shocks, and most slow-shock
runs fail. A third study sweeps the switch: tanh widths from 0.01 to 1 change
the errors by a few percent, tanh beats the sign switch slightly with
entropy viscosity, and the slow-shock failures are the same for every switch.

```yaml
metric_brackets:
  - type: viscous-regularization
    coefficient: {type: wavespeed, face: mean, limiter: van-leer, limiter_variable: channel}
```

Statistics: `max_viscosity`, with a limiter `mean_limiter_factor` (the mean
factor over the interior faces and the three channels); from the Hamiltonian `kinetic_energy`,
`internal_energy`, `min_rho`, `min_T`, `max_mach` and `momentum_x/y/z`; from
the system `mass_rho`, `mass_s` and, with open faces, the boundary rates.

Explicit stepping with viscosity needs `cfl` up to about 0.3 (0.4 fails with
`upwind` transport). Measured L1 errors at 400 cells with centered transport
and `entropy-viscosity` (`configs/compressible-euler/riemann-*.yaml`):

| Problem | $\rho$ | $u$ | $p$ |
|---|---|---|---|
| `sod` | 5.3e-3 | 1.4e-2 | 5.1e-3 |
| `toro-1` | 5.9e-3 | 1.5e-2 | 5.7e-3 |
| `toro-2` | 4.4e-3 | 3.2e-2 | 2.6e-3 |
| `lax` | 2.9e-2 | 6.7e-2 | 9.0e-2 |
| `modified-sod` | 1.7e-2 | 3.1e-2 | 2.2e-2 |

On Sod's problem the error in $\rho$ falls from 0.026 (100 cells) to 0.0082
(800 cells) with `wavespeed`, and to 0.0036 (800 cells) with
`entropy-viscosity`. Problems with temperature ratios of $10^3$ or more across
a discontinuity (`toro-3`, `toro-4`, `stationary-contact`, `leblanc`) fail in
the first step: heat conducted into the cold cell changes its entropy density
by an amount whose exponential overflows. `toro-5` and `slow-shock` run, but
with large errors from noise upstream of slow shocks. Smooth problems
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
