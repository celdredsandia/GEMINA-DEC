# Time integration

`timestepping.method` names an integrator; its options go in a block of the
same name. Explicit Runge–Kutta methods step in Shu–Osher form when they have
one (so each stage is a convex combination of forward-Euler steps) and in
Butcher form otherwise.

| Method | Stages | Order | Notes |
|---|---|---|---|
| `euler` | 1 | 1 | testing only |
| `ssprk2` | 2 | 2 | Heun, SSP coefficient 1 |
| `ssprk3` | 3 | 3 | Shu–Osher, SSP coefficient 1, imaginary axis to $\sqrt 3$ |
| `ssprk43` | 4 | 3 | Kraaijevanger, SSP coefficient 2 |
| `ssprk104` | 10 | 4 | Ketcheson, SSP coefficient 6, low storage |
| `rk4` | 4 | 4 | classical, imaginary axis to $2\sqrt 2$ |
| `kinnmark-gray-sS-pP` | S = 3–5 | 2 (linear P) | low-storage, maximal imaginary-axis stability |
| `kinnmark-gray-s3-n3`, `kinnmark-gray-s5-n3` | 3, 5 | 3 | near-optimal imaginary-axis stability, nonlinear order 3 |

`kinnmark-gray` with the block `{stages: S, order: P}` selects the same
tableaux. The Kinnmark–Gray form
$Y_k = y^n + \beta_{k-1}\,\Delta t\, f(Y_{k-1})$, $y^{n+1} = y^n + \Delta t\, f(Y_s)$
has the stability polynomial
$R(z) = 1 + z + \beta_{s-1} z^2 + \beta_{s-1}\beta_{s-2} z^3 + \dots$.
Its order is 2 for nonlinear problems; P is the order for linear ones. The
free coefficients maximize the stable interval $[0, y_{\max}]$ of the
imaginary axis:

| S | P | $y_{\max}$ |
|---|---|---|
| 3 | 2 | 2 |
| 3 | 3 | $\sqrt 3$ |
| 4 | 2, 3 | $2\sqrt 2$ (the RK4 polynomial) |
| 5 | 2 | 4 |
| 5 | 3 | 3.913 |

`tools/kinnmark_gray.py` checks these values, and with `--optimize`
recomputes them.

`{stages: S, nonlinear_order: 3}` selects instead Kinnmark and Gray's (1984)
near-optimal methods, which are third order on nonlinear problems too and
stable on the imaginary axis up to $\sqrt{(S-1)^2 - 1}$, slightly short of
the optimum. They use the form of Guerra and Ullrich (2016):
$Y_k = y^n + c_{k-1}\,\Delta t\, f(Y_{k-1})$ for $k = 2, \dots, S$ and
$y^{n+1} = (1 - a)\,y^n + a\,Y_2 + b\,\Delta t\, f(Y_S)$.

| S | $c_1, \dots, c_{S-1}$ | $a$ | $b$ | $y_{\max}$ | method |
|---|---|---|---|---|---|
| 3 | 1/3, 2/3 | 3/4 | 3/4 | $\sqrt 3$ | Heun's third-order method (`kinnmark-gray-s3-n3`) |
| 4 | | | | $2\sqrt 2$ | `rk4` (fourth order) |
| 5 | 1/5, 1/5, 1/3, 2/3 | 5/4 | 3/4 | $\sqrt{15}$ | KGU35 (`kinnmark-gray-s5-n3`) |

`order` is not used with `nonlinear_order: 3`.

With `cfl: C`, the step is $C\, h_{\min} / s$ where $s$ is the model's maximum
wave speed (for advection, $\sum_a |u_a|$; for Maxwell, the largest light
speed $1/\sqrt{\varepsilon\mu}$; for shallow water, $\max(\sum_a |u_a| + \sqrt{hs})$).

## Energy coordinates and the entropy floor

For fluid models whose Hamiltonian provides energy coordinates
(`compressible-euler`), every explicit Runge–Kutta method takes the block keys

```yaml
timestepping:
  method: ssprk3
  ssprk3:
    coordinates: energy     # state (default) | energy
    entropy_floor: local    # none (default) | local | global; needs coordinates: energy
```

`coordinates: energy` forms every stage combination in $(\rho, m, E)$, with
the energy rate $\dot E_i = B_{\rho,i}\dot\rho_i + u_i\cdot\dot m_i + T_i\dot s_i$ of each
cell as the tendency of $E$, and recovers $s$ from $E$ cell by cell. The
semi-discrete system and the order are unchanged; because the cell energy
rates of an energy-conserving model sum to zero, the total energy is
conserved to round-off by every explicit method (measured $10^{-13}$ with
SSPRK3, RK4 and SSPRK(10,4) on a periodic shock tube, against drifts above
$10^{-9}$ in state coordinates). It also removes the overflow of explicit
steps in $s$ on strong temperature jumps.

`entropy_floor` replaces $s$ after each stage by $\max(s, \sigma_{\min}\rho)$,
with $\sigma_{\min}$ the smallest specific entropy $s/\rho$ over each cell and its
face neighbours in the states the stage combines (`local`), or over the
domain (`global`); a cell whose internal energy would not be positive gets
$s = \sigma_{\min}\rho$. This keeps the minimum entropy principle and positive
internal energy, and adds energy to the floored cells. Statistics:
`entropy_floor_cells` (floored cells in the last step, over its stages) and
`entropy_floor_energy` (energy added since the start). See
[Invariant domains](../theory/invariant-domains.md) for why both are needed and
what they guarantee.

## Split methods

`split` advances the terms of a metriplectic model in groups, each with its
own method and number of substeps. The terms are `model` (all the brackets)
and each forcing, named by its type; every term belongs to exactly one
group.

```yaml
timestepping:
  method: split
  split:
    scheme: lie               # lie (first order) | strang (second order, symmetric)
    groups:
      - {terms: [model], method: ssprk3, subcycles: 2}
      - {terms: [three-way-physics], method: euler}
  dt: 400.0
```

`lie` advances the groups in order, each over $\Delta t$. `strang` advances
groups $1, \dots, m-1$ over $\Delta t/2$, the last over $\Delta t$, then
$m-1, \dots, 1$ over $\Delta t/2$ (measured order 2.08 on the moist double
vortex with RK4 in both groups). A group's method takes its options from a
block of its own name inside the group, and `subcycles` (default 1) divides
its interval into equal substeps. A group with only `model` may use any
integrator, including the energy-conserving and staggered ones; splits do
not nest. Statistics are those of each group's method, prefixed with
`group<i>_`.

## Staggered methods

Models whose variables split into two groups, each driven only by the other
($x_0' = f_0(x_1)$, $x_1' = f_1(x_0)$), can use staggered (Yee-type) methods.
A *kick* advances group 0 with $f_0$ and a *drift* advances group 1 with
$f_1$. For Maxwell group 0 is $B$ and group 1 is $D$. A metriplectic model
has this structure when it has one Poisson bracket that declares two groups,
no metric brackets, and a Hamiltonian separable between the groups; other
models get a configuration error naming what is missing. Every method keeps
the run's state synchronized (both groups at the same time). Methods that
hold a half-step-offset group internally restart themselves if the time, the
step or the state changes between steps.

| Method | Block | Order | Evaluations per step | Stable for $\omega\,\Delta t <$ |
|---|---|---|---|---|
| `stormer-verlet` | `half_steps` (optional) | 2 | 2 | 2 |
| | `order: 4` | 4 | 9, plus 2 per fixed-point iteration | $2\sqrt 2$ |
| `yee` | `half_steps` (optional) | 2 | 2 | 2 |
| | `order: 4` | 4 | 6 | 5.69 |
| `composition` | `table: yoshida4` | 4 | 6 | 1.574 |
| | `table: suzuki4` | 4 | 10 | 2.721 |
| | `table: blanes-moan-prk4` | 4 | 12 | 3.133 |
| | `table: yoshida6` | 6 | 14 | 2.270 |
| | `table: kahan-li6` | 6 | 18 | 2.533 |
| | `table: blanes-moan-prk6` | 6 | 20 | 3.135 |
| | `table: kahan-li8` | 8 | 30 | 3.394 |
| `leapfrog-me4` | none | 4 | 6 | 5.69 (accuracy is lost well before) |

$\omega$ is the largest frequency of the semi-discrete system; on the Yee
grid with spacing $h$ and light speed $c$ in 3D it is $2c\sqrt 3/h$, so with
`cfl` (relative to $c$) Störmer–Verlet is stable for `cfl` below
$1/\sqrt 3$. The limits are those of the harmonic oscillator
($|{\rm trace}| < 2$ of the one-step matrix). For a fair comparison divide the
limit by the evaluations per step: Störmer–Verlet is the most efficient
per evaluation, and among the fourth-order methods `yoshida4`,
`blanes-moan-prk4` and `suzuki4` all give about 0.26 per evaluation.

- **Störmer–Verlet**: half kick, drift, half kick. The last kick of a step and
  the first of the next use the same $x_1$, so the tendency is reused and a
  step costs one evaluation of each group. `half_steps` names the variable
  whose group takes the half steps: by default the first group ($B$ for
  Maxwell, kick-drift-kick); `half_steps: D` gives drift-kick-drift. A name
  that is not a variable of the two groups is a configuration error naming
  `timestepping.stormer-verlet.half_steps`.
- **`yee`**: the Yee scheme. The state holds the other group at the run's
  time $t$ and the `half_steps` group (default the first) at $t + \Delta t/2$:
  $x_1^{n+1} = x_1^n + \Delta t\,f_1(x_0^{n+1/2})$,
  $x_0^{n+3/2} = x_0^{n+1/2} + \Delta t\,f_0(x_1^{n+1})$. The first step (and
  any step after the time, the step or the state changed) takes the state as
  synchronized and first moves the half-step group forward by $\Delta t/2$.
  The fields, `energy` and `error_<var>` of the half-step group are
  therefore $\Delta t/2$ ahead of the run's time (first-order errors against
  the exact solution at $t$); `shadow_energy` is the conserved quantity.
  Results are Störmer–Verlet's up to that offset.
- **Order 4** (`order: 4` for `stormer-verlet` and `yee`, linear systems
  only): the tendencies of the modified-equation leapfrog,
  $f_g \to W_g f_g$ with $W_g = 1 - \tfrac{\Delta t^2}{24}L_g$ and
  $L_g = -f_g f_{1-g}$, which is a fourth-order Hodge star in time eliminated
  through the equation. `yee` with `order: 4` stores the half-step group
  $\Delta t/2$ ahead and starts from the third-order Taylor series in the
  equation's derivatives (it is `leapfrog-me4` without the synchronization).
  `stormer-verlet` with `order: 4` is the same scheme split into half steps
  with a synchronized state:
  $x_h^{n+1/2} = C x_h^n + \tfrac{\Delta t}{2} W_h f_h(x_f^n)$,
  $x_f^{n+1} = x_f^n + \Delta t\,W_f f_f(x_h^{n+1/2})$,
  $C x_h^{n+1} = x_h^{n+1/2} + \tfrac{\Delta t}{2} W_h f_h(x_f^{n+1})$, with
  $C = 1 - \tfrac{\Delta t^2}{8}L_h$. $C x_h^n$ is the average of the two
  staggered values; without $C$ (plain half kicks with $W$) the synchronized
  $x_h$ would be only second order, since the average differs from
  $x_h(t^n)$ by $\tfrac{\Delta t^2}{8}x_h''$. $C$ is inverted by fixed-point
  iteration to a relative change of $10^{-14}$, which converges for
  $\omega\Delta t < 2\sqrt 2$ (8 iterations at `cfl: 0.3` on the
  Yee grid); `solver_iterations` reports the count. It is a genuine one-step
  method: a restart changes nothing.
- **`composition`**: the symmetric compositions of Störmer–Verlet by Yoshida
  (1990), Suzuki (1990) and Kahan and Li (1997, `s9odr6a` and `s15odr8`),
  with adjacent kicks fused; and the partitioned Runge–Kutta splittings of
  Blanes and Moan (2002). `base: energy-conserving` composes the
  energy-conserving method below instead (with its options in an
  `energy-conserving` sub-block); the Blanes–Moan tables are splittings, not
  compositions, and need `base: stormer-verlet`.
- **`leapfrog-me4`**: leapfrog with the third time derivatives taken from the
  equation (modified equation / Lax–Wendroff),
  $x_1^{n+1} = x_1^n + \Delta t\,(1 + \tfrac{\Delta t^2}{24} A_1 A_0)\,A_1 x_0^{n+1/2}$
  and likewise for $x_0$. Linear systems only (state-independent bracket,
  quadratic Hamiltonian).

On a linear system (state-independent bracket, quadratic Hamiltonian, such
as Maxwell) `stormer-verlet`, `yee`, every `composition` table with
`base: stormer-verlet`, and `leapfrog-me4` add the statistics
`shadow_energy`, the quadratic form the method conserves exactly, and
`shadow_energy_change`, its change relative to the initial state. For
Störmer–Verlet, `yee` and `leapfrog-me4` it is
$\tfrac12\langle x_1^n, x_1^n\rangle_H + \tfrac12\langle x_0^{n+1/2}, x_0^{n-1/2}\rangle_H$;
for the other tables it is a polynomial in $\Delta t^2$ times the
curl-curl operator (one pair of tendency evaluations per power, up to 14 for
`kahan-li8`). It differs from `energy` by $O(\Delta t^2)$ and its change stays
at round-off. The order-4 `stormer-verlet` and `yee` conserve the same
mixed-time-level form, with their staggered values. See
[Shadow energies](../theory/shadow-energy.md).

Measured orders on a discrete plane wave against the exact semi-discrete
solution ($8^3$ cells, $t = 0.25$, $N$ and $2N$ steps): every method above
gives its design order to within 0.03.

## Energy-conserving methods

`energy-conserving` is the collocation family of Cohen and Hairer (2011) for
metriplectic models. With nodes $c_1, \dots, c_s$, Lagrange basis $l_j$,
$b_j = \int_0^1 l_j$ and the stage polynomial
$u(\tau) = x + \Delta t \sum_j \big(\int_0^\tau l_j\big) K_j$, the stages solve

$$
K_i = J(Y_i)\,g_i + M(Y_i; g_i)\,\sigma_i,\qquad
Y_i = u(c_i),\qquad
g_i = \frac{1}{b_i}\int_0^1 l_i(\tau)\,\nabla H(u(\tau))\,d\tau
$$

($\sigma_i$ likewise with $\nabla S$), and $x \leftarrow u(1)$. Because $J$
is skew and the metric brackets annihilate $\nabla H$,
$H(u(1)) = H(x)$ exactly whenever the integrals are exact, so the energy
changes only by the nonlinear solver's tolerance. $s = 1$ with a Gauss node
is the average vector field method.

```yaml
timestepping:
  method: energy-conserving
  energy-conserving:
    stages: 2               # s (default 1)
    nodes: gauss            # gauss (order 2s, s = 1..8) | lobatto (order 2s - 2, s = 2..5)
    quadrature_points: auto # Gauss-Legendre points for the integrals; auto = ceil(p s / 2), exact for degree-p functionals
    solver: newton          # newton (matrix-free Newton-Krylov, PETSc prefix ec_) | picard
    rtol: 1.0e-12
    atol: 1.0e-14
    max_iterations: 50
```

`quadrature_points: auto` needs polynomial functionals (Maxwell's is
quadratic); otherwise give a number. The method advances only the brackets:
for a model with forcings, put it in a `split` group of its own. `newton` runs PETSc SNES with a
finite-difference Jacobian action and unpreconditioned GMRES; any `-ec_snes_*`
or `-ec_ksp_*` option changes it. `picard` iterates the stage equations; it
contracts by about $\omega\Delta t/2$, so it needs smaller steps. The next
step's initial guess extrapolates the previous stage polynomial. Statistics
add `solver_iterations` and `solver_residual` of the last step.

Measured on the discrete plane wave as above: Gauss $s = 1, 2, 3$ give
orders 2.00, 4.00, 6.00; Lobatto $s = 2, 3$ give 2.00 and 4.00; `yoshida4`
composed with $s = 1$ gives 3.98. On a cavity in an inhomogeneous medium the
relative energy change stays below $10^{-12}$ over 100 steps at CFL 0.5.

### In energy coordinates, bound preserving

For `compressible-euler` the method can be applied in energy coordinates
$(\rho, m, E)$, as the explicit methods above. There $H = \sum_i E_i$ is linear:
the collocation method becomes the classical collocation Runge–Kutta method
(Gauss $s = 1$ is the implicit midpoint rule, Lobatto $s = 2$ the trapezoidal
rule), needs no quadrature, and conserves energy exactly and cell by cell for
any solver tolerance. With a tableau whose SSP coefficient $C$ is positive
(midpoint and trapezoidal rules, $C = 2$; `scheme: sspirk3`, the optimal
two-stage third-order SSP SDIRK method, $C = 1 + \sqrt3$), the `ssp` solver
keeps every iterate a convex combination of the old state and forward Euler
steps of size $\Delta t / C$, so the solution stays in the invariant domain
whenever such forward Euler steps do, with exact energy at every iterate.

```yaml
timestepping:
  method: energy-conserving
  energy-conserving:
    coordinates: energy     # state (default) | energy
    solver: ssp             # newton | picard | ssp (energy coordinates, C > 0 only)
    scheme: collocation     # collocation (default; stages, nodes as above) | sspirk3 (energy coordinates)
    entropy_floor: none     # none (default) | local | global; needs coordinates: energy
    rtol: 1.0e-10
    atol: 1.0e-9
    max_iterations: 500
  cfl: 0.3
```

- `solver: ssp` iterates $Y_i \leftarrow v_i U_0 + \sum_j P_{ij}(Y_j + \tfrac{\Delta t}{C}F(Y_j))$
  (the Shu–Osher form at $r = C$); it converges by a factor of about $\tfrac12$
  (midpoint) or $0.37$ (`sspirk3`) per sweep, 17 to 26 sweeps per step at
  `rtol: 1e-10` on the 1D Riemann problems. If an iterate leaves the domain it
  stops with a message: forward Euler steps of $\Delta t / C$ are not admissible
  there, so reduce `dt` or use a floor. `newton` and `picard` also work in
  energy coordinates (stage states outside the domain are domain errors for
  the Newton line search) but carry no guarantee; Newton's finite-difference
  Jacobian action fails on near-vacuum states such as LeBlanc's.
- `entropy_floor` recovers the stage states with $s = \max(s(U), \sigma_{\min}\rho)$,
  which changes where the tendency is evaluated but not the energy of the
  step, and floors the new state, the only place the floor adds energy. The
  bound comes from the old state; an implicit step couples every cell, so it
  keeps the global minimum entropy principle but not the neighbour-local one,
  and `global` is the floor that matches it (`local` adds energy at large
  steps where nothing is wrong). A floor makes the stage map nonsmooth;
  loosen `atol` if the iteration stalls.
- Statistics: `solver_iterations`, `solver_residual`; with a floor
  `entropy_floor_cells`, `stage_floor_cells` and `entropy_floor_energy`.

Without any floor, the midpoint rule with `solver: ssp` runs Toro's test 3
up to CFL 0.4 and Toro 4, the stationary contact, LeBlanc and Sod up to at
least 0.8 at 100 cells, where forward Euler and SSPRK3 in energy coordinates
reach negative internal energy above 0.1 to 0.2 on the strong problems; at 400
cells and CFL 0.3 its density errors match SSPRK3 with the floor to within 1%.
`sspirk3` is third order (measured in the unit tests) and Gauss $s = 2$ fourth
order in these coordinates, but Gauss with $s \ge 2$ and Lobatto with $s \ge 3$
have $C = 0$ and no bound guarantee. Theory and measurements:
[Bound-preserving energy conservation](../theory/bound-preserving-energy-conservation.md).
