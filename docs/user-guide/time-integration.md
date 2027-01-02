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
| `ssprkS2` | S = 3–10 | 2 | Ketcheson's optimal family, SSP coefficient S − 1 (`ssprk32` … `ssprk102`) |
| `ssprkS3` | S = 9, 16, 25 | 3 | Ketcheson's optimal family, SSP coefficient $S - \sqrt S$ (`ssprk93`, `ssprk163`, `ssprk253`; `ssprk43` is S = 4) |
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

Every explicit Runge–Kutta method passes each stage value and the new state
through the model's constraints (`System::constrain`, strong boundary values)
at that stage's time. Integrators that do not (the staggered,
energy-conserving and split methods) refuse a model that has constraints when
the run is built.

## Diagonally implicit methods

For models that provide the linearization of their tendency, four
diagonally implicit Runge–Kutta methods take steps beyond the explicit
stability limit. `prescribed-advection` provides it, and so does a
metriplectic model whose components all have expression graphs (the
linearization is then the exact Jacobian of the model's graph): today the
Maxwell family, that is the `maxwell` energy (periodic or with walls, with
or without an internal energy) with the `born-infeld` and `dissipative-em`
brackets and `current` forcings. On the driven damped cavity
(`configs/maxwell/driven-damped-cavity.yaml` at $8^3$, $\Delta t = 0.025$),
`sdirk2` takes two Newton iterations and three GMRES iterations per stage.
Shallow water (the `thermal-shallow-water` and moist energies, `lie-poisson`,
`phase-change`, `shallow-water-viscosity`, `moist-diffusion` and `rain-formation`) also has graphs. With `upwind` transport its
linearization is the exact derivative where the upwind sides do not switch
(`piecewise`); with the `weno3` and `weno5` presets it is piecewise too
(the presets' domain-mean epsilon has its chain rule), but dense once
assembled, since that epsilon couples every cell. Bounded mixing ratios
keep the epsilon fixed (approximate). With `curl-form` it is the exact
derivative.
Compressible Euler's `lie-poisson` part is exact with `centered` transport
(also with `face_means: gibbs-duhem`) and piecewise with `upwind`. The
metric brackets are graphs with exact derivatives in the state and in
$dH$ except for viscosity coefficients that are frozen nodes: the
face viscosity of `viscous-regularization` with the entropy viscosity, a
ratio limiter, `compression` or `derivatives: frozen` (so its linearization is
approximate; with the other coefficients it is piecewise), the scale, WENO3 weights and wall weights of
`entropy-dissipation`, and all the coefficients of the `guermond-popov`
target and the convex limiter. `fourth-order-regularization` freezes nothing
and is piecewise. A dense linearization is applied
matrix-free, with the exact derivative, and preconditioned by the sparse
approximate linearization (`approximate_linearization()`, the
reconstruction's weights frozen at the iterate). On the shallow water
double vortex ($32^2$ cells) Newton's method takes 2 iterations per stage
at CFL 0.3 and 3 at CFL 1; `jacobian: picard`, which iterates with the
sparse approximate linearization alone, takes 7 and 10 but needs no
matrix-free products and is about 1.3 to 1.5 times faster in this case
(`timestepping: {method: sdirk2, sdirk2: {jacobian: picard}, cfl: 1.0}`; the
test `Implicit.ShallowWaterStagesConvergeWithThePicardIteration` runs it on
$16^2$ cells against `ssprk3` with small steps).

| Method | Stages | Order | Notes |
|---|---|---|---|
| `implicit-midpoint` | 1 | 2 | A-stable, symplectic; keeps quadratic invariants |
| `crank-nicolson` | 2 | 2 | trapezoidal rule, A-stable; first stage explicit |
| `sdirk2` | 2 | 2 | $\gamma = 1 - 1/\sqrt 2$, L-stable |
| `sdirk3` | 2 | 3 | Crouzeix, $\gamma = 1/2 + \sqrt 3/6$, A-stable |

```yaml
timestepping:
  method: sdirk2
  sdirk2: {rtol: 1.0e-10, atol: 1.0e-12, max_iterations: 100, jacobian: newton}   # the defaults
  cfl: 2.0
  final_time: 1.0
petsc:
  options: "-time_ksp_type gmres -time_pc_type ilu"              # the stage solver, prefix time_
```

Stage $i$ solves $Y_i - h F(t_i, Y_i) = R_i$ with $h = a_{ii} \Delta t$ and
$R_i = x^n + \Delta t \sum_{j<i} a_{ij} K_j$, then sets $K_i = (Y_i - R_i)/h$.
The stage equations go through DecLib++'s linear and nonlinear problems
(options prefix `time_`), with the model's tendency as a
`declib::NonlinearOperator` on the state and the matrix $I - hJ$ assembled
from the model's linearization $J$:

- a linear model (`centered` or `upwind` transport) solves
  $(I - hJ) Y_i = R_i$ as a `LinearProblem`, one Krylov solve per stage,
  and reuses the matrix and its preconditioner while $h$ is unchanged;
- Maxwell's equations without metric brackets are one solve for the electric field (below);
- otherwise a `NonlinearProblem` with $\sigma = 1$, $\tau = -h$ is solved by
  Newton's method: with the assembled matrix for an exact linearization
  (matrix-free, preconditioned by the sparse approximate linearization,
  when it is dense),
  and for an approximate one (WENO transport, a face bound: the
  reconstruction frozen at the iterate) by Jacobian-free Newton–Krylov
  with the assembled matrix as the preconditioner; `jacobian: picard`
  iterates with the assembled matrix itself (a Picard iteration, more
  iterations but no extra residual evaluations per Krylov step). A model
  whose tendency is affine (advection with inflow data) is not linear, so
  it runs Newton's method, which converges in one iteration with an exact
  linearization.

Every example model has a linearization: shallow water, compressible
Euler with any equation of state, Gibbs–Duhem face means, open faces,
`entropy-dissipation` and `viscous-regularization`. It is approximate
where a node is frozen (limiters, viscosities, the upwind-biased blend of
`expanding_faces`, the epsilon of bounded mixing ratios). On Euler with
the viscous regularization (`lax-liu-1`, 16×16, CFL 0.5, `sdirk2`)
Jacobian-free Newton–Krylov takes 5 or 6 iterations per step of two
stages with the entropy viscosity, and the Picard iteration 13 to 30;
with a `constant` viscosity the linearization is the piecewise-exact
Jacobian and Newton's method takes 2 iterations per stage
(`Implicit.EulerWithConstantViscosityTakesExactNewtonSteps`). The first matrix is assembled
at the state the run starts from, since these linearizations are not
defined at the zero state.

The defaults are monolithic AIJ matrices (`-time_declib_mat_type` chooses
another type), GMRES with ILU (block Jacobi in parallel) for one state
component and DecLib++'s field split by component for several, Krylov
tolerances $10^{-12}$ relative and $10^{-14}$ absolute; `rtol`, `atol` and
`max_iterations` are the Newton tolerances. A stage that does not converge
stops the run with the solver's reasons. The statistics add
`nonlinear_iterations` and `linear_iterations`, summed over the stages of
the last step. Other models fail when the run is built with a message that
names the components without an expression graph.

**Maxwell's equations.** Without metric brackets a stage of the `maxwell` model is the system

$$(M_\varepsilon + h^2 C^T M_\mu C + h K)\, \mathsf E = R_D + h\, C^T M_\mu R_B$$

for the edge values of $\mathsf E$ alone, with $C$ the curl, $M_\varepsilon$ and $M_\mu$ the mass matrices of the two
Hodge stars and $K$ the admittance of the open faces. $B$ and $D$ follow from their own equations, so
$\mathrm{div}\, B$ and the charge stay at round-off. Every star, wall, open face and `current` forcing is allowed, and
no step needs the $\mathsf E$ of a $D$, which is a solve of its own for many stars. Conjugate gradients solve the system
(GMRES for $D$ where the star has `sparse_side: dual`) to a relative tolerance of $10^{-12}$. The preconditioner is the
same system with the diagonal star, or with Whitney forms on skewed meshes: one cycle of hypre's AMS method for the
curl-curl operator (Hiptmair and Xu 2007; Kolev and Vassilevski 2009) at large steps, and the diagonal at small ones,
where that is cheaper. The iterations then depend neither on the grid nor on the step: on a stretched box with walls and
a contrast of 10 in $\varepsilon$ a stage takes 13 to 15 with the diagonal star and 23 or 24 with collocation of order
4, on $10^3$ and $20^3$ cells at 50 times the explicit step and on $10^3$ cells at 1000 times. Options: `-time_ksp_*`
for the solver, `-time_space_pc_*` for the preconditioner.

`implicit-midpoint` conserves the energy, and it takes a fifth of the time of `energy-conserving` with one stage for the
same numbers (collocation 4, $24^3$ cells, CFL 2). Explicit methods stay cheaper where the waves have to be resolved;
implicit steps pay where small cells or a fast medium limit the step and the waves there do not matter. Example:
`configs/maxwell/cavity-implicit.yaml`.

Measured temporal orders (tests in `tests/test_implicit.cpp`): $y' = -y^3$
gives 2.00 for the three second-order methods and 2.99 for `sdirk3`; centered
advection of a Gaussian on 64 cells (CFL 0.8 against 0.4, compared with a
fine RK4 solution of the same semi-discretization) gives 1.99, 1.99, 2.00 and
2.86. On centered advection `implicit-midpoint` and `crank-nicolson` keep the
$\ell^2$ norm to the solver tolerance at any step; with upwind transport
every method is contractive at CFL 4. Mass is conserved to the solver
tolerance (about $10^{-12}$ relative), not to round-off.

For transport alone implicit steps cost more than explicit ones of the same
accuracy. On the 2D Gaussian of `configs/tracer-advection/tracer-2d-implicit.yaml`
(32², WENO5, $t = 1$), `sdirk2` at CFL 2 takes about 4 Newton and 28 GMRES
iterations per stage and ends with an $\ell^2$ error of 0.27, where `ssprk3`
blows up and `ssprk104` has 0.07; at CFL 1, `sdirk2` has 0.11 and `ssprk3`
0.09. The implicit methods are for stiff terms such as diffusion.

## Split methods

`split` advances the terms of a metriplectic model in groups, each with its
own method and number of substeps. The terms are `model` (all the brackets),
each forcing, named by its type, and each metric bracket that a group names by
its type, which `model` then leaves out; every term belongs to exactly one
group.

```yaml
timestepping:
  method: split
  split:
    scheme: lie               # lie (first order) | strang (second order, symmetric)
    groups:
      - {terms: [model], method: ssprk3, subcycles: 2}
      - {terms: [phase-change], method: saturation-adjustment}
  dt: 400.0
```

`lie` advances the groups in order, each over $\Delta t$. `strang` advances
groups $1, \dots, m-1$ over $\Delta t/2$, the last over $\Delta t$, then
$m-1, \dots, 1$ over $\Delta t/2$ (measured order 2.08 on the moist double
vortex with RK4 in both groups). A group's method takes its options from a
block of its own name inside the group, and `subcycles` (default 1) divides
its interval into equal substeps. A group with only `model` may use any
integrator, including the energy-conserving and staggered ones. The staggered ones need every metric bracket in
another group. `energy-conserving` also takes a group of metric brackets alone. Splits do
not nest. Statistics are those of each group's method, prefixed with
`group<i>_`.

`saturation-adjustment` is a method for a group whose only term is the metric
bracket `phase-change` of moist shallow water
([Models](models.md#moist-shallow-water)). It takes one backward Euler step of
length $\Delta t$ of the phase changes in each cell, the reactions one after the
other, by `iterations` (4) Newton iterations in its block. (With a `step_limiter` the bracket can also stay in the unsplit
step of `energy-conserving`, for any `tau`.) Energy and water are
conserved to round-off and the entropy does not fall, for any step. With
`tau: 0` the step ends at saturation, or in dry air where the condensed water
does not suffice; one iteration is then the published update of Zerroukat and
Allen with the energy-conserving heating, and leaves
$q_v - q_{sat}$ of second order in the supersaturation.

`exact-ohmic` is a method for a group whose only term is `dissipative-em` with `conductivity` alone
([Models](models.md)). The charge flux decays as $D \to e^{-\sigma\Delta t/\varepsilon} D$, and the energy that the field
loses on an edge heats its two ends in equal parts. The energy is conserved to round-off for any step.
It needs an `internal_energy`, `coefficients: hat`, the energy's own Hodge star in the bracket and, with a star that is not
diagonal, constant `epsilon` and `conductivity`. A lossy wave with explicit steps for the Maxwell part:

```yaml
timestepping:
  method: split
  split:
    scheme: strang
    groups:
      - {terms: [dissipative-em], method: exact-ohmic}
      - {terms: [model], method: stormer-verlet}
  cfl: 0.5
```

The split is second order, also with a fourth-order method for the waves. A split starts each step of `leapfrog-me4` anew, which lowers its
limit on $\omega\Delta t$ from 5.69 to 3.23 and lets it damp the fastest waves; `stormer-verlet` keeps its limit of 2. In a good conductor, $\sigma\Delta t/\varepsilon \gg 1$,
it is stable but wrong: the electric field is gone after each step, so the magnetic field no longer diffuses. Resolve
$\sigma\Delta t/\varepsilon$, or use `leapfrog-ohmic` there.

`leapfrog-ohmic` is Störmer–Verlet for `maxwell` with `dissipative-em` in one group. Its step of $D$ solves
the conduction together with the curl of $\mathsf H$, so $B$ diffuses in a good conductor
([Theory](../theory/time-integration.md#conduction-in-the-step-of-d)). The waves are explicit, and the step is stable for $\omega\Delta t < 2$ whatever
the losses are, and second order.

```yaml
timestepping:
  method: leapfrog-ohmic
  leapfrog-ohmic: {conduction: midpoint}   # or exact
  cfl: 0.5
```

- `conduction: midpoint` (default) takes $D$ at the mean of its two ends in the current, the semi-implicit Yee step. It conserves the energy with
  the magnetic part $\langle B^{n+1/2}, B^{n-1/2}\rangle$, the statistic `shadow_energy`, to round-off. Where
  $\sigma\Delta t/\varepsilon > 2$, a field that starts far from $\mathsf E = d\mathsf H/\sigma$ oscillates in sign while it decays.
- `conduction: exact` solves the conduction exactly at a frozen $\mathsf H$. The field never oscillates, but in good conductors $B$ diffuses with an error
  of first order in $\Delta t$.
- With `midpoint` a star that is not diagonal also takes an `epsilon` or `conductivity` that varies in space, by
  one more solve per step. The bracket uses the energy's own Hodge star and `coefficients: hat`.
- The other losses are implicit too, and `shadow_energy` stays at round-off with them
  ([Theory](../theory/time-integration.md#the-other-losses)). `magnetization_relaxation` joins the step of $D$ and makes it
  a solve for $\mathsf E$ with the curl-curl operator. `polarization_relaxation` is a loss of $B$: then $D$ takes the half steps and $B$ the whole one,
  with the same kind of solve, and it does not go with the losses of $D$ or with open boundaries. Both need `midpoint`. `heat_conduction` is a step of the temperatures with
  the heat of the losses as its source, by `sdirk2`, and goes with each of them; it takes `heat_walls` too. `hall_conductivity` joins the step of $D$ too; its matrix is skew, so GMRES takes the place of
  conjugate gradients, with more iterations the larger $\sigma_H\Delta t/\varepsilon$ is. There is no `thermoelectric` coefficient.
  PETSc options of the solves: prefixes `electric_step_`, `magnetic_step_` and `heat_step_`, with `space_` after them for the preconditioners.
- Forcings that depend on the time alone, such as `current`, may join.
- With [open boundaries](models.md#maxwell-open-boundaries) the step of $D$ also solves the waves that leave, at the mean of its two ends, and takes the
  waves that enter at the middle of the step. It then needs no metric bracket. A star that is not diagonal costs one more solve per step, and takes
  `conduction: midpoint` only. `shadow_energy` falls by what leaves.

Examples: `configs/maxwell/conducting-slab.yaml`, `configs/maxwell/open-dipole.yaml` and, with three losses, `configs/maxwell/lossy-cavity.yaml`.

## Staggered methods

Models whose variables split into two groups, each driven only by the other
($x_0' = f_0(x_1)$, $x_1' = f_1(x_0)$), can use staggered (Yee-type) methods.
A *kick* advances group 0 with $f_0$ and a *drift* advances group 1 with
$f_1$. For Maxwell group 0 is $B$ and group 1 is $D$. A metriplectic model
has this structure when it has one Poisson bracket that declares two groups,
no metric brackets, a Hamiltonian separable between the groups, and only
forcings whose tendency on the two groups depends on time alone (such as
`current`), and no open boundaries; other models get a configuration error naming what is missing. Every method keeps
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
| `leapfrog-me4` | none | 4 | 6 | 5.69 (60 % of it for accuracy) |

$\omega$ is the largest frequency of the semi-discrete system; on the Yee
grid with spacing $h$ and light speed $c$ in 3D it is $2c\sqrt 3/h$, so with
`cfl` (relative to $c$) Störmer–Verlet is stable for `cfl` below
$1/\sqrt 3$. The limits are those of the harmonic oscillator
($|{\rm trace}| < 2$ of the one-step matrix). For a fair comparison divide the
limit by the evaluations per step: Störmer–Verlet is the most efficient
per evaluation, and among the fourth-order methods `yoshida4`,
`blanes-moan-prk4` and `suzuki4` all give about 0.26 per evaluation.

Which one to take for Maxwell (measured in the Maxwell study, `reports/maxwell-study/`): `stormer-verlet` with the second-order stars,
whose error in space its own error partly cancels. With the stars of order 4 and 6 take `leapfrog-me4`: at 60 % of
its stability limit its error is about a tenth of that of the star, for less than half of the work of `blanes-moan-prk4`. Take
`blanes-moan-prk4` when the error in time must be much smaller than that, or when `energy` may not oscillate
(over 10,000 steps near the limit by 2 % with `leapfrog-me4` and by 6e-8 with `blanes-moan-prk4`; neither drifts).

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

**Forcings.** A forcing that depends only on time (`current`) joins the
substeps: an update that moves a group over an interval of length $h$
completes itself with the forcing's tendency at the interval's midpoint
times $h$ (Yee's $J^{n+1/2}$), and the forcing advances its accumulators in
the same substep. The Blanes–Moan splittings are not compositions and take the forcing at the other
group's time instead, which keeps their order. Each group keeps its own clock, so this holds for
Störmer–Verlet with half steps on either group, for Yee's offset group and
for every substep of a composition. Yee and Störmer–Verlet stay second
order and the compositions and splittings keep their order (checked with `yoshida4`,
`blanes-moan-prk4` and `blanes-moan-prk6` on a driven plane wave).

The fourth-order modified-equation methods (`yee: {order: 4}`,
`stormer-verlet: {order: 4}`, `leapfrog-me4`) need more than the midpoint
value: with $x_u' = f_u x_v + r_u(t)$ the derivatives they take from the
equation pick up the forcing and its time derivatives,

$$
u' = f_u x_v + r_u,\qquad
u'' = f_u(f_v x_u + r_v) + r_u',\qquad
u''' = f_u(f_v u' + r_v') + r_u'' ,
$$

so the forcing provides $r$, $r'$ and $r''$ (for `current`, exact
derivatives of $g(t)$). An update over $[\tau - h/2, \tau + h/2]$ adds
$h\,(u' + h^2 u'''/24)$ at $\tau$, which is
$h\,[r_u + \tfrac{h^2}{24}(f_u f_v r_u + f_u r_v' + r_u'')]$ beyond the
autonomous update. The half steps (a fresh start, Störmer–Verlet's two
half steps and `leapfrog-me4`'s output) are the third-order Taylor series
$x_u \pm \tfrac{h}{2}u' + \tfrac{h^2}{8}u'' \pm \tfrac{h^3}{48}u'''$ with
these derivatives, forward from $t^n$ or backward from $t^{n+1}$; in the
backward one the $f_h f_f x_h$ part of $u''$ stays in Störmer–Verlet's
implicit $C$ and the forcing's part moves to the right side. The
accumulators take the same combination of $r, r', r''$ as the update (so
`charge_balance` stays at round-off) and integrate the work over each
interval by two-point Gauss with the group's cubic Taylor series.
Measured on the driven plane wave against RK4 with 800 steps ($8^3$ cells,
$t = 0.2$, 10 and 20 steps), all three give order 4.0 in the fields, and
`stormer-verlet` and `leapfrog-me4` order 4.0 in `energy_balance`; without
the $r'$ and $r''$ terms they drop to order 2. (Yee's `energy_balance`
mixes times, since its half-step group is $\Delta t/2$ ahead.)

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
    solver: newton          # newton (matrix-free Newton-Krylov, PETSc prefix ec_) | picard | sweeps (below)
    rtol: 1.0e-12
    atol: 1.0e-14
    max_iterations: 50
    forcings: none          # none (refuse forcings) | midpoint (advance them with the stages)
```

`quadrature_points: auto` needs polynomial functionals (Maxwell's is
quadratic); otherwise give a number. By default the method advances only the
brackets: for a model with forcings, put it in a `split` group of its own,
or set `forcings: midpoint`, which adds the forcings to every stage at the
stage state $Y_i$ and time $t + c_i\Delta t$ (for $s = 1$, the implicit
midpoint rule). The energy then changes by the forcing's work
$\Delta t\sum_i b_i\langle g_i, f(Y_i)\rangle$; for the `current` forcing,
whose tendency only touches $D$ while $E$ is linear in $D$, the averaged
gradient is $E$ at the midpoint, so with $s = 1$ the budget
$H + \sum W_J$ closes to the solver tolerance. `newton` solves the stacked stages $K - \Phi(K) = 0$ as a DecLib++
`NonlinearProblem` (the stage tendencies $\Phi$ as a
`declib::NonlinearOperator` with no linearization): Jacobian-free
Newton–Krylov with unpreconditioned GMRES; any `-ec_snes_*` or `-ec_ksp_*`
option changes it. The increment of its difference quotients is relative to the size of the unknown, so states in SI units
converge as [scaled ones](models.md#solver-iterations-with-scales) do in most cases; `-ec_mat_mffd_err 1.49e-8` gives PETSc's default. `picard` iterates the stage equations; it
contracts by about $\omega\Delta t/2$, so it needs smaller steps. The next
step's initial guess extrapolates the previous stage polynomial. Statistics
add `solver_iterations` and `solver_residual` of the last step.

Measured on the discrete plane wave as above: Gauss $s = 1, 2, 3$ give
orders 2.00, 4.00, 6.00; Lobatto $s = 2, 3$ give 2.00 and 4.00; `yoshida4`
composed with $s = 1$ gives 3.98. On a cavity in an inhomogeneous medium the
relative energy change stays below $10^{-12}$ over 100 steps at CFL 0.5.

### Sweeps that keep the energy and the bounds

`solver: sweeps` is an iteration for the average vector field step
(`stages: 1`, Gauss node) that keeps bounds and energy after every sweep. It
runs `compressible-euler`, whose energy is a sum of cell energies with an entropy
variable (below), and [shallow water](#shallow-water-bounded-steps).

For `compressible-euler` the state stays $(\rho, m, s)$. Each sweep applies the brackets at the
midpoint of the previous iterate with the averaged gradient, as `picard`
does, and then takes the entropy of every cell from that cell's energy
balance, a scalar equation solved with values of the energy. Every sweep
conserves mass and energy to round-off, converged or not, and a
`viscous-regularization` bracket with `target: guermond-popov` and
`convex_limiter: true` limits inside the step, so that every sweep keeps
$\rho > 0$ and the specific entropy above its local minimum
({ref}`theory <bounded-energy-conserving-step>`).

```yaml
timestepping:
  method: energy-conserving
  cfl: 0.3
  energy-conserving:
    solver: sweeps
    sweeps: 3               # converged (default) | a number of sweeps
    anderson: 0             # depth of the Anderson acceleration of the sweeps (0: none; 0 to 10)
    quadrature_points: 5    # an equation of state is not polynomial: give a number
    rtol: 1.0e-10           # sweeps: converged only (these are the defaults with solver: sweeps)
    atol: 1.0e-14
    max_iterations: 50
    close_energy: velocity  # shallow water only: velocity | none
```

With `sweeps: converged` the iteration stops when the change of an iterate
is below `rtol` times the size of the state plus `atol`; the entropy of a
cell counts with the precision its energy gives it (`rtol` times the terms
of the cell's energy balance over its temperature), since in cold fast gas
the entropy is known no better. A step that does not get there in
`max_iterations` sweeps is accepted, because it conserves and keeps the
bounds all the same, and is counted in the statistic `solver_unconverged`.
With a number, every step takes that many sweeps: one sweep is the
forward-Euler step of the conservative scheme, two or more are second-order
accurate.

`anderson: m` accelerates the converged iteration: the input of a sweep is
extrapolated from the last $m + 1$ sweeps (a least-squares problem of size
$m$, with whole-state vector operations only) instead of being the last
output. The first three sweeps run plain. An extrapolated input outside
the domain of the model, or well outside the bounds of the step, is
replaced by the last output (counted in the statistic `solver_fallbacks`),
and the step always ends with the output of a sweep, so conservation and
the bounds are those of the plain sweeps. The sweeps and the Picard
iteration (`solver: picard`) are fixed-point problems $K = g(K)$ solved by
DecLib++'s `NonlinearSolver` with its safeguarded Anderson iteration
(options prefix `ec_`, so `-ec_snes_monitor` prints the residuals). The converged states of the two
iterations differ where the limiter acts, since its factors depend on the
path of the iteration.

The bounds need the step of the low-order scheme,
$\Delta t\sum_f 2|f|W_f \le |{\rm cell}|$ (a CFL number of $1/2$ in one
dimension). `cfl` alone fixes $\Delta t$ from the initial state, so either
leave room for wave speeds that grow or set `adaptive: true`
([Configuration](configuration.md)). For longer steps give the limiter
substeps for its low-order update, `low_order_substeps` in the
`viscous-regularization` block
([Models](models.md#viscous-regularization)):
the bounds then hold for the step the substeps cover, over a
correspondingly wider neighbourhood. Three sweeps are themselves stable up
to a CFL number of about 1 ({ref}`theory <ec-steps-above-the-limit>`), so
the practical setting is three sweeps at `cfl: 0.8` with `adaptive: true`
and a few substeps:

```yaml
model:
  metric_brackets:
    - type: viscous-regularization
      stress: full
      target: guermond-popov
      convex_limiter: true
      low_order_substeps: 4
      coefficient: {type: wavespeed, limiter: second-difference}
timestepping:
  method: energy-conserving
  energy-conserving: {solver: sweeps, sweeps: 3, quadrature_points: 5}
  cfl: 0.8
  adaptive: true
  final_time: 0.012
```

`configs/compressible-euler/riemann-toro-3-energy-conserving.yaml` is Toro's
third problem (pressure ratio $10^5$), which no explicit method in
$(\rho, m, s)$ runs. Measured on the 38 one-dimensional Riemann problems
at 200 cells and `cfl: 0.3` with the scheme of that file: `ssprk3` fails on
15 of them in the first steps; `solver: sweeps` runs all 38, converged and
with three sweeps. On the 23 problems that `ssprk3` runs, the density
errors of three sweeps lie between 15% below and 9% above those of
`ssprk3` (within 2% on 10 of them), and those of the converged iteration within
1.7% of three sweeps. Three sweeps cost about as much as `ssprk3`; the
converged iteration takes 5 to 18 sweeps per step on average (32 on
LeBlanc's tube). On the stationary shocks 10 to 17% of the steps, and on
LeBlanc's tube 6%, end unconverged at 50 sweeps. Without boundary fluxes
the relative energy change is at round-off ($3\cdot 10^{-15}$ on Sod's
tube over 158 steps), and so is that of the momentum on a periodic domain.
With `expanding_faces` in the Lie–Poisson bracket three sweeps run all 38
problems too, but the bounds are not proved on the cells of expanding faces
(`low_order_violations` is nonzero on 25 problems), and the converged
iteration fails on the contact of density ratio $10^4$.

With `anderson: 3` the converged iteration runs the same 38 problems in
fewer sweeps on every one: between 0.50 (LeBlanc's tube, 16 sweeps per step
in place of 32) and 0.98 times those of the plain sweeps, 0.86 in the
median. The steps that end unconverged drop from 1426 to 835 of 30697: none
is left on LeBlanc's tube, and 6 to 12% of the steps on the stationary
shocks. One extrapolated input in all these runs was replaced (on
LeBlanc's tube). The density errors are within 0.8% of those of the plain
sweeps, within 0.5% on 36 problems.

Three sweeps with `adaptive: true`, 200 cells: at `cfl: 0.8` with
`low_order_substeps: 8` (two substeps in nearly every step) all 38 problems
run in 2.7 times fewer steps than at `cfl: 0.3`, with density errors
between 7.5% below and 7.5% above those at `cfl: 0.3` (1.5% above in the
median). Without substeps the same runs complete too, since in one
dimension the single local Lax–Friedrichs step keeps the density and the
energy positive up to a CFL number of 1, but without a proved entropy
bound: the errors then lie between 6.7% below and 12.5% above, and
`low_order_violations` counts more cells (31 in place of none on the
Woodward–Colella blast waves, 6 in place of 1 on LeBlanc's tube).
`configs/compressible-euler/riemann-toro-3-energy-conserving-large-step.yaml`
is Toro's third problem this way: 317 steps at 400 cells in place of the
599 of `riemann-toro-3-energy-conserving.yaml`, with a density error of
0.138 in place of 0.139.

(shallow-water-bounded-steps)=
### Shallow water steps that keep the energy and the bounds

For `thermal-shallow-water` and `moist-thermal-shallow-water`, in curl form or Lie–Poisson form,
`solver: sweeps` works together with the key `step_limiter` of the bracket
({ref}`theory <bounded-shallow-water-step>`):

```yaml
model:
  poisson_brackets:
    - type: curl-form                                  # or lie-poisson, with its own transport block
      transport: {depth: weno5, buoyancy: weno5, tracers: weno5}
      step_limiter:
        default: {bounds: positive}                    # positive | local | global | none
        per_variable: {S: {bounds: local}, q: {bounds: global, lower: 0.0, upper: 1.0}}
        sums:                                          # none by default
          total_water: {of: [Qv, Qc, Qr], bounds: local}   # or with weights, of: {Qv: 1.0, Qc: 1.0, Qr: 1.0}
        equilibrium: cap                               # cap (default) | none
timestepping:
  method: energy-conserving
  cfl: 0.6
  energy-conserving: {solver: sweeps, sweeps: 3}       # lie-poisson: also quadrature_points: 3 or more
```

- **Bounds.** The limiter acts on the ratios $a/h$ of the buoyancy, the water and the tracers.
  `positive` keeps $a \ge 0$; `local` keeps $a/h$ between its smallest and largest value at the start of
  the step in the cell and its face neighbours; `global` keeps it between `lower` and `upper`, or without
  them between the extremes of the initial state. The bounds hold after every step for any number of
  sweeps. Where the flow takes more than the mass of a cell out of it in a step (`max_outflow_number`
  above 1), the low-order part is split into as many substeps as the bounds need. With four or more
  sweeps those of `S` hold up to the flux through the faces whose flow turns after the third sweep.
- **Sums.** Each density has a limiter of its own, so vapour, cloud and rain can stay in their ranges while their sum
  leaves its own, most of all at the edge of a cloud. An entry of `sums` gives a weighted sum of densities `bounds`
  (`positive`, `local` or `global`, as above) as well, and the bounds of its members, the water and the energy stay as exact as before. The bounds are
  those of the transport: phase changes leave the total water of a cell alone, the diffusion of vapour may change it. A density can be
  in one sum only, `S` in none, and every member needs bounds. Sharp overlapping discs of cloud and rain in uniform total water
  had errors 6 to 11% larger with a sum than without after one turn through the box, overlapping bands up to 2% larger or smaller
  ([report](../verification/generated/tswe-bounded-total-water.md)). The statistics `min_ratio_<name>`, `max_ratio_<name>` and
  `mean_limiter_theta_<name>` show the sum.
- **Energy.** The limiter does not change the energy, so the converged step conserves it to the solver
  tolerance. After a fixed number of sweeps, at least three, or if the iteration does not converge, one
  factor on the velocity (on the momentum in Lie–Poisson form) makes the energy exact
  (`close_energy: velocity`; the statistic `energy_closure` is the factor less 1). With open boundaries the energy changes by the work at the faces in the last sweep. It changes no density,
  but it scales the vorticity too. To keep the circulation exactly, use `sweeps: converged`.
- **Water.** With bounds that keep vapour, cloud and rain non-negative, [diffusion](#moist-diffusion) and
  [phase changes](#moist-shallow-water) take no more water out of a cell than the transport leaves there, and no more
  heat than makes `S` vanish. The bounds of `S` other than 0 are those of the transport: latent heat and conduction may
  take $S/h$ out of its local range.
- **Equilibrium.** With `equilibrium: cap` a phase change stops at saturation, and an exchange of heat or vapour
  between two cells at $1/(2n)$ of the way to equal values ($n$ dimensions). So a step may be longer than
  the condensation time: with `tau: 60` and a step of 847 s, `double-vortex-bounded-curl-form.yaml` on $32^2$
  cells ends with
  3.806e12 of cloud after 12 hours (3.802e12 with small steps) and with a rising entropy; with `equilibrium:
  none` it ends with
  1.166e13 and a falling one. The statistics `max_reaction_number` (the step over the time of the reaction) and
  `max_diffusion_number` ($D\Delta t/\ell^2$) show how stiff the sources are, `capped_cells` and `capped_edges`
  where they stopped. Results there
  are robust, not accurate in time: the cap takes the place of a rate that the step does not resolve. `tau: 0` ends every sweep at saturation.
  The converged step takes as many sweeps for fast phase changes as for slow ones
  ([report](../verification/generated/tswe-bounded-stiff.md), `tau` from an hour to 0 with every kind of step). Two things can keep it from its tolerance, and three sweeps are
  the better choice then: diffusion with a `max_diffusion_number` above 1 (`anderson: 5` settles at 5, the plain
  iteration does not), and `equilibrium: none` with a reaction number above 2. A `coupling` of the `reactions` to each other, of any
  sign and at any `tau`, settles like uncoupled ones, and so do the cross effects of `moist-diffusion` (up to a `max_diffusion_number` of 0.5 at least).
  A `coupling` of phase changes to the flow (its times `condensation` and `rain_evaporation`) settles too, in 12 to 30 sweeps as a rule and up to 70 in single steps, with
  `tau` down to a thousandth of the step and flow times up to 8 steps. One of 2352 steps tested did not: it went back and forth between two states up to 1e-6 apart in the mixing ratios. With much longer flow times
  (25 steps) the pressure of the phase changes exceeds that of the fluid and drives a violent flow, which needs a shorter step.
- **Rain.** `rain-formation` is part of the bounded step too (with `forcings: midpoint` in the `energy-conserving` block). It takes no more
  cloud than the transport leaves, and with `equilibrium: cap` it stops at its threshold. Its converged step settles for rates up to
  $2/\Delta t$, more slowly near that. It can still be a group of its own of a `split` step. Other forcings are added without a limit.
- `step_limiter` needs `energy-conserving` with `solver: sweeps` or a strong stability preserving Runge–Kutta method
  ({ref}`below <shallow-water-ssp-steps>`); every other integrator refuses it.

The step is second order in time in both forms, with three, four or converged sweeps
([report](../verification/generated/tswe-bounded-temporal.md)), and stays so with diffusion and phase changes that the step resolves. Where phase changes are faster than
the step the water is first order ([report](../verification/generated/tswe-bounded-sources-temporal.md)). A sharp disc of buoyancy and a square of
tracer carried once through the box (453 steps, $64^2$ cells, WENO5, `local` bounds; the exact ranges are 0
to 0.7303 and 9.806 to 11.767; [report](../verification/generated/tswe-bounded-patch.md)):

| Step | Relative change of the energy | Range of $q/h$ | Range of $S/h$ |
|---|---|---|---|
| `curl-form`, three sweeps | 1e-14 | 0 to 0.7303 | 9.806 to 11.767 |
| the same without limiter | 2e-14 | -6e-5 to 0.7303 | 9.796 to 11.782 |
| `lie-poisson`, three sweeps | 4e-14 | 0 to 0.7303 | 9.806 to 11.767 |
| `lie-poisson`, converged, without limiter | 2e-14 | -1e-2 to 0.7505 | 9.763 to 11.827 |
| `curl-form`, `scheme: lie` with `mixing_ratios`, `ssprk3` | 2e-7 | not recorded | not recorded |

The errors are those of the unlimited step. Three sweeps with the limiter take 2.5 times as long as
`ssprk3` without one; without the limiter they take 1.3 times as long. The converged step at `rtol: 1e-10`
takes about 20 sweeps, or 15 with `anderson: 5`. The plain iteration contracts by $\omega\Delta t/2$ with
$\omega$ the fastest frequency on the grid, so it converges for $\omega\Delta t < 2$; three sweeps are
stable up to the same limit.

(shallow-water-ssp-steps)=
**Explicit steps.** The same limiter works in `euler` and the `ssprk` methods, unsplit with diffusion and phase changes:

```yaml
timestepping:
  method: ssprk3            # euler, ssprk2, ssprk3, ssprk43, ssprk104, ssprk32 ... ssprk253
  cfl: 0.6
  ssprk3: {close_energy: velocity}   # none (default) | velocity
```

Every stage is a mean of limited Euler steps, so it keeps `positive` and `global` bounds, in one step of any length that the flow
allows. `local` bounds hold per stage: after a step a ratio is between the extremes of the cells as many faces away as there are stages. The
caps of the sources work per stage too, `tau: 0` included. `max_outflow_number` is that of the last Euler step, $\Delta t/C$ long for a method with
SSP coefficient $C$; above 1 the donor-cell part takes substeps, as before. The waves have a stability limit of their own, which is
usually the shorter one. Where nothing is limited the step is that of the method without a limiter, at its order; where a limit or a cap is
active the order can fall, to about 2 for `ssprk3` with a few capped cells.

An explicit step changes the energy by its time error. `close_energy: velocity` takes that away with one factor on the
velocity, as after a fixed number of sweeps, and adds the work of the forcings. It keeps the order and all bounds, and it works without a
`step_limiter` as well. It needs a shallow water model without open boundaries. The statistic `energy_closure` is the factor less 1.

`double-vortex-bounded-curl-form.yaml` on $32^2$ cells for 12 hours, with `rain_evaporation` six times slower than `tau`, takes 51 steps of 847 s, or 17 with
`ssprk104` at `cfl: 1.8`. The entropy rises in every step and no water is negative:

| Step | Cloud, `tau: 1200` | `tau: 60` | `tau: 0` | Relative change of the energy |
|---|---|---|---|---|
| `energy-conserving`, three sweeps | 3.8125e12 | 3.8056e12 | 3.8051e12 | 2e-16 |
| `ssprk3` | 3.8120e12 | 3.8057e12 | 3.8044e12 | 2e-6 |
| `ssprk3`, `close_energy: velocity` | 3.8120e12 | 3.8057e12 | 3.8043e12 | 2e-16 |
| `ssprk43` | 3.8120e12 | 3.8048e12 | 3.8043e12 | 9e-7 |
| `ssprk104` | 3.8121e12 | 3.8052e12 | 3.8043e12 | 4e-7 |

`double-vortex-bounded-curl-form.yaml` carries a patch of cloudy air through dry surroundings
([report](../verification/generated/tswe-bounded-moist.md)): no negative water in any step, water and
energy with its latent part at round-off, and an entropy that never falls, with explicit steps and with rain formation inside the step too. So do a
flow over a mountain, Galewsky jets and geostrophic adjustment ([report](../verification/generated/tswe-bounded-problems.md)), except
that upwind transport may lower the entropy a little where few phase changes happen (4e-10 of its value in one step of the jet in a channel).

**Cost.** The same patch on $64^2$ cells, 8400 s of flow, with diffusion and phase changes, on one core of a cloud machine:

| Step | Steps | Seconds |
|---|---|---|
| `ssprk3` without limiter | 20 | 2.6 |
| three sweeps without bounds | 20 | 3.1 |
| `ssprk43`, bounded, `cfl: 1.0` | 12 | 4.1 |
| `ssprk3`, bounded | 20 | 5.1 |
| three sweeps, bounded | 20 | 5.5 |
| three sweeps and phase changes in a `split` step (Strang, two subcycles) | 20 | 10.7 |
| converged, bounded, `anderson: 5`, `rtol: 1e-12` | 20 | 33 |

(derivatives-of-steps)=
## Derivatives of steps

From C++, the steps of a metriplectic model have a tangent and an adjoint in the state, with everything that happens in them:
limiters, sources, forcings and the energy closure.

```cpp
gemina::StepTape tape;                 // gemina/system/step_tape.hpp
tape.start(x);
integrator.record(&tape);
for (int n = 0; n < steps; ++n) integrator.step(system, x, n * dt, dt);   // the same x as without the tape
integrator.record(nullptr);
gemina::State dx = tape.tangent(v);    // d x_n / d x_0 applied to v
gemina::State g = tape.adjoint(w);     // its transpose applied to the covector w
```

- The explicit Runge–Kutta methods and `energy-conserving` with `solver: sweeps` (without `anderson`) record their steps; the other
  integrators refuse. Models with open boundaries, forcings that depend on time and components without an expression graph are refused as well.
- Limiters and upwind sides give the derivative of the branch that they took. The step size and the coefficients of the model are constants.
- The tape keeps every step, so it is for short runs. Moist shallow water in curl form with a limiter, diffusion and phase changes on $64^2$ cells:
  4.6 MB for a step of `ssprk3` and 11 MB for one of three sweeps, 20 and 48 times the state. Recording adds 3 to 13% to a step, a tangent or
  an adjoint takes 3 to 5 times as long as a step.
