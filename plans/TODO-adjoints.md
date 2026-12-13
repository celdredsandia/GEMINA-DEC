# Plan: adjoints, tangent linear models and Hessian-vector products of the time stepping

This file is a plan, not documentation. It describes how GEMINA-DEC gets
discrete adjoints, tangent linear models and Hessian-vector products of a
whole run, following Zhang, Constantinescu and Smith, "PETSc TSAdjoint: a
discrete adjoint ODE solver for first-order and second-order sensitivity
analysis" (OSTI 1885149, arXiv:1912.07696), called "the report" below. The
derivatives of the spatial operators come from DecLib++, whose side is
planned in `plans/TODO-differentiable-operators.md` of that repository
("the DecLib++ plan"); this plan covers the models, the integrators, the
trajectory, the cost functionals and the driver.

PDE-constrained optimization is the piece of work after this one. It has
its own plan (pull request 41, `TODO-pde-constrained-optimization.md`); section I names the
seam it uses. Section K holds the open questions, each with a
recommendation. When the work is done this file stays in `plans/` and
`TODO.md` keeps what remains.

**Revised 2026-12-13**, for two reasons. The DecLib++ plan was reviewed and
decided: derivatives are graph transformations, piecewise-smooth schemes
give the derivative of their active branch, boundary data and essential
data are differentiable inputs, and solvers are not differentiated (a
model with a nested solve introduces an auxiliary variable and is written
as a larger coupled system; an integrator poses its own linearized and
transposed stage solves). And GEMINA-DEC's models have moved to expression
graphs since the first version, which was the largest step of this plan's
section C. Sections B, C, D, F and J are refit to both; the questions of
section K that these settle are marked.

Contents

- A. The method
- B. What exists now, and what that means for differentiation
- C. Differentiating the model
- D. Differentiating the integrators
- E. The trajectory
- F. Cost functionals and controls
- G. Driver and configuration
- H. Tests and verification
- I. The seam for optimization
- J. Order of work
- K. Open questions, with recommendations

---

## A. The method

The report differentiates the time-stepping algorithm itself, so the
derivatives are those of the numbers the code computes, to round-off. With
the step map `x_{n+1} = N_n(x_n, p)`, controls `eta` (the initial state)
and `p` (parameters), and the cost

    J(eta, p) = psi(x_N, p) + sum_n w_n r(t_n, x_n, p),

- **Tangent linear model** (forward): `xdot_{n+1} = N_x xdot_n + N_p pdot`,
  `Jdot = psi_x xdot_N + psi_p pdot + sum_n w_n (r_x xdot_n + r_p pdot)`.
  One run per direction.
- **Adjoint** (backward): `lambda_N = psi_x^T + w_N r_x^T`,
  `lambda_n = N_x^T lambda_{n+1} + w_n r_x^T`,
  `mu_n = mu_{n+1} + N_p^T lambda_{n+1} + w_n r_p^T`; then
  `dJ/d eta = lambda_0` and `dJ/dp = mu_0 + psi_p^T`. One run for the
  whole gradient.
- **Second-order adjoint** (forward over reverse): along a direction
  `(v_eta, v_p)` with its tangent `xdot_n`,
  `lambdadot_n = N_x^T lambdadot_{n+1} + (N_xx[xdot_n] + N_xp[v_p])^T lambda_{n+1} + w_n (r_xx xdot_n + r_xp v_p)`
  and likewise for `mudot`; `lambdadot_0` and `mudot_0` are the
  Hessian-vector product. About four runs' worth of work, whatever the
  number of controls.

These are the report's equations 2.4–2.11; its sections 2.3 and 2.4 treat
parameters and integral costs by augmenting the state, and derive the
formulas for the theta method. The report implements each `TS` method's
adjoint by hand and names that as the approach's cost. GEMINA-DEC has its
own integrators (explicit Runge–Kutta in Butcher and Shu–Osher form,
staggered and composition methods, split methods, diagonally implicit
Runge–Kutta, energy-conserving collocation), so section D derives the
step's derivatives mechanically from the step as it runs.

The time step is data: with `cfl` it is computed from the initial state
and held, and with `adaptive` the sequence of steps of the forward run is
recorded and reused; it is not differentiated (K.11).

## B. What exists now, and what that means for differentiation

- **Integrators see vectors.** Every integrator advances the state with
  whole-state vector operations (`VecCopy`, `VecAXPY`), evaluations of the
  system (`rhs`, `rhs_terms`, `group_tendency`, `rhs_frozen`, gradients,
  `constrain`) and, for the implicit ones, a solve. A step is therefore a
  short straight-line program of a few kinds of instruction. Some
  integrators keep state between steps (Yee's half-step offset, a cached
  last kick, the previous stages as an initial guess).
- **The model's tendency is an expression graph.** `MetriplecticSystem`
  builds DecLib++ graphs once after its components are bound
  (`tendency_graph(terms)`, the frozen and boundary graphs); Hamiltonians
  and entropies give a `ScalarExpr`, brackets and forcings their
  `expression()`. `rhs` evaluates the graph, and `linearization()` is its
  Jacobian, with `linearization_quality()` `Exact`, `Piecewise` or
  `Approximate` and `linearization_obstacle()` naming what stands in the
  way. The prescribed-advection and Hodge–Laplacian models give their
  linearizations too.
- **Not every node has a derivative yet.** A component without an
  expression joins the graph as a hand-written node
  (`hand_written_nodes`), which has none. Frozen coefficients
  (`frozen_nodes`, `frozen_linear_nodes`, DecLib++'s `frozen_apply` in
  `lie-poisson`) have no derivative in the frozen point, so the Jacobian of
  a Lie–Poisson tendency is a Picard linearization. Time-dependent data of
  forcings are parameters that `set_time()` refills.
- **Brackets freeze linearizations.** `lie-poisson` applies
  `T_a w = L_w a` and its pairing adjoint `T_a^+ B_a` with upwind sides and
  WENO weights frozen at a point, which is the state in `rhs` and an
  averaged state and gradient in the energy-conserving method. The
  tendency is `f(x) = J(x; x, dH(x)) dH(x) + ...`: its derivative goes
  through the gradient of `H` (so through the second variation of `H`),
  through the frozen point, and through an operator that is already an
  adjoint.
- **Implicit integrators use DecLib++'s problems and solvers**
  (`NonlinearProblem`, `NonlinearSolver`, `LinearSolver`) on the system's
  linearization: the diagonally implicit methods and the energy-conserving
  method (Newton, or a safeguarded fixed point).
- **Constraints.** A system may impose strong boundary values through
  `constrain()`, which integrators apply to every stage value.
- **Piecewise-smooth pieces** are everywhere they should be: upwind
  switches, WENO and TENO weights, limiters, bounds on mixing ratios, the
  moist physics thresholds (`max`, `min`), entropy-viscosity coefficients.

## C. Differentiating the model

Integrators differentiate a step through one interface of the system,
which models implement or not:

```cpp
class DifferentiableSystem {          // optional interface of a System
    // f_x[v], f_x^T w, and (f_xx[v])^T w at (t, x), for a set of terms
    virtual void rhs_tangent(Real t, const State& x, const State& v, State& out) const = 0;
    virtual void rhs_adjoint(Real t, const State& x, const State& w, State& out) const = 0;
    virtual void rhs_second_order_adjoint(Real t, const State& x, const State& v, const State& w, State& out) const = 0;
    // the same with respect to the model's parameters (F), and the mixed second-order blocks
    // how exact each order is (declib::DerivativeQuality), with the component that limits it
};
```

and the corresponding derivatives of `group_tendency`, `rhs_terms`,
`rhs_frozen` (in all three of its arguments) and `constrain`. A system that
does not implement it cannot be used in a sensitivity run, and the run says
so when it is built, naming the component (a `ConfigError`, as for every
bad combination). `LinearizableSystem` stays what implicit integrators use
for the forward solve; `DifferentiableSystem` adds the transposed and
second-order products and the parameters.

Components give their part as DecLib++ expressions (K.1, settled by the
move to graphs): the forward model already evaluates the graphs, so the
forward model and its derivatives cannot disagree.

- `MetriplecticSystem` implements the interface with `declib::tangent` and
  `declib::adjoint` of its tendency graphs: one composed operator per term
  set and product, built on first use, sharing the nodes of the tendency so
  that a stage that needs the value and a derivative evaluates them once.
  The second-order adjoint is the tangent of the adjoint graph.
- Parameters are leaves of the same graphs (section F), so `f_p` and the
  mixed blocks come from the same two transformations.
- **Hand-written nodes are obstacles.** A component that still joins the
  graph through `hand_written_nodes` makes the model non-differentiable,
  reported like `linearization_obstacle()` does now. The ones left get
  their expressions before the models that use them join a step of
  section J.
- **Frozen coefficients get derivatives.** A sensitivity run needs the
  derivative in the frozen point of a bracket. That is DecLib++'s frozen
  extrusion node and the derivative of `frozen_apply` coefficients (its
  plan, section F); `frozen_nodes` and `frozen_linear_nodes` here are
  replaced by nodes with derivatives, or get them, component by component.
  `T_a` and `T_a^+` remain transposes of one kernel by construction, and
  `<a, J b> = -<b, J a>` must hold to round-off as now; the existing
  bracket tests guard it.
- **Nested solves.** A component whose tendency would contain a solve (a
  diagnostic elliptic inversion, an implicit closure) is not written with
  a solve inside the graph. Its unknown is an auxiliary variable of the
  model and its equation a row of the stage residual, so the stage is one
  coupled system and its derivatives are those of the residual graph.
  DecLib++'s `inverse(A)` of a fixed operator (a non-diagonal Hodge star)
  is a linear node with a transposed solve and needs nothing.
- The hand-written fallback of the first version (tangent, adjoint and
  second-order methods coded per component) is not needed and is dropped.

Piecewise-smooth pieces give the derivative of their active branch
(DecLib++'s `Piecewise` kind and quality, which `LinearizationQuality`
here already mirrors at first order), and the run reports that the
gradient is of that kind and which components make it so. `linearization:
frozen-weights` asks instead for the Picard derivative (weights and sides
frozen), which is cheaper and inexact; it is an option, never the default
(K.6).

## D. Differentiating the integrators

**A recorded step** (recommended, K.2). Integrators stop calling PETSc and
the system directly and call a small interface instead:

```cpp
class StepOps {
    // y = sum_k c_k x_k                      (copy, axpy, scale, Shu-Osher combinations, group masks)
    // xdot = f(t, x) for a term set          (rhs, rhs_terms, group_tendency, rhs_frozen, gradients, constrain)
    // z = solution of R(z; inputs) = 0       (implicit stages, declared with their residual as a sub-step)
    // the staggered forcing hooks (substep, derivative, accumulate)
};
```

One implementation runs the step as now, with no overhead. Three more give
the derivatives, for every integrator at once:

- **Tangent:** every state register has a tangent companion; each
  instruction also applies its linearization (`rhs_tangent`, the same
  combination, a linear solve with the stage Jacobian).
- **Adjoint:** the step is run forward once more from its starting state,
  recording the instructions and the values the nonlinear ones read; the
  record is then run backward, each instruction replaced by its transpose:
  a combination scatters its coefficients, an evaluation applies
  `rhs_adjoint` and accumulates the parameter gradient, a solve becomes one
  transposed linear solve with the same stage matrix (as the report notes
  for the theta method).
- **Second-order adjoint:** tangent and record together, then backward
  with the second-order rule of each instruction.

What this buys: the adjoint is that of the algorithm as executed, including
Shu–Osher forms, low-storage forms, sub-cycles and Strang sequences of
`split`, compositions, the Yee start-up half step and resynchronization,
and integrator state carried between steps (a register that outlives the
step is part of the step-to-step state `x_n`). A new integrator is
differentiable when it is written. The alternative, deriving and coding
tangent, adjoint and second-order versions of each of the nine integrator
classes by hand, is what the report does for `TS` and names as its
drawback.

Details the step settles:

- Caches that only speed the step up (a reused last kick, the previous
  stages as a Newton guess) are either registers of the record or switched
  off in differentiated runs; results must be identical either way.
- Implicit stages (the diagonally implicit methods, energy-conserving
  collocation, the fourth-order Störmer–Verlet inversion). DecLib++ does
  not differentiate its solvers, so the integrator does it for its own
  stage `R(z; inputs) = 0`, at the converged `z` (implicit function
  theorem), with what exists there:

      tangent:   R_z zdot = -R_in indot             declib::LinearSolver::solve
      adjoint:   R_z^T lambda = zbar                declib::LinearSolver::solve_transpose
                 inbar = -R_in^T lambda             the adjoint graph of the residual
      second:    R_z^T lambdadot = ...              the same matrix, a new right-hand side

  One `declib::LinearProblem` per stage on the stage Jacobian (assembled or
  matrix-free, from the system's linearization as the forward solve builds
  it) serves all three, so the preconditioner of the forward Newton solve
  is reused, as the report notes for the theta method. The stage Jacobian
  must be the exact or active-branch one in a sensitivity run, also where
  the forward solve used a Picard linearization as a preconditioner.
  Gradient accuracy follows the forward solver tolerance, which
  sensitivity runs tighten by default (K.14). A fixed-point forward solve
  (the energy-conserving method's safeguarded iteration) is differentiated
  the same way, at its converged stage, not through its iterations.
- A stage with auxiliary variables (section C) is the same instruction
  with a larger `z`.
- `constrain` is an instruction with its own transpose: the constrained
  values are overwritten going forward, so going backward their covector is
  moved to the boundary data they were set from (a control or not) and
  zeroed in the state.
- Solver iteration counts, `StepKey` bookkeeping and statistics are not
  differentiated.

## E. The trajectory

The backward run needs the forward states in reverse order. `Trajectory`
stores the state at step boundaries (and any integrator registers that
outlive a step); the adjoint of step `n` restores `x_n`, re-runs the step
with recording to get its stage values, and reverses it. Storage (K.7):

- `memory`: every step. The default while it fits (a state is one vector;
  the run reports the bytes it will use before starting).
- `disk`: every step, through DecLib++'s `CheckpointFile`.
- `binomial`: `checkpoints: C` states in memory (or on disk) placed by the
  binomial schedule of Griewank and Walther (revolve), with recomputation
  of the stretches between them; the number of steps is known, so the
  offline schedule applies. The run reports the recomputation factor.

Storing stage values as well, which the report shows saves the re-run of
each step (its Figures 2 and 3), is an option once the simple form is
measured. The trajectory is also what a tangent or second-order run reads
the linearization points from when it runs separately from the forward
run.

## F. Cost functionals and controls

**Costs** are registered components (`CostFunctional`, `sensitivity.cost`
is a list whose values add):

- terminal functionals of the final state: a misfit
  `1/2 |x_N - x_ref|^2` in the DecLib++ inner product of chosen variables
  (reference from a file, from the exact solution, or from another run),
  the model's energy or entropy, any statistic that is a smooth functional;
- the same at chosen step times (`every`, or a list of times): the sum
  over `n` in section A, which is what observations at discrete times are;
- time integrals of a density `r(t, x, p)` computed with the integrator's
  own weights, by adding an accumulator variable `q` with `q' = r` to the
  state (the report's augmented system, and the mechanism forcings already
  use for their budgets), and a terminal cost on `q_N` (K.4).

Each is a DecLib++ `ComposedFunctional`, so its gradient and Hessian action
come with it.

**Controls** (`sensitivity.controls`, a list):

- the initial state, whole or by variable. The control is the discrete
  initial state (the cochains), not the parameters of an analytic profile;
- field parameters of the model, exposed by components as named leaves:
  topography, the Coriolis profile, material coefficients (permittivity,
  permeability, conductivity), a prescribed velocity, the amplitude field
  of a current;
- scalar parameters (physical constants, coefficients), through DecLib++'s
  `GlobalSpace`;
- boundary data: natural data, inflow (exterior) values and essential
  values of a variable, which are differentiable inputs of the DecLib++
  operators (its plan, section G.2). A control on data that are constant in
  time is one leaf; data that change in time are a leaf per step or stage
  that the adjoint run accumulates into, like any time-dependent control;
- later: general time-dependent controls (a forcing's time series).

All controls of a run form one `declib::MultiForm`, so one PETSc vector,
with the gradient and Hessian-vector product in the same layout.

**Hessian-vector products** have three modes (K.5): `exact` (the
second-order adjoint; needs second-order quality of every component),
`gauss-newton` (tangent then adjoint with the second-order terms dropped;
needs first order only, and is the Hessian of choice for least-squares
misfits), and `finite-difference` (a difference of two adjoint gradients;
always available, used as the check of the other two).

**Gradients on output** are written both as coefficient covectors (what an
optimizer takes) and as fields: the Riesz representative in the DecLib++
inner product of each control's space, which is what converges under
refinement and what one plots (K.12).

## G. Driver and configuration

The same driver, with one more top-level block (K.10):

```yaml
sensitivity:
  mode: adjoint                 # tangent | adjoint | hessian-vector | check
  cost:
    - {type: misfit, variables: [h], reference: {file: obs.h5}, at: final}
  controls: [initial.h, initial.m, hamiltonian.topography]
  direction: {type: random, seed: 1}      # tangent, hessian-vector and check
  hessian: exact                # exact | gauss-newton | finite-difference
  linearization: exact          # exact | frozen-weights
  trajectory: {storage: memory} # memory | disk | binomial, checkpoints: C
  check: {dot_product: true, taylor: [1.0e-2, 6]}
```

- `gemina-run --validate` checks the block as it checks the rest: unknown
  controls, a model or integrator that is not differentiable to the order
  asked, and a cost on a missing variable all fail at construction with
  the dotted path.
- Output: `gradient.h5` (and `hessian_vector.h5`) with XDMF, readable by
  `declib.post`; statistics columns for the cost, its parts, the gradient
  norm, the check results, the recomputation factor and the cost of the
  backward run relative to the forward run (the report's Tables 4 and 5
  measure the same ratio); the resolved config and provenance as now.
- C++: `SensitivityRun`, built by `Simulation`, and `ReducedFunctional`
  (section I), so tests and later the optimizer drive them directly.
- `gemina_workflows` learns the new block for sweeps and collects the new
  outputs; it still only writes YAML and runs the driver.

## H. Tests and verification

Exact discrete properties first, as everywhere:

- **Dot-product test:** `<Jdot from the tangent run along v, 1> = <gradient
  from the adjoint run, v>` to round-off (relative 1e-12), for random `v`,
  per model and integrator, on 1, 2 and 4 ranks. It checks the adjoint
  against the tangent with no truncation error.
- **Taylor tests:** the remainder `|J(c + h v) - J(c) - h <g, v>|` falls
  at order 2 (the report's Tables 2 and 3), and with the Hessian-vector
  product, `|J(c + h v) - J(c) - h <g, v> - h^2/2 <v, H v>|` at order 3.
- **Hessian symmetry:** `<w, H v> = <v, H w>` to round-off for the exact
  and Gauss–Newton modes; exact against finite differences of gradients.
- **Step level:** each integrator's tangent against a difference of two
  forward steps, and its adjoint against its tangent, on a small nonlinear
  system with a known Jacobian (so integrators are tested apart from the
  models).
- **Model level:** DecLib++'s `check_adjoint` and `check_second_derivative`
  on every term of every differentiable model, and bracket skewness and
  energy conservation unchanged wherever a frozen node is replaced.
- **Implicit stages:** the tangent and adjoint of a stage against
  differences of converged solves at tightened tolerances, and the
  transposed stage solve against the forward one by the dot-product test.
- **Trajectory:** binomial and disk storage give gradients identical to
  memory storage.
- **Linear models:** the tangent run along `v` equals the difference of
  two forward runs from `x_0 + v` and `x_0` to round-off (Maxwell with
  linear media, advection with a linear reconstruction), for every
  integrator.
- **Reference problems** in `workflows/verification/`: recovering the
  gradient of a terminal misfit with respect to the initial tracer
  (advection), to the initial fields and to a permittivity inclusion
  (Maxwell), and to the initial height and the topography (thermal shallow
  water, double vortex), each with its Taylor table in the docs.

## I. The seam for optimization

`ReducedFunctional` is the one object the later work needs:

```cpp
class ReducedFunctional {
    Real value(const Controls& c);                                // forward run
    void gradient(const Controls& c, Controls& g);                // forward + adjoint
    void hessian_action(const Controls& c, const Controls& v, Controls& Hv);   // per sensitivity.hessian
    // the control space, its inner product (mass matrix), bounds metadata
};
```

with `Controls` a `declib::MultiForm`. Its three methods are TAO's
objective, gradient and matrix-free Hessian callbacks, and equally a
Python optimizer's. Regularization terms are cost components. Nothing else
about optimization is designed here.

## J. Order of work

Each step is its own pull request on a new branch, run on Chris's go. CI
builds DecLib++ `main`, so a step starts when the DecLib++ step it names
has merged.

1. **Framework on linear transport.** `StepOps` and the tangent, record
   and reverse runs with `ButcherRK` (Butcher and Shu–Osher forms, the
   Kinnmark–Gray tableaux); `DifferentiableSystem`; `Trajectory` in
   memory; terminal cost functionals; `SensitivityRun`,
   `ReducedFunctional` (value and gradient), the `sensitivity` block and
   outputs; the dot-product and Taylor checks. Model:
   `prescribed-advection` with centered and upwind transport, controls the
   initial tracers and the prescribed velocity. Needs nothing beyond
   DecLib++ `main`.
2. **Metriplectic models with state-independent brackets.**
   `DifferentiableSystem` on `MetriplecticSystem` from its tendency graphs;
   Maxwell (`born-infeld`, `maxwell`, the `current` forcing); the staggered
   integrators, compositions and `split` on `StepOps`. Needs nothing beyond
   DecLib++ `main`; DecLib++ plan step 1 for the reported quality.
3. **Lie–Poisson models.** Derivatives in the frozen point of `lie-poisson`
   (frozen transport and its adjoint, Coriolis, mixing ratios) and of the
   remaining frozen and hand-written nodes of the shallow-water models and
   `three-way-physics`. First order with frozen weights (Picard) works on
   DecLib++ `main`; the exact and active-branch derivatives need DecLib++
   plan step 3.
4. **Implicit integrators.** Linearized and transposed stage solves for the
   diagonally implicit methods, energy-conserving collocation and the
   fourth-order Störmer–Verlet inversion; `constrain` in the record; the
   `dissipative-em` metric bracket and the Maxwell internal energy.
5. **Second order.** The second-order adjoint run; the three
   Hessian-vector modes; costs at step times and integral costs; the
   Hessian checks. Needs DecLib++ plan step 2 (and step 3 for Lie–Poisson
   models).
6. **Parameters and boundary data.** Field parameters as controls
   (topography, Coriolis profile, materials, current amplitude), scalar
   parameters, and boundary, inflow and essential data. Needs DecLib++
   plan steps 4 and 5; the field parameters that are already leaves of a
   graph need neither.
7. **Trajectory storage.** Disk and binomial checkpointing, memory
   accounting, backward-to-forward cost ratios in the verification report.
8. **Wrap-up.** Theory page (`docs/theory/sensitivities.md`), user-guide
   page, example configs and verification studies, `README.md` status,
   remaining items in `TODO.md`, and this file marked finished.

Steps 4 to 7 are independent of each other once 1 to 3 are in. Compressible
Euler with the viscous regularization, the open boundaries of the
Lie–Poisson bracket, the curl-form model and general time-dependent
controls are not in these steps; `TODO.md` gets them (K.8).

## K. Open questions, with recommendations

1. **How components give their derivatives.** As DecLib++ expressions that
   the forward code also evaluates (section C), or hand-written tangent,
   adjoint and second-order methods on every component?
   *Settled since the first version: the models moved to expression
   graphs, and the forward code evaluates them. What is left is section
   C's: derivatives of the frozen and hand-written nodes that remain.*
2. **How integrators give theirs.** A recorded step on a small `StepOps`
   interface (section D), or hand-derived versions per integrator as in
   PETSc?
   *Recommended: the recorded step. Nine integrator classes, with
   nesting (`split`, compositions), all become differentiable by the same
   three runs, and the adjoint is exactly that of the executed algorithm.*
3. **Which controls first.** The discrete initial state and prescribed
   fields in step 1; model field parameters, scalars and boundary, inflow
   and essential data in step 6 (DecLib++ now plans boundary data as
   differentiable inputs); general time-dependent controls later?
   *Recommended: yes, in that order.*
4. **Costs in time.** Terminal costs first (step 1), then sums at step
   times and integrals by an accumulator variable (step 4)? Or only one of
   the two forms in time?
   *Recommended: both, in step 4. Sums are what observations are; the
   accumulator is the report's treatment of integrals and reuses the
   forcings' mechanism.*
5. **Hessian-vector products.** All three modes (`exact`, `gauss-newton`,
   `finite-difference`), with `exact` refused when a component is not twice
   differentiable?
   *Recommended: all three; default `exact` where available, otherwise an
   error that names the component and suggests `gauss-newton`.*
6. **Piecewise-smooth schemes.** Differentiate the active branch and
   report it (default), with `linearization: frozen-weights` as the
   cheaper, inexact option? Or require smooth variants (`UpwindSwitch`,
   smooth TENO cutoff) for a sensitivity run?
   *Recommended: active branch by default, reported in the output and the
   statistics; smooth variants documented as the way to an exact
   derivative; frozen weights only on request. The DecLib++ plan decided
   the active branch for its operators.*
7. **Trajectory storage.** Memory, disk and binomial checkpointing with
   the step re-run for its stages, written here (the schedule is small),
   and stage storage as a later option?
   *Recommended: yes. PETSc's `TSTrajectory` cannot be used without
   `TS`.*
8. **Models in this plan.** Advection, Maxwell, thermal and moist shallow
   water, dissipative electrodynamics; compressible Euler with the viscous
   regularization, open boundaries and the curl-form model left for later?
   *Recommended: yes. The Euler model's shocks, entropy-viscosity
   coefficients and positivity failures (see `TODO.md`) make its
   derivatives a study of their own.*
9. **Integrators in this plan.** All of them: explicit Runge–Kutta and
   Kinnmark–Gray (step 1), staggered, compositions and `split` (step 2),
   the implicit ones (step 4)?
   *Recommended: yes.*
10. **Driver.** A `sensitivity` block of `gemina-run` plus the C++ classes
    `SensitivityRun` and `ReducedFunctional`, or a separate executable, or
    Python bindings of the library? And for the later optimization: TAO
    from C++ in the driver, or an optimizer in Python?
    *Recommended: the block and the C++ classes now; TAO in the driver
    later, since the control is already a PETSc vector. Python bindings
    only if the optimization work asks for them.*
11. **The time step.** Held fixed and not differentiated, also when it
    came from `cfl` or from an adaptive run?
    *Recommended: yes, as PETSc does; the resolved steps are recorded in
    the output so a perturbed run reuses them (the Taylor tests do).*
12. **Gradients on output.** Coefficient covectors and Riesz
    representatives both written; the L2 inner product (the diagonal Hodge
    star of each control's space) as the default Riesz map?
    *Recommended: yes, with the inner product configurable.*
13. **Forward-speed gate.** Replacing a frozen or hand-written node by a
    differentiable one may not slow the forward tendency by more than a
    few percent at 64^2 and 256^2 on one and four ranks; if it does, the
    DecLib++ node is improved first. (The first version asked this of the
    port to expressions, which is done.)
    *Recommended: yes, 5%.*
14. **Tolerances of implicit solves in sensitivity runs.** Tighten the
    forward tolerances by default (`rtol` 1e-12 as the energy-conserving
    method already uses) and solve the transposed systems to the same
    tolerance?
    *Recommended: yes.*
15. **Differentiating implicit stages** (new with this revision). The
    integrator differentiates its own converged stage with linear solves
    on the stage Jacobian (section D), since DecLib++ does not differentiate
    its solvers; models with a nested solve use auxiliary variables
    (section C). Is that the intended reading of the DecLib++ review for
    the time integrators too?
    *Recommended: yes. It adds nothing to DecLib++ and reuses the forward
    solve's matrices.*
