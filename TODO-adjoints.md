# Plan: adjoints, tangent linear models and Hessian-vector products of the time stepping

This file is a plan, not documentation. It describes how GEMINA-DEC gets
discrete adjoints, tangent linear models and Hessian-vector products of a
whole run, following Zhang, Constantinescu and Smith, "PETSc TSAdjoint: a
discrete adjoint ODE solver for first-order and second-order sensitivity
analysis" (OSTI 1885149, arXiv:1912.07696), called "the report" below. The
derivatives of the spatial operators come from DecLib++, whose side is
planned in `TODO-differentiable-operators.md` of that repository ("the
DecLib++ plan"); this plan covers the models, the integrators, the
trajectory, the cost functionals and the driver.

PDE-constrained optimization is the piece of work after this one. It is not
planned here, but section I names the seam it will use. Section K holds the
open questions, each with a recommendation. When the work is done this file
is deleted and `TODO.md` keeps what remains.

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
staggered and composition methods, split methods, energy-conserving
collocation), so section D derives the step's derivatives mechanically
from the step as it runs.

The time step is data: with `cfl` it is computed once from the initial
state and then held, and it is not differentiated (K.11).

## B. What exists now, and what that means for differentiation

- **Integrators see vectors.** Every integrator advances the state with
  whole-state vector operations (`VecCopy`, `VecAXPY`), evaluations of the
  system (`rhs`, `rhs_terms`, `group_tendency`, `rhs_frozen`, gradients)
  and, for the implicit ones, a solve. A step is therefore a short
  straight-line program of three kinds of instruction. Some integrators
  keep state between steps (Yee's half-step offset, a cached last kick,
  the previous stages as an initial guess).
- **The model's tendency is imperative code.** `MetriplecticSystem::rhs`
  calls `Hamiltonian::gradient`, `PoissonBracket::prepare` and `apply`,
  `MetricBracket::prepare` and `apply`, and `Forcing::apply`. Hamiltonians,
  metric brackets and forcings compute their pointwise physics in host
  loops over `VecGetArray`. Nothing gives a derivative of the tendency:
  the energy-conserving integrator's Newton solve is Jacobian-free by
  finite differences.
- **Brackets freeze linearizations.** `lie-poisson` applies
  `T_a w = L_w a` and its pairing adjoint `T_a^+ B_a` with upwind sides and
  WENO weights frozen at a prepared point, which is the state in `rhs` and
  an averaged state and gradient in the energy-conserving method. The
  tendency is `f(x) = J(x; x, dH(x)) dH(x) + ...`: its derivative goes
  through the gradient of `H` (so through the second variation of `H`),
  through the frozen point, and through an operator that is already an
  adjoint.
- **Piecewise-smooth pieces** are everywhere they should be: upwind
  switches, WENO and TENO weights, bounds on mixing ratios, the moist
  physics thresholds (`max`, `min`), entropy-viscosity coefficients.
- **The run** is fixed-step, with the number of steps known at the start.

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

and the corresponding derivatives of `group_tendency`, `rhs_terms` and
`rhs_frozen` (in all three of its arguments). A system that does not
implement it cannot be used in a sensitivity run, and the run says so when
it is built, naming the component (a `ConfigError`, as for every bad
combination).

How a component provides its part (K.1):

- **As a DecLib++ expression** (recommended). The component builds its
  contribution once, in `bind()`, as `declib::Expr` graphs of the state
  leaves: `Hamiltonian::expression(x)` a `ComposedFunctional`, whose
  gradient and second variation DecLib++ derives;
  `PoissonBracket::expression(x, frozen, a)` and
  `MetricBracket::expression(x, dH, dS, poisson)` the bracket actions;
  `Forcing::expression(t, x)` with its time-dependent data as parameter
  leaves. `MetriplecticSystem` assembles the tendency of each term set as
  one `ComposedOperator` and takes its `tangent()`, `adjoint()` and
  second-order adjoint from DecLib++. The component's `apply` evaluates the
  same graph, so the forward model and its derivatives cannot disagree,
  the hand-written gradients go away, and the pointwise physics runs as
  fused Kokkos kernels instead of host loops. The same conversion is what
  DecLib++'s planned stencil DSL needs to fuse a model's kernels, so it is
  done once, here, and serves both.
  - A frozen transport and its adjoint are written with DecLib++'s frozen
    extrusion node and the `adjoint` transformation, so `T_a` and `T_a^+`
    are transposes of one kernel by construction and stay differentiable in
    the frozen point. `<a, J b> = -<b, J a>` must hold to round-off as now;
    the existing bracket tests guard it.
  - The forward tendency must not get slower. Each port measures it
    against the current code (the Lie–Poisson bracket assembles frozen
    matrices every stage today, 60–80 ms per step at 64^2, so there is
    room).
- **By hand**: a component may implement tangent, adjoint and second-order
  methods itself, calling DecLib++'s products. Kept as the fallback for
  what DecLib++ cannot express yet; each such method is checked against
  the forward code by the tests of section H.

Piecewise-smooth pieces give the derivative of their active branch
(DecLib++'s `Piecewise` quality), and the run reports that the gradient is
of that kind and which components make it so. `linearization:
frozen-weights` asks instead for the Picard derivative (weights and sides
frozen), which is cheaper and inexact; it is an option, never the default
(K.6).

## D. Differentiating the integrators

**A recorded step** (recommended, K.2). Integrators stop calling PETSc and
the system directly and call a small interface instead:

```cpp
class StepOps {
    // y = sum_k c_k x_k                      (copy, axpy, scale, Shu-Osher combinations, group masks)
    // xdot = f(t, x) for a term set          (rhs, rhs_terms, group_tendency, rhs_frozen, gradients)
    // z = solution of R(z; inputs) = 0       (implicit stages, declared with their residual as a sub-step)
    // the staggered forcing hooks (substep, derivative, accumulate)
};
```

One implementation runs the step as now, with no overhead. Three more give
the derivatives, for every integrator at once:

- **Tangent:** every state register has a tangent companion; each
  instruction also applies its linearization (`rhs_tangent`, the same
  combination, a linearized solve).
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
tangent, adjoint and second-order versions of each of the eight integrator
classes by hand, is what the report does for `TS` and names as its
drawback.

Details the step settles:

- Caches that only speed the step up (a reused last kick, the previous
  stages as a Newton guess) are either registers of the record or switched
  off in differentiated runs; results must be identical either way.
- Implicit stages (energy-conserving collocation, the fourth-order
  Störmer–Verlet inversion): the adjoint is that of the converged stage
  equations (implicit function theorem), solved matrix-free with the
  transposed stage operator built from `rhs_adjoint` of `rhs_frozen` and
  the Hessian action of `H`. Gradient accuracy then follows the forward
  solver tolerance, which sensitivity runs tighten by default.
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
- later: time-dependent controls (a forcing's time series), boundary and
  inflow data.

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
  energy conservation unchanged after each port.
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

Each step is its own pull request on a new branch, run on Chris's go, and
bumps `DECLIB_REF` to the DecLib++ commit it needs.

1. **Framework on linear transport.** `StepOps` and the tangent, record
   and reverse runs with `ButcherRK` (Butcher and Shu–Osher forms, the
   Kinnmark–Gray tableaux); `DifferentiableSystem`; `Trajectory` in
   memory; terminal cost functionals; `SensitivityRun`,
   `ReducedFunctional` (value and gradient), the `sensitivity` block and
   outputs; the dot-product and Taylor checks. Model:
   `prescribed-advection` with centered and upwind transport, controls the
   initial tracers and the prescribed velocity. Needs DecLib++ plan steps
   1 and 2.
2. **Metriplectic models with state-independent brackets.** The
   expression interface of Hamiltonians, brackets and forcings; Maxwell
   (`born-infeld`, `maxwell`, the `current` forcing); the staggered
   integrators, compositions and `split` on `StepOps`. Needs DecLib++ plan
   step 3.
3. **Lie–Poisson models.** `lie-poisson` and the shallow-water
   Hamiltonians as expressions (frozen transport and its adjoint, Coriolis,
   mixing ratios), `three-way-physics`; forward-speed measurements. Needs
   DecLib++ plan step 4.
4. **Second order.** The second-order adjoint run; the three
   Hessian-vector modes; costs at step times and integral costs; the
   Hessian checks.
5. **Parameters.** Field parameters as controls (topography, Coriolis
   profile, materials, current amplitude) and scalar parameters. Needs
   DecLib++ plan step 6.
6. **Implicit and dissipative.** Energy-conserving collocation and the
   fourth-order Störmer–Verlet inversion; the `dissipative-em` metric
   bracket and the Maxwell internal energy.
7. **Trajectory storage.** Disk and binomial checkpointing, memory
   accounting, backward-to-forward cost ratios in the verification report.
8. **Wrap-up.** Theory page (`docs/theory/sensitivities.md`), user-guide
   page, example configs and verification studies, `README.md` status,
   remaining items in `TODO.md`, and this file deleted.

Steps 4 to 7 are independent of each other once 1 to 3 are in. Compressible
Euler with the viscous regularization, open and inflow boundaries, and
time-dependent controls are not in these steps; `TODO.md` gets them (K.8).

## K. Open questions, with recommendations

1. **How components give their derivatives.** As DecLib++ expressions that
   the forward code also evaluates (section C), or hand-written tangent,
   adjoint and second-order methods on every component?
   *Recommended: expressions, ported model by model, with hand-written
   methods allowed as a fallback. One source for the forward model and its
   derivatives, no host loops, and second order for free; the cost is
   rewriting each component's `apply` once, with a forward-speed check.*
2. **How integrators give theirs.** A recorded step on a small `StepOps`
   interface (section D), or hand-derived versions per integrator as in
   PETSc?
   *Recommended: the recorded step. Eight integrator classes, with
   nesting (`split`, compositions), all become differentiable by the same
   three runs, and the adjoint is exactly that of the executed algorithm.*
3. **Which controls first.** The discrete initial state and prescribed
   fields in step 1, model field parameters and scalars in step 5, boundary
   data and time-dependent controls later?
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
   derivative; frozen weights only on request.*
7. **Trajectory storage.** Memory, disk and binomial checkpointing with
   the step re-run for its stages, written here (the schedule is small),
   and stage storage as a later option?
   *Recommended: yes. PETSc's `TSTrajectory` cannot be used without
   `TS`.*
8. **Models in this plan.** Advection, Maxwell, thermal and moist shallow
   water, dissipative electrodynamics; compressible Euler with the viscous
   regularization and open boundaries left for later?
   *Recommended: yes. The Euler model's shocks, entropy-viscosity
   coefficients and positivity failures (see `TODO.md`) make its
   derivatives a study of their own.*
9. **Integrators in this plan.** All of them: explicit Runge–Kutta and
   Kinnmark–Gray (step 1), staggered, compositions and `split` (step 2),
   the implicit ones (step 6)?
   *Recommended: yes.*
10. **Driver.** A `sensitivity` block of `gemina-run` plus the C++ classes
    `SensitivityRun` and `ReducedFunctional`, or a separate executable, or
    Python bindings of the library? And for the later optimization: TAO
    from C++ in the driver, or an optimizer in Python?
    *Recommended: the block and the C++ classes now; TAO in the driver
    later, since the control is already a PETSc vector. Python bindings
    only if the optimization work asks for them.*
11. **The time step.** Held fixed and not differentiated, also when it
    came from `cfl`?
    *Recommended: yes, as PETSc does; the resolved `dt` is recorded in the
    output so a perturbed run reuses it (the Taylor tests do).*
12. **Gradients on output.** Coefficient covectors and Riesz
    representatives both written; the L2 inner product (the diagonal Hodge
    star of each control's space) as the default Riesz map?
    *Recommended: yes, with the inner product configurable.*
13. **Forward-speed gate.** A port to expressions may not slow the forward
    tendency by more than a few percent at 64^2 and 256^2 on one and four
    ranks; if it does, the DecLib++ graph is improved first.
    *Recommended: yes, 5%.*
14. **Tolerances of implicit solves in sensitivity runs.** Tighten the
    forward tolerances by default (`rtol` 1e-12 as the energy-conserving
    method already uses) and solve the transposed systems to the same
    tolerance?
    *Recommended: yes.*
