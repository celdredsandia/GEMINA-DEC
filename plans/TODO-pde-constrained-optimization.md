# Plan: PDE-constrained optimization

2026-12-11. This file is a plan, not documentation. It describes how
GEMINA-DEC gets PDE-constrained optimization: minimizing a cost of a
whole run over the initial conditions, over model coefficients
(parameters of a Hamiltonian, a forcing, a material or a dissipation
coefficient, as numbers or as fields) and over the weights of neural
networks in data-driven components, alone or together.

It builds on three plans that are open for review and does not repeat
them:

- `TODO-adjoints.md` (GEMINA-DEC pull request 33, "the adjoint plan"):
  discrete adjoints, tangent linear models and Hessian-vector products of
  the time stepping; cost functionals; controls; the trajectory; and
  `ReducedFunctional`, which its section I names as the seam for this
  work.
- `TODO-differentiable-operators.md` (DecLib++ pull request 98, "the
  differentiation plan"): derivatives of the spatial operators,
  `GlobalSpace` scalars, `ComposedFunctional`, Riesz maps. Its section K
  lists what optimization will need.
- `plans/TODO-data-driven-components.md` (GEMINA-DEC pull request 39,
  "the components plan") with `plans/TODO-learned-expressions.md`
  (DecLib++ pull request 109, "the learned-expressions plan"): learned
  Hamiltonians, forcings, materials and coefficients, their parameters
  `theta` as controls, and training.

The components plan had to plan training without an optimization plan to
stand on, so its sections G (training through the model) and H
(optimizers) design a first optimizer interface, libtorch's optimizers,
SOAP and Shampoo, and a thin TAO layer. This plan is the general layer
underneath: one problem description and one solver interface for
inversion, calibration and training, with ROL and TAO as the first
backends and room for others. Section N says exactly what it takes over
from the components plan and what it asks of the other plans. Those
plans are driven from the DecLib project and are not edited here.

Decisions that stay from earlier work: local MPI only, no Python
bindings of GEMINA-DEC, plans in `plans/`.

Section P holds the open questions, each with a recommendation. This
file is kept when the work is done (Chris, 2026-12-13): it stays in
`plans/` as the record of the design and of the decisions, with a note
at the top saying what was built and where it differs, and `TODO.md`
keeps what remains.

Contents

- A. The problems
- B. What exists, what is planned, and what this plan adds
- C. Controls
- D. The objective
- E. Constraints
- F. The solver interface
- G. The TAO backend
- H. The ROL backend
- I. Adam, SOAP and Shampoo
- J. Parallelism
- K. Driver, configuration and output
- L. Tests and verification
- M. Order of work
- N. What this plan takes over, and what it asks of the other plans
- O. Not in this plan
- P. Open questions, with recommendations
- Q. Sources

---

## A. The problems

With the step map `x_{n+1} = N_n(x_n, p)` of the adjoint plan, the
problem is

    minimize over c in C_ad     Jhat(c) = J(x_0, ..., x_N, p) + R(c)
    subject to                  x_0 = I(c),  p = P(c),  x_{n+1} = N_n(x_n, p),

with `c` the controls, `I` the map from controls to the discrete initial
state, `P` the map from controls to model parameters, `J` a sum of the
adjoint plan's cost functionals, `R` regularization that acts on the
controls alone, and `C_ad` the admissible set (bounds and, later, other
constraints). The state is eliminated by running the model: this is the
reduced-space formulation, and `Jhat` is what an optimizer sees. Its
gradient is one forward and one backward run,

    dJhat/dc = I_c^T lambda_0 + P_c^T (mu_0 + psi_p^T) + R_c,

with `lambda_0` and `mu_0` the adjoint plan's results. This is
discretize-then-optimize: the gradient is that of the numbers the code
computes, so derivative checks hold to round-off and an optimizer is
never fed an inconsistent gradient.

The uses, which differ only in what `c` is and how `Jhat` is summed:

| Use | Controls | Cost | Typical solver |
|---|---|---|---|
| initial-condition inversion, data assimilation (strong-constraint 4D-Var) | the initial state, or an increment to a background state | misfits to observations at times, plus a background term | quasi-Newton or Gauss–Newton–Krylov (TAO, ROL) |
| calibration | a few numbers: physical constants, coefficients of a parametric law | misfits to reference data | quasi-Newton, Newton; derivative-free where there is no adjoint |
| coefficient inversion | a field: topography, permittivity, a conductivity | misfits plus a smoothness term | bound-constrained quasi-Newton or Newton–Krylov |
| training a data-driven component | network weights `theta` | mean of window misfits over a data set | Adam, SOAP, Shampoo on mini-batches; quasi-Newton on the full batch |
| joint problems | any mix of the above | sums of the above | by the largest block |

Two properties of `Jhat` decide which solver fits, and the design keeps
them explicit:

- **Deterministic or a mean over samples.** Training minimizes
  `Jhat(c) = 1/S sum_s Jhat_s(c)` over windows of reference
  trajectories and wants stochastic mini-batch methods. An inversion is
  one sample (or a few experiments) and wants deterministic methods.
- **Distributed or replicated controls.** An initial state or a
  coefficient field is distributed over the ranks like the state.
  Scalars and network weights are a few numbers to a few million, the
  same on every rank.

## B. What exists, what is planned, and what this plan adds

Nothing of this exists in the code today. `gemina-run` is one forward
run; the model has no derivative of its tendency. The picture once the
plans named above are in:

| Piece | Planned in | This plan |
|---|---|---|
| derivatives of operators, functionals, solves | the differentiation plan | uses |
| `learn::Model`, `theta` as a `GlobalSpace` leaf, the parameter layout (name, shape, offset per tensor) | the learned-expressions plan | uses; the layout is what shaped optimizers read |
| tangent, adjoint and second-order runs; `Trajectory`; cost functionals; controls as one `declib::MultiForm`; `ReducedFunctional` with value, gradient, Hessian action | the adjoint plan | uses, and asks for the additions of section N |
| the `sensitivity` block of `gemina-run` | the adjoint plan | unchanged; the `optimization` block reuses its keys |
| data-driven components, the `learned` block, data sets, windows, the loss, failed runs | the components plan, sections A to G | uses; training is one kind of problem here |
| an optimizer interface, a libtorch adapter, SOAP and Shampoo, a TAO layer, `gemina-train` | the components plan, sections G and H | proposes to replace by the layer of sections C to K (N.1) |
| the problem description: control maps, inner products, scaling, bounds, regularizers, constraints | nowhere | sections C, D, E |
| a solver interface with several backends; ROL | nowhere | sections F, G, H |
| MPI-capable Adam, SOAP, Shampoo that also act on distributed controls | nowhere (the components plan has them on rank 0 through libtorch) | section I |

One fact of the current code matters for section D: since pull request
40 a run can be adaptive (`timestepping.adaptive`), and with `cfl` the
step is computed from the initial state. The adjoint plan wrote "the run
is fixed-step" before that.

## C. Controls

### C.1 The control space

All controls of a problem form one `declib::MultiForm`, so one PETSc
vector, as the adjoint plan has it. `ControlSpace` adds what an
optimizer needs to know about each block:

```cpp
namespace gemina::opt {

struct ControlBlock {
    std::string name;        // the dotted path: initial.h, hamiltonian.topography, forcings.0.tau, learned.e_corr
    enum class Kind { Field, Scalars, Tensors } kind;
    //   Field:   a distributed form of a DecLib++ form space
    //   Scalars: a GlobalSpace of a few numbers
    //   Tensors: a GlobalSpace with a model's parameter layout (name, shape, offset of each tensor)
    // per block: the inner product, the scale, bounds, a transform, the map to the model (C.2, C.3)
};

class ControlSpace {
public:
    const std::vector<ControlBlock>& blocks() const;
    Real inner(const Controls& u, const Controls& v) const;      // u^T M v
    void riesz(const Controls& covector, Controls& vector) const; // M^{-1} g
    void dual(const Controls& vector, Controls& covector) const;  // M v
    const Controls* lower() const;  const Controls* upper() const;
};

}
```

Control names are the names the adjoint plan's `sensitivity.controls`
uses, so a gradient check and an optimization name the same things.

### C.2 Initial conditions

The control is mapped to the discrete initial state by a differentiable
map `I`, chosen per variable (P.10):

- `identity` (default): the control is the cochain itself, the adjoint
  plan's control. Its gradient is `lambda_0` restricted to the variable.
- `increment`: `x_0 = x_b + c` around a background state `x_b` (the
  configured initial condition, or a file). The control starts at zero,
  the background term of D.2 is a norm of `c`, and bounds on `x_0`
  become bounds on `c`.
- `potential`: the variable is `d` of the control. A magnetic field
  written as `B = dA` satisfies `dB = 0` for every control, so the
  involution holds at every iterate and not only at the optimum. The map
  is a DecLib++ linear operator; its adjoint is the transpose. The null
  space of `d` makes the problem singular in `A`, which the regularizer
  or a gauge term removes.
- `profile` (later, step 10): the control is the few parameters of an
  analytic initial profile (an amplitude, a position, a width). The
  profile functions are evaluated on a dual-number scalar by the same
  discretization (de Rham map) that builds the initial state, which
  gives `I_c` column by column; there are few columns.

What a Hamiltonian does to the initial state after discretization
(`discretize`, for instance `D = eps E`; `constrain`) is part of `I` and
is differentiated with it.

Admissibility of the initial state (a positive depth or density) is a
bound on the control (C.5), not something an optimizer may discover by
a failed run.

### C.3 Model coefficients

- **Scalars**: components expose their numbers as named leaves of a
  `GlobalSpace` (the adjoint plan's step 5): a gravity, a ratio of
  specific heats, a relaxation time, the constants of a parametric law
  (an `AnalyticModel` of the learned-expressions plan).
- **Fields**: topography, the Coriolis profile, materials, a prescribed
  velocity, the amplitude of a current, a `FieldModel` coefficient.
- **Network weights**: `learned.<name>`, one `GlobalSpace` leaf per
  model with its parameter layout (the components plan's F.1).

A problem may hold some of a component's parameters fixed and optimize
others; anything not named in `controls` is data.

### C.4 Inner products and scaling

An optimizer that treats the control vector as a list of numbers
converges at a rate that depends on the mesh, because the coefficients
of a form are weighted by cell measures. Each block therefore carries an
inner product `M`, and every solver works in it: the steepest-descent
direction is `M^{-1} g`, gradient norms are `sqrt(g^T M^{-1} g)`, and
quasi-Newton methods start from `M`.

- Field blocks: `l2` (default), the diagonal Hodge star of the block's
  space, the adjoint plan's default Riesz map; `h1`, which adds a length
  scale times the Hodge Laplacian and smooths the steps (one solve with
  DecLib++'s `LinearSolver` per application); any DecLib++
  `InnerProduct`.
- Scalar and tensor blocks: Euclidean.
- `scale`: a typical size per block. Mixed problems (an initial depth of
  order 1, a topography of order 1e-2, weights of order 1) are
  nondimensionalized by it; it multiplies into `M`.

Both ROL and TAO take such an inner product (sections G and H), and the
first-order methods apply their update to the Riesz gradient.

### C.5 Bounds and transforms

- **Bounds** `lower`, `upper` per block: numbers or fields. They go to
  the solver as bound constraints where it has them (TAO's bounded
  methods, ROL's type B), and as a projection after each step for the
  first-order methods.
- **Transforms** per block: `log` (the control is the logarithm of a
  positive parameter), `logit` between two values. A transform is part
  of `P`, differentiated with it, and gives positivity to solvers
  without bounds. For networks, positivity and convexity are the heads
  of the components plan, not transforms here.

### C.6 Later controls, and what must not preclude them

Time-dependent controls (a forcing's time series) and boundary or inflow
data are left to the adjoint plan's later work. The layout is ready for
them: a time series is more blocks of the same `MultiForm`, one per
control interval.

## D. The objective

### D.1 The interface

```cpp
namespace gemina::opt {

class Objective {
public:
    virtual Real value(const Controls& c) = 0;
    virtual void gradient(const Controls& c, Controls& g) = 0;          // coefficient covector
    virtual Real value_and_gradient(const Controls& c, Controls& g);
    virtual void hessian_action(const Controls& c, const Controls& v, Controls& Hv);

    // what the solver is doing with c: Initial, Trial, Accept, Revert, Temporary
    virtual void update(const Controls& c, Update kind, long iteration);

    // objectives that are means over samples (windows, experiments)
    virtual long samples() const { return 1; }
    virtual void select(std::span<const long> batch);                   // empty: all samples

    // objectives that are sums of squares
    virtual bool has_residual() const { return false; }
    virtual void residual(const Controls& c, Vec r);
    virtual void jacobian_action(const Controls& c, const Controls& v, Vec Jv);
    virtual void jacobian_transpose_action(const Controls& c, Vec w, Controls& JTw);

    Capabilities capabilities() const;   // gradient or not, which Hessian, residual form, stochastic
};

}
```

`RunObjective` is the implementation for a model: the control maps `I`
and `P`, one `ReducedFunctional` (or one per sample), the cost
components and the regularizers. Analytic objectives (a quadratic,
Rosenbrock) implement the same interface for tests.

- **Caching.** Line searches and trust regions ask for a value at a
  trial point, then perhaps the gradient at the same point, then go back
  or go on. `RunObjective` keys what it holds (the trajectory, the
  value) on `Form::state()` of the control, keeps the accepted point's
  trajectory while a trial is evaluated when memory allows, and uses
  `update` to drop what a rejected trial left. A gradient at a point
  whose forward run is held costs only the backward run. The statistics
  count forward runs, backward runs and what the cache saved.
- **The step is frozen.** `dt` and the number of steps are resolved
  once, at the initial guess, and held for every evaluation; otherwise a
  `cfl`-derived step would change with the control and make `Jhat`
  discontinuous. The resolved values are written to the output, and
  `timestepping.adaptive` is refused in an optimization (P.12).
- **Failed runs.** A trial control can drive a run out of its admissible
  set. With the collective failure path that the components plan asks of
  `Simulation`, the objective reports the failure as an infinite value,
  which line searches and trust regions reject by shortening the step;
  for mini-batch methods the sample is skipped or the step halved, as
  the components plan's `on_failure` has it. Each backend is tested on
  it (L).
- **No derivative.** An objective may give values only (a model with no
  adjoint yet, such as compressible Euler). Derivative-free solvers
  accept it; every other solver is refused at construction (P.13).

### D.2 Cost components and regularizers

The cost is the adjoint plan's list (terminal, at step times, time
integrals), with the misfit scalings of the components plan. This plan
adds components that act on controls:

- `background`: `1/2 |c - c_b|^2` in a block's inner product, with a
  weight or a covariance operator; with observations in time this is
  strong-constraint 4D-Var.
- `tikhonov`: the same around a reference, with `l2` or `h1`.
- `total-variation`: smoothed, for coefficient fields with interfaces.
- `weight-decay` for tensor blocks is an option of the first-order
  solvers (decoupled), not a cost.

Each is a DecLib++ `ComposedFunctional` of the control, so its gradient
and Hessian action come with it. Non-smooth terms (an L1 norm, exact
total variation) need a solver that takes them apart from the smooth
part; that is step 10 (ROL's type P, TAO's terms).

### D.3 Hessians

The adjoint plan's three modes pass through: `exact`, `gauss-newton`,
`finite-difference`. For optimization the default is `gauss-newton`
(P.15): for misfit costs it is positive semi-definite, it needs first
derivatives only, and with a Krylov inner solver it is incremental
4D-Var. Its action is one tangent run and one adjoint run, plus the
regularizers' own Hessians. The residual form (`has_residual`) exposes
the same two runs to least-squares solvers.

### D.4 Means over samples

A sample is a window of the components plan (a start state, `K` steps,
observations) or one experiment of an inversion (its own run
configuration and data). `select(batch)` restricts the next evaluations
to a batch; the value and gradient are means over it. Deterministic
solvers never call it and see the full mean. Sampling, shuffling and
epochs belong to the stochastic loop of section I, seeded so that a run
is reproducible on any number of ranks. Initial-state controls go with
one sample, or with samples that share the initial state.

## E. Constraints

- **Bounds on controls**: C.5, from step 4.
- **Linear constraints on controls** (step 10): a fixed total mass of
  the initial state, a zero mean of an increment. They are DecLib++
  linear functionals of the control and go to the backend's linear
  constraints.
- **General constraints on controls or on the state** (step 10): a
  functional of the run (the energy at the final time, a maximum
  temperature) as an equality or inequality, through TAO's augmented
  Lagrangian (`almm`) and ROL's type E and type G methods. They need the
  constraint's value, its adjoint-run gradient, and one adjoint run per
  active constraint per iteration, which is why they come last.
- State constraints are otherwise handled as penalties, which are
  ordinary cost components.

What needs no constraint: the structure of the model. Brackets stay
skew and metric brackets stay positive for every `theta` (the components
plan's section E), and `potential` controls keep involutions, so every
iterate of an optimization is a structure-preserving model, not only
the last one.

## F. The solver interface

```cpp
namespace gemina::opt {

struct Problem {                       // built once from the `optimization` block
    std::shared_ptr<const ControlSpace> space;
    std::shared_ptr<Objective> objective;
    std::vector<std::shared_ptr<Constraint>> constraints;   // beyond bounds
};

class Solver {                         // registered by `optimization.solver.type`
public:
    virtual Requirements requirements() const = 0;   // gradient, Hessian, bounds, constraint kinds,
                                                     // sample means, block kinds, tensor layout
    virtual Result solve(Problem& problem, Controls& c, Monitor& monitor) = 0;
    virtual void save(CheckpointFile&) const;  virtual void load(CheckpointFile&);
};

}
```

- **Two kinds of backend, one interface.** ROL and TAO own their
  iteration and call the objective back. Adam, SOAP and Shampoo are
  single update rules; `StochasticLoop` owns their epochs, batches,
  learning-rate schedule, clipping and validation and presents them as a
  `Solver`. A backend is an adapter of a few hundred lines either way.
- **Matching at construction.** `requirements()` is compared with the
  problem's `capabilities()` when the problem is built, so a Newton
  method without a Hessian, a method without bounds on a bounded
  problem, Shampoo on a field block or a deterministic full-space method
  on a sampled objective fail under `--validate` with the dotted path,
  and never mid-run.
- **Monitor.** One callback per iteration from every backend: the
  iteration, value and its parts, gradient norm in the dual norm, step
  size, counts of evaluations and runs, times. It writes
  `optimization.h5`, saves the controls every so often, evaluates
  held-out samples, and can stop the solve. The statistics columns are
  the same for every backend, so sweeps compare them.
- **Stages.** `optimization.solver` may be a list run in order, each
  starting from the last one's controls: Adam to get near a minimum,
  then a quasi-Newton method on the full batch to finish, which is
  common practice for small networks in scientific machine learning
  (P.17).
- **Restart.** The first-order solvers save their whole state and
  continue identically. ROL and TAO restart from the saved controls
  with an empty quasi-Newton history; the output says so.

Backends planned and the abstraction checked against (not planned):

| Backend | Step | Notes |
|---|---|---|
| `tao` | 2 | PETSc is already a dependency |
| `adam`, `adamw`, `sgd` (native) | 2 | section I |
| `rol` | 3 | optional dependency |
| `soap`, `shampoo` (native) | 7 | section I |
| `torch` | 7 | optional: libtorch's six optimizers on tensor blocks |
| HiOp, Ipopt (large-scale nonlinear programming with general constraints) | not planned | need value, gradient, constraint Jacobian products: `Problem` has them; Ipopt is serial in the controls |
| NLopt, other derivative-free codes | not planned | values only: `Objective::value` |
| Dakota and similar black-box drivers | not planned | need no adapter: `gemina-run` with a `sensitivity` block already writes the value and gradient files they read |
| Python optimizers (SciPy, Optax, PyROL) | not planned | would need bindings of `Objective`, against an earlier decision |

## G. The TAO backend

No new dependency, and the control is already a PETSc vector.

- **Callbacks.** `TaoSetSolution` with the control vector;
  `TaoSetObjective`, `TaoSetGradient`, `TaoSetObjectiveAndGradient`;
  `TaoSetHessian` with a shell matrix whose product is
  `hessian_action`; `TaoSetVariableBounds`.
- **Inner product.** `TaoSetGradientNorm` with the block inner product,
  and the same matrix as the initial matrix of the limited-memory
  methods (`MatLMVMSetJ0`). Step 1 checks which methods honour the two
  (TAO's tutorial `ex3.c` is the reference use).
- **Methods this plan tests**: `lmvm`, `bqnls`, `blmvm` (quasi-Newton,
  the default: `bqnls`, which also handles bounds); `bnls`, `bntr`,
  `bntl` (bounded Newton with a Krylov inner solve on the Hessian
  action); `bncg`; `brgn` (regularized Gauss–Newton on the residual
  form); `pounders` and `nm` (derivative-free, for a few scalar
  parameters of a model without an adjoint); `almm` for the constraints
  of step 10. Other TAO types are reachable by name and untested.
- **Options.** `optimization.solver.tao.type` and an `options` map,
  passed to PETSc with a prefix through GEMINA-DEC's existing
  `petsc_options`, so every TAO option is available without a list here.
- **TaoTerm.** PETSc 3.25 added `TaoTerm` and `TaoAddTerm`, an
  objective as a sum of scaled, mapped terms with built-in L1 and
  quadratic terms. The manual says `TaoAddTerm` does not support the
  bounded Newton solvers, so the objective is summed on our side at
  first and `TaoTerm` is revisited for the non-smooth terms of step 10.
- **Full space.** `lcl` (state and design in one vector, with the
  constraint Jacobians in the state and the design) is not used; see O.
- **What TAO does not have**: stochastic or mini-batch methods. Neither
  the 3.25 changes nor the development changes after 3.26.2 name Adam
  or stochastic gradient methods (checked 2026-12-11).

## H. The ROL backend

- **Dependency.** ROL is now also a standalone project,
  `github.com/sandialabs/rol` (BSD-3-Clause), which needs only BLAS,
  LAPACK and CMake; it is also still a package of Trilinos.
  `GEMINA_ENABLE_ROL` (default `OFF`) finds an installation through
  `ROL_DIR`. The standalone repository showed no tagged release when
  checked, so CI builds a pinned commit and caches it (P.5).
- **`RolVector`**, a `ROL::Vector<Real>` around the control vector. Its
  linear algebra is PETSc's, so it is collective and stays on the device
  of the Kokkos backend; ROL itself never sees MPI. Two classes, primal
  and dual: `dot` of the primal one is `u^T M v`, of the dual one
  `g^T M^{-1} h`, and `dual()` converts with the Riesz map of C.4. This
  is ROL's own mechanism for function-space inner products, and with it
  ROL's trust-region and Krylov methods are mesh independent without
  further options.
- **`RolObjective`**, a `ROL::Objective<Real>`: `value`, `gradient`,
  `hessVec`, and `update` with ROL's update types (initial, trial,
  accept, revert, temporary), which map one to one onto D.1's caching.
- **Bounds.** A `ROL::BoundConstraint` subclass written with PETSc's
  pointwise vector operations. ROL's generic `ROL::Bounds` works
  through elementwise virtual calls on the vector, which would run on
  the host for distributed controls.
- **Problem and solver.** `ROL::Problem<Real>` with the objective, the
  bounds and, in step 10, linear and general constraints;
  `ROL::Solver<Real>` chooses the algorithm from the problem type and
  the parameter list.
- **Options.** `optimization.solver.rol` is copied key by key into a
  `ROL::ParameterList`, sublists as nested maps, so ROL's own
  documentation is the reference:

  ```yaml
  solver:
    type: rol
    rol:
      General: {Secant: {Type: Limited-Memory BFGS, Maximum Storage: 20}}
      Step: {Type: Trust Region, Trust Region: {Subproblem Solver: Truncated CG}}
      Status Test: {Gradient Tolerance: 1.0e-8, Iteration Limit: 200}
  ```
- **Methods this plan tests**: type U trust region with truncated CG on
  the Gauss–Newton or exact Hessian, and with limited-memory secants;
  line-search quasi-Newton; type B (bounds) Lin–Moré trust region and
  projected methods; in step 10 type E (composite-step SQP, augmented
  Lagrangian), type G, and type P (a smooth cost plus a convex
  non-smooth term, by proximal gradient and proximal Newton).
- **What ROL adds over TAO for this work**: trust-region methods built
  for inexact values and gradients, the non-smooth type P, a richer set
  of constrained methods, and its checks (`checkVector`,
  `checkGradient`, `checkHessVec`, `checkHessSym`), which the tests run
  on our adapters.
- **Parts of ROL not used.**
  - `ROL::DynamicConstraint`, `ROL::DynamicObjective` and
    `ROL::ReducedDynamicObjective` build a reduced objective from a time
    stepper's per-step residuals. Its documentation says it is set up
    for single-step integrators and piecewise-constant controls only.
    GEMINA-DEC's integrators (staggered, compositions, split,
    collocation) are differentiated by the adjoint plan's recorded step,
    with its own trajectory and checkpointing, so ROL sees the reduced
    objective only. `ReducedDynamicObjective`'s low-rank sketching of
    the state history is an idea to remember for `Trajectory`.
  - `ROL::Constraint_SimOpt` and `ROL::Objective_SimOpt` (full space):
    see O.
  - `ROL::StochasticProblem`, sample generators and risk measures
    (optimization under uncertainty): see O. The sample interface of D.4
    is what a later adapter would hand to them.
- **What ROL does not have**: Adam or any stochastic gradient method
  (its class list names none, checked 2026-12-11). Its stochastic
  optimization is sample-average and risk-averse problems solved by its
  deterministic methods.

## I. Adam, SOAP and Shampoo

### I.1 What exists (surveyed 2026-12-11)

| Library | Language | Adam | SOAP, Shampoo | MPI | Verdict |
|---|---|---|---|---|---|
| libtorch `torch::optim` (2.15) | C++ | Adam, AdamW, SGD, RMSprop, Adagrad, LBFGS | no | no; C++ has no distributed API | usable on replicated weights when we reduce the gradient ourselves |
| SOAP reference (`nikhilvyas/SOAP`, MIT) | Python | | SOAP | no | the reference to port and test against |
| Distributed Shampoo (`facebookresearch/optimizers`, BSD) | Python | | Shampoo | through `torch.distributed`: spreads the preconditioner computations of very large models over GPUs | reference only |
| NVIDIA Emerging-Optimizers (Apache-2.0) | Python | | SOAP, Shampoo, PSGD | no | reference only |
| ensmallen (BSD-3) | C++, header-only, on Armadillo | Adam and its variants (AdaMax, AMSGrad, Nadam and others), the SGD family, L-BFGS | no | no | works on Armadillo matrices: a copy of the weights each step, no distributed controls, nothing Kronecker-factored |
| Flashlight (MIT) | C++, on ArrayFire | Adam family | no | yes: gradient all-reduce through MPI | the nearest thing to "MPI-enabled C++ Adam", but a whole framework with its own tensors and autograd |
| LBANN (LLNL) | C++, MPI-native | Adam, SGD and others, and K-FAC | no | yes | trains whole networks described through its Python front end; not a library of optimizers for someone else's parameters; a deep dependency stack |
| ROL | C++ | no | no | through the vector | deterministic methods only (H) |
| TAO | C | no | no | yes | deterministic methods only (G) |

So: no maintained C++ library offers Adam, SOAP and Shampoo for use
under MPI, and I found no C++ implementation of SOAP or Shampoo at all.
The components plan found the same for libtorch.

### I.2 What "MPI-enabled" has to mean here

There are three places where parallelism enters, and only the first two
are work:

1. **Inside a gradient.** Each gradient is a forward and a backward run
   on the whole communicator. The contribution to `theta` is summed over
   ranks with one `MPI_Allreduce` (the learned-expressions plan's C.4);
   field controls are ordinary distributed vectors. This is below the
   optimizer and is the same for every backend.
2. **Across the samples of a batch.** Windows can run at the same time
   on sub-communicators, with the gradients summed over the groups
   (section J). This is in the objective, not in the optimizer.
3. **The update.** For Adam it is elementwise. For SOAP and Shampoo the
   Kronecker factors of a weight tensor are square matrices of the size
   of a layer's width (tens to a few thousand), and their
   eigendecompositions take milliseconds. There is nothing here to
   distribute for the networks of the components plan. What the update
   must be is the same on every rank, and able to act on a distributed
   block.

Distributed Shampoo's "distributed" is a fourth thing, spreading the
factor computations of models with billions of weights over workers. It
is not needed here and is left out (the components plan already said
so).

### I.3 Recommendation: write them here, on the control vector (P.7)

A small native family, `sgd`, `adam`, `adamw`, `soap`, `shampoo`,
written against section C's `ControlSpace`:

- **Vector work through PETSc.** Moments are vectors in the control
  layout; the elementwise update uses PETSc's pointwise vector
  operations. So Adam acts on a distributed field block exactly as on
  weights, in parallel and on the device, and a problem that mixes
  network weights with a field or an initial state has one optimizer.
  The components plan's design, a libtorch optimizer on rank 0, cannot
  do either and sends field controls to TAO.
- **Shaped work through the layout.** For `Tensors` blocks the
  optimizer reads the parameter layout and treats each tensor by its
  shape. Factor matrices and eigenbases are small dense arrays on the
  rank that stores the `GlobalSpace` (rank 0), with LAPACK's symmetric
  eigensolver and QR through PETSc's `petscblaslapack.h`. No new
  dependency, and no libtorch: calibrating a parametric law with Adam
  works in a build without it.
- **Block kinds.** Adam, AdamW and SGD act on every block. SOAP and
  Shampoo precondition tensors of order two and higher; vectors
  (biases), scalar blocks and field blocks get their diagonal form,
  which for SOAP is Adam. That is what the reference implementations do
  for one-dimensional parameters.
- **The algorithms** are those the components plan's section H
  specifies, feature for feature and default for default (SOAP after
  Vyas and others with its eigenbasis refresh by one power iteration and
  QR; Shampoo in the practical form of Distributed Shampoo with
  grafting, without blocking and without distributed preconditioners).
  Only what they are written on changes.
- **Around them** (`StochasticLoop`): batches and epochs, schedules
  (constant, warm-up plus cosine, step, plateau), gradient-norm
  clipping, per-block and per-tensor options (rate, weight decay on
  weights and not on biases), projection onto bounds, an optional
  running average of the controls, validation and early stopping, exact
  restart.
- **Size.** Adam is about a hundred lines, SOAP and Shampoo a few
  hundred each, plus tests against stored trajectories of the Python
  references.

The alternative the components plan chose, SOAP and Shampoo as C++
subclasses of `torch::optim::Optimizer`, is less code per optimizer
(`torch::linalg::eigh` and `qr`, libtorch's serialization) and could be
offered to others as libtorch optimizers. Against it: it needs libtorch
for any first-order training, runs on one rank's copy of the weights
only, cannot take a field block, and leaves two optimizer stacks to keep
consistent. The `torch` backend stays as an option for libtorch's own
six, and is the oracle the native Adam is tested against where the
build has libtorch.

The registry takes further update rules later (K-FAC, PSGD, Muon and
whatever comes next) without touching the loop.

### I.4 Which solver for which problem

- Mini-batch training of networks: `adam` first, `soap` or `shampoo`
  where curvature matters.
- Small networks or parametric laws on the full batch: a quasi-Newton or
  Gauss–Newton method of TAO or ROL is often faster and more accurate
  than a first-order method; stages (section F) combine the two.
- Fields and initial states: TAO or ROL with the inner product of C.4;
  Adam remains available for them.
- A model without an adjoint and a handful of scalars: TAO's
  derivative-free methods.

## J. Parallelism

- **Spatial**: every run uses the whole communicator, as now.
- **Samples** (step 9): the communicator is split into groups, each
  builds its own `Simulation` and runs its share of the batch; values
  and gradients are summed over the groups. Replicated controls
  (scalars, tensors) are broadcast to the groups. A field control would
  have a different partition in every group, so sample parallelism is
  limited to replicated controls at first and field controls evaluate
  their samples one after the other on the whole communicator (P.16).
  This stays within local MPI.
- **Determinism.** Seeds, shuffling and the dense algebra are the same
  on every rank count. Sums over ranks and groups differ in the last
  bits, and an optimization amplifies that, so tests compare a few
  iterations to a tolerance and final answers to the problem's accuracy.
- **Devices.** Vector work goes through PETSc's Kokkos vectors. The
  dense factors of SOAP and Shampoo, and ROL's and TAO's own small
  dense work, run on the host.
- **Memory.** An optimization holds the trajectory between a value and
  its gradient and, with trial caching, a second one. The run reports
  the bytes before it starts, and `trajectory` chooses memory, disk or
  binomial checkpointing as in the adjoint plan.

## K. Driver, configuration and output

A new executable, `gemina-optimize`, reads a run configuration and an
`optimization` block (P.2). `gemina-run` stays one run and keeps the
`sensitivity` block. `--validate` builds everything (the base run, the
controls, the costs, the solver), checks requirements against
capabilities, and runs nothing.

```yaml
base: run.yaml                      # mesh, model, learned, initial-conditions, timestepping
optimization:
  controls:
    - {name: initial.h, map: increment, bounds: {lower: 1.0e-3}}
    - {name: hamiltonian.topography, inner_product: {type: h1, length: 0.05}}
    - {name: forcings.0.tau, transform: log}
    - {name: learned.e_corr}
  cost:
    - {type: misfit, variables: [h], reference: {file: obs.h5}, at: [0.5, 1.0], scale: variance}
    - {type: background, control: initial.h, weight: 1.0}
    - {type: tikhonov, control: hamiltonian.topography, weight: 1.0e-4}
  hessian: gauss-newton             # exact | gauss-newton | finite-difference
  linearization: exact              # the adjoint plan's key
  trajectory: {storage: memory}     # the adjoint plan's key
  check: {gradient: true}           # dot-product and Taylor checks at the initial guess, then solve
  solver:
    type: tao
    tao: {type: bqnls, options: {tao_gatol: 1.0e-8, tao_max_it: 200}}
  output: {controls_every: 10}
```

Training is the same block with samples and a first-order solver; the
keys under `samples` are the components plan's `training.data`,
`windows`, `validation` and `on_failure`, unchanged:

```yaml
optimization:
  controls: [{name: learned.e_corr}, {name: learned.microphysics}]
  samples:
    data: [{run: reference/vortex.yaml, fields: reference/vortex/fields.h5, coarsen: 3}]
    windows: {length: 8, stride: 4}
    validation: {fraction: 0.1}
    on_failure: skip
  cost: [{type: misfit, variables: [h, m, S], at: every-step, scale: variance}]
  solver:
    - {type: soap, lr: 3.0e-3, betas: [0.95, 0.95], batch_size: 8, epochs: 200,
       schedule: {type: cosine, warmup: 100}, clip_grad_norm: 1.0}
    - {type: tao, tao: {type: lmvm}}
```

- **Output**: `optimization.h5` (section F's monitor columns, in the
  layout of the run statistics, which are HDF5 since pull request 45);
  `controls.h5` and periodic copies through DecLib++'s `CheckpointFile`,
  with XDMF for field blocks; the optimized initial state as a file that
  `initial-conditions` reads; parameter files for learned models as the
  components plan's section C has them; `optimized.yaml`, the base
  configuration with optimized scalars written in and files referenced,
  so `gemina-run optimized.yaml` reproduces the optimal run; the
  resolved configuration and provenance (with the ROL commit or PETSc
  version, and the libtorch version where used).
- **Code**: a library target `gemina_opt` holding sections C to F, the
  TAO backend and the native first-order family. It is written against
  PETSc and DecLib++ types only (no `Simulation`, no `System`), so it
  can move to DecLib++ unchanged if other codes built on DecLib++ want
  it (P.3). `RunObjective` and the driver are the GEMINA-DEC side. The
  ROL adapter is compiled with `GEMINA_ENABLE_ROL`, the `torch` adapter
  with `GEMINA_ENABLE_TORCH`; ROL's and libtorch's headers stay inside
  their adapters' sources.
- `gemina_workflows` learns the block for sweeps (solver comparisons,
  regularization weights) and collects `optimization.h5`; it still only
  writes YAML and runs executables.

## L. Tests and verification

- **Adapters on analytic problems**, with no model: a quadratic with a
  weighted inner product and bounds, and Rosenbrock, through every
  backend to the known minimizer; ROL's `checkVector` on `RolVector`
  (primal and dual) and its gradient and Hessian checks on
  `RolObjective`; TAO's gradient test. On 1, 2 and 4 ranks.
- **Mesh independence**: a field control on a sequence of refined grids;
  iteration counts of the quasi-Newton methods of both backends stay
  level with the `l2` inner product and grow without it.
- **Protocol**: the cache serves a gradient after a value without a
  second forward run; a rejected trial restores the accepted point; an
  infinite value is survived by each backend's globalization; the frozen
  step is the same in every evaluation.
- **Twin experiments** in `workflows/verification/`, each generating its
  data with a known control and recovering it:
  1. the initial tracer of linear advection: a linear-quadratic problem,
     so Newton–Krylov converges in one outer iteration and the answer is
     checked against the normal equations;
  2. the initial fields of Maxwell with `B = dA`, checking `dB = 0` at
     every iterate, and a permittivity inclusion with bounds;
  3. the initial height and the topography of thermal shallow water;
  4. a scalar with a known optimum (the components plan's one-parameter
     forcing), with a derivative-free method too;
  5. the training twins of the components plan.
- **Agreement**: TAO and ROL reach the same minimizer on 1 to 4, each
  with a quasi-Newton and a Newton–Krylov method.
- **First-order family**: the components plan's optimizer tests (SOAP
  with identity bases equals AdamW; stored trajectories of the Python
  references; a quadratic and Rosenbrock; exact restart), plus: native
  Adam equals `torch::optim::Adam` to round-off where the build has
  libtorch; Adam on a field block gives the same iterates on 1, 2 and 4
  ranks to a tolerance; a mixed problem (weights and a field) runs.
- **Configuration**: every mismatch of section F under `--validate`.
- **Cost**: the report gives, per study, runs per iteration and the
  optimizer's own share of the time.

## M. Order of work

Each step is its own pull request on a new branch, run on Chris's go.
"Adjoint step n" is a step of the adjoint plan, "components step n" of
the components plan.

1. **Study.** In `tools/studies/optimization/`, no library code:
   standalone ROL built in a cloud session and in CI; a PETSc-backed
   `ROL::Vector` with primal and dual inner products; TAO with the
   gradient norm and the initial quasi-Newton matrix; both on a
   quadratic over a DecLib++ form space under refinement and on
   Rosenbrock; what each does with an infinite value; LAPACK through
   PETSc for a SOAP update. Findings recorded, and anything this plan
   assumed wrongly corrected here.
2. **Core, TAO and Adam.** `gemina_opt`: `ControlSpace`, `Objective`,
   `Problem`, `Solver`, the monitor and output; the TAO backend
   (quasi-Newton, bounds, the inner product, derivative-free methods);
   native `sgd`, `adam`, `adamw` with `StochasticLoop` and schedules;
   `gemina-optimize` on analytic objectives and on values-only
   objectives of forward runs, with scalar controls written into the
   run's configuration: derivative-free calibration, which needs nothing
   from the other plans (P.13).
3. **ROL.** `GEMINA_ENABLE_ROL`, `RolVector`, `RolObjective`, bounds,
   the parameter list, CI; the tests of step 2 through ROL.
4. **Initial conditions.** `RunObjective` on `ReducedFunctional`; the
   `identity` and `increment` maps; `l2` and `h1` inner products; bounds;
   `background` and `tikhonov`; caching and the frozen step; the
   advection twin; the optimized initial state as output. Needs adjoint
   step 1.
5. **Newton–Krylov.** Hessian actions through both backends,
   Gauss–Newton as the default, the residual form and `brgn`; the
   `potential` map and the Maxwell initial-field twin. Needs adjoint
   steps 2 and 4.
6. **Coefficients.** Scalar and field parameters as controls,
   transforms, block scales, mixed problems; the permittivity,
   topography and scalar twins. Needs adjoint steps 3 and 5.
7. **SOAP and Shampoo; fits without the model.** The two optimizers
   with their tests, per-tensor options, exact restart, the `torch`
   adapter; pointwise fits (the components plan's F.3) as a problem
   whose objective is a regression. This is components step 7 on this
   layer, and like it needs nothing from the adjoint plan.
8. **Training through the model.** `learned.<name>` controls, windows
   as samples, the failure path, validation, stages. This is components
   step 8 on this layer. Needs components steps 2 to 4.
9. **Sample parallelism.** Groups on sub-communicators for replicated
   controls (components step 9).
10. **Constraints and non-smooth terms.** Linear and general
    constraints (TAO `almm`, ROL types E and G), L1 and total variation
    (ROL type P, `TaoTerm`), `profile` controls of the initial
    condition.
11. **Wrap-up.** Theory and user-guide pages, example configs, the
    verification studies in the report, `README.md`, remaining items in
    `TODO.md`. This file is kept, with a note at its top on what was
    built and where it differs from the plan.

Steps 1 to 3 can start now: they depend on no open plan. Steps 4 to 6
follow the adjoint plan; 7 can run any time after 2; 8 and 9 follow the
components plan; 5, 6, 7 and 10 are independent of each other.

## N. What this plan takes over, and what it asks of the other plans

1. **The components plan, sections G and H.** If this plan is accepted,
   its `Objective` and `Optimizer` classes become section D's
   `Objective` and section F's `Solver`; `gemina-train` and the
   `training` block become `gemina-optimize` and the `optimization`
   block with `samples` (K); its `TorchOptimizer` becomes the optional
   `torch` backend; SOAP and Shampoo are written natively (I.3) and not
   as libtorch subclasses; its `tao` optimizer is section G. Its steps
   7, 8 and 9 are this plan's 7, 8 and 9. Everything else in it stands:
   the components, the `learned` block, the data, windows, loss, failure
   path and tests. Its questions L.13 to L.17 are touched by this
   plan's P.2, P.7 and P.16; its L.8 (training in C++) and L.18 (the
   feature sets of SOAP and Shampoo) stand.
2. **The adjoint plan**, on `ReducedFunctional`: a value without a
   gradient; a combined value and gradient; the caching protocol of
   D.1; a failure reported and not aborted; a start from a given state
   for a given number of steps (a window); the time step taken as data
   from outside (D.1), given that runs can now be adaptive; the residual
   form of misfit costs (the tangent run's observations as a vector);
   and bounds metadata reduced to what `ControlSpace` holds. Its
   question K.10 (TAO in the driver, later) is answered by P.2.
3. **The differentiation plan**: the inner products as matrices or
   shell matrices that TAO and ROL can apply (`riesz()` exists as a
   function); pointwise vector operations valid on a `GlobalSpace`
   block of a `MultiForm`'s vector. Its section K (what optimization
   will need) is otherwise met as written.
4. **The learned-expressions plan**: nothing new. The parameter layout
   (its N.23) is what I.3 reads, and `FieldModel` parameters are a
   `Field` block here.

## O. Not in this plan

- **Full-space (all-at-once) methods**, where the state is an
  optimization variable and the model a constraint (TAO's `lcl`, ROL's
  SimOpt interface). With explicit integrators the state is eliminated
  at the cost of a run and the full space has one unknown per step and
  cell; it pays for steady or implicit problems. The differentiation
  plan's section K keeps the door open.
- **Time-dependent and boundary controls**: they follow the adjoint
  plan's later work (C.6).
- **Optimization under uncertainty and risk measures** (ROL's
  stochastic problems), **optimal experimental design**,
  **weak-constraint 4D-Var and multiple shooting**, **shape
  optimization**, **multi-objective problems**.
- **Sensitivities of compressible Euler**: deferred by the adjoint
  plan. Until then Euler has derivative-free calibration (step 2) and
  offline fits of an equation of state (step 7).
- **Global optimization**: every method here is local; several starts
  are a sweep of `gemina_workflows`.

## P. Open questions, with recommendations

1. **One optimization layer.** Inversion, calibration and training on
   one problem description and one solver interface, replacing the
   optimizer interface of the components plan's section H (N.1)?
   *Recommended: yes. They differ in the controls and in how the cost is
   summed, and a mixed problem (weights with a field or an initial
   state) is otherwise nobody's.*
2. **Driver.** One executable `gemina-optimize` with an `optimization`
   block, of which training is a case, or `gemina-train` kept as a
   second executable for sampled problems?
   *Recommended: one executable and one block. A `training` block and
   the name `gemina-train` can stay as aliases if you prefer the word.*
3. **Where the layer lives.** A `gemina_opt` target here, written
   against PETSc and DecLib++ types only, or in DecLib++ from the start
   (other codes on DecLib++ would use it too), or a repository of its
   own?
   *Recommended: here, kept free of GEMINA-DEC types so it can move
   down later. This project drives GEMINA-DEC, and the design is not
   settled enough to freeze as a DecLib++ interface.*
4. **Reduced space only.** Full-space methods left out (O)?
   *Recommended: yes.*
5. **ROL's source.** The standalone `sandialabs/rol` at a pinned
   commit, or ROL from a Trilinos installation?
   *Recommended: standalone, pinned, built in CI and cached; a Trilinos
   installation accepted through the same `ROL_DIR`. Standalone needs
   only BLAS and LAPACK, which PETSc brings.*
6. **Order of the two backends.** TAO in step 2 and ROL in step 3, or
   ROL first?
   *Recommended: TAO first. It needs no new dependency, so the core is
   built and tested before a second library enters; ROL follows at once
   against the same tests.*
7. **Adam, SOAP and Shampoo.** Written here on the control vector with
   LAPACK (I.3), or as libtorch subclasses on rank 0 with the gradient
   reduced by MPI (the components plan's H), or wait for a library?
   *Recommended: written here. No library offers them (I.1), they are
   small, and only this form handles distributed blocks and builds
   without libtorch. The `torch` backend stays for libtorch's own six.*
8. **Inner products.** `l2` (the diagonal Hodge star) by default for
   field blocks, `h1` as an option, Euclidean for scalars and weights,
   and every solver working in them?
   *Recommended: yes.*
9. **Bounds and transforms.** Both offered: bounds for fields with the
   bounded methods, transforms for positive scalars, projection for the
   first-order methods?
   *Recommended: yes.*
10. **Initial-condition maps.** `identity` and `increment` in step 4,
    `potential` in step 5, `profile` parameters in step 10?
    *Recommended: yes, in that order.*
11. **Regularizers.** `background`, `tikhonov` (`l2`, `h1`) and
    smoothed total variation as cost components; exact L1 and total
    variation with the non-smooth solvers of step 10?
    *Recommended: yes.*
12. **The time step.** Resolved once at the initial guess, held for
    every evaluation, and `timestepping.adaptive` refused in an
    optimization?
    *Recommended: yes. It extends the adjoint plan's K.11 to the
    adaptive runs that came after it.*
13. **Derivative-free calibration early.** Values-only objectives with
    TAO's `pounders` and `nm` in step 2, before any adjoint exists?
    *Recommended: yes. It is small, it exercises the driver, the
    configuration and the outputs on real models at once, and it is the
    only optimization compressible Euler gets for a while.*
14. **Failed runs.** Reported as an infinite value to line searches and
    trust regions, skipped or backtracked in mini-batch loops?
    *Recommended: yes.*
15. **Default Hessian.** `gauss-newton` in an optimization (the adjoint
    plan's default for a single Hessian-vector product is `exact`)?
    *Recommended: yes; `exact` on request.*
16. **Sample parallelism.** Replicated controls only at first, field
    controls one sample after the other?
    *Recommended: yes.*
17. **Solver stages.** A list of solvers run in order?
    *Recommended: yes; it is a loop over section F's interface.*
18. **Constraints.** Bounds from step 4, linear and general constraints
    in step 10, state constraints as penalties until then?
    *Recommended: yes.*
19. **Other backends.** None beyond ROL, TAO, the native family and the
    `torch` adapter for now, with the table of section F as the check
    that the interface does not exclude them?
    *Recommended: yes. If one is wanted soon, say which, and the study
    of step 1 includes it.*
20. **Names.** `gemina-optimize`, the `optimization` block and its keys
    (`controls`, `cost`, `samples`, `solver`, `hessian`, `check`), the
    target `gemina_opt`, the namespace `gemina::opt`,
    `GEMINA_ENABLE_ROL`, and this file's name.
    *Recommended: as written.*

## Q. Sources

Checked on 2026-12-11.

- ROL: <https://github.com/sandialabs/rol> (standalone repository,
  BSD-3-Clause, BLAS and LAPACK only, no tagged release shown in the
  copy of the page read);
  <https://rol.sandia.gov/>; class documentation
  <https://docs.trilinos.org/dev/packages/rol/doc/html/namespaceROL.html>
  and
  <https://docs.trilinos.org/dev/packages/rol/doc/html/classROL_1_1ReducedDynamicObjective.html>;
  the 2024 Trilinos user group update (algorithm types U, B, E, G, P)
  <https://trilinos.github.io/pages/community/trilinos_user_meetings/TUG_2024/2024-10-22/06a_ROL-main.pdf>;
  the 2026 update that names the standalone project
  <https://trilinos.github.io/pages/community/trilinos_user_meetings/HPSF-TUG_2026/HPSF_TUG_Update_Perego.pdf>.
  Javeed, Kouri, Ridzal and von Winckel, "Get ROL-ing: An Introduction
  to Sandia's Rapid Optimization Library" (2022).
- TAO: the manual <https://petsc.org/main/manual/tao/>; changes in 3.25
  (`TaoTerm`, `TaoAddTerm`) <https://petsc.org/main/changes/325/>;
  development changes <https://petsc.org/main/docs/changes/dev>;
  <https://petsc.org/main/manualpages/Tao/TaoSetGradientNorm/>.
- libtorch's optimizers, SOAP and Shampoo: section M of the components
  plan.
- NVIDIA Emerging-Optimizers:
  <https://docs.nvidia.com/nemo/emerging-optimizers/latest/>.
- ensmallen: <https://ensmallen.org/docs.html>.
- Flashlight: <https://github.com/flashlight/flashlight>,
  <https://fl.readthedocs.io/en/latest/dist.html>.
- LBANN: <https://github.com/llnl/lbann>, <https://lbann.readthedocs.io/>.
- Zhang, Constantinescu and Smith, "PETSc TSAdjoint" (arXiv:1912.07696),
  the adjoint plan's reference.
