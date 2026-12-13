# Plan: data-driven model components

This file is a plan, not documentation. It describes how GEMINA-DEC gets
data-driven (learned) pieces of a model: Hamiltonians and energy terms,
forcing functions, material coefficients and dissipation coefficients
whose values come from a parameterized model, a neural network or a
simpler parametric family, with trainable parameters `theta`.

All of these are the same kind of object: a data-driven form or
expression. The mechanism is in DecLib++ and is planned in
`plans/TODO-learned-expressions.md` of that repository ("the DecLib++
plan"): a pointwise learned map as a node of `declib::Expr` graphs, its
backends (libtorch, parametric C++ families, one value per site), heads
that enforce structure, the Hodge stars that take a learned coefficient,
and every derivative in the parameters and the inputs. This plan covers
what GEMINA-DEC adds: the components, their configuration, what stays
exact, the parameters as controls of a sensitivity run, and training: the
data, the loss and the optimizers.

It builds on `TODO-adjoints.md` ("the adjoint plan"), which gives the
gradient of a cost of a whole run with respect to controls, and names
`ReducedFunctional` as the seam for optimization. Training a data-driven
component is PDE-constrained optimization with `theta` among the
controls. Neither that plan nor the DecLib++ plan designs the
optimization, so it is planned here: the training problem in section G
and the optimizers in section H (libtorch's own, SOAP and Shampoo, which
libtorch does not have and which are written here, and TAO).

Sections G and H and the items marked "(from the training plan)" come
from a second plan, written separately for the same request and merged
into this one on 2026-12-11 (pull request #38, closed).

Section L holds the open questions, each with a recommendation. When the
work is done this file stays in `plans/`, marked finished at the top, and
`TODO.md` keeps what remains.

Decisions that stay from earlier work: local MPI only, no Python
bindings of GEMINA-DEC, forcings are terms outside the brackets.

Contents

- A. What a data-driven component is here
- B. What exists now
- C. Models and their configuration
- D. The components
- E. What holds for every `theta`
- F. Parameters as controls, and fitting without the model
- G. Training through the model
- H. Optimizers
- I. Differentiability each use needs
- J. Tests and verification
- K. Order of work
- L. Open questions, with recommendations
- M. Sources for the optimizers

---

## A. What a data-driven component is here

A component (a Hamiltonian, a forcing, a bracket coefficient) builds part
of its `declib::Expr` graph from a learned map
`y_i = N(theta; f_i)`, evaluated point by point at cell centres or
vertices on inputs `f` taken from the state. Everything else about the
component is unchanged: it is registered, configured from YAML and
validated like any other, and a model mixes data-driven and conventional
components freely.

| Component | Inputs | Output of the model | Use |
|---|---|---|---|
| material (`epsilon`, `mu`, a conductivity) | coordinates, given fields | positive scalar or positive definite tensor | coefficient of a DecLib++ Hodge star |
| energy term | point values of the state | an energy density `e` | a term of the Hamiltonian; its gradient enters the brackets |
| equation of state | `rho`, `eta` | the specific internal energy `e(rho, eta)` | the `compressible-euler` Hamiltonian and its thermodynamics |
| forcing | point values of the state, time | tendencies, or fluxes | a term of the right-hand side outside the brackets |
| dissipation coefficient | point values of the state | non-negative scalar or positive semi-definite tensor | the coefficient a metric bracket freezes |

"Data-driven" does not have to mean a network. A classical law with
trainable constants (a relaxation time, a ratio of specific heats, a
polynomial coefficient) is a model of the parametric C++ family of the
DecLib++ plan, runs in Kokkos kernels and needs no libtorch. It goes
through the same components, and is the first thing each step builds
and tests (L.3).

## B. What exists now

- **Components are imperative.** `Hamiltonian::gradient`,
  `Forcing::apply` and the brackets compute their pointwise physics in
  host loops. The adjoint plan (its section C, question K.1) ports them
  to DecLib++ expressions that the forward code also evaluates. A learned
  map is a node of such an expression, so this plan follows that port,
  model by model.
- **One Hamiltonian per model** (`model.hamiltonian`), with duties beyond
  value and gradient: `max_wavespeed`, `separable`, `discretize`,
  `restore_local_energy`, `constrain`, statistics.
- **Materials** of `maxwell` are numbers or scalar profile blocks
  (`make_scalar_field`), turned into immutable DecLib++ `Material`s.
- **Equations of state** are fundamental relations `e(rho, eta)` behind
  `EquationOfState`, called point by point, with second derivatives and
  inversions.
- **Forcings** are terms of their own with a YAML type; `three-way-physics`
  is the one with state-dependent pointwise physics.
- **Metric brackets** freeze their coefficients in `prepare`, so their
  symmetry, positivity and degeneracy hold for whatever non-negative
  coefficient they are given.
- **Sensitivities** are planned, not built: the `sensitivity` block,
  `SensitivityRun`, `ReducedFunctional`, controls as one
  `declib::MultiForm`. Compressible Euler is outside the adjoint plan's
  steps (its K.8).
- **Python** only writes YAML and runs the driver. There are no bindings.

## C. Models and their configuration

Models are declared once, by name, in a top-level block, and components
refer to them:

```yaml
learned:
  eps_field:
    backend: mlp                 # mlp | convex-mlp | file | field | a registered parametric family
    hidden: [32, 32]
    activation: tanh
    head: {type: bounded, min: 0.5, max: 8.0}
    parameters: {seed: 1}        # or {file: eps_field.h5}
    precision: double
```

- The block builds DecLib++ `learn::Model`s through their C++
  constructors, so a run needs no Python. `backend: file` loads a module
  exported from Python by `declib.learn.export`.
- Input and output counts are not written here; the component that uses
  the model fixes them, and a mismatch (also with a loaded file) is a
  `ConfigError` with the dotted path.
- `gemina-run --validate` also checks: a libtorch backend in a build
  without libtorch; a head that does not fit the use (a material needs a
  positive head, a full tensor the positive definite one, an energy term
  a smooth model); a model not differentiable to the order the
  integrator or the `sensitivity` block asks for (section I); a loaded
  module with layers whose output depends on the batch (batch
  normalization, dropout), since a batch is a rank's subdomain and the
  model would depend on the partition.
- One model may serve several components (the same `theta`), and the
  parameters of every model are named controls (section F).
- Parameters are read from and written to HDF5 through DecLib++'s
  `CheckpointFile`, with the model description as attributes. The run
  metadata records the description and a hash of the parameters.
- The build option `GEMINA_ENABLE_TORCH` follows DecLib++'s
  `DECLIB_ENABLE_TORCH`; without it the parametric and field backends
  remain.

## D. The components

### D.1 Learned materials

Wherever a component takes a scalar profile for a material, it also takes

```yaml
hamiltonian:
  type: maxwell
  epsilon: {type: learned, model: eps_field, inputs: [x]}
  mu: 1.0
```

and builds its star as a DecLib++ `MaterialHodgeStar` with the
coefficient expression in place of an immutable `Material`. `inputs` name
coordinates and given fields, so the coefficient is static: it is
evaluated once per `theta`, the stars are assembled once per run, and a
forward run costs what it costs now. `tensor: diagonal | full` asks for a
tensor coefficient where the star scheme takes one. `discretize`
(`D = eps E`) uses the same coefficient.

A material that depends on the state is not offered inside a
Hamiltonian: there the energy route of D.2 is the consistent one (the
DecLib++ plan's D.2 and N.6).

### D.2 Learned energy terms

```yaml
hamiltonian:
  type: sum
  terms:
    - {type: thermal-shallow-water, topography: 0.0}
    - {type: learned-density, model: e_corr, inputs: [h, s], normalize: {h: 1.0, s: 1.0}}
```

- `sum` adds Hamiltonians: values and gradients add, variables are the
  union, `max_wavespeed` and the other duties are combined as below.
- `learned-density` is `H_theta = integral e_theta(f)`, a DecLib++
  `ComposedFunctional`. Its inputs are named point fields (D.5). Its
  gradient, which the brackets pair, comes from DecLib++ as the
  derivative of the same model.
- `normalize` selects the head that gives the term zero value and zero
  gradient at a reference state, so a known rest state of the base model
  stays at rest for every `theta`.
- Duties of a Hamiltonian for a learned term: `max_wavespeed` from the
  local Hessian of `e` (a bound per cell, computed when the Hessian is);
  `polynomial_degree` is -1; `separable` from the declared inputs;
  `restore_local_energy` by a scalar Newton iteration per cell on the
  model, available when the energy is convex in the entropy input;
  `discretize` and `constrain` are left to the base terms.

### D.3 A learned equation of state

```yaml
hamiltonian:
  type: compressible-euler
  eos: {type: learned, model: eos_net}       # e(rho, eta), head: convex
```

One model gives the fundamental relation `e(rho, eta)`; temperature,
pressure, chemical potential, sound speed and heat capacity are its
derivatives, so the thermodynamics are consistent by construction, and a
convex head gives a positive heat capacity and a real sound speed for
every `theta`. The inversions of `EquationOfState` (entropy from
`(rho, p)`, the state from `(mu, T)`) are Newton iterations on the model.

Convexity is asked of `e` in the specific volume and entropy, together
with growth in the entropy (a positive temperature). It is also what
makes the system hyperbolic, what makes `(mu, T)` invertible for the
Gibbs–Duhem face means, and what lets the conserved energy bound the
solution. A smaller first case needs no network (from the training
plan): `type: learned-gruneisen`, the family
`e = e_c(rho) + c_v T`, `T = exp(L(rho) + eta / c_v)` that
`GruneisenEquationOfState` already implements, with the cold curve `e_c`
and `L` as parametric or one-input learned curves. A positive temperature
and heat capacity hold by form, the closed-form inversions are reused,
and only the sound speed needs a check.

`EquationOfState` is called point by point today, which a network cannot
afford, so this needs the thermodynamics of `compressible-euler` and of
the brackets that read them as expressions or batched calls first: array
versions of `evaluate` and `response` (the scalar ones stay, and the
defaults loop over them, so the seven analytic equations of state do not
change), and the three inversions, `restore_local_energy` included,
written once as a safeguarded Newton iteration over all points at a time. The
adjoint plan leaves Euler out of its steps, so a learned equation of
state is at first used forward, with parameters fitted offline to
equation-of-state data (F.3), and becomes trainable through the model
when Euler gets sensitivities (L.6).

### D.4 Learned forcings

```yaml
forcings:
  - type: learned
    model: microphysics
    inputs: [h, s, qv, qc, qr, b]
    outputs: [Qv, Qc, Qr, S]
    conserve: [[Qv, Qc, Qr]]            # exchange head: these tendencies sum to zero cell by cell
    limit: {Qc: tau, Qr: tau}           # cannot remove more than is present over tau
    scale: h                            # tendencies of densities = h times the model's output
```

- A `Forcing` whose expression is a learned map from named point fields
  to tendencies of state variables. `form: flux` makes the model's output
  the proxy of a flux, discretized with DecLib++'s `ProxyDiscretization`
  and put under `d`, which conserves the total for every `theta`.
- It is a term of its own, so `split` integrators advance it separately,
  and a known forcing plus a learned correction are two entries of the
  list. It reports `staggered()` only when its inputs are the time alone.
- Accumulator variables for budgets (the mechanism `Forcing::variables`
  has) are declared by `budgets: [...]`. Two are offered for every
  learned forcing: its work `<dH, f>` and its entropy source `<dS, f>`.
  With the work, `H(t) - H(0)` closes to the integrator's accuracy, and
  exactly with `energy-conserving` and `forcings: midpoint`, whose energy
  change is the forcing's work with the averaged gradient.
- The integrator rules do not change: a state-dependent forcing is
  advanced by Runge–Kutta stages, by `split` (with `subcycles` when a
  learned relaxation is stiff) or by `energy-conserving` with
  `forcings: midpoint`, and the staggered methods refuse it.

### D.5 Named point fields

Components choose inputs by name. A Hamiltonian publishes the point
fields it defines, as expressions at the cell centres (`h`, `s = S/h`,
`u`, `|u|^2`, `qv = Qv/h`, `b`; `rho`, `eta`, `T`, `p`; `|D|^2`,
`|B|^2`), next to the built-in ones (`x`, `t`, the state variables as
densities). `--list-components` prints them per Hamiltonian, and an
unknown name is a `ConfigError`. Vector quantities enter through their
invariants unless a component asks for components.

### D.6 Learned dissipation coefficients

```yaml
metric_brackets:
  - type: viscous-regularization
    coefficient: {type: learned, model: nu_net, inputs: [rho, T, grad_u_norm]}
```

A metric bracket takes a learned coefficient where it takes a constant or
a computed one: the viscosity and heat conductivity of
`viscous-regularization`, the conductivities and relaxation coefficients
of `dissipative-em`. The model's head makes it non-negative (or positive
semi-definite), and the bracket freezes it in `prepare` as it freezes
every coefficient.

## E. What holds for every `theta`

The reason to put the learned parts where this plan puts them:

- **A learned Hamiltonian is a Hamiltonian.** The brackets pair the
  gradient of whatever `H` they are given, and their skewness does not
  depend on it, so the energy `H_theta` is conserved by the semi-discrete
  model for every `theta`, and by the energy-conserving integrators to
  the accuracy they reach for the existing non-polynomial Hamiltonians:
  the quadrature error of the averaged gradient, with an explicit
  `quadrature_points`, and round-off with `solver: sweeps`, which uses
  values of `H` alone and needs a local energy with a positive
  temperature. Casimirs of the bracket (mass, total entropy) are
  conserved as now. The conserved energy is the learned one; training
  decides how close it is to the physical one.
- **What a learned Hamiltonian does not give by itself**: a positive
  temperature, which the metric brackets need for their entropy
  production, and convexity, which gives a real sound speed and
  stability. Both come from the head (convex, increasing in the entropy
  input), not from the bracket; without such a head the run reports the
  smallest temperature and squared sound speed and stops when one is not
  positive.
- **A learned material keeps Maxwell's structure**: `dB = 0`, Gauss's
  law and the energy `1/2 <D, star_{1/eps} D> + 1/2 <B, star_{1/mu} B>`
  with positive definite stars, for every `theta`.
- **A learned dissipation coefficient cannot violate the second law**:
  the metric bracket is symmetric, positive semi-definite and degenerate
  for any non-negative coefficient, so entropy production is
  non-negative and energy is conserved.
- **A learned forcing** breaks the bracket guarantees by design, as every
  forcing does. What it conserves is what its heads say: totals under
  `conserve` or `form: flux`, non-negativity under `limit`.

These are tested with random parameters, not trained ones (section J).

## F. Parameters as controls, and fitting without the model

### F.1 Controls

The parameters of a model are a control of the adjoint plan's
`sensitivity` block, by name:

```yaml
sensitivity:
  mode: adjoint
  cost: [{type: misfit, variables: [h], reference: {file: obs.h5}, at: [0.5, 1.0]}]
  controls: [learned.e_corr, learned.eps_field]
```

Each is a leaf of a DecLib++ `GlobalSpace`, so the controls stay one
`MultiForm`, and `ReducedFunctional` returns the gradient (and
Hessian-vector products) with respect to `theta` in the same layout.
`gradient.h5` holds it next to the field gradients.

### F.2 Static coefficients stay out of the time loop

For a coefficient that depends on `theta` and fixed fields only, the
backward run accumulates the covector at the coefficient (one field),
and the model is differentiated once after the run. The adjoint plan's
`mu` accumulation gets this cut from DecLib++; a run reports how many
model evaluations and reverse passes it made.

### F.3 Fitting without the model

Parameters can be fitted to pointwise data with no PDE solve: an
equation-of-state table, coefficients measured in a finer simulation, the
output of an existing parameterization. It needs no adjoints, and it is
how a learned component is first used and how training through the model
is initialized. Two routes (L.13):

- `gemina-train` with `mode: pointwise` (section G), in C++ with the
  optimizers of section H. It needs no export step and no Python, and it
  is how those optimizers are exercised before any adjoint exists.
- `gemina_workflows.learn`, in Python with plain `torch` on the module
  that `declib.learn.export` round-trips, writing the parameter file a
  run reads. It needs no bindings of GEMINA-DEC.

## G. Training through the model

(From the training plan.) With the step map `x_{n+1} = N_n(x_n, theta)`
of the adjoint plan, reference data `y`, and windows `w` of a few steps
each that start from reference states,

    L(theta) = 1/|B| sum_{w in B} sum_n w_n r(x_n^w(theta), y_n^w) + R(theta),

and the gradient is the adjoint plan's `dJ/dp`: one forward and one
backward run per window through `ReducedFunctional`. Nothing in it is
new beyond section F; what is new is everything around it.

**Driver.** A new executable, `gemina-train`, reads a run configuration
and a `training` block (L.14). `gemina-run` stays one run, and the
adjoint plan's `sensitivity` block stays there. `--validate` builds
everything, checks the data against the mesh and variables and the
differentiability of model and integrator (section I), and runs nothing.

```yaml
base: run.yaml                    # mesh, model, the `learned` block, timestepping
training:
  mode: trajectory                # pointwise | trajectory
  parameters: [learned.e_corr, learned.microphysics]     # the others stay fixed
  data:
    - {run: reference/vortex.yaml, fields: reference/vortex/fields.h5, coarsen: 4}
  validation: {fraction: 0.1}
  windows: {length: 8, stride: 4, lengthen: {every: 50, by: 4, max: 32}}
  loss:
    - {type: misfit, variables: [h, m, S], at: every-step, scale: variance}
  batch_size: 8
  epochs: 200
  optimizer: {type: soap, lr: 3.0e-3, betas: [0.95, 0.95], precondition_frequency: 10}
  schedule: {type: cosine, warmup: 100}
  clip_grad_norm: 1.0
  on_failure: skip
  checkpoint_every: 10
  seed: 0
```

**Modes.** `pointwise` is the fit of F.3: a regression of one model
against tables, with libtorch's own gradient (or the model's adjoint
product for a parametric family). `trajectory` is the problem above.

**Reference data** (`training.data`, a list):

- a stored GEMINA-DEC run: its configuration and `fields.h5`, read at its
  stored times; from a finer grid with `coarsen: r`, the restriction of
  the cochains to a nested coarser grid (sums of fine cells and faces
  over each coarse one), which keeps every conserved integral exactly.
  This is DecLib++'s `Restriction` (the DecLib++ plan's L.2 and step
  9). It is exact for any integer ratio for variables on the primal
  complex and for odd ratios only for variables on the dual complex, so
  a model in the Yee layout coarsens by 3 or 5, and an even ratio there
  is a `ConfigError`;
- an exact solution, through the initial condition's fields at `t > 0`;
- for `pointwise`: tables in HDF5.

**Windows.** A window is a start time in a reference trajectory and `K`
steps. Its initial state is the reference state (the discrete cochains),
its observations are reference states at chosen steps. `length`,
`stride`, and a schedule that lengthens windows as training proceeds.
The time step is fixed and divides the data spacing (the adjoint plan's
K.11). Windows are short, so the trajectory is kept in memory.

**Loss.** A list of the adjoint plan's cost functionals, summed: misfits
in the DecLib++ inner product of chosen variables at the observed steps,
each scaled by the variance of its variable in the data; optional
penalties as cost components (a time-integrated cost, the distance of
`theta` from its initial value).

**Batches.** An optimizer step uses `batch_size` windows and the mean of
their gradients. Each window is one forward and one backward run on the
whole communicator, one after the other; systems are built once per
distinct mesh and reused, and static coefficients (F.2) are evaluated
once per `theta`, not once per window. Running the windows of a batch at
the same time on sub-communicators comes later (L.17); `Simulation`
already takes its communicator, and this stays within local MPI.

**Failed runs.** A model in training can drive a run out of its
admissible set (a nonpositive temperature, a NaN). That must not end the
training. Today a failure on one rank of several aborts the job
(`MPI_Abort`), so `Simulation` gets a collective failure path: the check
is reduced over the ranks and every rank leaves the step together. The
window then counts as failed: `on_failure: skip` drops it from the batch
and counts it, `backtrack` halves the last update and retries, and
training stops after a set number in a row.

**Validation and output.** Held-out windows are evaluated every
`validate_every` steps (values only); the best parameters are kept.
`training.csv` has the step, epoch, loss and its parts, gradient norm,
learning rate, failed windows and times. Checkpoints hold the parameters
(the files of section C), the optimizer's state and the position in the
data, so a run restarts exactly. `run-metadata.yaml` records the
libtorch version and the seed next to the parameter hashes.
`gemina_workflows` learns to produce reference data sets and training
configurations and to collect the curves; it still only writes YAML and
runs executables.

**Not chosen: a Python training loop.** `torch.optim` in Python around
DecLib++'s `as_torch_function` would need Python bindings of
`ReducedFunctional`, which GEMINA-DEC does not have by an earlier
decision. The request was for libtorch as the C++ backend and for its
optimizers, so the loop is in C++ (L.8).

## H. Optimizers

(From the training plan.) One interface, a registry by
`training.optimizer.type`, two families:

```cpp
class Objective {      // the batch loss: a ReducedFunctional per window, or the pointwise loss
    virtual Real value_and_gradient(const Controls& c, Controls& g) = 0;
};
class Optimizer {
    virtual void step(Objective& f, Controls& c) = 0;   // may evaluate f more than once (L-BFGS)
    // state save and load, statistics
};
```

**1. libtorch optimizers** (`TorchOptimizer`, an adapter around any
`torch::optim::Optimizer`).

- **Shaped parameters.** Shampoo and SOAP precondition a weight matrix
  from the left and from the right, which a flat control vector cannot
  express. The adapter therefore gives the optimizer one tensor per
  parameter tensor of each model, with its shape, as a view of that
  model's block of the control vector on rank 0 (`from_blob`; the PETSc
  vector stays the truth, as the DecLib++ plan's G.3 has it). The views
  are built from the layout in the model description, which lists each
  tensor's name, shape and offset in `theta` (the DecLib++ plan's C.4).
- **A step** is a closure that evaluates the objective, copies the
  control gradient into each tensor's `grad`, and returns the loss; then
  `optimizer.step(closure)`. The optimizer runs on rank 0 only (L.15),
  so no rank can drift from another through an eigendecomposition, and
  the changed leaf reaches the other ranks as any change of a
  `GlobalSpace` leaf does.
- **From libtorch's core**, which in PyTorch 2.15 has exactly these six
  (checked in its headers on 2026-12-11): `adam`, `adamw`, `sgd`,
  `lbfgs`, `rmsprop`, `adagrad`.
- **Not in libtorch, nor in PyTorch's Python core: `soap` and
  `shampoo`.** Both are written here, in C++, as subclasses of
  `torch::optim::Optimizer` with their own options and per-parameter
  state classes (and `serialize`, so saving and restarting work as for
  the core ones). They use `torch::linalg::eigh` and `qr`, in double
  precision.
  - `soap` (Vyas and others, 2024), ported from the authors' reference
    implementation (MIT licence): per tensor, moving averages `L`, `R` of
    `G G^T` and `G^T G` (one per mode for higher-order tensors); their
    eigenbases, from an eigendecomposition the first time and one power
    iteration with a QR factorization every `precondition_frequency`
    steps after; Adam's two moments in the rotated basis, with bias
    correction and decoupled weight decay; the first step only gathers
    statistics; vectors (biases) get plain Adam unless `precondition_1d`;
    a mode larger than `max_precond_dim` is not rotated; `merge_dims`.
    Defaults as the reference (`lr` 3e-3, `betas` (0.95, 0.95), `eps`
    1e-8, `precondition_frequency` 10, `max_precond_dim` 10000), except
    `weight_decay`, 0 here against 0.01 there.
  - `shampoo` (Gupta, Koren, Singer, 2018), in the practical form of
    Distributed Shampoo (Shi and others, 2023; BSD licence): per-mode
    factors as moving averages or sums; inverse roots `-1/(2k)` for a
    tensor of order `k` (with an override) from a symmetric
    eigendecomposition regularized by `epsilon`, every
    `precondition_frequency` steps; the grafted method alone before
    `start_preconditioning_step`; grafting of the step length (Adam by
    default, SGD, none); gradient filtering, momentum, bias correction,
    decoupled weight decay; a mode above `max_preconditioner_dim` falls
    back to a diagonal. Left out on purpose: blocking and merging of
    dimensions, the coupled Newton iteration for roots, and distributing
    preconditioners over workers; the models here are small.
- **Schedules.** libtorch's C++ API has only `StepLR` and
  reduce-on-plateau, so a small `Schedule` here (constant, warm-up plus
  cosine, step, plateau) sets the rate of each parameter group at every
  step. Gradient-norm clipping is libtorch's. Parameter groups give each
  model its own rate and weight decay.
- **Build.** The optimizers are the one part of GEMINA-DEC that includes
  libtorch headers itself (everything else reaches libtorch through
  DecLib++'s `learn::Model`). They live in a target of their own,
  `gemina_train`, built with `GEMINA_ENABLE_TORCH`, with the headers
  confined to its sources.

**2. `tao`.** PETSc's TAO (limited-memory quasi-Newton, and Newton–Krylov
with the Gauss–Newton Hessian action) on the control vector, through the
same `Objective`. This is the optimizer the adjoint plan names for later;
with `ReducedFunctional` in place it is a thin layer, and it needs no
libtorch (L.16).

Which to use: libtorch optimizers act on parameters that are the same on
every rank, so on the `theta` of network and parametric models and on
scalar parameters. A distributed control (a `field` model, an initial
state, a topography) needs global reductions that a libtorch optimizer
would do on one rank's data only, so those go through TAO. Stochastic
batches go with Adam, SOAP and Shampoo; L-BFGS and TAO want the full
batch. Training network parameters and a field together is not planned
yet.

## I. Differentiability each use needs

| Use | Forward run | Adjoint gradient | Exact Hessian-vector product |
|---|---|---|---|
| material, forcing, dissipation coefficient | value | first derivatives | second |
| energy term, equation of state | first derivatives (the gradient of `H`) | second | third |
| the same with an implicit integrator | one order more than the forward column, for Newton | as above | as above |

A model reports its order; a run that needs more fails at construction,
naming the model, and suggests `hessian: gauss-newton` where that is
enough. Energy terms need smooth activations in any case. The
optimizers of section H that train networks use gradients alone, so
training never needs the last column; TAO's Newton methods use the
Gauss–Newton product.

## J. Tests and verification

- **Equivalence with the built-in components.** A parametric model set
  to the ideal gas reproduces `compressible-euler` with `gamma` to
  round-off; a parametric forcing that implements the formulas of
  `three-way-physics` reproduces it; a `field` material set to a profile
  reproduces the profile block.
- **Structure with random parameters**: energy conservation with a
  learned energy term (to round-off in the semi-discrete pairing test and
  with the energy-conserving integrators), bracket skewness unchanged,
  non-negative entropy production with a learned coefficient, totals
  conserved by `conserve` and `form: flux`, on 1, 2 and 4 ranks.
- **Derivatives**: the adjoint plan's dot-product and Taylor tests with
  `theta` among the controls, per component; the static cut of F.2
  against the gradient without it.
- **Twin experiments** in `workflows/verification/`, each generating data
  with a known component and checking the gradient, not the training:
  a permittivity inclusion (field and network), a correction to the
  shallow-water potential energy, a relaxation rate of the moist physics.
  One example runs a few optimizer steps and checks that the misfit
  falls.
- **Configuration**: every error of section C under `--validate`.
- **Optimizers** (from the training plan): `soap` with identity bases
  equals `torch::optim::AdamW` to round-off; `soap` and `shampoo`
  reproduce stored trajectories of their Python reference
  implementations on small fixed problems (a script in
  `tools/optimizers/` with pinned versions regenerates the numbers; CI
  needs no Python torch); convergence on a quadratic and on Rosenbrock;
  a saved and reloaded optimizer continues identically; the shaped views
  of `theta` agree with the model's own parameter tensors.
- **Training**: a training step gives the same parameters on 1, 2 and 4
  ranks to round-off; a failed window is skipped on every rank at once;
  a restart from a checkpoint continues identically. Recovering known
  physics, as verification studies with their curves in the report: a
  one-parameter forcing whose exact optimum is known (the regression
  test of the whole chain), the rates of `three-way-physics` from moist
  runs, and the shallow-water potential energy from runs with the true
  one.

## K. Order of work

Each step is its own pull request on a new branch, run on Chris's go, and
bumps `DECLIB_REF`. "DecLib++ step n" is a step of the DecLib++ plan.

1. **Models and learned materials, forward.** The `learned` block and its
   validation, parameter files, `type: learned` material profiles in
   `maxwell` through `MaterialHodgeStar`, with the parametric and field
   backends and, where the build has libtorch, networks. Needs DecLib++
   steps 2 and 3 (4 for networks), and `maxwell` as an expression (the
   adjoint plan's step 2).
2. **Parameters as controls.** `learned.<name>` in
   `sensitivity.controls`, the static cut, the permittivity twin
   experiment. Needs the adjoint plan's steps 2 and 5.
3. **Learned energy terms.** The `sum` Hamiltonian, `learned-density`,
   named point fields, the Hamiltonian duties, the shallow-water twin
   experiment. Needs DecLib++ step 5 and the adjoint plan's step 3.
4. **Learned forcings.** `type: learned` with its heads and the flux
   form, budgets, the moist-physics example. Needs DecLib++ step 6.
5. **Learned dissipation coefficients** in `dissipative-em` and
   `viscous-regularization`. Needs the adjoint plan's step 6 for their
   sensitivities.
6. **A learned equation of state**, forward: batched thermodynamics of
   `compressible-euler`, the `learned` equation of state with a convex
   head, the offline fit to an existing equation of state as its test.
7. **Optimizers.** `Objective`, `Optimizer`, the libtorch adapter with
   shaped views, `soap` and `shampoo` with their tests, schedules, state
   save and load; `gemina-train` with `mode: pointwise` on a toy
   regression and on the fit of step 6. Needs DecLib++ step 4 for
   libtorch in the toolchain and for networks; nothing from the adjoint
   plan.
8. **Training through the model.** `mode: trajectory`: data sets,
   windows, the loss, batches, the collective failure path, checkpoints
   and restart; first a learned forcing on moist shallow water with
   explicit integrators, then a learned energy term. Needs steps 2 to 4,
   and DecLib++ step 9 (the restriction between nested grids) for
   coarsened reference data.
9. **Scale and robustness.** Batches on sub-communicators, validation
   and early stopping, the `tao` optimizer, `energy-conserving` stepping
   in training (the adjoint plan's step 6).
10. **Wrap-up.** `gemina_workflows.learn` (F.3), the user-guide and
    theory pages, example configs, the verification studies, the
    `README.md` status, remaining items in `TODO.md`, this file kept in
    `plans/` and marked finished at the top.

Steps 3 to 6 are independent of each other once 1 and 2 are in. Step 7
depends on none of steps 1 to 6 except for its last fit and can run
first; the Python fit of step 10 can also move ahead. Training of
compressible Euler through the model waits for what the adjoint plan
itself defers (its K.8).

## L. Open questions, with recommendations

1. **One plan for all data-driven pieces.** Materials, energy terms,
   forcings and dissipation coefficients as instances of one learned
   expression from DecLib++, configured through one `learned` block?
   *Recommended: yes.*
2. **Composition of Hamiltonians.** A `sum` Hamiltonian that adds
   registered ones (D.2), or hooks for learned terms inside each
   Hamiltonian?
   *Recommended: `sum`. It also serves conventional uses (a model energy
   plus a separately defined potential), and each Hamiltonian stays as it
   is.*
3. **Parametric laws first.** Build and test every component with the
   parametric and field backends before networks, so that each step is
   useful without libtorch?
   *Recommended: yes. Calibrating a few constants of a known law is the
   most common data-driven use, and it runs in kernels.*
4. **State-dependent materials inside a Hamiltonian.** Not offered;
   nonlinear media are learned energy densities?
   *Recommended: yes. A state-dependent coefficient in a quadratic
   energy is not the gradient of that energy.*
5. **Inputs.** Named point fields published by the Hamiltonian (D.5),
   with invariants for vectors, or free expressions in YAML?
   *Recommended: named fields. They validate, they document themselves in
   `--list-components`, and an expression language in YAML is a project
   of its own.*
6. **The learned equation of state.** Plan it as step 6, forward only
   until Euler has sensitivities, or leave it out until then?
   *Recommended: step 6. The batched thermodynamics it needs is also
   what the expression port of Euler needs, and an offline-fitted model
   already replaces tabulated equations of state.*
7. **Forcing heads.** `conserve`, `limit` and `form: flux` as the set to
   start with; entropy-production constraints left to the loss?
   *Recommended: yes.*
8. **Where training runs.** In C++ (`gemina-train`, with libtorch's
   optimizers on model parameters and TAO on field controls), or in
   Python with `torch.optim`? The second needs Python bindings of
   `ReducedFunctional`, which GEMINA-DEC does not have.
   *Recommended: C++, as sections G and H plan it. The request named
   libtorch as the C++ backend and its optimizers, and the decision
   against Python bindings stays.*
9. **Time-dependent and boundary inputs** of forcings (learned inflow
   data, time series)?
   *Recommended: the time as an input now; boundary data follows the
   adjoint plan, which leaves it for later.*
10. **Precision and device.** Double precision models on the device of
    the Kokkos backend by default, single precision only on request?
    *Recommended: yes, as in DecLib++.*
11. **Forward-speed gate.** A static learned material may not slow a
    forward run at all after setup; a state-dependent component reports
    its share of the right-hand side in the statistics. Use the adjoint
    plan's 5% gate for the first and report only for the second?
    *Recommended: yes.*
12. **Names.** The `learned` block, `type: learned` for materials,
    forcings and coefficients, `learned-density`, `sum`,
    `GEMINA_ENABLE_TORCH`, `gemina_workflows.learn`, `gemina-train`,
    the `training` block, the target `gemina_train`.
    *Recommended: as written.*
13. **Fitting without the model.** `gemina-train` with `mode: pointwise`
    in C++, `gemina_workflows.learn` in Python, or both?
    *Recommended: both, the C++ one first (step 7). It tests the
    optimizers without adjoints and has no export step; the Python one
    stays in the wrap-up for those who prefer it.*
14. **Driver.** A separate `gemina-train`, or a `training` block of
    `gemina-run`?
    *Recommended: `gemina-train`. Training reads many runs and writes
    parameters; `gemina-run` stays one run.*
15. **Where the optimizer runs.** On rank 0 with the parameters
    broadcast, or replicated on every rank?
    *Recommended: rank 0.*
16. **TAO.** In this plan (step 9), or its own?
    *Recommended: here. It is small once `Objective` exists, it is what
    distributed controls need, and it works without libtorch.*
17. **Batches in parallel.** One window after the other first, windows
    on sub-communicators in step 9?
    *Recommended: yes.*
18. **Shampoo and SOAP variants.** The feature sets of section H, with
    SOAP's weight decay defaulting to 0, verified against stored
    trajectories of the Python references?
    *Recommended: yes.*
19. **A learned equation of state of Grüneisen form** (D.3) as the
    first learned Hamiltonian, before the general convex one?
    *Recommended: yes. It reuses every closed-form inversion and fits
    question 3 (parametric laws first).*
20. **Failed runs in training.** Skip the window by default, with
    `backtrack` as the option?
    *Recommended: yes.*

## M. Sources for the optimizers

- PyTorch 2.15.0, the current release (28 October 2026):
  <https://github.com/pytorch/pytorch/releases>. Its C++ optimizers
  (`torch/csrc/api/include/torch/optim/`) are Adagrad, Adam, AdamW,
  LBFGS, RMSprop and SGD, with `StepLR` and reduce-on-plateau as
  schedulers: <https://docs.pytorch.org/cppdocs/api/optim/index.html>.
- SOAP: N. Vyas and others, "SOAP: Improving and Stabilizing Shampoo
  using Adam", <https://arxiv.org/abs/2409.11321>; reference
  implementation <https://github.com/nikhilvyas/SOAP>.
- Shampoo: V. Gupta, T. Koren, Y. Singer, "Shampoo: Preconditioned
  Stochastic Tensor Optimization" (2018); H.-J. M. Shi and others, "A
  Distributed Data-Parallel PyTorch Implementation of the Distributed
  Shampoo Optimizer", <https://arxiv.org/abs/2309.06497>; implementation
  <https://github.com/facebookresearch/optimizers>.
