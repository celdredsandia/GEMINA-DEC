# Plan: learned Hamiltonians and forcings, and their training

Dec 11, 2026 · written in the repository (there is no Claude Doc of it)

This file is a plan, not documentation, and no code exists for it yet. It
describes how GEMINA-DEC gets learned components: a Hamiltonian, or a part
of one, and forcings given by neural networks (libtorch), and how their
parameters are trained by PDE-constrained optimization with the adjoint
machinery that is already planned. It also brings in libtorch's optimizers
and adds SOAP and Shampoo, which libtorch does not have.

It builds on three plans, all still open pull requests:

- **the adjoint plan**, `TODO-adjoints.md` (GEMINA-DEC pull request #33):
  tangent, adjoint and Hessian-vector runs of the time stepping, cost
  functionals, controls, and `ReducedFunctional`;
- **the DecLib++ plan**, `TODO-differentiable-operators.md` (DecLib pull
  request #98): derivatives of operators and expression graphs, parameter
  leaves, `GlobalSpace`, `ComposedFunctional`;
- **the stencil plan**, `TODO-stencil-dsl.md` (DecLib pull request #99):
  the kernel compiler for composed operators.

There is no separate optimization plan. The adjoint plan stops at the seam
(its section I, `ReducedFunctional`, with TAO named for later), so the
optimization layer that training needs is designed here, in sections G and
H. Section L holds the open questions, each with a recommendation.

Earlier decisions that stay: local MPI only, no Python bindings (training is
driven from C++ by a YAML file), forcings are terms outside the brackets,
operators come from DecLib++.

Contents

- A. The idea, and what holds for every parameter value
- B. What this builds on, and what it asks of the other plans
- C. The learned pointwise map
- D. Learned Hamiltonians
- E. Learned forcings
- F. Parameters as controls, and the derivatives of a learned component
- G. The training problem
- H. Optimizers
- I. Build, driver and configuration
- J. Tests and verification
- K. Order of work
- L. Open questions, with recommendations
- M. Sources

---

## A. The idea, and what holds for every parameter value

The brackets are never learned. A model stays

    x_t = J(x) dH(x) + M(x; dH) dS(x) + sum_k f_k(t, x),

with `J` and `M` built from DecLib++ operators as now. Two things can be
replaced by networks with parameters `theta`: the energy `H` (whole, or one
term of it, such as the internal energy), and any forcing `f_k`.

For a learned energy this split decides what is guaranteed. The properties
below hold for every `theta`, trained or random, because they are
properties of the bracket and of the fact that `dH` is the derivative of
`H`:

| Property | For every theta? | Condition |
|---|---|---|
| The learned energy `H_theta` is conserved by the Poisson part (semi-discrete) | yes | `dH_theta` is the exact derivative of the value: it comes from automatic differentiation of the same network |
| Casimirs of `J`: mass, total entropy, magnetic Gauss law, charge | yes | none (they do not involve `H`) |
| Metric brackets conserve `H_theta` and produce entropy | yes | the temperature of `H_theta` is positive (section D) |
| `energy-conserving` steps conserve `H_theta` | to quadrature error; to round-off with `solver: sweeps` | section D |
| Hyperbolicity, a positive sound speed, nonlinear stability | no | only with a convex architecture (section D) |
| A learned forcing conserves chosen totals | no | only with a constrained output head (section E) |
| A learned forcing's effect on energy and entropy | no | reported as a budget (section E) |

The conserved energy is the learned one. Training decides how close it is
to the physical one; the structure does not depend on that.

Training is PDE-constrained optimization. With the step map
`x_{n+1} = N_n(x_n, theta)` of the adjoint plan, reference data `y`, and
windows `w` of a few steps each that start from reference states,

    L(theta) = 1/|B| sum_{w in B} sum_n w_n r(x_n^w(theta), y_n^w) + R(theta),

and the gradient is the adjoint plan's `dJ/dp = mu_0`: one forward and one
backward run per window. The only new ingredient is the product
`f_theta^T lambda` of a learned component, which libtorch's automatic
differentiation supplies (section F).

## B. What this builds on, and what it asks of the other plans

| Needed here | Comes from |
|---|---|
| Tangent and adjoint of the tendency (`DifferentiableSystem`) | adjoint plan C |
| Adjoint of every integrator, `split` and implicit stages included (`StepOps`) | adjoint plan D |
| Forward states for the backward run (`Trajectory`) | adjoint plan E |
| Misfits at step times, time integrals (`CostFunctional`) | adjoint plan F |
| Value, gradient, Hessian action on one control vector (`ReducedFunctional`) | adjoint plan I |
| Components written as DecLib++ expressions | adjoint plan C, K.1 |
| Any leaf of a graph can be differentiated against | DecLib++ plan G.1, P.5 |
| Scalars as leaves, mixed controls in one vector (`GlobalSpace`) | DecLib++ plan G.3, step 6 |
| Functionals from expressions, with derived gradients | DecLib++ plan H, step 3 |
| Exactness reported per component (`derivative_quality`) | DecLib++ plan J |
| Adjoint of a converged solve | DecLib++ plan I, adjoint plan step 6 |

This plan assumes the recommended answers of those plans' open questions,
in particular: components as expressions (adjoint K.1), the recorded step
(K.2), a fixed time step (K.11), any leaf differentiable (DecLib++ P.5) and
`GlobalSpace` (P.6). If one is decided otherwise, sections C, F and G here
change with it.

Not everything waits for them. Steps 1 to 5 of section K (libtorch in the
build, the optimizers, the networks, learned forcings and equations of
state in forward runs, and training against pointwise data) need none of
the adjoint work.

New requests to DecLib++ (libtorch itself stays out of DecLib++, L.1):

1. **An external pointwise node.** A map of `k` forms on one space to `m`
   forms on it, with a parameter leaf, whose kernel is a batch callback
   that the user library provides together with its tangent, adjoint and
   (optionally) second-order products and its declared exactness. Today's
   pointwise maps take one or two arguments and scalar functors; the
   Python callback adapters are the closest thing.
2. **`GlobalSpace` values readable on every rank.** The DecLib++ plan
   stores them on rank 0. A network is evaluated on every rank, so its
   parameters must be broadcast when they change.
3. **The stencil compiler treats the node as an opaque call**: inputs are
   materialized, the callback runs, fusion resumes after it. Its plan
   already lists Krylov inverses and Python-defined operators as not
   lowered; this joins them.
4. **Restriction of cochains between nested grids** (sums of fine cells
   and faces over each coarse one), for reference data from finer runs
   (section G). DecLib++ has no grid transfer operator now.

## C. The learned pointwise map

One primitive carries everything learned: a network `N_theta : R^k -> R^m`
applied at every point of one space.

- **Inputs are intensive point values**: values of 0-forms, and densities
  of n-forms (the cochain divided by the cell measure). Then the same
  `theta` is valid on every grid, resolution and rank count, and the
  function is translation invariant by construction.
- **Everything nonlocal is a DEC operator around the node.** A closure
  that needs a gradient or a neighbour takes it as a feature computed by
  `d`, a Hodge star, a face mean or an interior product, and its output
  is assembled by DEC operators again (a learned flux goes through `d`).
  The form degrees stay typed, MPI and boundaries are handled by
  operators that already handle them, and the node needs no ghost
  exchange. Convolutional networks on grid tensors are not planned (L.2).
- **Vector inputs enter through invariants** (`|u|^2`, `|D|^2`), never as
  components, so the map does not depend on the grid's axes. Internal
  energies do not take the velocity, which keeps Galilean invariance.

The class (GEMINA-DEC, with libtorch behind a private implementation):

```cpp
class PointwiseNetwork {
    // n points at a time: u is n x k, y is n x m; theta is the parameter block
    void value(u, y) const;
    void tangent(u, du, dtheta, dy) const;                  // N_u du + N_theta dtheta
    void adjoint(u, ybar, ubar, thetabar) const;            // N_u^T ybar, N_theta^T ybar
    void second_order_adjoint(u, du, dtheta, ybar, dybar, ubar_dot, thetabar_dot) const;
    // potential mode (section D): a scalar net phi; value() is phi, gradient() is d phi / du
    [[nodiscard]] declib::DerivativeQuality quality(int order) const;
};
```

How it is evaluated:

- Values of the input forms are gathered into one `n x k` tensor of the
  rank's own points (`torch::from_blob` on the host arrays, float64
  throughout; PETSc's reals are double and so are the networks, L.14).
  `value` runs without a graph. `adjoint` is
  `torch::autograd::grad({y}, {u, theta}, {ybar})`. `tangent` uses forward
  mode (the dual-level functions are in the C++ headers of PyTorch 2.15;
  whether every layer used has a forward rule is checked in step 3), with
  the double-backward construction as the fallback.
- No tape outlives a call. In the backward run of a step the node is
  evaluated again at the recorded stage inputs, as every other
  instruction of the adjoint plan's record is.
- **MPI.** Each rank evaluates its own points. Parameter gradients are
  accumulated locally over the whole backward run and summed over ranks
  once at its end. Results on 1, 2 and 4 ranks agree to round-off (the
  order of the sums changes).
- **Layers whose output depends on the batch are refused** when the
  network is built (batch normalization, dropout): the batch is a rank's
  subdomain, so the model would depend on the decomposition.
- **Smoothness.** `quality` is `Exact` with smooth activations (softplus,
  tanh, GELU, SiLU) and `Piecewise` with ReLU. Potential mode needs twice
  differentiable activations, because the tendency already contains a
  derivative of the network; ReLU there is a `ConfigError`.
- **Kokkos.** Host first: the prebuilt PETSc and CI run the Serial and
  OpenMP back ends. On a device build the same tensor can share device
  memory with the Kokkos view (`from_blob` with a device pointer); that
  is a later step (L.13).

Architectures are built in C++ from YAML, from a small registry
(`network.architecture`), since there are no Python bindings (L.3):

- `mlp`: width, depth, activation.
- `icnn`: input-convex (Amos, Xu, Kolter), with softplus activations and
  nonnegative weights on the convex path by reparametrization, and an
  optional list of inputs in which the output is also nondecreasing.
- `sum`: a sum of networks over groups of inputs (separable energies).

Every network has fixed input and output scalings (affine, or logarithmic
for positive inputs such as densities), given in the configuration and
stored with the weights; they are not trained. With `base:` physics next
to a network (a correction), the last layer starts at zero, so an
untrained model is exactly the base model.

Cost. A tendency evaluation calls the node once per stage on all cells: a
few matrix products of the width per cell, and for potential mode one
reverse pass more. Step 3 measures it against the analytic physics it
replaces, on one and four ranks, and the number goes into the user guide.
Two ways to make it faster are left for after that measurement (L.12):
tabulating networks of one or two inputs into splines at every parameter
update, and lowering small networks into generated kernels with the
stencil compiler.

## D. Learned Hamiltonians

A learned energy is a `Hamiltonian` like any other: it registers under a
type name, the brackets see only `value`, `gradient` and the interfaces
they already ask for, and no bracket changes. Three forms, from the most
constrained to the most free.

### D.1 A learned equation of state

`compressible-euler` keeps its form
`H = integral |m|^2 / (2 rho) + rho e(rho, s / rho)` and takes

```yaml
hamiltonian:
  type: compressible-euler
  eos:
    type: learned
    network: {architecture: icnn, inputs: [specific_volume, specific_entropy],
              monotone: [specific_entropy], width: 32, depth: 3}
    scales: {specific_volume: 1.0, specific_entropy: 1.0, energy: 1.0}
    weights: weights/eos.h5
```

The kinetic energy is untouched, so the Lie–Poisson bracket's velocity
`u = m / rho` and everything built on it stay as they are. All else that
the brackets read follows from `e_theta` and its first two derivatives:
`T = de/d eta`, `p`, `mu`, the sound speed, `c_v`, `(dp/dT)_rho`
(`FluidHamiltonian::thermodynamics`), the wave speed of the CFL step, the
inversions `entropy(rho, p)` of the initial conditions and
`intensive_state(mu, T)` of the Gibbs–Duhem face means, and the cell
energy balance of `solver: sweeps` (`restore_local_energy`). So metric
brackets, bound-preserving stepping and the unified scheme work with a
learned equation of state without knowing it.

Two things are needed for that.

**A batched `EquationOfState`.** The interface is one virtual call per
point now (`evaluate(rho, eta, e, T, p)` and so on, used from host loops
in `compressible_euler.cpp`). A network cannot be called point by point
at any useful speed. The class gets array versions of `evaluate` and
`response` (the scalar ones stay and the defaults loop over them, so the
seven analytic equations of state do not change), and the three
inversions are written once as a safeguarded Newton iteration over all
points at a time, with the algorithms they have now. This is the same
move off host loops that the adjoint plan's port to expressions asks of
every Hamiltonian (its section C), so it is done once, there or here,
whichever comes first.

**Thermodynamic admissibility.** A fundamental relation `e(v, eta)` in
the specific volume and entropy is admissible when it increases in `eta`
(`T > 0`) and is convex (`c_v > 0`, a real sound speed, an invertible
`(mu, T)` map). Convexity is also what makes the system hyperbolic and
symmetrizable, and with it the conserved energy bounds the solution. The
choices (L.4):

- `icnn` in `(v, eta)`, nondecreasing in `eta`: admissible for every
  `theta`, by construction. Pretrained on a known equation of state
  (section G) so that training starts from sensible physics.
- `type: learned-gruneisen`: the family
  `e = e_c(rho) + c_v T`, `T = exp(L(rho) + eta / c_v)` that
  `GruneisenEquationOfState` already implements, with the cold curve
  `e_c` and `L` given by one-input networks. `T > 0` and `c_v > 0` hold
  by form, the closed-form inversions are reused, and only the sound
  speed needs a check. This is the smallest first learned Hamiltonian.
- `base:` plus an unconstrained `mlp` correction: nothing is guaranteed.
  The run reports `min_T` and the smallest `c^2` as it does now and stops
  when one is not positive. For exploration only.

### D.2 Other learned energy densities

The same pattern for the other models, each a small step of its own:

- **Thermal shallow water:** a learned potential energy density
  `P_theta(h, S)` in place of `h S / 2` (the layer's equation of state),
  convex for the same reasons.
- **Maxwell:** the internal energy `u_theta(s)` (convex and increasing, so
  the temperature is positive), and nonlinear media
  `w_E(|D|^2) + w_B(|B|^2)`. Kept as a sum of an electric and a magnetic
  part, the energy stays separable and the Yee and Störmer–Verlet
  integrators still apply. It needs the point values of `|D|^2` and
  `|B|^2` from staggered components, the same DecLib++ support as the
  Born–Infeld Hamiltonian of `TODO.md`; the two share that item.

### D.3 A general learned term

    H = H_base + sum_cells |cell| phi_theta(features at the cell)

as `hamiltonian: {type: sum, terms: [...]}`, with features that are
expressions of the state ending on one space (`rho`, `eta`, `|d rho|^2`
for a capillary or dispersive energy). This is a `ComposedFunctional` of
the DecLib++ plan with a learned scalar node: its gradient is the adjoint
of the feature graph seeded with `d phi / d features`, derived, not
written. It waits for DecLib++ step 3. The thermodynamic interfaces that
metric brackets read come from the base term, so a learned term that
changes the thermodynamics must be a learned equation of state instead;
the model checks this when it is built.

### What a learned Hamiltonian declares

- `polynomial_degree() = -1`, so `energy-conserving` asks for an explicit
  `quadrature_points`, as it does for the ideal gas now. Its energy error
  is then the quadrature error of the averaged gradient. With
  `solver: sweeps` the cell energy balance is restored from values of `H`
  alone, so energy is conserved to round-off for any network that has a
  local energy and a positive temperature (D.1).
- `separable()` from the architecture (`sum` over the two groups).
- `max_wavespeed()` from the learned sound speed; a general term (D.3)
  gives a bound in its configuration.
- Statistics: the learned energy and its parts, and with a `reference:`
  Hamiltonian block the physical energy next to it, so a run shows how
  far the two are apart.

## E. Learned forcings

`type: learned` is a `Forcing`: a term of the right-hand side named in
YAML (`name:`), which `split` advances on its own, Runge–Kutta methods
add to the stages, and `energy-conserving` takes with
`forcings: midpoint`. It depends on the state, so `staggered()` is false
and the staggered methods refuse it, as they refuse `three-way-physics`.
None of these rules change.

```yaml
forcings:
  - type: learned
    name: microphysics
    inputs: [h, s, qv, qc, qr, topography]      # intensive point values; hamiltonian fields by name
    head: {type: exchange, between: [Qv, Qc, Qr], rates: nonnegative,
           coupled: {S: {to: Qv, factor: 98.0616}}, limit: available}
    network: {architecture: mlp, width: 64, depth: 3, activation: gelu}
    weights: weights/microphysics.h5
```

The output head says what holds for every `theta`:

| Head | Tendency | Guaranteed |
|---|---|---|
| `tendency` | network outputs times the cell measure, on the listed variables | nothing |
| `exchange` | transfers between listed variables that cancel cell by cell; `coupled` variables follow one of them with a fixed factor; `limit: available` caps a rate by what the donor holds | the total of the listed variables to round-off (and a coupled combination, such as the equivalent buoyancy); nonnegative rates if asked |
| `flux` | the network gives an (n-1)-form on faces from face features; the tendency is its exterior derivative; zero on wall faces | the integral of each variable, exactly |
| `relaxation` | `-(x - x_eq) / tau` with learned `x_eq` and `tau > 0` | the sign of the relaxation |

The example is a learned replacement of `three-way-physics` with that
forcing's own guarantees (total water and equivalent buoyancy conserved
cell by cell). A term of bracket form (`A_theta dH` with `A` skew, or a
learned dissipation) is a learned bracket, not a forcing, and is not in
this plan (L.6).

**Budgets.** A forcing is outside the bracket structure, so its effect on
energy and entropy is reported, not constrained. Every learned forcing
integrates its work `<dH, f>` and its entropy source `<dS, f>` in
accumulator variables (the mechanism forcings already have for their
budgets), so `H(t) - H(0)` equals the accumulated work to the
integrator's accuracy, and exactly with `energy-conserving` and
`forcings: midpoint`, whose energy change is the forcing's work with the
averaged gradient.

Features may include the time and derived DEC quantities. A learned
relaxation can be stiff; `split` with `subcycles` is the answer for now.

## F. Parameters as controls, and the derivatives of a learned component

- **Controls.** The parameters of each learned component are one block of
  the control `MultiForm` of the adjoint plan (a `GlobalSpace`, tensors
  concatenated in a recorded order), named by the component's
  configuration path. `training.parameters` lists the components that
  train; the others are constants. Field and scalar controls of the
  adjoint plan can sit in the same vector (section H says which optimizer
  may then be used).
- **In the graph.** A learned component gives its contribution as an
  expression, like every component in the adjoint plan, with the node of
  section C in it and `theta` a parameter leaf. The tendency's tangent,
  adjoint and parameter gradient then come from the graph
  transformations; nothing is derived by hand for a learned model. Until
  the expression interface exists (adjoint plan step 2), forward runs call
  the node from `apply` and `gradient` directly, and that code moves into
  the expression unchanged.
- **A learned energy inside a bracket.** The tendency is
  `J(x; x, dH_theta(x)) dH_theta(x)`. Its derivatives go through the
  second derivative of the network (in `x` and mixed in `x` and
  `theta`): the Hessian in `x` is symmetric, so tangent and adjoint in
  the inputs are one product, and the parameter product is a double
  backward pass.
- **Orders.** First order is exact for smooth activations. Second-order
  adjoints exist for forcing networks (double backward). For learned
  energies they need third derivatives of the network, so the adjoint
  plan's `hessian: exact` is refused for them, with the message pointing
  to `gauss-newton`, which needs first order only. The optimizers of
  section H that train networks use gradients alone.
- **Implicit stages** (`energy-conserving`): the adjoint of the converged
  stage equations, as in the adjoint plan; the Hessian action of
  `H_theta` it needs is the product above.
- **Piecewise parts of the scheme** (upwind sides, WENO weights,
  limiters) are treated as the adjoint plan decides (active branch). The
  learned node adds none when its activations are smooth.

## G. The training problem

**Two modes**, both run by the new driver (section I):

- `a-priori`: regression of a component against pointwise data, with no
  PDE solve: an equation of state against a table or an analytic one, a
  forcing against tendencies of a reference forcing sampled on stored
  states. The gradient is libtorch's alone. It gives the initial weights
  for the other mode, and it is how the optimizers are exercised before
  any adjoint exists.
- `trajectory`: the PDE-constrained problem of section A, through
  `ReducedFunctional`.

**Reference data** (`training.data`, a list):

- a stored GEMINA-DEC run: its configuration and `fields.h5`, read at its
  stored times; from a finer grid with `coarsen: r` (restriction of the
  cochains, request 4 of section B, which keeps every conserved integral
  exactly);
- an exact solution, through the initial condition's fields at `t > 0`;
- for `a-priori`: tables in HDF5.

**Windows.** A window is a start time in a reference trajectory and `K`
steps. Its initial state is the reference state (discrete cochains), its
observations are reference states at chosen steps. `length`, `stride`,
and a schedule that lengthens windows as training proceeds. The time
step is fixed and divides the data spacing (adjoint plan K.11). Windows
are short, so the trajectory is kept in memory.

**Loss.** A list of the adjoint plan's cost functionals, summed: misfits
in the DecLib++ inner product of chosen variables at the observed steps,
each scaled by the variance of its variable in the data; optional
penalties (a time-integrated cost, a distance of the weights from their
initial values).

**Batches.** An optimizer step uses `batch_size` windows and the mean of
their gradients. Each window is one forward and one backward run on the
whole communicator, one after the other; systems are built once per
distinct mesh and reused. Running the windows of a batch at the same
time on sub-communicators comes later (L.10); `Simulation` already takes
its communicator, and this stays within local MPI.

**Failed runs.** A network in training can drive a run out of its
admissible set (a nonpositive temperature, a NaN). That must not end the
training. Today a failure on one rank of several aborts the job
(`MPI_Abort`), so `Simulation` gets a collective failure path: the
check is reduced over the ranks and every rank leaves the step together.
The window then counts as failed: `on_failure: skip` drops it from the
batch and counts it, `backtrack` halves the last update and retries, and
training stops after a set number in a row.

**Validation and output.** Held-out windows are evaluated every
`validate_every` steps (values only); the best weights are kept.
`training.csv` has the step, epoch, loss and its parts, gradient norm,
learning rate, failed windows and times. Checkpoints hold the weights,
the optimizer's state and the position in the data, so a run restarts
exactly. `run-metadata.yaml` records the libtorch version, the seed and
a hash of every weights file a run read. `gemina_workflows` learns to
produce reference data sets and training configurations and to collect
the curves; it still only writes YAML and runs executables.

```yaml
base: run.yaml                    # mesh, model with learned components, timestepping
training:
  mode: trajectory                # a-priori | trajectory
  parameters: [model.hamiltonian.eos, model.forcings.microphysics]
  data:
    - {run: reference/vortex.yaml, fields: reference/vortex/fields.h5, coarsen: 4}
  validation: {fraction: 0.1}
  windows: {length: 8, stride: 4, lengthen: {every: 50, by: 4, max: 32}}
  loss:
    - {type: misfit, variables: [rho, m, s], at: every-step, scale: variance}
  batch_size: 8
  epochs: 200
  optimizer: {type: soap, lr: 3.0e-3, betas: [0.95, 0.95], precondition_frequency: 10}
  schedule: {type: cosine, warmup: 100}
  clip_grad_norm: 1.0
  on_failure: skip
  checkpoint_every: 10
  seed: 0
```

## H. Optimizers

One interface, a registry by `training.optimizer.type`, two families:

```cpp
class Objective {      // the batch loss: a ReducedFunctional per window, or the regression loss
    virtual Real value_and_gradient(const Controls& c, Controls& g) = 0;
};
class Optimizer {
    virtual void step(Objective& f, Controls& c) = 0;   // may evaluate f more than once (L-BFGS)
    // state save and load, statistics
};
```

**1. libtorch optimizers** (`TorchOptimizer`, an adapter around any
`torch::optim::Optimizer`). The parameters it holds are the networks' own
tensors, with their shapes: Shampoo and SOAP precondition a weight matrix
from the left and from the right, which a flat control vector cannot
express. A step is a closure that evaluates the objective, copies the
control gradient into each tensor's `grad`, and returns the loss; then
`optimizer.step(closure)`. The optimizer runs on rank 0 and the new
parameters are broadcast (L.8), so no rank can drift from another
through an eigendecomposition.

- From libtorch's core, which in PyTorch 2.15 has exactly these six:
  `adam`, `adamw`, `sgd`, `lbfgs`, `rmsprop`, `adagrad`.
- **Not in libtorch, nor in PyTorch's Python core: `soap` and
  `shampoo`.** Both are written here, in C++, as subclasses of
  `torch::optim::Optimizer` with their own options and per-parameter
  state classes (and `serialize`, so saving and restarting work as for
  the core ones). They use `torch::linalg::eigh` and `qr`, in float64.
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
    preconditioners over workers; the networks here are small.
- Learning-rate schedules: libtorch's C++ API has only `StepLR` and
  reduce-on-plateau, so a small `Schedule` here (constant, warm-up plus
  cosine, step, plateau) sets the rate of each parameter group at every
  step. Gradient-norm clipping is libtorch's. Parameter groups give each
  learned component its own rate and weight decay.

**2. `tao`.** PETSc's TAO (limited-memory quasi-Newton, and Newton–Krylov
with the Gauss–Newton Hessian action) on the control vector, through the
same `Objective`. This is the optimizer the adjoint plan names for later;
with `ReducedFunctional` in place it is a thin layer (L.9).

Which to use: libtorch optimizers act on parameters that are the same on
every rank, so on network weights and scalar parameters. A distributed
field control (an initial state, a topography) needs global reductions
that a libtorch optimizer does on one rank's data only, so those go
through TAO. Stochastic batches go with Adam, SOAP and Shampoo; L-BFGS
and TAO want the full batch. Training weights and a field together is
not planned yet.

## I. Build, driver and configuration

- **CMake.** `GEMINA_ENABLE_TORCH` (off by default; the library builds
  and tests as now without it), `find_package(Torch)`, and a target
  `gemina_learn` (`include/gemina/learn/`, `src/learn/`). libtorch's
  headers are included only in `src/learn/*.cpp`, behind private
  implementations, which keeps their compile time and macros out of the
  rest of the code.
- **Without libtorch** the learned type names are still registered and
  fail at construction with a `ConfigError` that says the build lacks
  `GEMINA_ENABLE_TORCH`, so `--validate` and `--list-components` stay
  truthful.
- **`gemina-run`** runs models with learned components (it reads their
  weights). **`gemina-train`** is a new executable for the `training`
  block (L.11); `--validate` builds everything, checks the data against
  the mesh and variables and the differentiability of model and
  integrator, and runs nothing.
- **Weights files** are HDF5: the checkpoint of the parameter
  `MultiForm` (through DecLib++'s `CheckpointFile`, so independent of
  the rank count), with the resolved network configuration and scales as
  attributes. They are read by `h5py` like every other output. libtorch's
  own archives are used only for optimizer state (L.7).
- **Getting libtorch.** The prebuilt CPU archive of a pinned version
  (`TORCH_VERSION` in `ci.yml`, next to `DECLIB_REF`; 2.15.0 is current),
  which needs GCC 9 and glibc 2.29 or newer. CI downloads and caches it.
  Cloud agent sessions cannot reach `download.pytorch.org`, so the pinned
  archive is mirrored as a release asset, as the PETSc cache is, and
  `tools/cloud-setup.sh` learns it (L.13).
- **Two OpenMP runtimes.** The prebuilt archive ships its own copy of the
  OpenMP runtime, and Kokkos' OpenMP back end uses the system's. Step 1
  tests that combination on 1, 2 and 4 ranks; libtorch's thread count is
  set to one on several ranks either way. If it misbehaves, the
  alternatives are a libtorch linked against the system runtime
  (conda-forge) or built from source.

## J. Tests and verification

Exact discrete properties first, as everywhere, on 1, 2 and 4 ranks.

- **Structure with random weights.** Every bracket's energy and Casimir
  tests run again with a randomly initialized learned energy and pass
  unchanged: energy to solver tolerance with `energy-conserving`, to
  round-off with `sweeps`. This is the strongest check that the gradient
  is the derivative of the value.
- **Gradient of the value:** Taylor remainder of `H_theta(x + h d)` with
  `<d, dH_theta>` at order 2.
- **Admissibility:** an `icnn` equation of state has `T > 0` and
  `c^2 > 0` at random states for random weights.
- **Heads:** `exchange` and `flux` conserve their totals to round-off
  with random weights; the work accumulator closes the energy budget.
- **The node:** DecLib++'s `check_jacobian`, `check_adjoint` and
  `check_second_derivative`, in the inputs and in the parameters.
- **Rank independence:** values, gradients and a training step agree on
  1, 2 and 4 ranks to round-off.
- **Whole runs:** the adjoint plan's dot-product and Taylor tests with
  the parameters as controls, per integrator.
- **Optimizers:** `soap` with identity bases equals `torch::optim::AdamW`
  to round-off; `soap` and `shampoo` reproduce stored trajectories of
  their Python reference implementations on small fixed problems (a
  script in `tools/optimizers/` with pinned versions regenerates the
  numbers; CI needs no Python torch); convergence on a quadratic and on
  Rosenbrock; a saved and reloaded optimizer continues identically.
- **Recovering known physics** (verification studies, with their curves
  in the report): the ideal gas from smooth Euler runs, starting from a
  different gas; the rates of `three-way-physics` from moist runs; a
  one-parameter forcing whose exact optimum is known, as the regression
  test of the whole chain.

## K. Order of work

Each step is its own pull request on a new branch, run on Chris's go.
"Adjoint n" and "DecLib n" are the steps of those plans.

1. **libtorch in the build.** The option, the `gemina_learn` target, CI
   and cloud provisioning, tensors on form arrays, and the OpenMP and MPI
   checks. No models.
2. **Optimizers.** `Objective`, `Optimizer`, the libtorch adapter, `soap`
   and `shampoo` with their tests, schedules, state save and load;
   `gemina-train` with `mode: a-priori` on a toy regression.
3. **Networks.** `PointwiseNetwork`, the architectures, scalings,
   weights files, the derivative checks, the cost measurement.
4. **Learned forcings in forward runs.** The `learned` forcing with the
   `tendency` and `exchange` heads and budgets; a-priori training of a
   `three-way-physics` emulator as the first study.
5. **Learned equations of state in forward runs.** The batched
   `EquationOfState`, `learned-gruneisen`, then `learned` with `icnn`;
   the structure tests; a-priori fits to the analytic equations of state.
6. **Trajectory training with explicit integrators.** The `trajectory`
   mode, data sets, windows, the collective failure path. First a
   learned forcing on moist shallow water. Needs adjoint 1 to 3 and 5,
   DecLib 1 to 4 and 6, and requests 1 and 2 of section B.
7. **Trajectory training of learned energies.** The learned equation of
   state and the shallow-water potential in Lie–Poisson models on smooth
   flows; `energy-conserving` stepping. Needs adjoint 6.
8. **Scale and robustness.** Batches on sub-communicators, validation
   and early stopping, the `tao` optimizer, the `flux` and `relaxation`
   heads.
9. **More energies.** The general term (D.3, needs DecLib 3) and the
   Maxwell media (D.2, with the Born–Infeld item).
10. **Wrap-up.** `docs/theory/learned-components.md`, user-guide pages,
    example configurations, the verification studies, `README.md`,
    remaining items in `TODO.md`.

Steps 1 to 5 depend on nothing outside this plan and can start now.
Trajectory training of compressible Euler with shocks and the viscous
regularization waits for what the adjoint plan itself defers (its K.8);
forward runs and a-priori training have no such limit.

## L. Open questions, with recommendations

1. **Where the learned node lives.** A generic external pointwise node
   in DecLib++ with libtorch only in GEMINA-DEC, libtorch as a DecLib++
   dependency, or a node that only GEMINA-DEC knows?
   *Recommended: the generic node in DecLib++, libtorch here. DecLib++
   keeps its dependencies, its graph can differentiate through the node,
   and any other evaluator can sit behind the callback.*
2. **What networks see.** Pointwise networks on DEC features, or also
   convolutional networks on grid tensors?
   *Recommended: pointwise only. Stencils come from typed DEC operators,
   MPI and boundaries need nothing new, and conservation is by
   construction. Convolutions would need ghost-aware tensors and their
   adjoint exchanges.*
3. **How a network is defined.** Built in C++ from YAML, or imported
   from Python as TorchScript?
   *Recommended: C++ from YAML. TorchScript is deprecated upstream in
   favour of `torch.export`, whose compiled artifacts are aimed at
   inference; and the constrained architectures need to be known to the
   code anyway.*
4. **Admissibility of a learned equation of state.** By construction
   (`icnn`, `learned-gruneisen`), or free networks with run-time checks?
   *Recommended: by construction as the default and in every study;
   `base` plus a free correction allowed, with the checks, for
   exploration.*
5. **Which learned Hamiltonians, in which order.** `learned-gruneisen`,
   the `icnn` equation of state, the shallow-water potential, then the
   general term and Maxwell media?
   *Recommended: that order.*
6. **Learned brackets.** Learned nonnegative coefficients of metric
   brackets (entropy production kept by a softplus), learned dissipation,
   learned entropies?
   *Recommended: not in this plan. A learned coefficient is the natural
   next step and the node of section C serves it unchanged; record it in
   `TODO.md`.*
7. **Weights files.** HDF5 through `CheckpointFile`, or libtorch
   archives?
   *Recommended: HDF5 for weights, libtorch archives for optimizer state
   only.*
8. **Where the optimizer runs.** On rank 0 with a broadcast of the
   parameters, or replicated on every rank?
   *Recommended: rank 0.*
9. **TAO.** In this plan (step 8), or its own?
   *Recommended: here. It is small once `Objective` exists, and it is
   what field controls need.*
10. **Batches in parallel.** One window after the other first, windows
    on sub-communicators in step 8?
    *Recommended: yes.*
11. **Driver.** A separate `gemina-train`, or a `training` block of
    `gemina-run`?
    *Recommended: `gemina-train`. Training reads many runs and writes
    weights; `gemina-run` stays one run, and the adjoint plan's
    `sensitivity` block stays there.*
12. **Speed of the learned node.** Tabulation of low-dimensional
    networks, lowering into generated kernels?
    *Recommended: measure in step 3, decide then.*
13. **Getting libtorch, and devices.** The pinned prebuilt CPU archive,
    mirrored for cloud sessions; GPU builds later?
    *Recommended: yes. Sharing device memory between Kokkos and libtorch
    is a step of its own once there is a device build to test on.*
14. **Precision.** Float64 for networks and optimizers?
    *Recommended: yes. The state is double, the gradient checks need it,
    and the networks are small.*
15. **Shampoo and SOAP variants.** The feature sets of section H, with
    SOAP's weight decay defaulting to 0?
    *Recommended: yes.*
16. **Second order for learned energies.** Gauss–Newton only?
    *Recommended: yes; exact Hessians would need third derivatives of
    the networks.*

## M. Sources

- PyTorch 2.15.0, the current release (28 October 2026):
  <https://github.com/pytorch/pytorch/releases>. Its C++ optimizers
  (`torch/csrc/api/include/torch/optim/`) are Adagrad, Adam, AdamW,
  LBFGS, RMSprop and SGD, with `StepLR` and reduce-on-plateau as
  schedulers: <https://docs.pytorch.org/cppdocs/api/optim/index.html>.
- Installing libtorch: <https://docs.pytorch.org/cppdocs/installing.html>.
- TorchScript's deprecation notice:
  <https://docs.pytorch.org/docs/2.9/jit.html>.
- SOAP: N. Vyas and others, "SOAP: Improving and Stabilizing Shampoo
  using Adam", <https://arxiv.org/abs/2409.11321>; reference
  implementation <https://github.com/nikhilvyas/SOAP>.
- Shampoo: V. Gupta, T. Koren, Y. Singer, "Shampoo: Preconditioned
  Stochastic Tensor Optimization" (2018); H.-J. M. Shi and others, "A
  Distributed Data-Parallel PyTorch Implementation of the Distributed
  Shampoo Optimizer", <https://arxiv.org/abs/2309.06497>; implementation
  <https://github.com/facebookresearch/optimizers>.
- Input-convex networks: B. Amos, L. Xu, J. Z. Kolter, "Input Convex
  Neural Networks" (2017).
- The discrete adjoint method both underlying plans follow: H. Zhang,
  E. Constantinescu, B. Smith, "PETSc TSAdjoint", arXiv:1912.07696.
