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
exact, the parameters as controls of a sensitivity run, and the seam that
training uses.

It builds on `TODO-adjoints.md` ("the adjoint plan"), which gives the
gradient of a cost of a whole run with respect to controls, and names
`ReducedFunctional` as the seam for optimization. Training a data-driven
component is PDE-constrained optimization with `theta` among the
controls. The optimization itself (optimizer, schedules, data handling)
is not planned here; section F lists what it needs from this plan.

Section J holds the open questions, each with a recommendation. When the
work is done this file is deleted and `TODO.md` keeps what remains.

Contents

- A. What a data-driven component is here
- B. What exists now
- C. Models and their configuration
- D. The components
- E. What holds for every `theta`
- F. Parameters as controls, and the seam for training
- G. Differentiability each use needs
- H. Tests and verification
- I. Order of work
- J. Open questions, with recommendations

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
and tests (J.3).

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
  integrator or the `sensitivity` block asks for (section G).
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

`EquationOfState` is called point by point today, which a network cannot
afford, so this needs the thermodynamics of `compressible-euler` and of
the brackets that read them as expressions or batched calls first. The
adjoint plan leaves Euler out of its steps, so a learned equation of
state is at first used forward, with parameters fitted offline to
equation-of-state data (F.3), and becomes trainable through the model
when Euler gets sensitivities (J.6).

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
  has) are declared by `budgets: [...]`.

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
  the accuracy they reach for the existing non-polynomial Hamiltonians.
  Casimirs of the bracket (mass, total entropy) are conserved as now.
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

These are tested with random parameters, not trained ones (section H).

## F. Parameters as controls, and the seam for training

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
output of an existing parameterization. `gemina_workflows.learn` does
that in Python with plain `torch` on the module that
`declib.learn.export` round-trips, and writes the parameter file a run
reads. It needs no bindings and no adjoints, and is how a learned
component is first used and how training through the model is
initialized.

### F.4 What training through the model needs later

Not planned here; listed so that nothing above is in its way:

- a reduced functional summed over several runs (initial conditions,
  observation sets), with the runs spread over sub-communicators;
- an optimizer on the control vector: TAO from the driver, or
  `torch.optim` from Python through DecLib++'s `as_torch_function` (which
  would need bindings of `ReducedFunctional`);
- regularization of `theta` as cost components;
- parameter checkpoints and loss histories in the output.

## G. Differentiability each use needs

| Use | Forward run | Adjoint gradient | Exact Hessian-vector product |
|---|---|---|---|
| material, forcing, dissipation coefficient | value | first derivatives | second |
| energy term, equation of state | first derivatives (the gradient of `H`) | second | third |
| the same with an implicit integrator | one order more than the forward column, for Newton | as above | as above |

A model reports its order; a run that needs more fails at construction,
naming the model, and suggests `hessian: gauss-newton` where that is
enough. Energy terms need smooth activations in any case.

## H. Tests and verification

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

## I. Order of work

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
7. **Wrap-up.** `gemina_workflows.learn` (F.3), the user-guide and theory
   pages, example configs, the `README.md` status, remaining items in
   `TODO.md`, this file deleted.

Steps 3 to 6 are independent of each other once 1 and 2 are in. The
offline fit of step 7 can move ahead of any of them.

## J. Open questions, with recommendations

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
8. **Where training runs.** The driver with TAO on the control vector,
   or Python with `torch.optim`? The second needs Python bindings of
   `ReducedFunctional`, which GEMINA-DEC does not have.
   *Recommended: decide with the optimization work. This plan needs
   neither; the offline fit of F.3 covers the first uses.*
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
    `GEMINA_ENABLE_TORCH`, `gemina_workflows.learn`.
    *Recommended: as written.*
