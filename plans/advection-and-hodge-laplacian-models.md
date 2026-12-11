# Plan: the advection and Hodge Laplacian models in GEMINA-DEC

2026-12-11. A plan, not documentation: nothing here is implemented.

It moves the solvers of two repositories,
[AdvectionModelDEC](https://github.com/celdredsandia/AdvectionModelDEC) and
[HodgeLaplacianDEC](https://github.com/celdredsandia/HodgeLaplacianDEC), into
GEMINA-DEC as two models, so that time integrators, sensitivities,
PDE-constrained optimization and learned components are built once, here,
and not once per repository. Read against AdvectionModelDEC `fc600dd`,
HodgeLaplacianDEC `d56bac0`, GEMINA-DEC `93c36bb` and DecLib++ `dfc1e14`
(GEMINA-DEC's CI pin is DecLib++ `e1358a1`).

Plans this one refers to and does not change:

- adjoints, tangent linear models and Hessian-vector products of the time
  stepping: GEMINA-DEC PR 33 (`TODO-adjoints.md`), "the adjoint plan";
- differentiable operators: DecLib++ PR 98
  (`TODO-differentiable-operators.md`), "the DecLib++ derivative plan", and
  the stencil language of DecLib++ PR 99;
- data-driven components: GEMINA-DEC PR 39
  (`plans/TODO-data-driven-components.md`) and DecLib++ PR 109
  (`plans/TODO-learned-expressions.md`), "the learned-components plans";
- PDE-constrained optimization: GEMINA-DEC PR 41
  (`plans/TODO-pde-constrained-optimization.md`), "the optimization
  plan", written in parallel with this one. Section I says what this plan
  hands it.

Contents

- A. Summary of what is proposed
- B. What is duplicated today
- C. What exists in the two repositories
- D. Framework work in GEMINA-DEC
- E. The advection model
- F. The Hodge Laplacian model
- G. Workflows, tests, examples and documentation
- H. What stays in DecLib++, and the fate of the two repositories
- I. Sensitivities, optimization and learned components
- J. CI and the DecLib++ pin
- K. Order of work
- L. Open questions, with recommendations

---

## A. Summary of what is proposed

1. **Advection becomes GEMINA-DEC's `prescribed-advection` model, grown to
   AdvectionModelDEC's feature set.** GEMINA-DEC already has that model
   (tracers of degree 0 and n, uniform and solid-body velocities, explicit
   Runge-Kutta). It gains forms of every degree, orientation and bundle,
   the velocity fields and exact solutions of AdvectionModelDEC, the skew
   form, density-weighted velocities and inflow data.
2. **The Hodge Laplacian becomes a model `hodge-laplacian` that is an
   ordinary GEMINA-DEC `System`**, the heat flow `u_t = -(L_w u - f)` of the
   weighted Hodge Laplacian. The source problem is its steady state and the
   eigenproblem is the spectrum of its linearization, so GEMINA-DEC gets
   two new *run kinds* next to time stepping, `steady` and `eigen`, that
   every model with a linearization can use. Time stepping the same system
   is the Hodge heat equation, which neither repository has today.
3. **Four framework pieces carry the deduplication** (section D): a
   linearization interface on `System`, diagonally implicit Runge-Kutta
   methods and the missing SSP families on top of it, the two run kinds,
   and variables and initial conditions for forms of every degree and
   bundle. Each is used at once by the two models and is what the adjoint
   and optimization plans attach to.
4. **Nothing moves into or out of DecLib++'s operator layers.** Both models
   already call DecLib++ for every operator and solver; those calls move
   with them. Three sentences in DecLib++ that name the two repositories
   are updated (section H).
5. **The Python tool sets fold into `gemina_workflows`**, the convergence
   studies into the verification report, and the documentation into
   GEMINA-DEC's docs. Both repositories are archived once GEMINA-DEC passes
   every test they pass now.
6. **No DecLib++ pin bump is needed to start.** Both repositories build
   against the pinned DecLib++ `e1358a1` (checked, section J). A bump to
   the current DecLib++ is still recommended as its own pull request.

## B. What is duplicated today

The three repositories each carry a full stack around DecLib++:

| Piece | AdvectionModelDEC | HodgeLaplacianDEC | GEMINA-DEC |
|---|---|---|---|
| Driver | `advect` (YAML) | `hodge-cli` (PETSc options) | `gemina-run` (YAML) |
| Config reader | yaml-cpp reader, mirrored by a Python schema with a drift test | `spec_from_options`, plus a JSON Schema and a YAML-to-options translator in Python | `Config` with strict keys, `--validate` |
| Time integrators | Shu-Osher explicit RK (SSP families, RK4), DIRK with SNES | none | Butcher and Shu-Osher explicit RK, Kinnmark-Gray, staggered, compositions, energy-conserving collocation, split |
| Implicit solves | `NonlinearProblem` per DIRK stage | `LinearProblem`, SLEPc | SNES inside `energy-conserving` only |
| Output | `run.h5` (fields and diagnostics), XDMF | results and spectrum files (`CheckpointFile`) | `statistics.csv`, `fields.h5`, `run-metadata.yaml` |
| Sweeps | `advect-runs sweep` | `hodge-flow generate` | `gemina_workflows.generate_cfgs` |
| Batch runner | `advect-runs run` | `hodge-flow run` | `gemina_workflows.run_batch` |
| Summaries | `summary.h5` | `hodge-flow collect` | `gemina_workflows.collect` |
| Convergence analysis | `advect-runs converge` | C++ `convergence_study`, `hodge-flow collect` | `gemina_workflows.report` |
| Plots | `plots.py` on `declib.post` | `plot.py`, `fields.py` on `declib.post` | `figures.py` (its own HDF5 readers) |
| Docs | Sphinx, Doxygen, Breathe, Exhale (RST), GitHub Pages | the same | Sphinx with MyST (Markdown), Doxygen, GitHub Pages |
| CI | builds DecLib++ `main` | fetches DecLib++ `main` | builds DecLib++ at `DECLIB_REF` |

Sizes, to judge the port: AdvectionModelDEC has 3,200 lines of C++ library
and driver, 1,760 of C++ tests (63 tests), 2,900 of Python tools and 1,150
of Python tests (50 tests). HodgeLaplacianDEC has 5,200 lines of library
and driver, 2,100 of C++ tests (45 tests), 1,940 of Python tools and 460 of
Python tests (24 tests). GEMINA-DEC has 18,100 lines of library, 5,500 of
C++ tests and 4,900 of Python.

What would be built three times if nothing changes: tangent, adjoint and
second-order runs of each stepper (the adjoint plan), the reduced
functional and the optimizers (the optimization plan), learned materials
and forcings (the learned-components plans), every new integrator, and
every improvement to sweeps, reports and plots. The adjoint plan already
picks `prescribed-advection` as its first model (its step 1), and the
learned-components plans start with learned Hodge star materials, which is
the coefficient problem HodgeLaplacianDEC solves. The two repositories are
the natural first test problems of those plans and cannot be reached by
them where they are.

## C. What exists in the two repositories

### C.1 AdvectionModelDEC

Solves `alpha_t + L_X alpha = 0` for straight and twisted k-forms,
k = 0..n, n = 1, 2, 3, on both grid mappings.

- **Forms:** scalar, or valued in a trivial bundle of any rank, the
  tangent bundle or the cotangent bundle (straight or twisted fibers).
- **Velocity:** a twisted (n-1)-form (the flux) or a straight vector-valued
  0-form; fields `constant`, `solid_body`, `vortex`, `deformation`
  (time-dependent) and `compressible`; optionally a density-weighted
  velocity `F / rho_bar` with a prescribed or the advected density, of
  order 2 or 4.
- **Operators (all DecLib++):** `LieDerivative` with centered, upwind,
  WENO3 and WENO5 reconstructions, velocity order 2, 4, 6, smooth upwind
  switches, gradient or adjoint fiber term; `SkewLieDerivative` (the
  energy-conserving split form) with SAT or strong inflow on open grids.
- **Open boundaries:** inflow data as DecLib++ exterior values, from the
  exact solution at each stage time or zero.
- **Exact solutions:** the pullback by the inverse flow map, with the fiber
  map (identity, `J^-1`, `J^T`) for bundles.
- **Time stepping:** `forward_euler`, `ssprk<s>2`, `ssprk33`, `ssprk<m^2>3`,
  `ssprk104`, `rk4`; `implicit_midpoint`, `crank_nicolson`, `sdirk2`,
  `sdirk3` on a `RightHandSide` interface with `jacobian()`, `linear()`,
  `has_exact_jacobian()`, `autonomous()` and `constrain()`.
- **Diagnostics:** L1, L2 and L-infinity errors (per fiber component too),
  energy, mass, minimum, maximum, undershoot, overshoot, and the boundary
  terms of the energy rate.
- **Studies:** 15 convergence studies and 10 example configs; their tables
  and plots are committed under `docs/convergence/`.

Open items it tracks: restart, Gauss-Legendre methods, the cost of implicit
WENO, and three DecLib++ items (a fourth-order WENO5 outflow closure, the
skew form for k >= 1 on open grids, a higher-order fiber term).

### C.2 HodgeLaplacianDEC

Solves the source problem `Delta u = f` and the eigenproblem
`Delta u = lambda u` for k-forms of every degree and orientation in 1D to
3D, on both grid mappings.

- **Boundary conditions:** periodic, essential or natural per face.
  `plan_boundary_conditions()` chooses the DecLib++ mechanism (essential
  dofs, implicit natural, dual boundary cells) and solves for the Hodge
  dual `star u` where DecLib++ has no direct mechanism.
- **Formulations:** primal (`declib::hodge_laplacian`, or assembled by
  hand as a check) and mixed (a saddle-point system in `sigma = delta u`
  and `u`, solved with a Schur-complement field split).
- **Coefficients:** density and conductivity (diffusion), permittivity and
  permeability (electromagnetics), scalar or diagonal tensors; constant,
  trigonometric, layered, box or read from a checkpoint, through DecLib++'s
  material Hodge star.
- **Solvers:** `declib::LinearProblem` and `LinearSolver` (CG with GAMG,
  MUMPS as a fallback), with the harmonic forms as the null space; SLEPc
  Krylov-Schur with shift-and-invert for the eigenproblem, with a second,
  deflated solve that checks no copy of a repeated eigenvalue was missed.
- **Manufactured solutions:** trigonometric forms with exact `d`, `delta`,
  `star` and `Delta`, also weighted, with homogeneous or nonzero boundary
  data; exact box spectra.
- **Refinement in C++:** `convergence_study` and `eigen_study` loop over
  levels inside one run.
- **Backend rule:** only the mesh factory may name `declib::stag`; a CMake
  check enforces it.

It has no time stepping. Open items it tracks: unstructured grids, Slurm
support, a license, tensor and interface test cases, and two DecLib++ items
(`BoundaryHodgeStar` with a material, saving a material in a checkpoint).

### C.3 Conventions that differ

| Topic | The two repositories | GEMINA-DEC (kept) |
|---|---|---|
| Key names | `snake_case`, `straight_on_primal` | kebab-case names of components and values (`straight-on-primal`), `snake_case` option keys |
| Validation | Python schema plus C++ reader | the C++ reader only, through `gemina-run --validate` |
| CFL number | Euclidean speed, scaled by the SSP coefficient by default | sum over axes of `|u_a|`, not scaled |
| Statistics | HDF5 (`/diagnostics`), "no CSV anywhere" | `statistics.csv` with 17 digits |
| Fields | `run.h5` | `fields.h5` and `exact.h5` (also `CheckpointFile`) |
| Completion mark | attribute in `run.h5` | `run-metadata.yaml` |
| Refinement | Hodge: levels inside one run | one run per resolution, grouped by the sweep |
| Test ranks | 1 and 2 (advection); 1, 2, 4 (Hodge) | 1, 2, 4 |
| Field plots | `declib.post` | `figures.py` reads `fields.h5` itself |

L.8 to L.11 ask about the ones that are real choices.

## D. Framework work in GEMINA-DEC

### D.1 A linearization on `System`

Implicit methods, steady solves and eigen runs all need the derivative of
the tendency. AdvectionModelDEC's `RightHandSide` already has the right
shape. In GEMINA-DEC it becomes an optional interface of a `System`:

```cpp
class LinearizableSystem {            // optional interface of a System
    // df/dx at (t, x), or an approximation good enough for Newton, as a DecLib++ operator on the
    // state's MultiFormSpace: it applies matrix-free and assembles for a preconditioner
    virtual declib::MultiOpPtr linearization(Real t, const State& x) const = 0;
    virtual bool linear() const;                    // f is affine in x
    virtual bool exact_linearization() const;       // not a Picard (frozen-weight) approximation
    virtual bool autonomous() const;
    virtual declib::NullSpace null_space() const;   // of the linearization, for singular solves
};
```

and `System` gains `constrain(t, x)`, with an empty default: unknowns that
are data (strong inflow, essential values that depend on time), whose rows
of the tendency are zero. `ButcherRK` and the new implicit methods call it
on every stage value; integrators that do not call it refuse, in `check()`,
a system that constrains.

This is the forward half of the adjoint plan's `DifferentiableSystem`
(`rhs_tangent` is this operator's action, `rhs_adjoint` its transpose). The
two are one interface: whichever lands first defines the class, and the
other extends it (L.12). When components become DecLib++ expressions
(adjoint plan, section C), `linearization()` is the `tangent()` of the
tendency graph and is no longer written by hand.

### D.2 Integrators

| AdvectionModelDEC | GEMINA-DEC now | Work |
|---|---|---|
| `forward_euler`, `ssprk22`, `ssprk33`, `ssprk43`, `ssprk104`, `rk4` | `euler`, `ssprk2`, `ssprk3`, `ssprk43`, `ssprk104`, `rk4` | none |
| `ssprk<s>2`, s >= 2 | `ssprk2` only | tableau family by name |
| `ssprk<m^2>3` (`ssprk93`, `ssprk163`) | `ssprk43` only | tableau family by name |
| `implicit_midpoint`, `crank_nicolson`, `sdirk2`, `sdirk3` | none for a general `System` | new `DiagonallyImplicitRK` |
| none | Kinnmark-Gray, staggered, compositions, `energy-conserving`, `split` | available to advection after the move |

`DiagonallyImplicitRK` (`implicit-midpoint`, `crank-nicolson`, `sdirk2`,
`sdirk3`) is a port of AdvectionModelDEC's class onto the `MultiForm`
state: each stage is a `declib::NonlinearProblem` solved by a
`NonlinearSolver` (options prefix `time_`), one Krylov solve when the
system is linear, with the matrix kept across steps when it is also
autonomous, Newton with the assembled matrix when the linearization is
exact, Jacobian-free Newton-Krylov preconditioned by it otherwise. It
requires `LinearizableSystem` and says so when the run is built. If the
adjoint plan's `StepOps` exists by then, the integrator is written on it
(a stage solve is its "solve" instruction); if not, it is moved onto it
with the other integrators in that plan's step 6.

Not ported: the CFL scaling by the SSP coefficient (L.11). Recorded in
`TODO.md`: fully implicit Gauss-Legendre methods for a general `System`
(the collocation code of `energy-conserving` is the place to start), and
lagging the frozen-WENO matrix across steps.

### D.3 Run kinds: `steady` and `eigen`

Today a run is a `Simulation`: a `System`, an initial state and a
`timestepping` block. Two more top-level blocks select two more kinds of
run on the same model, mesh, initial condition, output and PETSc options.
Exactly one of the three is given.

- **`steady:`** find `x` with `f(t0, x) = 0`. The model's tendency and
  `LinearizableSystem` give a `declib::NonlinearProblem` (a
  `LinearProblem` when `linear()`), solved by DecLib++'s solvers with the
  model's null space; options prefix `steady_`. A model whose steady
  equation has a better form than `f = 0` (the symmetric `K u = W f` of
  the Hodge Laplacian, or its mixed saddle-point system) supplies the
  problem itself through an optional `SteadyProblem` interface.
  Statistics are those of a time run at one "step": the model's
  statistics, errors against `exact_state`, and the solver's iterations
  and residual.
- **`eigen:`** the lowest `count` eigenpairs of `-f_x v = lambda v` at
  the initial state, with SLEPc. A model with a symmetric form supplies
  `K` and `W` with `-f_x = W^-1 K` (a `SymmetricForm` interface: the
  generalized Hermitian problem `K v = lambda W v`, shift-and-invert below
  the spectrum);
  HodgeLaplacianDEC's solver, with its check for missed copies of repeated
  eigenvalues, is ported as it is. Output: `spectrum.csv` (computed
  eigenvalues, exact ones and errors where the model knows them) and the
  modes as fields `mode_<i>` in `fields.h5`. SLEPc is an optional
  dependency (`GEMINA_ENABLE_SLEPC`, on when found); without it an `eigen`
  block is a `ConfigError`.

`Simulation` keeps the time loop; `SteadyRun` and `EigenRun` are small
classes beside it, and the shared construction (context, model, initial
condition, output, provenance) is factored out of `Simulation` so the
three do not repeat it. `gemina-run --validate` and
`--list-components` cover the new blocks.

Why run kinds and not a separate class of "stationary models": the
steady state of a `System` needs nothing the system does not already
have once D.1 exists, so every linearizable model gets steady solves and
normal modes (cavity modes of Maxwell, linear waves of the shallow-water
models, steady advection with inflow), and the adjoint of a steady run is
one transposed solve, the same instruction the adjoint plan already has
for implicit stages (section I). L.3 asks.

### D.4 Variables, initial conditions and boundary types

- **Variables of every form type.** `StateVariable` already holds a
  `declib::FormType` with its bundle. What is missing is in the models
  (`prescribed-advection` refuses degrees other than 0 and n) and in
  `discretize_scalar`, which maps only 0-forms and n-forms.
- **`form-fields` initial condition.** One entry per variable:
  `shape` (a `ScalarField` profile) times constant coefficients
  `components` on the basis k-forms, and `fiber` entries per fiber
  component for bundles; `tracer-fields` stays as the scalar case. The
  profiles map as `sine`, `gaussian`, `cosine_bell` to `cosine-bell` and
  `box` to `step`; parameters are checked one by one in the port.
- **Boundary types `essential` and `natural`** join `slip-wall`,
  `transmissive` and `inflow` in `mesh.boundaries`. As now, each model
  says which types it takes.
- **Error norms.** `Simulation` reports `error_<var>`, a relative
  coefficient 2-norm. The mass-weighted L1, L2 and L-infinity errors of
  AdvectionModelDEC and the relative L2 and maximum errors of
  HodgeLaplacianDEC are added as `error_l1_<var>`, `error_l2_<var>`,
  `error_linf_<var>`, computed once in the run classes with DecLib++'s
  inner products. `error_<var>` stays, since every existing study checks
  it.

## E. The advection model

One model, `prescribed-advection`, extended (L.2). Its block after the
move, with AdvectionModelDEC's key in the comment:

```yaml
mesh:
  dim: 2
  cells: [64, 64]
  periodic: false                          # mesh.boundary: open
  grid_mapping: twisted-on-primal          # mesh.mapping
  boundaries: {default: {type: inflow, moving: true}}   # inflow.data: exact
model:
  type: prescribed-advection
  velocity:
    type: vortex                           # velocity.field; its params inline
    representation: flux                   # flux | vector
    density: {shape: gaussian}             # velocity.density; or `advected`
  transport:
    reconstruction: weno5                  # discretization.*
    velocity_order: 4
    lie_form: cartan                       # cartan | skew
    fiber_term: gradient                   # gradient | adjoint
    density_order: 2
    inflow: sat                            # inflow.skew: sat | strong
  variables:
    tracers:
      - {name: alpha, degree: 1, orientation: straight, bundle: tangent}   # form.*
initial-conditions:
  name: form-fields                        # initial_condition.*
  params: {alpha: {shape: gaussian, components: [1, 0]}}
timestepping: {method: sdirk3, cfl: 2.0, final_time: 1.0}   # time.*
output: {directory: runs/vortex, stats_every: 10, fields_every: 50, exact_fields: true}
```

- **Velocities** become a small registry in the model: `uniform`
  (AdvectionModelDEC's `constant`), `solid-body` (2D and 3D), `vortex`,
  `deformation`, `compressible`, each with its inverse flow map, the
  Jacobian of that map, a speed bound and whether it is steady. A
  time-dependent field is rediscretized at each stage time; `rhs` already
  receives the time.
- **Open boundaries** use GEMINA-DEC's existing boundary configuration and
  nothing new: an open face is an `inflow` face, `moving: true` takes the
  exterior state from the exact solution at the stage time, and a
  segment's own `state` with a zero profile is AdvectionModelDEC's
  `inflow.data: zero`. The model writes the exterior state into DecLib++'s
  exterior values as AdvectionModelDEC does. `transmissive` faces
  (zero-gradient exterior) come for free. `slip-wall` is accepted only
  where the velocity has no normal component.
- **Exact solutions** go behind `System::exact_state`, which pulls each
  variable back by the velocity's inverse flow map and applies the fiber
  map. GEMINA-DEC's translated-profile solution for uniform flow is the
  special case and is removed.
- **Rejections** move from the two config readers to `ConfigError`s of the
  model: the skew form needs centered transport and a steady,
  divergence-free field, and on open grids a primal-hosted 0-form; the
  adjoint fiber term needs covector-valued twisted top-degree forms;
  `moving` inflow needs a flow map known at all times.
- **Statistics** keep GEMINA-DEC's column names (`mass_<var>`,
  `min_<var>`, `max_<var>`, `norm2_<var>`) and add `energy_<var>`,
  `undershoot_<var>`, `overshoot_<var>`, the per-fiber errors and
  `boundary_flux_<var>`.
- **Bound limiters** (`bound`, `ratio_bounds`), which GEMINA-DEC's
  transport block has and AdvectionModelDEC does not, become available to
  every advected form that DecLib++ supports them for.

## F. The Hodge Laplacian model

### F.1 The system

`hodge-laplacian` is a `System` in `models/` with one variable `u`, a
k-form of any degree and orientation:

    u_t = -(L_w u - f),      L_w = d delta_w + delta_w d,

the gradient flow of the functional
`F[u] = 1/2 (du, du)_w + 1/2 (delta_w u, delta_w u)_w - (f, u)_w`.
The operator is `declib::hodge_laplacian` on the solved space with the
materials of the coefficients, exactly as HodgeLaplacianDEC builds it, so
the boundary data stay the constant part of an affine operator that
DecLib++'s `LinearProblem` moves to the right-hand side.

| Problem | Run kind | What solves it |
|---|---|---|
| Source problem `L_w u = f` | `steady` | `SteadyProblem`: the symmetric primal system, or the mixed one |
| Eigenproblem `L_w u = lambda u` | `eigen` | `SymmetricForm`: `K x = lambda W x` on the free dofs, or the mixed pencil |
| Heat equation (new) | `timestepping` | `rhs` and `linearization` with the implicit methods of D.2, or explicit methods at a parabolic step |

```yaml
mesh:
  dim: 2
  cells: [16, 16]
  periodic: [false, true]
  grid_mapping: straight-on-primal
  boundaries: {x-low: essential, x-high: natural}
model:
  type: hodge-laplacian
  variables: {u: {degree: 1, orientation: twisted}}
  formulation: mixed                 # primal | mixed
  primal_operator: declib            # declib | composed (the hand-assembled check)
  coefficients:
    physics: diffusion               # none | diffusion | electromagnetics
    conductivity: {shape: sine, background: 1.75, amplitude: 0.5, wavenumbers: [1, 1]}
  source: manufactured               # or a form-fields entry
initial-conditions:
  name: hodge-manufactured
  params: {family: trig, boundary_data: inhomogeneous}
steady: {}                           # or  eigen: {count: 10}
```

### F.2 What ports, and where

| HodgeLaplacianDEC | GEMINA-DEC |
|---|---|
| `ProblemSpec`, `options`, the JSON Schema | the `model` block and `Config` checks |
| `MeshFactory`, `StagBoxMeshFactory` | `DecContext` |
| `bc_translator` (`BCPlan`, the Hodge-dual route) | in the model, driven by `mesh.boundaries`; the table generator stays, as a test that the docs table is current |
| `DiscreteProblem` (spaces, traces, harmonic forms, weights) | the model's constructor and its `null_space()` |
| `assembly` (primal, composed, mixed) | the model's `SteadyProblem` and `SymmetricForm` |
| `source_solver` | `SteadyRun` (generic) |
| `eigen_solver`, `spectrum` | `EigenRun` (generic) and the model's exact spectra |
| `manufactured`, `trig_term`, `form_basis`, `WeightedExact` | the `hodge-manufactured` initial condition and `exact_state` |
| `coefficient_spec`, `coefficient` | GEMINA-DEC's profile blocks (the Maxwell Hamiltonian already builds `declib::Material`s from them), plus what they lack: a phase per axis, layered and box profiles per cell, a coefficient read from a checkpoint, and derivatives of smooth profiles for the weighted manufactured source |
| `convergence_study`, `eigen_study`, `observed_rates` | removed: one run per level, rates from `gemina_workflows.report` |
| `output` | `fields.h5`, `statistics.csv`, `spectrum.csv` |

The mixed formulation stays (L.7): with DecLib++'s diagonal star it
duplicates the primal one, but DecLib++ now has Galerkin, MGD and
collocation stars whose inverses are not diagonal, which is the case the
mixed form exists for.

The model keeps HodgeLaplacianDEC's backend rule: it reaches the mesh only
through `DecContext`, `DiscreteManifold` and `FormSpace`, and the CMake
check that enforces it comes along (L.16).

### F.3 Time-dependent Hodge problems

- **Heat equation.** Comes with the system: step K.7 adds the tests (exact
  decay of box modes at the rate of each eigenvalue, every degree and
  boundary set, temporal orders of the implicit methods) and an example.
  It is the stiff, linear test problem the implicit integrators lack, and
  the first parabolic problem for the adjoint and optimization plans.
- **Wave equation** `u_tt + L_w u = 0` is a canonical Hamiltonian system
  in `(u, p)` with `H = 1/2 (p, p) + 1/2 (du, du) + 1/2 (delta u, delta u)`,
  so it belongs in the bracket framework (a `canonical` Poisson bracket
  and a `hodge-energy` Hamiltonian), where the staggered and
  energy-conserving integrators apply unchanged. Not in this plan's steps;
  recorded in `TODO.md` (L.4).
- A bracket form of the heat flow (a metric bracket with the entropy
  `-F`) is possible and not proposed (L.5).

## G. Workflows, tests, examples and documentation

### G.1 Python tools

`advectiondec_tools` and `hodge_flow` are not ported as packages. Their
functions map onto `gemina_workflows`, and the gaps are closed there:

| Function | In the two repositories | In `gemina_workflows` | Gap to close |
|---|---|---|---|
| Schema and validation | `config.py` (both), JSON Schema | `gemina-run --validate` on every generated config | none; the Python mirrors and the drift tests go away |
| Sweeps | products, `zip`, labelled options, `exclude`, `where` rules, sub-sweeps | `parameters`, `tied_parameter_sets`, `variants`, `fixed`, `exclude` | labelled options on more than one key (GEMINA-DEC has one `variants` axis); check that a parameter value may be a whole block |
| Batch runs | thread pool, `mpiexec`, skip finished runs | `run_batch` | none |
| Summaries | `summary.h5`, results tables | `collect` (CSV) | none |
| Convergence | `converge` with expected orders; errors against the finest level with `declib.post.restrict` | `report`: `convergence`, `self-convergence`, `min_order` | `self-convergence` across grids needs the restriction of the finest run (`declib.post.restrict`); an analysis for spectra (eigenvalue errors and rates per mode) |
| Plots | solution against exact, per-fiber panels, diagnostics series, sweep and convergence plots, mode and spectrum plots, 3D screenshots | `figures.py`: profiles, maps, slices, lines, histories | figure kinds for k-forms and bundles drawn with `declib.post` (L.10), spectrum and mode plots |
| Reading a run | `Run` (`advectiondec_tools.io`) | none as a public class | a small `Run` reader of GEMINA-DEC run directories |

### G.2 Tests

GEMINA-DEC's rule "never weaken, skip or delete a test" is applied to the
move: every test of the two repositories is ported, or shown to be covered
by a named GEMINA-DEC test of the same property, or dropped with its
reason because its subject no longer exists. Each porting pull request
carries that ledger test by test. By file:

| Source | Tests | Destination |
|---|---|---|
| advection `test_stepper`, `test_time` | 13 | `tests/test_integrators.cpp` (orders of the new methods on scalar ODEs and on advection, implicit steps beyond the explicit limit, energy conservation of the skew form with implicit midpoint) |
| advection `test_fields` | 13 | `tests/test_advection_fields.cpp` |
| advection `test_solver` | 24 | `tests/test_advection.cpp`, beside the existing gate tests |
| advection `test_config`, `test_output` | 13 | `tests/test_config.cpp` and `tests/test_advection.cpp`; the tests of the reader itself (round trip through YAML, the SSP scaling) are dropped with the reader |
| advection pytest | 50 | `workflows/tests/` for sweep, runner, collect and plots; the convergence orders become studies of the verification report with `min_order`; the schema drift tests are dropped with the Python schema |
| Hodge `test_source`, `test_bc_solve`, `test_bc_plan`, `test_basis`, `test_manufactured` | 21 | `tests/test_hodge_laplacian.cpp` |
| Hodge `test_eigen`, `test_coefficient` | 14 | `tests/test_hodge_eigen.cpp`, `tests/test_hodge_coefficients.cpp` |
| Hodge `test_spec`, `test_output`, `test_mesh_factory` | 10 | `tests/test_config.cpp` and `tests/test_hodge_laplacian.cpp`; the mock mesh factory tests become tests against `DecContext` |
| Hodge pytest | 24 | `workflows/tests/`; the option-translation tests are dropped with the translator |

Advection's C++ tests run on 1 and 2 ranks today; in GEMINA-DEC they run
on 1, 2 and 4, so a few grids grow to keep 4 cells per axis per rank.

### G.3 Examples and studies

- Example configs: AdvectionModelDEC's 10 go to `configs/tracer-advection/`
  beside the existing 4; HodgeLaplacianDEC's 3 to
  `configs/hodge-laplacian/`. Each runs as a driver check in CTest, as the
  existing examples do.
- Studies: the 15 advection studies and its example sweep, and the 5
  Hodge sweeps (source, eigen, materials) become specs in `workflows/verification/` and two
  sections of `suite.yaml`, with the observed orders the two repositories
  assert today as `min_order`. Section J says which run at the `ci` level.
- The committed tables and plots of `docs/convergence/` and
  `docs/examples/figures/` are not copied: the verification report
  generates their equivalents.

### G.4 Documentation

GEMINA-DEC's docs are Markdown (MyST); the two repositories' are RST, so
pages are converted, not copied.

| Source | Destination |
|---|---|
| advection `equation`, `bundles`, `discretization`, `open-boundaries` | `docs/theory/advection.md` (new) and the `prescribed-advection` section of `docs/user-guide/models.md` |
| advection `time-stepping` | `docs/user-guide/time-integration.md` and `docs/theory/time-integration.md` (the new methods, with measured orders) |
| advection `fields`, `configuration`, `output`, `sweeps`, `convergence` | `docs/user-guide/configuration.md`, `output.md`, `workflows.md` |
| Hodge `theory/forms`, `discrete`, `coefficients`, `proxies`, `bc-table` | `docs/theory/hodge-laplacian.md` and `hodge-boundary-conditions.md` (new), about 1,100 lines |
| Hodge `cli`, `workflow`, `results`, `examples` | `docs/user-guide/models.md`, a new `docs/user-guide/run-kinds.md` for `steady` and `eigen`, and the verification report |
| both `developer`, `getting-started` | nothing new: GEMINA-DEC's pages cover them |

`docs/developer/architecture.md` gains the run kinds and the
linearization interface, `README.md` the two models, and `TODO.md` the
open items of both repositories that are not DecLib++'s.

## H. What stays in DecLib++, and the fate of the two repositories

**Stays in DecLib++, unchanged:** every operator and solver the two models
call (`LieDerivative`, `SkewLieDerivative`, `ExtrusionScheme`,
`DensityWeightedVelocity`, `VelocityGradient`, `hodge_laplacian`,
`hodge_laplacian_terms`, the material stars, essential and natural
conditions, `boundary_projection`, `schur_complement`, `LinearProblem`,
`NonlinearProblem` and their solvers, `CheckpointFile`), `declib.post`, and
the PETSc cache with SLEPc, MUMPS and hypre. DecLib++'s own tests of the
Hodge Laplacian and of advection are operator tests and stay. Its examples
that step in time in user code (`advection.cpp`, `explicit_advection.py`,
`trisk_shallow_water.cpp`) stay too: they are short, they show operators,
and DecLib++ decided that time integration belongs to user libraries.

**Changes in DecLib++** are three sentences: `TODO.md` cites
AdvectionModelDEC's measurement of the WENO5 outflow closure, the
`petsc-cache.yml` header names HodgeLaplacianDEC as the user of SLEPc and
MUMPS, and `AGENTS.md` mentions "downstream codes". They point to
GEMINA-DEC after the move.

**Moves into DecLib++:** nothing in this plan. Three things are candidates
and are left in GEMINA-DEC unless L.6 is answered otherwise: a wrapper of
SLEPc next to `LinearSolver`, the cohomology of a box
(`harmonic_masks`), and the manufactured forms with exact `d`, `delta`,
`star` and `Delta`, which DecLib++'s own tests could use.

**DecLib++ items the two repositories wait for** stay in DecLib++'s
`TODO.md`, where they already are, and GEMINA-DEC's `TODO.md` names them:
a fourth-order WENO5 outflow closure, the skew form for k >= 1 and for
dual-hosted forms on open grids, a higher-order fiber term,
`BoundaryHodgeStar` with a material, saving a material in a checkpoint,
and a direct natural condition for dual-hosted forms.

**The two repositories.** The code is rewritten onto GEMINA-DEC's
interfaces, so their git history is not imported; each porting pull
request names the source commit. When GEMINA-DEC passes the ledger of G.2
for a repository, that repository gets a last commit (a README that points
to GEMINA-DEC and to the page that replaces its docs) and is archived,
which also freezes its GitHub Pages site. Archiving is a repository
setting, so it is Chris's step; the last commit needs the repository
attached to a project, since this project reads them only.

## I. Sensitivities, optimization and learned components

Nothing here is designed in this plan. It lists what the move gives the
other plans, and the one seam it adds.

- **Advection** is the adjoint plan's step 1 model. After the move that
  step can also cover forms of every degree and bundles, time-dependent
  velocities, the implicit methods (whose adjoint is one transposed solve
  per stage with the same matrix) and inflow data. Centered transport and
  the skew form are linear, so their derivatives are exact; upwind and
  WENO are piecewise smooth and fall under that plan's K.6. Controls: the
  initial forms and the velocity, as that plan lists, and later the inflow
  data.
- **A steady run** is, in the adjoint plan's terms, a run of one step
  whose step is one solve. `SteadyRun` is written on that plan's solve
  instruction, so `sensitivity` blocks work with `steady` without a
  trajectory: the adjoint is one transposed solve
  (`LinearSolver::solve_transpose`, or `solve_linearized_transpose` of the
  DecLib++ derivative plan, section I), and for the symmetric Hodge system
  it reuses the forward solver. `ReducedFunctional` then needs no second
  form for stationary problems, which is what the optimization plan should
  be able to assume.
- **The Hodge model's controls** are the source, the coefficients and the
  boundary data. Coefficients enter through the two-argument material star
  (DecLib++ derivative plan G.2, its step 6). The model's coefficient
  slots are the same `declib::Material`s the learned-components plans
  replace by learned materials (PR 39 D.1), so a learned conductivity or
  permittivity works in `hodge-laplacian` without model code.
- **Problems for the optimization plan.** Its first twin experiment is
  the initial tracer of linear advection (its section L); after the move
  that experiment can also use implicit steppers, forms of any degree and
  a velocity as the control. New ones the move makes available:
  recovering a conductivity from observations of a steady diffusion
  problem (linear state equation, exact Gauss-Newton Hessian,
  manufactured truth), and the heat equation as its parabolic version.
  That plan leaves full-space methods out and notes that they pay for
  steady and implicit problems (its section O); the steady Hodge problem
  is the natural test if they are taken up.
- **Eigenvalue sensitivities** (`d lambda = x^T (dK - lambda dW) x` for a
  simple eigenvalue) are not in any plan. `EigenRun` keeps `K`, `W` and
  the modes so that they can be added; recorded in `TODO.md`.

## J. CI and the DecLib++ pin

- **The pin.** GEMINA-DEC builds DecLib++ at `DECLIB_REF = e1358a1`
  (DecLib++ PR 64); DecLib++ `main` is at PR 121. The two repositories
  build DecLib++ `main` in CI, with no pin. Checked for this plan on
  2026-12-11 in a cloud session: both repositories at the commits above
  configure and build, tests and drivers included, against DecLib++
  `e1358a1` with the current PETSc cache (PETSc 3.26, SLEPc 3.26).
  Their C++ suites pass against it on one rank: AdvectionModelDEC's 63
  tests in 106 s, HodgeLaplacianDEC's 45 tests in 578 s and its driver
  checks. Not run: 2 and 4 ranks, the advection example runs and the two
  pytest suites. So the port can start on the current pin.
- **A bump is still due**, as its own pull request before or beside the
  port: the pin is 28 merged pull requests behind, and DecLib++ changed the
  extrusion reconstructions in that range, so the verification report's
  numbers can move and need review on their own, not mixed into a port.
- **What the pin changes for the two models.** Today a DecLib++ change
  that breaks them shows at their next CI run against `main`. After the
  move it shows at GEMINA-DEC's next pin bump. A scheduled build of
  GEMINA-DEC against DecLib++ `main`, weekly and not required for merging,
  keeps the early signal (L.13). A DecLib++ feature a model needs is used
  as GEMINA-DEC does now: the pull request pins to the DecLib++ branch
  until it merges.
- **SLEPc.** The PETSc cache GEMINA-DEC's CI downloads already holds SLEPc
  and MUMPS. CI asserts that SLEPc was found, so the eigen tests cannot be
  skipped silently.
- **`declib.post`.** The workflow tests that plot k-forms need it; CI
  installs it from the pinned DecLib++ checkout (`pip install ./python`
  installs it without the compiled extension).
- **Time.** GEMINA-DEC's verification report takes about 2 h 10 min at the
  `ci` level. The new sections are split by level: at `ci`, the 1D and 2D
  advection orders on the two finest grids of each study and the 2D Hodge
  source and eigen matrices; at `full`, everything the two repositories
  run today (3D, the 256^2 bundle studies, the material sweeps). The C++
  tests of both repositories run in full in CTest; on one rank they take
  about 2 and 10 minutes today (4 cores, one OpenMP thread), so the Hodge
  convergence matrices are the part to watch on 1, 2 and 4 ranks.
- **Docs.** The strict Sphinx build covers the new pages. The Pages sites
  of the two repositories stop changing when they are archived.
- This plan's pull request touches only `plans/`, so it starts no
  workflow.

## K. Order of work

Each step is one pull request on a new branch, started on Chris's go.
Steps 1 to 3 (advection) and 4 to 6 (Hodge) are independent tracks; 4
needs only D.1 from step 1.

0. **Pin bump** (recommended, independent): `DECLIB_REF` to the current
   DecLib++ `main`, the verification report regenerated and its changes
   reviewed.
1. **Linearization and integrators.** `LinearizableSystem`,
   `System::constrain`, `DiagonallyImplicitRK`, the SSP families; the
   existing tracer model implements the interface from
   `LieDerivative::jacobian`. Tests: orders on scalar ODEs and on
   advection, implicit steps beyond the explicit limit.
2. **Advection, periodic.** Variables of every degree and bundle,
   `form-fields`, the velocity registry with both representations and time
   dependence, exact solutions by pullback, the new statistics and error
   norms. Ports `test_fields` and the periodic part of `test_solver`.
3. **Advection, complete.** Inflow data on `mesh.boundaries`, the skew
   form with SAT and strong inflow, density-weighted velocities, the
   adjoint fiber term; the remaining tests, the example configs, the 15
   studies in the report, the docs pages, the workflow gaps of G.1 that
   advection needs. AdvectionModelDEC reaches parity and is archived.
4. **Run kinds.** `steady` and `eigen`, the shared run construction,
   boundary types `essential` and `natural`, SLEPc as an optional
   dependency, `spectrum.csv` and mode output; a first `hodge-laplacian`
   restricted to 0-forms (the Poisson problem) so the run kinds land with
   a user and tests.
5. **Hodge Laplacian, complete without coefficients.** Every degree,
   orientation and mapping, the boundary plan with the Hodge-dual route,
   manufactured solutions with nonzero data, primal and mixed
   formulations, harmonic forms, exact box spectra. Ports the source,
   boundary and eigen tests.
6. **Coefficients.** The material slots on GEMINA-DEC's profile blocks,
   layered and checkpoint coefficients, weighted manufactured solutions,
   the coefficient eigenproblem; the sweeps in the report, the theory
   pages, the workflow gaps of G.1 for spectra. HodgeLaplacianDEC reaches
   parity and is archived.
7. **Heat equation.** Tests and an example of time stepping
   `hodge-laplacian` with the implicit methods (F.3).
8. **Wrap-up.** `README.md`, `docs/developer/architecture.md`,
   `TODO.md`; the three sentences in DecLib++; the last commits of the two
   repositories.

The sensitivity work on the two models belongs to the adjoint plan's
steps and starts when its step 1 and the DecLib++ derivative plan's
solver step exist.

## L. Open questions, with recommendations

1. **One repository.** Move both solvers into GEMINA-DEC and archive the
   two repositories at parity, or keep them as thin applications that link
   GEMINA-DEC?
   *Recommended: move and archive. A thin application would still need its
   own CI, docs and pin, which is the duplication this removes.*
2. **Advection.** Extend `prescribed-advection`, or add a second model
   beside it?
   *Recommended: extend. It is the same equation, the gate tests keep
   guarding it, and the adjoint plan already names it as its first model.*
3. **Shape of the Hodge Laplacian.** A `System` (the heat flow) with
   `steady` and `eigen` run kinds that any linearizable model can use, or
   a separate class of stationary problems with its own registry?
   *Recommended: the `System` with run kinds. One model object, steady
   solves and normal modes for every model, and the adjoint of a steady
   run reuses the adjoint plan's solve instruction.*
4. **Time-dependent Hodge problems.** The heat equation as step 7, and the
   wave equation later as a canonical bracket model?
   *Recommended: yes to both, in that order. The heat equation costs
   little once steps 1 and 5 exist and gives the implicit methods and the
   optimization plan a parabolic problem.*
5. **Brackets for the heat flow.** Write it as a metric bracket, or keep
   it a plain `System`?
   *Recommended: a plain `System` now. The functional is written so that a
   bracket form can use it later.*
6. **Where the eigensolver lives.** `EigenRun` in GEMINA-DEC calling SLEPc,
   or a DecLib++ `EigenSolver` next to `LinearSolver`?
   *Recommended: GEMINA-DEC first. Move the wrapper to DecLib++ when
   eigenvalue derivatives are planned, since they need its graph.*
7. **The mixed formulation.** Port it, or keep only the primal one?
   *Recommended: port it. DecLib++'s non-diagonal stars are the case it is
   for, and it checks the primal form.*
8. **Output.** GEMINA-DEC's `statistics.csv`, `fields.h5` and
   `run-metadata.yaml` for the two models, although AdvectionModelDEC
   chose HDF5 for everything?
   *Recommended: yes, unchanged. The verification report reads them. HDF5
   statistics for all models would be a change of its own.*
9. **Configuration.** GEMINA-DEC's names and the C++ reader as the only
   schema, with no converter for old configs?
   *Recommended: yes. The shipped configs and studies are converted by
   hand in the port; there are 13 configs and 21 sweep and study files.*
10. **Field plots.** Draw the new figure kinds (k-forms, bundles, modes)
    with `declib.post`, making it an optional dependency of
    `gemina_workflows`, or extend `figures.py`'s own readers?
    *Recommended: `declib.post`. It already reconstructs proxies of
    k-forms; the existing figure kinds stay as they are.*
11. **CFL.** GEMINA-DEC's CFL number (sum over axes, not scaled by the SSP
    coefficient), with each converted study's `cfl` recomputed?
    *Recommended: yes. Sweeps tie `cfl` to the method where they compare
    SSP methods. AdvectionModelDEC's own notes prefer the sum over axes.*
12. **Order against the adjoint plan.** Steps 1 to 3 before that plan's
    step 1, with `LinearizableSystem` and `DifferentiableSystem` settled
    as one interface?
    *Recommended: yes. The port is forward-only and gives that step the
    full model; doing it after would mean differentiating the small model
    and then again the large one.*
13. **The pin.** Bump `DECLIB_REF` as step 0, and add a weekly build
    against DecLib++ `main` that does not block merging?
    *Recommended: both.*
14. **CI budget.** The split of J between the `ci` and `full` report
    levels?
    *Recommended: as in J, adjusted after the first measured run.*
15. **Strong inflow.** Port the skew form's strong inflow, which needs
    `System::constrain` in the integrators, or only the SAT version?
    *Recommended: port it. Essential data that depend on time (the heat
    equation, Maxwell) need the same hook.*
16. **Backend rule.** Make HodgeLaplacianDEC's rule, that only the mesh
    layer names `declib::stag`, a rule of all of GEMINA-DEC, with its CMake
    check? GEMINA-DEC already follows it: `src/discrete/dec_context.cpp`
    is the only file that names the backend.
    *Recommended: yes, for every file outside `discrete/`.*
17. **License.** HodgeLaplacianDEC lists a license as open, and none of
    the four repositories has a license file. Does the move wait for one?
    *Recommended: no, but decide it before the repositories are
    archived.*
