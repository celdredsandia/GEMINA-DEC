# Plan: the advection and Hodge Laplacian models in GEMINA-DEC

2026-12-11, revised 2026-12-12 with Chris's answers from the two rounds of
the review of PR 42 (section L), and extended the same day with the move of
all of GEMINA-DEC to DecLib++ expressions and solvers (section M). A plan, not documentation: nothing here is implemented.

It moves the solvers of two repositories,
[AdvectionModelDEC](https://github.com/celdredsandia/AdvectionModelDEC) and
[HodgeLaplacianDEC](https://github.com/celdredsandia/HodgeLaplacianDEC), into
GEMINA-DEC as two models, so that time integrators, sensitivities,
PDE-constrained optimization and learned components are built once, here,
and not once per repository. Read against AdvectionModelDEC `fc600dd`,
HodgeLaplacianDEC `d56bac0`, GEMINA-DEC `93c36bb` and DecLib++ `dfc1e14`
(GEMINA-DEC's CI pin was DecLib++ `e1358a1`).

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
  plan", written in parallel with this one.

This plan is carried out before the adjoint plan (L.12). Section D.1 says
how its interfaces are shaped for that plan, and section I lists what the
other plans should know about it.

Contents

- A. Summary of what is decided
- B. What is duplicated today
- C. What exists in the two repositories
- D. Framework work in GEMINA-DEC
- E. The advection model
- F. The Hodge Laplacian model
- G. Workflows, tests, examples and documentation
- H. DecLib++: what stays, what it gains, and the fate of the two repositories
- I. Sensitivities, optimization and learned components
- J. CI: building against DecLib++ `main`
- K. Order of work
- L. Decisions
- M. Everything through DecLib++ expressions and solvers (decided)

---

## A. Summary of what is decided

1. **Advection becomes GEMINA-DEC's `prescribed-advection` model, grown to
   AdvectionModelDEC's feature set.** GEMINA-DEC already has that model
   (tracers of degree 0 and n, uniform and solid-body velocities, explicit
   Runge-Kutta). It gains forms of every degree, orientation and bundle,
   the velocity fields and exact solutions of AdvectionModelDEC, the skew
   form with SAT and strong inflow, density-weighted velocities and inflow
   data.
2. **The Hodge Laplacian becomes a model `hodge-laplacian` that is an
   ordinary GEMINA-DEC `System`**, the heat flow `u_t = -(L_w u - f)` of the
   weighted Hodge Laplacian. The source problem is its steady state and the
   eigenproblem is the spectrum of its linearization, so GEMINA-DEC gets
   two new *run kinds* next to time stepping, `steady` and `eigen`, that
   every model with a linearization can use. Time stepping the same system
   is the Hodge heat equation, which neither repository has today. The
   primal and the mixed formulation are both ported.
3. **Framework pieces that carry the deduplication** (section D): a
   linearization interface on `System`, built here first and shaped so
   that the adjoint plan extends it; diagonally implicit Runge-Kutta
   methods and the missing SSP families; the two run kinds; variables and
   initial conditions for forms of every degree and bundle.
4. **DecLib++ keeps every operator and gains two things** (section H): an
   `EigenSolver` class on SLEPc next to `LinearSolver`, and whatever
   `declib.post` lacks for the new plots.
5. **GEMINA-DEC's statistics move from CSV to HDF5 for every model**
   (D.5), with `run-metadata.yaml` kept, before the ports.
6. **The Python tool sets fold into `gemina_workflows`** with GEMINA-DEC's
   configuration schema as the only one, the convergence studies into the
   verification report, and the documentation into GEMINA-DEC's docs. Both
   repositories are archived once GEMINA-DEC passes every test they pass
   now and a license is chosen.
7. **GEMINA-DEC's CI builds DecLib++ `main`** in place of a pinned commit
   (section J), so a DecLib++ change that breaks GEMINA-DEC shows at once.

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

| Topic | The two repositories | GEMINA-DEC |
|---|---|---|
| Key names | `snake_case`, `straight_on_primal` | kebab-case names of components and values (`straight-on-primal`), `snake_case` option keys |
| Validation | Python schema plus C++ reader | the C++ reader only, through `gemina-run --validate` |
| CFL number | Euclidean speed, scaled by the SSP coefficient by default | sum over axes of `|u_a|`, not scaled |
| Statistics | HDF5 (`/diagnostics`), "no CSV anywhere" | `statistics.csv` with 17 digits today; HDF5 after step 1 (D.5) |
| Fields | `run.h5` | `fields.h5` and `exact.h5` (also `CheckpointFile`) |
| Completion mark | attribute in `run.h5` | `run-metadata.yaml` |
| Refinement | Hodge: levels inside one run | one run per resolution, grouped by the sweep |
| Test ranks | 1 and 2 (advection); 1, 2, 4 (Hodge) | 1, 2, 4 |
| Field plots | `declib.post` | `figures.py` reads `fields.h5` itself; new figure kinds use `declib.post` |

GEMINA-DEC's convention is kept in every row but two: statistics move to
HDF5 for all of GEMINA-DEC (L.8), and new plots use `declib.post` (L.10).

## D. Framework work in GEMINA-DEC

### D.1 A linearization on `System`

Implicit methods, steady solves and eigen runs all need the derivative of
the tendency. AdvectionModelDEC's `RightHandSide` already has the right
shape. In GEMINA-DEC it becomes an optional interface of a `System`:

```cpp
enum class LinearizationQuality { Exact, Piecewise, Approximate };

class LinearizableSystem {            // optional interface of a System
    // df/dx at (t, x) as a DecLib++ operator on the state's MultiFormSpace: apply() is the tangent
    // product, apply_transpose() the adjoint product, assemble() the matrix for a preconditioner
    virtual declib::MultiOpPtr linearization(Real t, const State& x) const = 0;
    virtual bool linear() const;                              // f is affine in x
    virtual LinearizationQuality linearization_quality() const;
    virtual bool autonomous() const;
    virtual declib::NullSpace null_space() const;             // of the linearization, for singular solves
};
```

and `System` gains `constrain(t, x)`, with an empty default: unknowns that
are data (strong inflow, essential values that depend on time), whose rows
of the tendency are zero. `ButcherRK` and the new implicit methods call it
on every stage value; integrators that do not call it refuse, in `check()`,
a system that constrains.

**Fit with the adjoint plan.** This plan runs first (L.12), so the
interface is fixed here and has to be the one the adjoint plan extends.
Checked against that plan's sections C and D and the DecLib++ derivative
plan's sections J and O, that asks for the following, all part of step 2:

- *One operator, both products.* `linearization(t, x)` returns a
  `declib::MultiOperator`, which already has `apply`, a matrix-free
  `apply_transpose` and `assemble`. Its action is the adjoint plan's
  `rhs_tangent` and its transpose is `rhs_adjoint`. `DifferentiableSystem`
  then derives from `LinearizableSystem`, gets both products from it by
  default, and adds only what is new there: the second-order product, the
  derivatives with respect to parameters, and the versions per term set
  (`rhs_terms`, `group_tendency`, `rhs_frozen`).
- *Transposes are algebraic*, of coefficient vectors in the layout of the
  `MultiFormSpace`, which is the covector convention the DecLib++
  derivative plan proposes (its P.9).
- *Three qualities, not a boolean.* `Exact`, `Piecewise` (the derivative
  of the active branch: upwind sides) and `Approximate` (frozen WENO
  weights, Picard) are the values of DecLib++'s planned
  `DerivativeQuality`; the enum becomes an alias of it when it exists.
  Implicit solves use Newton with the assembled operator for `Exact` and
  `Piecewise`, and Jacobian-free Newton-Krylov preconditioned by it for
  `Approximate`. A sensitivity run will refuse `Approximate` unless asked.
- *Prescribed data are named forms of the model*, not values captured in
  closures: the velocity, the inflow state, the source and the
  coefficients. The adjoint plan's controls ("a prescribed velocity",
  "material coefficients") then attach to them as leaves without a
  rewrite of the model.
- *Integrators use three kinds of instruction only*: linear combinations
  of state vectors, evaluations of the system (`rhs`, `constrain`) and
  solves declared by their residual. The new implicit integrator and the
  steady run are written that way, so moving them onto the adjoint plan's
  `StepOps` is a mechanical change. `constrain` is an affine projection,
  whose tangent and transpose are the projection. Matrices kept across
  steps are caches that do not change results.
- *Fixed steps.* The new integrators take the step they are given, as the
  adjoint plan assumes; no step-size control inside them.
- *The checks exist before the adjoint plan starts.* Both models get the
  dot-product test `<J v, w> = <v, J^T w>` to round-off and the Taylor
  test of `linearization` against `rhs` (order 2; `Piecewise` operators
  away from their switches), on 1, 2 and 4 ranks. These are the
  model-level tests of the adjoint plan's section H.

When components become DecLib++ expressions (adjoint plan, section C),
`linearization()` is the `tangent()` of the tendency graph and is no
longer written by hand.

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
`Exact` or `Piecewise`, Jacobian-free Newton-Krylov preconditioned by it
when it is `Approximate`. It requires `LinearizableSystem` and says so
when the run is built. The adjoint plan's `StepOps` does not exist yet,
so the integrator is written directly, under the rules of D.1 (a stage
solve is declared by its residual), and moves onto `StepOps` with the
other integrators in that plan's step 6.

Not ported: the CFL scaling by the SSP coefficient (L.11); each converted
study's `cfl` is recomputed for GEMINA-DEC's CFL number. Recorded in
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
  the initial state, with DecLib++'s `EigenSolver` (H; options prefix
  `eigen_`). A model with a symmetric form supplies `K` and `W` with
  `-f_x = W^-1 K` (a `SymmetricForm` interface: the generalized Hermitian
  problem `K v = lambda W v`, shift-and-invert below the spectrum).
  HodgeLaplacianDEC's solver, with its check for missed copies of repeated
  eigenvalues, moves to DecLib++ and is called from here. Output: a group
  `/spectrum` in the statistics file (D.5: computed eigenvalues, exact
  ones and errors where the model knows them, residuals) and the modes as
  fields `mode_<i>` in `fields.h5`. GEMINA-DEC does not link SLEPc itself:
  when `declib::EigenSolver::available()` is false, an `eigen` block is a
  `ConfigError`.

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
for implicit stages (section I). Decided in L.3.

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

### D.5 Statistics in HDF5

Decided in review (L.8): GEMINA-DEC writes its statistics to HDF5 for
every model, as AdvectionModelDEC does, and keeps `run-metadata.yaml`.
This changes existing code and is its own step (K.1), before the ports, so
that the ported studies are written once.

- **File.** `statistics.csv` becomes `statistics.h5`: a group
  `/statistics` with one extendable double-precision dataset per column,
  under the column names used now, one entry per statistics row. This is
  AdvectionModelDEC's `/diagnostics` layout. Eigen runs add a group
  `/spectrum` (D.3). It is a file of its own, not a group of `fields.h5`
  (L.18): it is written at every row and must stay readable when a run is
  killed, while `fields.h5` is written in parallel by DecLib++'s
  `CheckpointFile` and can be large or absent. A run directory is
  `statistics.h5`, `fields.h5`, `exact.h5` and `run-metadata.yaml`.
- **Writer.** `StatisticsWriter` keeps its interface (`StatsRow`), so no
  model or integrator changes. It writes from rank 0 and flushes the file
  at every row, so a run that fails or is killed leaves the rows written
  so far readable. The verification report relies on that today for the
  runs that are expected to fail; a test kills a run and reads the file.
- **Completion and provenance** stay in `run-metadata.yaml`
  (`completed`, the failure record, the commit hashes), which
  `run_batch --skip-existing` reads. AdvectionModelDEC's `complete`
  attribute is not ported.
- **HDF5 becomes a required dependency.** Today field output is skipped
  without a message when DecLib++ was built without HDF5; with statistics
  in HDF5 the build fails at configure time instead.
- **Readers.** One function in `gemina_workflows` reads a run's
  statistics, and `collect`, `report`, `figures` (the history plots) and
  `tools/check_stats.py` (the driver checks of CTest) use it. The docs
  pages that show `statistics.csv` (quickstart, output, workflows) and
  four workflow test files change with them.
- **Summaries** (L.19). `collect` writes `summary.h5`, in
  AdvectionModelDEC's layout, with `--csv` for a copy to look at. The
  tables the verification report commits under
  `docs/verification/generated/` stay Markdown and YAML: they are
  documentation that is read and diffed in pull requests.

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
- **Statistics** (in HDF5, D.5) keep GEMINA-DEC's column names (`mass_<var>`,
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
| `eigen_solver` | DecLib++ `EigenProblem` and `EigenSolver` (H), called by `EigenRun` (generic) |
| `spectrum` | the model's exact spectra |
| `manufactured`, `trig_term`, `form_basis`, `WeightedExact` | the `hodge-manufactured` initial condition and `exact_state` |
| `coefficient_spec`, `coefficient` | GEMINA-DEC's profile blocks (the Maxwell Hamiltonian already builds `declib::Material`s from them), plus what they lack: a phase per axis, layered and box profiles per cell, a coefficient read from a checkpoint, and derivatives of smooth profiles for the weighted manufactured source |
| `convergence_study`, `eigen_study`, `observed_rates` | removed: one run per level, rates from `gemina_workflows.report` |
| `output` | `fields.h5` and the statistics file with its `/spectrum` group (D.5) |

The mixed formulation stays (L.7): with DecLib++'s diagonal star it
duplicates the primal one, but DecLib++ now has Galerkin, MGD and
collocation stars whose inverses are not diagonal, which is the case the
mixed form exists for.

The model keeps HodgeLaplacianDEC's backend rule: it reaches the mesh only
through `DecContext`, `DiscreteManifold` and `FormSpace`, and the CMake
check that enforces it comes along (L.16).

### F.3 Time-dependent Hodge problems

- **Heat equation.** Comes with the system: step K.9 adds the tests (exact
  decay of box modes at the rate of each eigenvalue, every degree and
  boundary set, temporal orders of the implicit methods) and an example.
  It is the stiff, linear test problem the implicit integrators lack, and
  the first parabolic problem for the adjoint and optimization plans.
- **Later models** (L.4), recorded in `TODO.md` and not in this plan's
  steps: the Hodge wave equation in first-order form, advection-diffusion
  and wave-diffusion.
- The heat flow stays a plain `System`; it is not written as a metric
  bracket (L.5).

## G. Workflows, tests, examples and documentation

### G.1 Python tools

`advectiondec_tools` and `hodge_flow` are not ported as packages. Their
functions map onto `gemina_workflows`, and the gaps are closed there:

| Function | In the two repositories | In `gemina_workflows` | Gap to close |
|---|---|---|---|
| Schema and validation | `config.py` (both), JSON Schema | `gemina-run --validate` on every generated config | none; the Python mirrors and the drift tests go away |
| Sweeps | products, `zip`, labelled options, `exclude`, `where` rules, sub-sweeps | `parameters`, `tied_parameter_sets`, `variants`, `fixed`, `exclude` | labelled options on more than one key (GEMINA-DEC has one `variants` axis); check that a parameter value may be a whole block |
| Batch runs | thread pool, `mpiexec`, skip finished runs | `run_batch` | none |
| Summaries | `summary.h5`, results tables | `collect` (CSV) | `collect` reads HDF5 statistics and writes `summary.h5`, with `--csv` for a copy (D.5, L.19) |
| Convergence | `converge` with expected orders; errors against the finest level with `declib.post.restrict` | `report`: `convergence`, `self-convergence`, `min_order` | `self-convergence` across grids needs the restriction of the finest run (`declib.post.restrict`); an analysis for spectra (eigenvalue errors and rates per mode) |
| Plots | solution against exact, per-fiber panels, diagnostics series, sweep and convergence plots, mode and spectrum plots, 3D screenshots | `figures.py`: profiles, maps, slices, lines, histories | figure kinds for k-forms and bundles drawn with `declib.post`, with missing features added to `declib.post` in DecLib++ (L.10, H); spectrum and mode plots |
| Reading a run | `Run` (`advectiondec_tools.io`) | none as a public class | a small `Run` reader of GEMINA-DEC run directories (metadata, HDF5 statistics, spectrum, fields through `declib.post`); the one statistics reader of D.5 |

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
| Hodge `test_eigen`, `test_coefficient` | 14 | `tests/test_hodge_eigen.cpp`, `tests/test_hodge_coefficients.cpp`; `Eigen.ExactSpectra` and `Eigen.FormulationsAgree` also become DecLib++ tests of `EigenSolver` (H), and stay here as tests of the `eigen` run |
| Hodge `test_spec`, `test_output`, `test_mesh_factory` | 10 | `tests/test_config.cpp` and `tests/test_hodge_laplacian.cpp`; the mock mesh factory tests become tests against `DecContext` |
| Hodge pytest | 24 | `workflows/tests/`; the option-translation tests are dropped with the translator |

Advection's C++ tests run on 1 and 2 ranks today; in GEMINA-DEC they run
on 1, 2 and 4, so a few grids grow to keep 4 cells per axis per rank.
Tests that read `/diagnostics` of `run.h5` read the HDF5 statistics
instead; GEMINA-DEC's own tests and driver checks that read
`statistics.csv` change in step 1 without a change of what they assert.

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
open items of both repositories that are not DecLib++'s. The pages that
describe `statistics.csv` (quickstart, output, workflows, and one passage
of `docs/theory/weak-solutions.md`) change in step 1.

## H. DecLib++: what stays, what it gains, and the fate of the two repositories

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

**DecLib++ gains an eigensolver** (L.6). HodgeLaplacianDEC's
`eigen_solver` moves into DecLib++'s `solvers/` as two classes shaped like
`LinearProblem` and `LinearSolver`, in a DecLib++ pull request with its
tests, Python mirror and docs, as DecLib++'s conventions ask:

```cpp
class EigenProblem {      // A x = lambda B x on a FormSpace or a MultiFormSpace
    static EigenProblemPtr create(OpPtr A, OpPtr B = nullptr);            // B null: the identity
    static EigenProblemPtr create(MultiOpPtr A, MultiOpPtr B);            // block pencils
    // the kind (Hermitian, generalized Hermitian, non-Hermitian), essential conditions eliminated
    // by restriction to the free unknowns, and the components on which B vanishes
};
struct EigenSolverOptions { PetscInt count; Real shift; bool check_multiplicity; std::string prefix; /* ... */ };
class EigenSolver {
    static bool available();                       // false when DecLib++ was built without SLEPc
    void set_problem(EigenProblemPtr problem);
    EigenResult solve();                           // converged pairs, iterations, residuals
    Real eigenvalue(std::size_t i) const;
    void eigenvector(std::size_t i, Form& x) const;   // and a MultiForm overload
    EPS eps() const;                               // for what the options do not cover
};
```

- What is ported as it is: the generalized Hermitian problem restricted to
  the free unknowns with shift-and-invert below the spectrum; the mixed
  pencil whose `B` vanishes on the `sigma` block, shift-inverted by hand
  on the block where `B` is definite so that infinite eigenvalues never
  appear; the factorization defaults (MUMPS `LDL^T` when PETSc has it);
  and the second, deflated solve that checks no copy of a repeated
  eigenvalue was missed.
- SLEPc is an optional dependency of DecLib++ (`DECLIB_ENABLE_SLEPC`, on
  when found), as HDF5 is for `CheckpointFile`. The PETSc cache already
  holds SLEPc and slepc4py.
- The first version carries all of that (L.21). Non-Hermitian problems
  are accepted by the interface and tested on one small case only;
  GEMINA-DEC's `eigen` run on models that are not symmetric (advection,
  linear waves) is not in this plan's steps.
- Tests in DecLib++: the exact box spectra of `hodge_laplacian` for every
  degree, orientation, mapping and boundary set, the agreement of the
  primal and mixed pencils, repeated eigenvalues, on 1, 2 and 4 ranks.
  These are HodgeLaplacianDEC's `Eigen.ExactSpectra` and
  `Eigen.FormulationsAgree`; the model-level eigen tests (the convergence
  matrix, coefficients) go to GEMINA-DEC.
- GEMINA-DEC's `EigenRun` is then thin: it takes the pencil from the
  model, calls `declib::EigenSolver`, and writes the spectrum and the
  modes.

**`declib.post` gains what the plots need** (L.10). New figure kinds in
`gemina_workflows` draw fields with `declib.post`, and a generic feature
that is missing goes into `declib.post` in a DecLib++ pull request, not
into GEMINA-DEC. That was AdvectionModelDEC's rule and becomes
GEMINA-DEC's. Known gaps: `restrict` handles only primal-hosted forms,
which limits errors against the finest level; the rest is listed as each
port step meets it.

**Three sentences in DecLib++ change:** `TODO.md` cites
AdvectionModelDEC's measurement of the WENO5 outflow closure, the
`petsc-cache.yml` header names HodgeLaplacianDEC as the user of SLEPc and
MUMPS, and `AGENTS.md` mentions "downstream codes". They point to
GEMINA-DEC after the move.

**Left in GEMINA-DEC:** the cohomology of a box (`harmonic_masks`) and the
manufactured forms with exact `d`, `delta`, `star` and `Delta`, although
DecLib++'s own tests could use the latter.

**DecLib++ items the two repositories wait for** stay in DecLib++'s
`TODO.md`, where they already are, and GEMINA-DEC's `TODO.md` names them:
a fourth-order WENO5 outflow closure, the skew form for k >= 1 and for
dual-hosted forms on open grids, a higher-order fiber term,
`BoundaryHodgeStar` with a material, saving a material in a checkpoint,
and a direct natural condition for dual-hosted forms.

**The two repositories** are moved and archived (L.1). The code is
rewritten onto GEMINA-DEC's interfaces, so their git history is not
imported; each porting pull request names the source commit. When
GEMINA-DEC passes the ledger of G.2 for a repository, that repository gets
a last commit (a README that points to GEMINA-DEC and to the page that
replaces its docs) and is archived, which also freezes its GitHub Pages
site. A license is chosen before either is archived (L.17); the move does
not wait for it. Archiving is a repository setting, so it is Chris's
step; the last commit needs the repository attached to a project, since
this project reads them only.

## I. Sensitivities, optimization and learned components

Nothing here is designed in this plan. Since this plan now runs before
the adjoint plan (L.12), the section lists what the other plans can
assume once it is done. Those plans are not edited here.

- **For the adjoint plan (PR 33).** `LinearizableSystem` exists and is
  what `DifferentiableSystem` extends (D.1); its step 1 does not create
  that interface from nothing. Its step 1 model, `prescribed-advection`,
  is by then the full model: forms of every degree and bundle,
  time-dependent velocities, inflow data, and the implicit methods, whose
  adjoint is one transposed solve per stage with the same matrix. Centered
  transport and the skew form are linear, so their derivatives are exact;
  upwind and WENO are piecewise smooth and fall under that plan's K.6. The
  implicit integrator and the steady run move onto `StepOps` with the
  other integrators (D.1 keeps that mechanical).
- **A steady run** is, in the adjoint plan's terms, a run of one step
  whose step is one solve. Its adjoint is one transposed solve
  (`LinearSolver::solve_transpose`, or `solve_linearized_transpose` of the
  DecLib++ derivative plan, section I), and for the symmetric Hodge system
  it reuses the forward solver. No trajectory is stored.
  `ReducedFunctional` then needs no second form for stationary problems,
  which is what the optimization plan should be able to assume.
- **The Hodge model's controls** are the source, the coefficients and the
  boundary data. Coefficients enter through the two-argument material star
  (DecLib++ derivative plan G.2, its step 6). The model's coefficient
  slots are the same `declib::Material`s the learned-components plans
  replace by learned materials (PR 39 D.1), so a learned conductivity or
  permittivity works in `hodge-laplacian` without model code.
- **Problems for the optimization plan (PR 41).** Its first twin
  experiment is the initial tracer of linear advection (its section L);
  after the move that experiment can also use implicit steppers, forms of
  any degree and a velocity as the control. New ones the move makes
  available: recovering a conductivity from observations of a steady
  diffusion problem (linear state equation, exact Gauss-Newton Hessian,
  manufactured truth), and the heat equation as its parabolic version.
  That plan leaves full-space methods out and notes that they pay for
  steady and implicit problems (its section O); the steady Hodge problem
  is the natural test if they are taken up.
- **Statistics.** The adjoint and optimization plans describe new
  statistics columns and CSV output; after D.5 those are datasets of
  `statistics.h5`.
- **Eigenvalue sensitivities** (`d lambda = x^T (dK - lambda dW) x` for a
  simple eigenvalue) are not in any plan. With the eigensolver in DecLib++
  (H), they belong to the DecLib++ derivative plan's later work; recorded
  in `TODO.md`.

## J. CI: building against DecLib++ `main`

Decided in review (L.13): GEMINA-DEC builds against DecLib++ `main`, not
against a pinned commit, so that a DecLib++ change that breaks GEMINA-DEC
shows at once. This is step 0, before any port.

- **What changes in `ci.yml`.** `DECLIB_REF` becomes `main`. A first step
  of the job resolves it to a commit hash
  (`git ls-remote https://github.com/celdredsandia/DecLib.git main`), and
  that hash is used where `DECLIB_REF` is used now: the key of the
  DecLib++ build cache, the checkout, and `GEMINA_DECLIB_GIT_HASH`, which
  puts it in every `run-metadata.yaml` and in the verification report's
  index. A run therefore still says exactly which DecLib++ it used, and
  DecLib++ is rebuilt only when `main` moved. The sentence of `AGENTS.md`
  about the pinned commit changes with it.
- **The first switch is the jump from `e1358a1`**, 28 merged DecLib++ pull
  requests. DecLib++ changed the extrusion reconstructions in that range,
  so the verification report's numbers can move. The step regenerates the
  report and its pull request shows what moved, before anything else is
  mixed in.
- **What it costs.** GEMINA-DEC's `main` can turn red without a
  GEMINA-DEC commit, and a pull request can fail for a reason that is not
  in its diff. The report's numbers follow DecLib++ and are no longer a
  function of the GEMINA-DEC commit alone; the recorded hash is what makes
  a change traceable. That is the price of the early signal and it is the
  one the two repositories pay today.
- **A nightly run** (L.20). CI runs on GEMINA-DEC pushes, so a DecLib++
  merge would show only at GEMINA-DEC's next push. A scheduled run of the
  build and tests (not the report) on GEMINA-DEC's `main` every night
  closes that; it needs no secret. A step in DecLib++'s CI that starts
  GEMINA-DEC's workflow after a merge would be faster by hours and needs
  a token stored in DecLib++; it is added only if nightly proves too
  slow. The verification report keeps running on pushes to GEMINA-DEC's
  `main` only.
- **Work that needs an unmerged DecLib++ branch** uses a
  `workflow_dispatch` input `declib_ref` (and, while a pull request
  depends on one, the same value in the file, removed before merging).
  This is how step 6 is developed against the DecLib++ `EigenSolver`
  branch of step 5.
- **Evidence kept from the first version of this plan.** Checked on
  2026-12-11 in a cloud session: both repositories at the commits above
  configure and build, tests and drivers included, against DecLib++
  `e1358a1` with the current PETSc cache (PETSc 3.26, SLEPc 3.26). Their
  C++ suites pass against it on one rank: AdvectionModelDEC's 63 tests in
  106 s, HodgeLaplacianDEC's 45 tests in 578 s and its driver checks. Not
  run: 2 and 4 ranks, the advection example runs and the two pytest
  suites. Both repositories' own CI builds DecLib++ `main`, so the ports
  start from code that is known to work on both.
- **SLEPc** comes through DecLib++ (H). The PETSc cache GEMINA-DEC's CI
  downloads already holds SLEPc and MUMPS. CI asserts
  `declib::EigenSolver::available()`, so the eigen tests cannot be skipped
  silently.
- **`declib.post`.** The workflow tests that plot k-forms need it; CI
  installs it from the same DecLib++ checkout it builds
  (`pip install ./python` installs it without the compiled extension), so
  the C++ library and the Python package are of one commit.
- **HDF5** is required (D.5); the DecLib++ build of CI already enables it.
- **Time** (L.14, as proposed). GEMINA-DEC's verification report takes
  about 2 h 10 min at the `ci` level. The new sections are split by level:
  at `ci`, the 1D and 2D advection orders on the two finest grids of each
  study and the 2D Hodge source and eigen matrices; at `full`, everything
  the two repositories run today (3D, the 256^2 bundle studies, the
  material sweeps). The split is adjusted after the first measured run.
  The C++ tests of both repositories run in full in CTest; on one rank
  they take about 2 and 10 minutes today (4 cores, one OpenMP thread), so
  the Hodge convergence matrices are the part to watch on 1, 2 and 4
  ranks.
- **Docs.** The strict Sphinx build covers the new pages. The Pages sites
  of the two repositories stop changing when they are archived.
- This plan's pull request touches `plans/` and `TODO.md`. `plans/` is
  ignored by the workflows; the `TODO.md` change starts the build and the
  tests, not the report.

## K. Order of work

Each step is one pull request on a new branch, started on Chris's go.
Steps 0 and 1 change existing GEMINA-DEC code and come first. After step
2, the advection track (3, 4) and the Hodge track (5 to 9) are
independent of each other. The adjoint plan starts after this one (L.12).

0. **Build against DecLib++ `main`** (J). `DECLIB_REF: main` with the
   resolved hash in the cache key and the provenance, the `declib_ref`
   input, the nightly scheduled run; the verification report regenerated
   on the new DecLib++ and its changes reviewed.
1. **Statistics in HDF5** (D.5). The writer, the one reader in
   `gemina_workflows`, `collect`, `report`, `figures`,
   `tools/check_stats.py`, the workflow tests and the docs pages that show
   the file. No model changes; the report's numbers do not change.
2. **Linearization and integrators.** `LinearizableSystem` with the
   quality enum, `System::constrain`, `DiagonallyImplicitRK`, the SSP
   families; the existing tracer model implements the interface from
   `LieDerivative::jacobian`. Tests: orders on scalar ODEs and on
   advection, implicit steps beyond the explicit limit, and the
   dot-product and Taylor tests of D.1.
3. **Advection, periodic.** Variables of every degree and bundle,
   `form-fields`, the velocity registry with both representations and time
   dependence, exact solutions by pullback, the new statistics and error
   norms. Ports `test_fields` and the periodic part of `test_solver`.
4. **Advection, complete.** Inflow data on `mesh.boundaries`, the skew
   form with SAT and strong inflow, density-weighted velocities, the
   adjoint fiber term; the remaining tests, the example configs, the 15
   studies in the report, the docs pages, the workflow gaps of G.1 that
   advection needs (with their `declib.post` additions in DecLib++).
   AdvectionModelDEC reaches parity.
   *Done as:* PR 50 (models, tests, examples) and step 4b (the studies):
   16 specs in `workflows/verification/advection-*.yaml` and the
   "Prescribed advection" section of `suite.yaml`, with `min_order` =
   AdvectionModelDEC's expected order less its tolerance, keyed by
   reconstruction or variant. The CFLs are converted (GEMINA-DEC's speed is
   $\sum_a |X^a|$ and is not scaled by the SSP coefficient), and the sweep
   gains `links` for the grid mapping that follows the orientation and for
   profile keys. At `ci` the 2D studies run their two finest grids
   (the `density` study 64 and 128); the 3D study and the three 256²
   bundle studies (open box, vortex, schemes in the vortex) run at `full`
   only. Deferred to `TODO.md`: figures of k-forms and
   bundles through `declib.post`.
5. **DecLib++ `EigenSolver`** (H). A DecLib++ pull request:
   `EigenProblem`, `EigenSolver`, optional SLEPc, the Python mirror, the
   spectrum tests, docs. Independent of steps 1 to 4; it can start first.
6. **Run kinds.** `steady` and `eigen`, the shared run construction,
   boundary types `essential` and `natural`, `/spectrum` and mode output;
   a first `hodge-laplacian` restricted to 0-forms (the Poisson problem)
   so the run kinds land with a user and tests.
7. **Hodge Laplacian, complete without coefficients.** Every degree,
   orientation and mapping, the boundary plan with the Hodge-dual route,
   manufactured solutions with nonzero data, primal and mixed
   formulations, harmonic forms, exact box spectra, the backend check for
   all of GEMINA-DEC (L.16). Ports the source, boundary and eigen tests.
   *Done as:* `HodgeProblem` (`include/gemina/models/hodge_problem.hpp`:
   the plan, spaces with the four traces, weights, harmonic forms, primal,
   composed and mixed operators) under the `hodge-laplacian` model
   (`formulation`, `primal_operator`, any degree; the solved form is
   `star_u` on the Hodge-dual route, the mixed state `(sigma, u)`);
   `ManufacturedForm` and the exact spectra in
   `include/gemina/ic/manufactured_form.hpp`; `hodge-manufactured`
   `family: trig`; `System::check_run_kind` (mixed has no time stepping) and
   the `SteadySystem` hooks `steady_solver_options` and `steady_solution`
   (the harmonic part); the CTest `backend-rule`. Deviations: the generated
   40-row mechanism table is a 2x2 host table in the docs (the mechanism
   depends only on the host and the face type; `HodgeKForms.Plan` tests it);
   the mixed formulation on a solved 0-form is a configuration error where
   HodgeLaplacianDEC fell back to the primal one.
8. **Coefficients.** The material slots on GEMINA-DEC's profile blocks,
   layered and checkpoint coefficients, weighted manufactured solutions,
   the coefficient eigenproblem; the sweeps in the report, the theory
   pages, the workflow gaps of G.1 for spectra. HodgeLaplacianDEC reaches
   parity.
   *Done as:* `model.coefficients` (`include/gemina/models/hodge_coefficients.hpp`:
   the physical slot table, `HodgeWeights` per straight degree, `WeightedForm`
   for the weighted traces and source from the jets of the profiles,
   `weighted_exact_modes`) on DecLib++ `Material` and `MaterialSet`, with the
   layered series side chosen per slot; values are numbers, profile blocks
   (new `layers` shape, per-axis `sine` phase, `ScalarField::jet`), lists for
   diagonal tensors, or `{checkpoint, dataset}`; weighted harmonic forms by
   MINRES; `System::static_fields` writes `coefficient_<name>` to `fields.h5`;
   the theory page `docs/theory/hodge-laplacian.md`; four studies in a
   "Hodge Laplacian" section of the report and the value kind
   `spectrum:<column>:<i>` (eigenvalue errors per mode, the G.1 spectrum gap).
   `test_coefficient` and `Output.CoefficientFields` are
   `tests/test_hodge_coefficients.cpp`. Deviations: the HodgeLaplacianDEC
   string coefficient types (`trig:`, `layers:`, `box:`) are GEMINA-DEC profile
   blocks (`box` is `step`); the 24 `hodge_flow` pytest tests are not ported,
   because their subjects are GEMINA-DEC's workflows now (config schema and
   options translation: `--validate` and the ConfigError tests; sweeps and the
   run, collect and plot workflow: `workflows/tests`; the shipped sweeps: the
   four report studies); `declib.post` field plots of k-forms stay in
   `TODO.md`; variable-coefficient spectra are checked by self-convergence in
   the unit tests only (the report compares eigenvalues with exact spectra).
9. **Heat equation.** Tests and an example of time stepping
   `hodge-laplacian` with the implicit methods (F.3).
   *Done as:* `hodge-manufactured` `family: mode` (eigenform number `mode` of
   the box, `InitialCondition::manufactured_eigenvalue`), whose heat flow
   without a source the model compares with its exact decay
   ($e^{-\lambda t}$, split into exact and coexact parts with constant
   coefficients); `tests/test_hodge_heat.cpp` (decay at second order in space
   for every degree and orientation, 1D and 2D on all four boundary sets, 3D
   on the mixed one; constant coefficients; temporal orders 2, 2, 2 and 3 of
   `implicit-midpoint`, `crank-nicolson`, `sdirk2` and `sdirk3` against the
   semi-discrete exact decay of a discrete eigenvector; stiff steps); the
   example `heat-mode-1form-2d.yaml`.
10. **Wrap-up.** `README.md`, `docs/developer/architecture.md`,
    `TODO.md`; the three sentences in DecLib++; then, once a license is
    chosen (L.17), the last commits of the two repositories and their
    archiving.
    *Done as:* the README lists both models, the implicit methods and the
    verification report; `docs/developer/architecture.md` has a section on
    the two models and the run kinds; `TODO.md` keeps what is left of the
    move (figures of k-forms, the DecLib++ items the models wait for) under
    one item. DecLib++ PR 144 changes the three sentences, citing
    GEMINA-DEC's own orders for the outflow closure (`advection-inflow-2d`:
    WENO5 L2 3.4 and L-infinity 3.0, WENO3 L-infinity 2.8, from 64 to 128
    cells). Both repositories were unchanged since the commits this plan was
    read against (`fc600dd`, `d56bac0`), so the ledgers of steps 4 and 8
    stand. Chris chose the BSD 3-Clause license (L.17): `LICENSE` here, and
    in the last commits of the two repositories, pull requests on each with
    a README banner and a table of where each part went. Archiving them
    after those merge is Chris's step.

Steps G1 to G7 (section M.7) move all of GEMINA-DEC to DecLib++
expressions and solvers; steps 3 to 9 are written that way from the start.

Not in these steps, recorded in `TODO.md`: the Hodge wave equation in
first-order form, advection-diffusion and wave-diffusion (L.4). The
sensitivity work on the two models belongs to the adjoint plan's steps.

## L. Decisions

Chris answered the 17 questions of the first version in the review of
PR 42 (2026-12-11), and the four that his answers raised (18 to 21) in a
second round on the same day. They keep their numbers, since the sections
above refer to them. Text in quotation marks is his. No numbered question
is open; the one reading of mine that is not confirmed is the heat
equation in L.4.

1. **One repository.** "Move and archive." Both solvers move into
   GEMINA-DEC and the two repositories are archived at parity (H).
2. **Advection.** "Extend." `prescribed-advection` is extended; no second
   model (E).
3. **Shape of the Hodge Laplacian.** "System with run kinds." (D.3, F.1)
4. **Time-dependent Hodge problems.** "We will do the (1st) order Hodge
   wave equation and other models such as advection-diffusion and
   wave-diffusion as future steps. Put this in TODO.md." They are in
   `TODO.md` under Models and not in this plan's steps. The heat equation
   stays as step 9: the answer names the other models only, and the heat
   flow is the `System` of L.3 itself, so the step adds tests and an
   example and no model. Say so if it should wait with the others.
5. **Brackets for the heat flow.** "Keep it as a plain system." (F.3)
6. **Where the eigensolver lives.** "Let's actually do this in DecLib as a
   new EigenSolver class." This reverses the recommendation: step 5 is a
   DecLib++ pull request and GEMINA-DEC's `EigenRun` calls it (H, D.3).
7. **The mixed formulation.** "Port it." (F.2)
8. **Output.** "Let's actually swap GEMINA-DEC over to HDF5 statistics
   plus a run-metadata.yaml file." This reverses the recommendation: all
   of GEMINA-DEC moves to HDF5 statistics in step 1 (D.5).
9. **Configuration.** Yes: GEMINA-DEC's schema is the only one. No
   Python mirror and no converter; the 13 configs and 21 sweep and study
   files are converted by hand (G.1).
10. **Field plots.** "Use declib.post, and add new features to it as
    required." New features go into DecLib++ (H, G.1).
11. **CFL.** "Yes." GEMINA-DEC's CFL number, with each converted study's
    `cfl` recomputed (D.2).
12. **Order against the adjoint plan.** "Yes, we will actually do this
    plan before the adjoint plan so make sure that the interface developed
    here will also work for the adjoint plan." The whole plan runs first;
    D.1 lists what that asks of the interface.
13. **The pin.** "Let's just pin GEMINA-DEC against DecLib++ main so we
    catch issues immediately." This goes further than the recommendation
    (a bump and a weekly build): CI builds DecLib++ `main` (J, step 0).
14. **CI budget.** "As in J."
15. **Strong inflow.** "Port it." (D.1, E)
16. **Backend rule.** "Yes." Only `discrete/` names `declib::stag`, in all
    of GEMINA-DEC, with the CMake check (step 7).
17. **License.** "No, but yes decide on a license before archiving the
    repositories." The move does not wait; archiving does (H, step 10).
18. **The statistics file.** A file of its own or a group of
    `fields.h5`? "yes this run directory structure": `statistics.h5`,
    `fields.h5`, `exact.h5` and `run-metadata.yaml` (D.5).
19. **How far HDF5 goes.** "Follow the recommended path": `collect`
    writes `summary.h5`, with `--csv` for a copy to look at; the tables
    the verification report commits stay Markdown and YAML (D.5).
20. **Learning of a DecLib++ merge.** "A nightly run is good": a nightly
    scheduled run of the build and tests on GEMINA-DEC's `main`, plus the
    `declib_ref` input for branches; no dispatch from DecLib++ for now
    (J).
21. **Scope of the DecLib++ `EigenSolver`.** "Follow the recommended
    path": the first version carries everything HodgeLaplacianDEC's
    solver does (generalized Hermitian problems, the mixed pencil with a
    singular `B`, the multiplicity check, a Python mirror, SLEPc
    optional); non-Hermitian problems are accepted by the interface and
    tested on one small case only (H).

---

## M. Everything through DecLib++ expressions and solvers

Added 2026-12-12 at Chris's request, during step 3: "as part of this plan
and in preparation for the differentiability work, let's move all the
gemina code (including the new advection model and Hodge laplacian)
entirely over to DecLib operators (i.e. elements of Expr graphs) and
solvers. This should replace all the 'imperative' code that currently
exists. This should also include making sure all DecLib operators can be
used as part of an Expr graph." Chris's answers to the questions this
raised are in M.8 (decided in review, 2026-12-12).

### M.1 What the move means

- **Every tendency is a graph.** Each model builds its tendency once, when
  it is bound, as `declib::Expr` graphs of the state (argument leaves),
  its data (parameter leaves: velocities, materials, boundary data, frozen
  points) and DecLib++ operators, and `System::rhs` evaluates one
  `declib::ComposedOperator` per term set. Hamiltonians and entropies are
  scalar graphs whose gradients DecLib++ derives; brackets and forcings
  are form-valued graphs.
- **Every solve is a DecLib++ problem.** Linear and nonlinear solves go
  through `LinearProblem`/`NonlinearProblem` and their solvers, eigen
  solves through the DecLib++ `EigenSolver` of step 5. The DIRK stages
  and the energy-conserving Newton already do (GEMINA-DEC PR 47, on
  DecLib++ PR 132).
- **No host loops in models.** No `VecGetArray` loop computes physics:
  pointwise physics is a pointwise node (DecLib++'s fused kernels, or a
  `PointwiseMap` with its own Kokkos functors), reductions are scalar nodes.
- **Linearizations come from the graph.** `LinearizableSystem` gets a
  default from the `ComposedOperator`'s Jacobian (exact, or approximate
  by the nodes' rules), so no model writes one by hand.
- **What stays imperative, by design (M.8, question 1):** the time loop
  and the integrators (whole-state vector programs over `rhs`, as the
  adjoint plan differentiates them), configuration, output and the
  driver. Initial conditions keep evaluating profiles pointwise through
  DecLib++'s de Rham maps, which are not part of any tendency.

### M.2 GEMINA-DEC today

Read on `main` at 2026-12-12 (after PR 44). No source file uses
`declib::Expr` or `ComposedOperator`.

| Component | Imperative today | Needs from DecLib++ (M.3) |
|---|---|---|
| `MetriplecticSystem` | calls `gradient`, `prepare`, `apply` of each part in turn | scalar graphs, gradient expressions (1) |
| Hamiltonians: Maxwell, thermal shallow water, compressible Euler (+ EOS, entropy) | hand-written values and gradients; host loops in Maxwell's internal energy; Euler's EOS as host scalar functions | scalar nodes (1); EOS as pointwise functors (4) |
| `lie-poisson` bracket | frozen transport `T_a` and its pairing adjoint `T_a^+ B_a` applied by hand; host loops in the Gibbs–Duhem terms and open boundaries | adjoint of a frozen linearization as a node (2); boundary data as leaves (3) |
| `born-infeld` bracket | operator applications in sequence | nothing new |
| `dissipative-em` bracket | 13 host loops in `prepare` (coefficients, products of forms) | pointwise nodes on 1- and 2-forms (4); wedges are nodes already |
| `entropy-dissipation`, `viscous-regularization` | interior products and face means applied by hand; the subcycled low-order update | face mean as an operator (GEMINA `FaceMean` built from DecLib++ nodes); reductions (1) |
| forcings: `current`, `current-source`, `three-way-physics` | host loops in the moist physics | pointwise nodes with `min`/`max` (exist) |
| `FaceMean` (`discrete/`) | three host loops over interior-product data | pointwise nodes (4) |
| `prescribed-advection` | applies `LieDerivative` per tracer; hand-built linearization | nothing new (step 3 is written graph-first) |
| energy-conserving integrator: limited sweeps, Anderson with the admissibility safeguard | own fixed-point and Anderson loops | Anderson through `NonlinearSolver` with a step check hook (5) |
| statistics of the models (mass, extrema, norms) | `VecSum`, `VecMin`, `VecMax` | reductions as scalar nodes (1) |

### M.3 DecLib++: making every operator a graph node

Read on DecLib++ `main` `c0ddde4` plus PRs 132 and 133. A graph node is
a `LinearOperator`, `BilinearOperator`, `NonlinearOperator` (which
`LieDerivative`, `SkewLieDerivative` and `PointwiseMap` are), a pointwise
function, a sum or a parameter. These are not:

1. **Scalars.** `TopologicalPairing`, `CrossPairing`, `InnerProduct`, the
   boundary pairings, `Functional` (no concrete one), reductions (sum,
   integral, min, max, norms). New: scalar nodes `pair`, `inner`,
   `integral`, `boundary_pair`, `reduce_min`/`reduce_max` (piecewise),
   sums and products of scalars, and scalars that scale forms; a
   `ComposedFunctional` with `value`, `gradient` (the reverse sweep seeded
   with 1, in the dual space) and `gradient_expression()`, which puts the
   gradient inside another graph. This is the forward and first-order part
   of section H of the DecLib++ derivative plan.
2. **Adjoints of frozen linearizations.** `Expr::frozen()` freezes a node
   for approximate Jacobians, but a graph cannot contain
   `T_a^+ B = (D_a L_w a)^+ B` as a function of `a` and `B`. New: a node
   for the transposed (and pairing-adjoint) action of a node's
   linearization at a point, frozen or not (item 2 of section B of the
   DecLib++ derivative plan).
3. **Boundary data and closures.** Exterior values, natural and essential
   values are set on forms by hand (`set_exterior_values`,
   `set_natural_values`, `set_essential_values`, `apply_essential`),
   `SkewLieDerivative::impose_inflow` and the TRiSK closures
   (`TriskWallClosure`, `TriskOpenBoundary`) are classes of their own. New:
   `Expr::with_exterior(x, data)` and its natural/essential siblings (the
   data a parameter leaf, so inflow data that change with time are a
   parameter that the model refills), and the closures as linear or
   nonlinear operators.
4. **Pointwise functions beyond 0- and n-forms.** `PointwiseMap` acts on
   0-forms and n-forms only and throws on other degrees. New: pointwise
   functions on the proxies of k-forms where a model needs them (the
   dissipative electrodynamics coefficients act on 1- and 2-forms), or a
   rewrite of those terms with Hodge stars and wedges; decided per term
   when step G4 starts.
5. **Solver hooks.** The energy-conserving Anderson iteration rejects
   inputs below an entropy bound (`MetricBracket::step_admissible()`).
   New: a step check on `NonlinearSolver` (PETSc's `SNESLineSearchSetPostCheck`
   or `SNESSetUpdate`), so the iteration can be `SNESANDERSON` with the
   safeguard.
6. **Python.** Each new node gets its mirror in `declib.composed`, by
   DecLib++'s rules.

Each is a DecLib++ pull request with the operator contract tests
(Jacobian, transpose, Taylor test), on 1, 2 and 4 ranks.

### M.4 GEMINA-DEC interfaces

- `Hamiltonian::expression(leaves)` returns a `ComposedFunctional`;
  `gradient` becomes its gradient (hand-written gradients are deleted
  once the graph matches them). `Entropy` the same.
- `PoissonBracket::expression(x, dH, frozen)` and
  `MetricBracket::expression(x, dH, dS)` return form-valued `Expr`s;
  frozen points (the state in `rhs`, the averaged state and gradient of
  the energy-conserving method) are parameter leaves that the caller
  sets, so `prepare` disappears.
- `Forcing::expression(t, x)`, with time-dependent data as parameters
  refilled at each evaluation.
- `MetriplecticSystem` assembles one `ComposedOperator` per term set
  (`rhs`, `rhs_terms`, `group_tendency`, `rhs_frozen`) and takes
  `linearization()` from it. This is the "as a DecLib++ expression" route
  of section C of the adjoint plan, done here rather than there.
- `prescribed-advection` (steps 3 and 4) and `hodge-laplacian` (steps 6
  to 8) are written this way from the start: the advection tendency is
  `-L_X(alpha)` with `X` a parameter refilled when the velocity depends
  on time; the Hodge Laplacian is DecLib++'s `hodge_laplacian(Expr)`, its
  steady problem a `LinearProblem` of that graph and its eigenproblem the
  `EigenSolver`'s.

### M.5 Results and speed

- **Same numbers.** Each port reproduces the current tendency to round-off
  on the existing tests and on the verification report's runs; the report
  is regenerated in the port's pull request. A port that replaces a
  hand-written approximation by the graph's exact derivative (a Jacobian
  that becomes exact) says so and shows the changed numbers.
- **Speed measured, not bounded** (decided, M.8 item 4). Each port times
  `rhs` per step against the current code on the cases the adjoint plan
  names (2D 64^2 and a 3D case), reports the ratio in its pull request and
  is made as fast as the graph allows. A port more than 10% slower may
  still land: the real speed comes with the stencil DSL (DecLib++ PR 99).
  The Lie–Poisson bracket assembles frozen matrices every stage today, so
  it has room.

### M.6 Fit with the other plans

- **Adjoint plan (GEMINA-DEC PR 33).** Its section C ("As a DecLib++
  expression") is done here; its derivative interfaces
  (`DifferentiableSystem`: tangent, adjoint, second-order adjoint) then
  come from the graphs, and the hand-written fallback it keeps is not
  needed for any component that this section converts.
- **DecLib++ derivative plan (DecLib++ PR 98).** Items 1, 2 and 3 of M.3
  are the forward and first-order parts of its sections H and B.2; second
  derivatives, derivatives in parameters, exact WENO derivatives and
  differentiating through solves stay there.
- **Stencil language (DecLib++ PR 99).** Its input is exactly these
  graphs, so a model converted here is ready for it.
- **Learned components (GEMINA-DEC PR 39, DecLib++ PR 109).** A learned
  Hamiltonian or forcing is one more node in the same graphs.

### M.7 Steps

The G steps join section K. G1 and G2 are DecLib++ pull requests and can
start at once; step 3 goes on, written graph-first, and needs neither.

- **G1. DecLib++ scalar nodes and `ComposedFunctional`** (M.3 items 1
  and 6): pairings, inner products, integrals, reductions, value,
  gradient, `gradient_expression()`.
- **G2. DecLib++ graph coverage** (M.3 items 2, 3, 5 and 6): adjoints of
  linearizations as nodes, boundary data and closures as nodes, the
  solver step check.
- **G3. GEMINA-DEC framework** (M.4): the `expression` interfaces,
  `MetriplecticSystem` as `ComposedOperator`s, linearizations from the
  graph, model statistics through scalar nodes. After G1.
- **G4. Maxwell family**: the Maxwell Hamiltonian, `born-infeld`,
  `dissipative-em`, the current forcings (and M.3 item 4). After G2.
- **G5. Shallow water family**: the thermal shallow-water Hamiltonian,
  the CF bracket, `three-way-physics`. After G2.
- **G6. Compressible Euler family**: the Hamiltonian with every EOS as
  pointwise functors, the LP bracket with the Gibbs–Duhem terms and open
  boundaries, `entropy-dissipation`, `viscous-regularization` with
  `FaceMean` and the low-order substeps, and the energy-conserving
  iteration on `NonlinearSolver`. After G2; the largest. *Done as:* the
  energy as value-wise functors for every EOS; the per-face and per-cell
  algorithms without a closed form (the Gibbs–Duhem quadrature, open-face
  upwind sides, the metric brackets' limiters, sensors and low-order
  substeps) as frozen and frozen-linear nodes whose loops stay
  hand-written until G7 moves them to DecLib++ functors; the Picard and
  sweep iterations on `NonlinearSolver`'s safeguarded Anderson iteration.
- **G7. Clean-up**: the hand-written gradients and `prepare` methods
  deleted, `docs/developer/architecture.md` rewritten around the graphs,
  a CMake check that no model source calls `VecGetArray`. *Done as:* the
  hand-written energies, gradients, bracket and forcing applies and
  `rhs_terms_reference()` deleted (functionals evaluate their graphs, and
  the base classes refuse an `apply()` of a graph-only component); tests
  keep the numbers through fingerprints recorded while both existed; the
  components' statistics as scalar nodes (`ScalarNodes`); the `no-host-loops`
  CTest test. By Chris's choice (2026-12-13) the per-face loops inside the
  frozen and frozen-linear nodes (Gibbs–Duhem quadrature, open-face upwind
  sides, the metric brackets' limiters, sensors and low-order substeps) and
  the per-cell equation-of-state evaluations stay hand-written, allowlisted
  in `cmake/host-loop-allowlist.txt`, until the stencil DSL (DecLib++ PR 99)
  can express them; no face-kernel API in DecLib++ now.

Steps 3 and 4 (advection) and 6 to 9 (Hodge) are written graph-first and
need none of G1 to G7; the adjoint plan starts after G7.

### M.8 Decisions

Chris answered the six questions in review of this section (2026-12-12):

1. **Integrators** stay whole-state vector programs over graph tendencies.
   Making a step a graph is recorded in `TODO.md` as later work: it may
   open optimizations once the stencil DSL has landed.
2. **Taking over parts of the other plans**: yes. M.3 items 1 and 2 and
   the expression route of the adjoint plan's section C are done here,
   and those plans are edited later to point here.
3. **Same numbers**: yes, to round-off, except where a Jacobian becomes
   exact (M.5).
4. **Speed**: measured in every port and made as fast as possible, but
   more than 10% slower is acceptable (M.5).
5. **Order**: G1 and G2 now, alongside steps 3 and 4.
6. **Diagnostics**: statistics through scalar nodes as well.
