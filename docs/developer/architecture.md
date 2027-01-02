# Architecture

| Layer | Path | Role |
|---|---|---|
| core | `include/gemina/core/` | `Config` (YAML with dotted paths and strict keys), `Registry`, errors, logging, PETSc options |
| discrete | `include/gemina/discrete/` | `DecContext`: the DecLib++ topology, geometry and manifold built from `mesh`; with `scales`, in scaled coordinates, next to the grid in the configuration's units |
| variables | `include/gemina/variables/` | `StateVariable` (name, form type, role, on the domain or on its boundary) and `VariableSet`, which owns the `MultiFormSpace` of the state |
| ic | `include/gemina/ic/` | pointwise `ScalarField` profiles, `InitialCondition`, and their discretization through `from_function` |
| system | `include/gemina/system/` | the `System` interface ($x_t = f(t, x)$, with optional constraints `constrain(t, x)`), the optional `LinearizableSystem` interface (the linearization of $f$ as a DecLib++ `MultiOperator`, its quality, linearity and null space), the optional `SteadySystem` (a model's own steady problem) and `SymmetricSystem` (a symmetric form $-f_x = W^{-1}K$) interfaces, the component registrations, and the runs: `ModelRun` (the construction they share), `Simulation` (the time loop), `SteadyRun` and `EigenRun`, chosen by `make_run()` from the configuration's run block |
| models | `include/gemina/models/` | concrete systems that are not assembled from brackets (`prescribed-advection`, `hodge-laplacian`, below), with the velocity registry and exact solutions by pullback (`velocity_fields.hpp`), the boundary plan and operators of the Hodge Laplacian (`hodge_problem.hpp`), its preconditioner for hard coefficients (`hodge_preconditioner.hpp`) and its material coefficients (`hodge_coefficients.hpp`) |
| system (metriplectic) | `include/gemina/system/{bracket,functional,metriplectic}.hpp` | `PoissonBracket`, `MetricBracket`, `Hamiltonian`, `Entropy` and their registries; `MetriplecticSystem`, which assembles a model from them and exposes the partitioned structure (`PartitionedSystem`) that staggered integrators use |
| system (forcings) | `include/gemina/system/forcing.hpp` | `Forcing`: physics outside the brackets, added to the tendency as a term of its own; `MetriplecticSystem::rhs_terms` evaluates any subset of the terms through its graph, and `TermSubsystem` is a view of one subset that split integrators advance |
| brackets | `include/gemina/brackets/` | concrete brackets (`born-infeld`, `lie-poisson`, `curl-form`, and the metric brackets `dissipative-em`, `entropy-dissipation`, `moist-diffusion`, `phase-change`, `shallow-water-viscosity` and `viscous-regularization`) |
| functionals | `include/gemina/functionals/` | concrete Hamiltonians (`maxwell`, `thermal-shallow-water`, `compressible-euler`) and entropies (`total-entropy`, `moist-shallow-water`); `FluidHamiltonian` gives metric brackets the thermodynamic state |
| forcings | `include/gemina/forcings/` | concrete forcings (`rain-formation`, `current`) |
| time | `include/gemina/time/` | tableaux, `ButcherRK`, `DiagonallyImplicitRK` (stage solves through DecLib++'s `LinearProblem` and `NonlinearProblem`, the tendency as a `declib::NonlinearOperator`), the staggered integrators, the energy-conserving collocation methods, quadrature and collocation polynomials, the `Integrator` interface and registry |
| io | `include/gemina/io/` | statistics (`statistics.h5`), field output, run metadata |

The state is a DecLib++ `MultiForm`, so integrators work on whole-state
PETSc vectors while models address each variable as a `Form`. Staggered
integrators are the exception: they update the variables of one group at a
time, through the group indices that `PartitionedSystem` reports.
Integrators stay whole-state vector programs over the graph tendencies
below (making a step a graph waits for the stencil DSL, see `TODO.md`).

## Models outside the brackets

Two models are `System`s of their own rather than metriplectic assemblies.
They came from the AdvectionModelDEC and HodgeLaplacianDEC repositories
(`plans/advection-and-hodge-laplacian-models.md`) and use the same
integrators, run kinds, output and workflows as the bracket models.

- `prescribed-advection` (`PrescribedAdvection`, a `LinearizableSystem`):
  the tendency $-L_X \alpha$ of every tracer is one DecLib++
  `ComposedOperator` over DecLib++'s Lie derivative, for forms of any
  degree, orientation and bundle. The velocity comes from the registry in
  `velocity_fields.hpp`, which also knows the inverse flow maps, so the
  exact solution is the pullback of the initial form. Open boxes take
  inflow data as exterior values on a copy of the state; strong inflow of
  the skew form is a constraint (`System::constrain`). Its linearization is
  the Jacobian of that graph, so the implicit methods apply.
- `hodge-laplacian` (`HodgeLaplacian`, a `LinearizableSystem`,
  `SteadySystem` and `SymmetricSystem`): `HodgeProblem` chooses, from the
  host of the form and the type of each face, how a boundary condition
  enters (essential values, an implicit natural condition, or the Hodge
  dual, which solves for `star_u` on the other complex), and builds the
  primal operator (DecLib++'s, or composed from $d$, $\delta$ and the
  weights), the mixed operator on `(sigma, u)` and the harmonic forms. The
  same model is a steady problem (its own `LinearProblem`, with solver
  options per formulation), a symmetric pencil $K v = \lambda W v$ for
  eigen runs, and a tendency $-L u$ for the heat equation. Coefficients
  (`HodgeWeights`) are DecLib++ materials in the Hodge stars of each
  degree. Exact solutions come from `ManufacturedForm`
  (`include/gemina/ic/manufactured_form.hpp`): forms on a box with exact
  $d$, $\delta$, $\star$ and $\Delta$, and the box's exact eigenforms.

**Run kinds.** A configuration has exactly one run block. `make_run()`
builds the shared part (`ModelRun`: context, variables, model, initial
state, output) and then a `Simulation` (`timestepping`), a `SteadyRun`
(`steady`: a `SteadySystem`'s own problem, or Newton on the tendency of a
`LinearizableSystem`) or an `EigenRun` (`eigen`: DecLib++'s `EigenSolver`
on a `SymmetricSystem`'s pencil or on the linearization).
`System::check_run_kind()` lets a model refuse a run kind (the mixed
formulation has no time stepping). Steady runs write one statistics row;
eigen runs add the `/spectrum` table to `statistics.h5` and the modes to
`fields.h5`.

## Models are expression graphs

A model's mathematics is a set of DecLib++ expression graphs
(`declib::Expr`, `declib::ComposedOperator`, `declib::ComposedFunctional`),
built once when the model is bound. Components do not read or write vector
entries: they describe their energy, bracket or forcing as nodes (DecLib++
operators, value-wise maps, reductions and pairings), and DecLib++ evaluates
and differentiates them. The `no-host-loops` CTest test enforces this: no
source names `VecGetArray`, except the loops listed in
`cmake/host-loop-allowlist.txt` (below).

**Functionals.** `Functional::expression()` returns the energy or entropy
as a `declib::ScalarExpr` of one argument leaf per state variable
(`StateExprs`). `Functional::value()` and `gradient()` evaluate that graph by
default (a `ComposedFunctional` built on first use, with the gradient as its
reverse sweep), so a model writes its energy once. Inside the tendency
graphs the system takes the gradient as the functional's
`gradient_expression()`. An energy whose gradient must be projected (the
`maxwell` energy's wall constraint) gives the projection as
`Functional::constraint_expression()`.

**Brackets and forcings.** `PoissonBracket::expression(x, frozen, a)`,
`MetricBracket::expression(x, dH, dS, poisson)` and
`Forcing::expression(x, dH)` return one expression per state variable. The
brackets are linear in their last gradient argument; the state and the
frozen gradient enter as coefficients, so $\langle a, J b\rangle =
-\langle b, J a\rangle$ and the symmetry, positivity and degeneracy of the
metric brackets hold to round-off for any pair of gradients. The metric
brackets also see the Poisson tendency (the entropy-viscosity residual uses
it). `MetriplecticSystem::poisson_bilinear()` and `metric_bilinear()`
evaluate these properties through the graphs for tests. Boundary types live
in `DecContext` (`mesh.boundaries`); a Poisson bracket closes its fluxes at
slip walls itself and returns the flux through open faces from
`PoissonBracket::boundary_expression()`, which the system adds outside the
bracket and reports in its energy and mass budgets.

**Building blocks.** Beyond DecLib++'s exterior derivatives, Hodge stars,
wedges and Lie derivatives, models use:

- value-wise maps (`declib::valuewise`): functions of the coefficients of
  forms of any degree, including custom functors with their derivatives
  (`PointwiseMap::on_values`, the Mie–Grüneisen cold curve);
- `declib::fiber_map`: per-cell sums, copies and components between the
  momentum and the densities;
- layout identities between a space and its dual, and transposed wedges
  (`declib::transpose_left`), for the dissipative electrodynamics bracket;
- `declib::frozen_apply`: an operator whose coefficients (upwind sides,
  reconstruction weights) are frozen at copies of the state and the frozen
  gradient, so that the transport and its pairing adjoint see the same
  coefficients (the `lie-poisson` bracket);
- point nodes (`point_nodes()` in `system/point_nodes.hpp`): a per-face or
  per-cell algorithm without a closed form (iterations, adaptive
  quadrature), written once as a kernel templated on its number type
  (`core/dual.hpp`) and run in real numbers for values, dual numbers for
  first derivatives and hyper-dual numbers for second derivatives, so the
  node has exact derivatives of both orders. The kernel branches on
  `value()` only, so that every number type takes the same branch. It is a
  C++ function (`declib::PointFunction`) that the loops generated by
  DecLib++ call at every entry, or contain (below), so a point node is a
  `declib::StencilOperator` and fuses with the nodes around it. It sees the
  values of its inputs only: what differs from entry to entry, such as the
  cell volume, is an input. A kernel may throw where it has no value (a
  state outside the equation of state); the message is then thrown on every
  rank. Where a graph is differentiated node by node, first derivatives are
  dense blocks cached per point, or applied on the fly (`PointJacobians`,
  the configuration key `point_jacobians`). The
  Gibbs–Duhem face values are point nodes, and so are the cell
  thermodynamics of a fluid (`FluidHamiltonian::thermodynamics_nodes()`,
  from `EquationOfState::point_values()`, which composes the curves of a
  Grüneisen-type equation of state and their first four derivatives with
  the density).
  The kernels in `include/gemina/kernels` are plain types whose text the
  build embeds (`declib_embed_kernel_headers()`), so that the generated
  loops contain their code, also those for a GPU: the equations of state
  (`eos.hpp`, the table of `mie-gruneisen` as a `declib::KernelTable`), the
  cells of the Euler energy (`euler.hpp`), the Gibbs–Duhem face values,
  which invert the equation of state and bisect their quadrature
  (`gibbs_duhem.hpp`), and the cells and faces of the metric brackets
  (`metric.hpp`). Loops for the host call the kernels that iterate
  (`KernelOptions::iterates`) in place of containing them.
  `kernel_function<K>(name, eos, n)` picks the type by dimension and
  `EquationOfState::kernel()`. These headers use the functions of
  `declib/kernel` only, allocate nothing, and return the number of an error
  in place of an exception; the test `kernel-headers/gemina_kernels` checks
  that. An equation of state of your own without a plain type
  (`EquationOfState::kernel()`) is called on the host by the same kernels
  (`CalledEos`);
- graphs outside the tendency: `ScalarNodes` (statistics: the largest wave
  speed and Mach number, the smallest temperature and pressure) and
  `FormNodes` (the state weights and the cell energy balance of the
  energy-conserving methods) in `system/graph.hpp` build such a graph once
  and evaluate it at given states;
- frozen nodes (`frozen_nodes()` in `system/graph.hpp`): coefficients that a
  per-face or per-cell algorithm computes from its inputs, again when an
  input changes (a new vector or state, decided on all ranks); no exact
  derivative, held fixed in approximate Jacobians (the Gibbs–Duhem face
  values on expanding faces). `frozen_values()` does the same for
  coefficients that are expressions: the expressions run as generated
  loops, and only their derivative is dropped;
  `entropy-dissipation` is a graph whose scale, WENO3 weights and wall
  weights are `frozen_values()`. `viscous-regularization` has point nodes
  for its cell thermodynamics, mobilities and face secant updates, DecLib++
  operators for the face gradients, means and jumps, and one frozen
  coefficient, the face viscosity (a constant when
  `coefficient.type: constant` has no limiter). With
  `target: guermond-popov` it is exact in $dS$, and one frozen node gives
  its coefficients: the face mobilities and the flux of the convex limiter
  (`src/brackets/viscous_target.cpp`). That node is a sequence of graphs
  (`FormNodes`), one per sweep and per low-order substep, and only the
  sequence, which depends on the time step, is written by hand;
- hand-written nodes (`hand_written_nodes()`): the extension point for a
  component that has no expression yet. One node per output, all computed
  by one call of the component's `apply()` (or `gradient()`,
  `open_boundary()`), once per count of a `GraphEpoch`, which the system
  advances before each evaluation at a new point. They have no derivatives.
  The only built-in user is the `current` forcing on a grid where the
  electric field and D do not share a layout (off the Yee layout); the
  tests use one (`tests/hand_written_forcing.hpp`) to check the refusals
  below.

Loops over the entries of a vector are generated from graphs, and
`cmake/check_host_loops.cmake` (the `no-host-loops` test) keeps it so. One is
written by hand: `close_slip_walls()` sets exterior values, which DecLib++'s
stencil operators only read. What is computed once from the grid (the
widths of the cells, the mask of the cells away from the walls, the
measures of the statistics) is a `declib::StencilOperator` as well, with
tables along the axes for what depends on the position; it is evaluated
without compiling a kernel (`detail::at_setup()`).

**The system's graphs.** `MetriplecticSystem` builds one graph per set of
terms (`rhs`, `rhs_terms`), one for the bracket part at frozen gradients
(`rhs_frozen`, used by the energy-conserving methods), one per group of a
partitioned bracket (`group_tendency`) and one for the boundary term of open
faces. Their arguments are the state leaves and, for `rhs_frozen`, the
frozen energy and entropy gradients.

A bracket with a `step_limiter` adds the graph of a bounded step, `BoundedStage` (`system/bounded_stage.hpp`): each
bracket gives its part in `stage_expression()`, the transport first, and the metric brackets in their order take from
what is left. What a later sweep must hold goes through `StageGraph::held()` and `decreasing()`, which make it an input and
an output of the graph, and values for statistics through `watch()`. The number of donor-cell substeps is fixed in
a graph; a sweep that needs more is evaluated again with a graph that has them.

**Linearizations.** The linearization that implicit integrators need is
the Jacobian of a tendency graph: a `MetriplecticSystem` (and a
`TermSubsystem`) is a `LinearizableSystem` whose
`linearization_obstacle()` names any hand-written component that keeps it
from being one, and an implicit method on such a model is a configuration
error that names it. Implicit integrators find `LinearizableSystem` with
`dynamic_cast` and refuse, in `Integrator::check()`, a model without it.
They use only linear combinations of state vectors, evaluations of the
system (`rhs`, `constrain`) and solves through DecLib++'s `LinearProblem`
and `NonlinearProblem`. `check_integrator()` adds the check that a
constrained model (`System::constrained()`) gets an integrator that applies
the constraints to every stage value. The linearization is exact when
every node has an exact derivative; with `frozen_apply` or frozen
nodes (the Lie–Poisson bracket, the Euler metric brackets)
it is the graph's approximate one, which freezes the coefficients (a Picard
linearization), and the implicit methods use it to precondition
Jacobian-free Newton–Krylov.

**Statistics.** The model's energy, entropy and boundary energy and mass
rates are scalar nodes of the same graphs. Components compute their own
statistics through `ScalarNodes` (`system/graph.hpp`): a scalar graph of
the state leaves per statistic (`sum_of`, `min_of`, `max_of`, pairings),
built on first use. The wave speed of the CFL condition is one too, except
for `compressible-euler`, whose sound speed needs the equation of state per
cell.

**Same numbers.** The graphs replaced hand-written code that computed the
same quantities; tests keep those numbers through fingerprints
(`tests/fingerprints.hpp`, data in `tests/data/graph-*.yaml` and
`tests/data/entropy-dissipation.yaml`), recorded
while both existed: a norm of every energy gradient and tendency and its
pairing with a generic form that does not depend on the decomposition, so
the same data checks 1, 2 and 4 ranks.

A Hamiltonian may declare the variables it owns (`Functional::variables()`,
such as $h$ and $S$), and the system adds them after those of the brackets.
Components register explicitly in `register_builtin_components()` (no
static initializers), and each registry entry carries a one-line
description that `gemina-run --list-components` prints.

Adding a component: implement the interface (`System`, `InitialCondition` or
`Integrator`; for a metriplectic component its `expression()`), validate its YAML block with `Config::expect_keys`, throw
`ConfigError` with the dotted path for bad values, register it in
`src/system/components.cpp`, and add tests and an example config.
