# Architecture

| Layer | Path | Role |
|---|---|---|
| core | `include/gemina/core/` | `Config` (YAML with dotted paths and strict keys), `Registry`, errors, logging, PETSc options |
| discrete | `include/gemina/discrete/` | `DecContext`: the DecLib++ topology, geometry and manifold built from `mesh` |
| variables | `include/gemina/variables/` | `StateVariable` (name, form type, role) and `VariableSet`, which owns the `MultiFormSpace` of the state |
| ic | `include/gemina/ic/` | pointwise `ScalarField` profiles, `InitialCondition`, and their discretization through `from_function` |
| system | `include/gemina/system/` | the `System` interface ($x_t = f(t, x)$, with optional constraints `constrain(t, x)`), the optional `LinearizableSystem` interface (the linearization of $f$ as a DecLib++ `MultiOperator`, its quality, linearity and null space), the optional `SteadySystem` (a model's own steady problem) and `SymmetricSystem` (a symmetric form $-f_x = W^{-1}K$) interfaces, the component registrations, and the runs: `ModelRun` (the construction they share), `Simulation` (the time loop), `SteadyRun` and `EigenRun`, chosen by `make_run()` from the configuration's run block |
| models | `include/gemina/models/` | concrete systems that are not assembled from brackets (`prescribed-advection`, `hodge-laplacian`) |
| system (metriplectic) | `include/gemina/system/{bracket,functional,metriplectic}.hpp` | `PoissonBracket`, `MetricBracket`, `Hamiltonian`, `Entropy` and their registries; `MetriplecticSystem`, which assembles a model from them and exposes the partitioned structure (`PartitionedSystem`) that staggered integrators use |
| system (forcings) | `include/gemina/system/forcing.hpp` | `Forcing`: physics outside the brackets, added to the tendency as a term of its own; `MetriplecticSystem::rhs_terms` evaluates any subset of the terms, and `TermSubsystem` is a view of one subset that split integrators advance |
| brackets | `include/gemina/brackets/` | concrete brackets (`born-infeld`, `lie-poisson`, and the metric bracket `viscous-regularization`) |
| functionals | `include/gemina/functionals/` | concrete Hamiltonians and entropies (`maxwell`, `thermal-shallow-water`, `compressible-euler`, `total-entropy`); `FluidHamiltonian` gives metric brackets the thermodynamic state |
| forcings | `include/gemina/forcings/` | concrete forcings (`three-way-physics`) |
| time | `include/gemina/time/` | tableaux, `ButcherRK`, `DiagonallyImplicitRK` (stage solves through DecLib++'s `LinearProblem` and `NonlinearProblem`, the tendency as a `declib::NonlinearOperator`), the staggered integrators, the energy-conserving collocation methods, quadrature and collocation polynomials, the `Integrator` interface and registry |
| io | `include/gemina/io/` | statistics (`statistics.h5`), field output, run metadata |

The state is a DecLib++ `MultiForm`, so integrators work on whole-state
PETSc vectors while models address each variable as a `Form`. Staggered
integrators are the exception: they update the variables of one group at a
time, through the group indices that `PartitionedSystem` reports.

Implicit integrators find `LinearizableSystem` with `dynamic_cast` and
refuse, in `Integrator::check()`, a model without it or one whose
`linearization_obstacle()` is not empty. They use only linear
combinations of state vectors, evaluations of the system (`rhs`,
`constrain`) and solves declared by their residual, so they need nothing
from a model beyond these two interfaces. `check_integrator()` adds the
check that a constrained model (`System::constrained()`) gets an integrator
that applies the constraints to every stage value.

Brackets that depend on the state, such as `lie-poisson`, freeze their
linearizations in `PoissonBracket::prepare(x, frozen)` before every
`apply`, from the state and the frozen gradient rather than from the
argument, so $\langle a, J b\rangle = -\langle b, J a\rangle$ holds exactly
for any pair of gradients. A Hamiltonian may declare the variables it owns
(`Functional::variables()`, such as $h$ and $S$), and the system adds them
after those of the brackets. Metric brackets freeze their coefficients in
`MetricBracket::prepare(x, dH, poisson)`, which also sees the Poisson
tendency (the entropy-viscosity residual uses it), so symmetry, positivity and
degeneracy hold exactly for the frozen operator. Boundary types live in
`DecContext` (`mesh.boundaries`); a Poisson bracket closes its fluxes at slip
walls itself and returns the flux through open faces from
`PoissonBracket::open_boundary`, which the system adds to the tendency outside
the bracket and reports in its energy and mass budgets. Components
register explicitly in `register_builtin_components()` (no static
initializers), and each registry entry carries a one-line description that
`gemina-run --list-components` prints.

## Expression graphs

`MetriplecticSystem` evaluates every tendency through DecLib++ expression
graphs (`declib::Expr`, `declib::ComposedOperator`), built once when the
model is bound: one graph per set of terms (`rhs`, `rhs_terms`), one for
the bracket part at frozen gradients (`rhs_frozen`, used by the
energy-conserving methods), one per group of a partitioned bracket
(`group_tendency`) and one for the boundary term of open faces. Their
arguments are the state variables (`StateExprs`, one leaf per variable)
and, for `rhs_frozen`, the frozen energy and entropy gradients.

A component takes part in two ways:

- **With an expression.** `Functional::expression()` returns the
  functional as a `declib::ScalarExpr` of the state leaves; the system
  builds a `declib::ComposedFunctional` from it and takes the gradient as
  that functional's reverse sweep (`gradient_expression()`), inside the
  tendency graphs. `PoissonBracket::expression(x, frozen, a)`,
  `MetricBracket::expression(x, dH, dS, poisson)` and
  `Forcing::expression(x, dH)` return one expression per state variable
  (a forcing reads the energy gradient: the `current` forcing's heating is
  $\sigma(\star E)\cdot J$). An energy whose gradient must be projected
  (the `maxwell` energy's wall constraint) gives the projection as
  `Functional::constraint_expression()`. The Maxwell family has
  expressions: the `maxwell` energy (periodic or with walls, with or
  without an internal energy), `total-entropy`, the `born-infeld` and
  `dissipative-em` brackets and the `current` forcing. Value-wise maps
  (`declib::valuewise`, functions of the coefficients of any degree),
  layout identities between a space and its dual and transposed wedge
  products (`declib::transpose_left`) carry the dissipative bracket's
  weights and forces.
  Shallow water has expressions too: the `thermal-shallow-water` and
  `moist-thermal-shallow-water` energies (value-wise products, with the
  per-cell sum and copy between the momentum and the densities as
  `declib::fiber_map` nodes), the `lie-poisson` bracket without Gibbs–Duhem
  face means or open faces, and `three-way-physics`. The bracket's
  operators freeze their upwind sides and reconstruction weights at the
  state and the frozen gradient: each (the transport of every quantity,
  its pairing adjoint, the momentum advection) is a `declib::frozen_apply`
  node on the copies of the state and gradient it holds, so the transport
  and its adjoint see the same coefficients and the bracket stays skew; the
  Coriolis term is a value-wise product with a per-cell rotation
  (`fiber_map`).
  Compressible Euler has expressions for every component: the
  `compressible-euler` energy for every equation of state (the specific
  energy $e(\rho, \eta)$ of a Grüneisen-form equation of state as
  value-wise functors, the Mie–Grüneisen cold curve as a
  `PointwiseMap::on_values` functor with its derivatives), and the
  `lie-poisson` bracket with Gibbs–Duhem face means and open faces. The
  per-face and per-cell algorithms that have no closed form (the
  Gibbs–Duhem quadrature with its equation-of-state inversions, the upwind
  sides of open faces) are frozen nodes (`frozen_nodes()` in
  `system/graph.hpp`): coefficients computed by hand from their inputs,
  again when an input changes (a new vector or state, decided on all
  ranks), held fixed in approximate Jacobians and without an exact
  derivative. The metric brackets `entropy-dissipation` and
  `viscous-regularization` are linear in $dS$ with coefficients
  computed from the state and $dH$ by their `prepare()` (limiters,
  sensors, the low-order substeps): `MetricBracket::frozen_linear()`
  makes them frozen-linear nodes (`frozen_linear_nodes()`,
  `frozen_linear_metric()`), linear in $dS$ with exact derivatives there
  and frozen in their coefficients.
- **Hand-written.** A component without an expression enters as a
  hand-written node (`hand_written_nodes()` in `system/graph.hpp`): one
  node per output, all computed by one call of the component's
  `gradient()`, `prepare()` and `apply()` (or `open_boundary()`,
  `apply_group()`, `constrain()`). The nodes recompute once per count of
  a `GraphEpoch`, which the system advances before each evaluation at a
  new point, so a component's outputs are computed once per evaluation
  and its hidden inputs (the time, inflow data, step announcements) stay
  fixed during one count. Hand-written nodes have no derivatives.

`rhs_terms_reference()` keeps the hand-written sequence of calls, without
graphs; tests check that the graphs give the same numbers to round-off on
every kind of example configuration. The linearization that implicit
integrators need is the Jacobian of a tendency graph, so a
`MetriplecticSystem` (and a `TermSubsystem`) is a `LinearizableSystem`
whose `linearization_obstacle()` names the hand-written components that
keep it from being one; an implicit method on such a model is a
configuration error that names them. The linearization is exact when
every node has an exact derivative; with `frozen_apply`, frozen or
frozen-linear nodes (the Lie–Poisson bracket, the Euler metric brackets)
it is the graph's approximate one, which freezes
the operators' coefficients (a Picard linearization), and the
implicit methods use it to precondition Jacobian-free Newton–Krylov. The model's energy, entropy and the
boundary energy and mass rates in `statistics()` are scalar nodes
(`ComposedFunctional`s) of the same graphs.

Adding a component: implement the interface (`System`, `InitialCondition` or
`Integrator`), validate its YAML block with `Config::expect_keys`, throw
`ConfigError` with the dotted path for bad values, register it in
`src/system/components.cpp`, and add tests and an example config.
