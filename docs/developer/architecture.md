# Architecture

| Layer | Path | Role |
|---|---|---|
| core | `include/gemina/core/` | `Config` (YAML with dotted paths and strict keys), `Registry`, errors, logging, PETSc options |
| discrete | `include/gemina/discrete/` | `DecContext`: the DecLib++ topology, geometry and manifold built from `mesh` |
| variables | `include/gemina/variables/` | `StateVariable` (name, form type, role) and `VariableSet`, which owns the `MultiFormSpace` of the state |
| ic | `include/gemina/ic/` | pointwise `ScalarField` profiles, `InitialCondition`, and their discretization through `from_function` |
| system | `include/gemina/system/` | the `System` interface ($x_t = f(t, x)$, with optional constraints `constrain(t, x)`), the optional `LinearizableSystem` interface (the linearization of $f$ as a DecLib++ `MultiOperator`, its quality, linearity and null space), the component registrations, and `Simulation` (the run loop) |
| models | `include/gemina/models/` | concrete systems that are not assembled from brackets |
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
refuse, in `Integrator::check()`, a model without it. They use only linear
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

Adding a component: implement the interface (`System`, `InitialCondition` or
`Integrator`), validate its YAML block with `Config::expect_keys`, throw
`ConfigError` with the dotted path for bad values, register it in
`src/system/components.cpp`, and add tests and an example config.
