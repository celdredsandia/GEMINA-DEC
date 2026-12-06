# Architecture

| Layer | Path | Role |
|---|---|---|
| core | `include/gemina/core/` | `Config` (YAML with dotted paths and strict keys), `Registry`, errors, logging, PETSc options |
| discrete | `include/gemina/discrete/` | `DecContext`: the DecLib++ topology, geometry and manifold built from `mesh` |
| variables | `include/gemina/variables/` | `StateVariable` (name, form type, role) and `VariableSet`, which owns the `MultiFormSpace` of the state |
| ic | `include/gemina/ic/` | pointwise `ScalarField` profiles, `InitialCondition`, and their discretization through `from_function` |
| system | `include/gemina/system/` | the `System` interface ($x_t = f(t, x)$), the component registrations, and `Simulation` (the run loop) |
| models | `include/gemina/models/` | concrete systems |
| time | `include/gemina/time/` | tableaux, `ButcherRK`, the `Integrator` interface and registry |
| io | `include/gemina/io/` | statistics CSV, field output, run metadata |

The state is a DecLib++ `MultiForm`, so integrators work on whole-state
PETSc vectors while models address each variable as a `Form`. Components
register explicitly in `register_builtin_components()` (no static
initializers), and each registry entry carries a one-line description that
`gemina-run --list-components` prints.

Adding a component: implement the interface (`System`, `InitialCondition` or
`Integrator`), validate its YAML block with `Config::expect_keys`, throw
`ConfigError` with the dotted path for bad values, register it in
`src/system/components.cpp`, and add tests and an example config.
