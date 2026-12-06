# GEMINA-DEC

GEMINA-DEC builds structure-preserving models of fluids and plasmas from
metriplectic brackets, discretized with discrete exterior calculus on
[DecLib++](https://github.com/celdredsandia/DecLib). A model is assembled from
YAML: its variables, the brackets and functionals that define its dynamics,
an initial condition, a time integrator and the outputs to write.

The library provides the framework (configuration, registries, state,
integrators, output and the `gemina-run` driver), a tracer model advected by
a prescribed velocity, Maxwell's equations on the Yee grid, thermal and moist
shallow water in Lie–Poisson form, and the Python tooling for parameter
sweeps and batch runs.

```{toctree}
:maxdepth: 2
:caption: Getting started

getting-started/installation
getting-started/quickstart
```

```{toctree}
:maxdepth: 2
:caption: User guide

user-guide/configuration
user-guide/models
user-guide/time-integration
user-guide/output
user-guide/workflows
user-guide/reference-solutions
```

```{toctree}
:maxdepth: 2
:caption: API reference

api/cpp
api/python
```

```{toctree}
:maxdepth: 2
:caption: Developer guide

developer/architecture
developer/testing
```
