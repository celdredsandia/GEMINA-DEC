# GEMINA-DEC

GEMINA-DEC builds structure-preserving models of fluids and plasmas from
metriplectic brackets, discretized with discrete exterior calculus on
[DecLib++](https://github.com/celdredsandia/DecLib). A model is assembled from
YAML: its variables, the brackets and functionals that define its dynamics,
an initial condition, a time integrator and the outputs to write.

The library provides the framework (configuration, registries, state,
integrators, steady and eigen runs, output and the `gemina-run` driver), a
tracer model advected by a prescribed velocity, the Hodge Laplacian (Poisson,
eigenvalue and heat problems), Maxwell's equations on the Yee grid (with dissipative
electrodynamics as a metric bracket), thermal and moist
shallow water in Lie–Poisson and curl form, compressible Euler in Lie–Poisson
form (with a viscous regularization as a metric bracket), and the Python tooling for parameter
sweeps, batch runs and the verification report.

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
user-guide/hodge-stars
user-guide/time-integration
user-guide/run-kinds
user-guide/output
user-guide/workflows
user-guide/reference-solutions
```

```{toctree}
:maxdepth: 2
:caption: Theory and verification

theory/index
verification/index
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
