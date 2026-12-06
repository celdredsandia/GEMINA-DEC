# TODO

## Framework

- [ ] Move `DECLIB_REF` in CI to DecLib++ main once its PR 48 (`LieDerivative::vector_field_jacobian`) merges
- [ ] Blanes–Moan RKN splittings (they need the second group's tendency to be linear in the first)
- [ ] Energy-conserving methods: an assembled frozen-bracket Jacobian (the Lie–Poisson bracket's frozen
      blocks are assembled matrices already) and a preconditioner for Newton,
      and composition coefficients chosen for the energy-conserving base
- [ ] Integrator statistics summed over a step (a composition reports its last sub-step's solver data)
- [ ] `gemina-run --print-schema` generated from the registries
- [ ] Boundary conditions beyond ghosted zero data (transmissive, inflow)
- [ ] Tracers of intermediate degree
- [ ] Doxygen/Breathe C++ API pages in the docs, and a docs CI job that publishes them

## Models

- [ ] Born–Infeld (nonlinear) electrodynamics Hamiltonian for the `born-infeld` bracket
- [ ] Maxwell in 1D and 2D (TE and TM reductions)
- [ ] Maxwell boundary conditions beyond conducting walls (absorbing or transmissive)
- [ ] Boundary data for the Lie–Poisson bracket on bounded meshes (walls, inflow and outflow states):
      the bracket runs there, but the exterior is empty, so a fluid drains through the boundary
- [ ] Shallow water gravity-wave initial condition, and a convergence study of the shallow water
      models (in CI)
- [ ] Rotating 3D Lie–Poisson models (the bracket takes `coriolis: [2 Omega]` in 3D, but no 3D
      Hamiltonian uses it yet)
- [ ] Compressible Euler and the viscous regularization, with open boundaries
- [ ] MHD
- [ ] Curl-form (CF) versions, once DecLib++ provides the PV and KE wedge products

## Workflows

- [ ] Convergence-rate and comparison helpers on top of `collect`, reading fields with `declib.post`
      (the exact 1D Riemann solutions in `gemina_workflows.riemann` are ready for them)
- [ ] The `riemann-1d` initial condition takes its problems from `tools/riemann/problems.toml`, so runs
      and reference data share one definition
- [ ] `variants` that switch whole model components in the example sweeps
