# TODO

## Framework

- [ ] Metriplectic system classes: brackets, Hamiltonians, entropies, forcings, `ModelBuilder`
- [ ] Integrators for brackets: leapfrog and Störmer–Verlet on the Yee grid, the Cohen–Hairer
      energy-conserving family, compositions, staggered Adams–Bashforth, modified-equation leapfrog
- [ ] `gemina-run --print-schema` generated from the registries
- [ ] Boundary conditions beyond ghosted zero data (transmissive, inflow)
- [ ] Vector-valued initial conditions (`from_vector_field`) and tracers of intermediate degree
- [ ] Doxygen/Breathe C++ API pages in the docs, and a docs CI job that publishes them

## Models

- [ ] Maxwell (and Born–Infeld) on the Yee grid
- [ ] Lie–Poisson thermal and moist shallow water
- [ ] Compressible Euler and the viscous regularization, with open boundaries
- [ ] MHD
- [ ] Curl-form (CF) versions, once DecLib++ provides the PV and KE wedge products

## Workflows

- [ ] Convergence-rate and comparison helpers on top of `collect`, reading fields with `declib.post`
- [ ] `variants` that switch whole model components in the example sweeps
