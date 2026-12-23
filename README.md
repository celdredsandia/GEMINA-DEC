# GEMINA-DEC

Structure-preserving models of fluids and plasmas built from metriplectic
brackets and discretized with discrete exterior calculus on
[DecLib++](https://github.com/celdredsandia/DecLib) (PETSc `DMStag` + Kokkos).
Models are assembled from YAML and run with one driver, `gemina-run`.

## Status

- YAML configuration with dotted-path errors, strict keys and `--set` overrides
- Registries for models, initial conditions and integrators (`gemina-run --list-components`)
- `MultiForm` state built from typed state variables
- Explicit Runge–Kutta integrators: SSPRK(2,2), SSPRK(3,3), SSPRK(4,3), SSPRK(10,4), Ketcheson's optimal
  SSP families of orders 2 and 3, RK4 and the Kinnmark–Gray low-storage family with maximal
  imaginary-axis stability, and the near-optimal Kinnmark–Gray methods of nonlinear order 3
- Diagonally implicit Runge–Kutta methods (implicit midpoint, Crank–Nicolson, SDIRK2, SDIRK3) for any
  model with a linearization (`LinearizableSystem`), with stage solves through DecLib++'s linear and
  nonlinear problems (Newton, Jacobian-free Newton–Krylov or Picard)
- `prescribed-advection`: forms of every degree and bundle carried by a prescribed velocity
  (uniform, solid-body, vortex, deformation, compressible; flux or vector representation) through
  DecLib++'s Lie derivative (centered, upwind, WENO3, WENO5), written as one DecLib++ expression
  graph; exact solutions by pullback along the flow map; densities conserve mass to round-off;
  inflow data on open boundaries, the energy-conserving skew form (SAT or strong inflow),
  density-weighted and advected densities, and the adjoint fiber term of momentum densities
- `hodge-laplacian`: the Hodge Laplacian of straight and twisted k-forms of every degree in 1D, 2D and
  3D, on either grid mapping, with essential, natural and periodic faces (forms on the dual complex
  through the Hodge dual), primal and mixed formulations, harmonic forms, and material coefficients
  (diffusion or electromagnetic slots; constant, smooth, layered or from a checkpoint); source
  problems at second order, spectra against the exact box eigenvalues, and the heat equation with the
  implicit methods against the exact decay of box eigenforms; manufactured solutions
  (`hodge-manufactured`)
- Run kinds: time runs (`timestepping`), steady runs (`steady`: a model's own linear problem, or
  Newton on the tendency) and eigen runs (`eigen`: DecLib++'s `EigenSolver` on a symmetric pencil or the
  linearization; needs SLEPc)
- Metriplectic models assembled from YAML: Poisson and metric brackets, Hamiltonians, entropies,
  and boundary constraints owned by the Hamiltonian
- Maxwell's equations on the Yee grid (`born-infeld` bracket, `maxwell` Hamiltonian): linear
  inhomogeneous media, perfectly conducting walls, plane-wave and cavity-mode exact solutions; second
  order in space, with dB and the free charge constant to round-off
- Dissipative electrodynamics (`dissipative-em` metric bracket in Öttinger form, `maxwell` with an
  internal energy): Ohmic and heat conduction, the thermoelectric effect, magnetization and
  polarization relaxation, with energy conserved exactly and entropy never decreasing; an external current
  (`current` forcing) with exact charge and work budgets, advanced by Runge–Kutta, split,
  energy-conserving (`forcings: midpoint`) and second-order staggered methods
- Staggered integrators for partitioned systems: Störmer–Verlet (half steps on either group), the
  Yee scheme, symmetric compositions and
  Blanes–Moan splittings to order 8, fourth-order Yee and Störmer–Verlet, modified-equation leapfrog
- Cohen–Hairer energy-conserving collocation methods (order 2s with s Gauss nodes; Newton–Krylov
  or Picard), which conserve energy to the solver tolerance
- Thermal and moist shallow water in Lie–Poisson form (`lie-poisson` bracket, `thermal-shallow-water`
  and `moist-thermal-shallow-water` Hamiltonians): skew for every reconstruction, both the adjoint-fiber
  and velocity-gradient momentum advection, Coriolis, topography, passive tracers; double-vortex,
  density-wave and Gaussian initial conditions
- Thermal and moist shallow water in curl form (`curl-form` bracket: the velocity as a 1-form on
  DecLib++'s TRiSK operators) on 2D grids, periodic or with slip walls, with $h$ and $S$ on the
  primal or on the dual cells: energy, mass and total buoyancy exact, the circulation of each wall
  changed by the baroclinic source only, potential and relative vorticity output; centred, APVM and WENO
  edge values of the potential vorticity, centred, upwind and WENO depth and buoyancy, or transport by Lie
  derivatives and their adjoints, and four kinetic energies, all with exact energy
- Bounded energy-conserving steps of both shallow water brackets (`step_limiter` with `solver: sweeps`):
  non-negative water and tracers and a local minimum and maximum principle, with the energy exact, also after
  a fixed number of sweeps
- Moist thermodynamics of both shallow water brackets: two moist entropies with their saturation curves, phase
  changes with latent heat as a metric bracket (`phase-change`: energy and water conserved exactly,
  entropy never decreases), instantaneous condensation as a step (`saturation-adjustment`), and edge
  values with which the transport conserves the entropy (`entropy-conserving`)
- Viscosity (`shallow-water-viscosity`, dry or moist), heat conduction and diffusion of vapour
  (`moist-diffusion`) as metric brackets of both shallow water brackets: exact energy and water,
  entropy never decreases, free-slip walls
- Cross effects of these processes with the same guarantees: Soret, Dufour and cross-diffusion, transport perpendicular
  to the gradients, and phase changes coupled to each other and to the divergence of the flow
- Compressible Euler in Lie–Poisson form (`compressible-euler` Hamiltonian, entropy density as a state
  variable) with the Abgrall–Busto–Dumbser / Svärd thermodynamically compatible viscous regularization
  as a metric bracket (`viscous-regularization`: symmetric or full velocity-gradient stress, optional
  Svärd heat flux, energy conserved exactly, entropy never decreases; wavespeed and entropy-viscosity
  coefficients); slip walls that keep the bracket skew, transmissive and inflow
  boundaries with closed energy and mass budgets, faces split into segments of different types and
  inflow states that follow the stage time; 1D Riemann problems compared with exact solutions, the 19
  Lax–Liu 2D Riemann problems, the double Mach reflection, astrophysical jets and 2D/3D Noh implosions
- Forcings outside the brackets (`rain-formation`, `current`) and a Lie/Strang `split` integrator with a
  method and substeps per group of terms
- Output: statistics and fields in HDF5 (fields with XDMF; eigen runs add the `/spectrum` table and the
  modes), resolved config and run provenance
- Python workflows: sweep generation with validation, local batch runs, result collection, and the
  verification report (convergence studies with minimum orders for every model, including the
  advection and Hodge Laplacian studies)

The `prescribed-advection` and `hodge-laplacian` models replace the archived AdvectionModelDEC and
HodgeLaplacianDEC repositories (`plans/advection-and-hodge-laplacian-models.md`).

Remaining work is in [TODO.md](TODO.md).

## Quick start

```bash
# DecLib++ installed in /opt/declib, PETSc in /opt/petsc
export PKG_CONFIG_PATH=/opt/petsc/lib/pkgconfig Kokkos_DIR=/opt/petsc/lib/cmake/Kokkos
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_PREFIX_PATH=/opt/declib
cmake --build build -j
ctest --test-dir build -j 4 --output-on-failure

mpiexec -n 4 build/gemina-run configs/tracer-advection/tracer-2d.yaml --output-dir runs/tracer-2d
```

See `docs/` (Sphinx, `sphinx-build -W docs docs/_build/html`, needs Doxygen) for installation, configuration,
the integrators, output files, the workflow tools and the C++ and Python API reference.

## Layout

| Path | Contents |
|---|---|
| `include/gemina/`, `src/` | the library: `core`, `discrete`, `variables`, `ic`, `system`, `models`, `brackets`, `functionals`, `forcings`, `time`, `io` |
| `apps/gemina_run.cpp` | the driver |
| `configs/` | example configs |
| `tests/` | GoogleTest suite and CTest driver checks, on 1, 2 and 4 ranks |
| `workflows/` | Python package `gemina_workflows` and its pytest suite |
| `tools/` | `check_stats.py`, `kinnmark_gray.py`, `riemann/` (exact 1D Riemann reference data generator) |
| `third_party/` | `ExactRiemannProblemSolver`, a fork of Roy Arazi's exact Riemann solver (MIT) |
| `docs/` | Sphinx + MyST documentation |

## License

BSD 3-Clause, see [LICENSE](LICENSE). `third_party/ExactRiemannProblemSolver` keeps its own MIT license.
