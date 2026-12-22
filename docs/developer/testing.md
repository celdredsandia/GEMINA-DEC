# Testing

`ctest --test-dir build -j 4 --output-on-failure` runs everything, four cores at a time (each entry claims as many cores as it has ranks). With OpenMPI configure with `-DGEMINA_MPIEXEC_PREFLAGS="--oversubscribe --bind-to none"`: by default every `mpiexec` binds its ranks to the first cores, so entries running side by side would share cores and run several times slower.

| CTest name | What it runs |
|---|---|
| `unit_npN/<Suite>` | each GoogleTest suite of `tests/gemina-tests` on N = 1, 2 and 4 ranks, one entry per suite (listed after each link by `cmake/MpiGTestSuites.cmake`, so a new suite needs no CMake change; `ctest -L unit` runs them all, `ctest -L np4` one rank count) |
| `no-host-loops` | `cmake/check_host_loops.cmake`: no source outside `src/discrete/` names `VecGetArray`, except the loops of `cmake/host-loop-allowlist.txt` (at most as many lines as listed there) |
| `backend-rule` | `cmake/check_backend.cmake`: no C++ source outside `src/discrete/` and `include/gemina/discrete/` names `declib::stag` or the `declib/stag` headers |
| `gemina-run-tracer-2d-npN`, `check-tracer-2d-npN` | the 2D tracer example through the driver, then `tools/check_stats.py` on its statistics (mass drift below 1e-13, final error below 0.08) |
| `gemina-run-dielectric-cavity-npN`, `check-dielectric-cavity-npN` | the dielectric cavity (fourth-order energy-conserving method, walls, inhomogeneous medium) through the driver: energy drift below 1e-12, `max_divB` and `charge_drift` below 1e-13 |
| `gemina-run-double-vortex-ec-npN`, `check-double-vortex-ec-npN` | the double vortex with the energy-conserving integrator: energy, `mass_h` and `mass_S` drift below 1e-13 |
| `gemina-run-double-vortex-moist-npN`, `check-double-vortex-moist-npN` | the moist double vortex through the split integrator: `total_water` and `mass_h` drift below 1e-13 |
| `gemina-run-riemann-sod-npN`, `check-riemann-sod-stats-npN`, `check-riemann-sod-error-npN` | Sod's shock tube (400 cells, `entropy-viscosity`): the entropy never decreases and mass is conserved to 1e-13 (no wave reaches the ends), and the L1 errors against the exact solution stay below the stored baselines (rho 5.8e-3, u 1.5e-2, p 5.6e-3; measured 5.59e-3, 1.30e-2, 5.08e-3) |
| `gemina-run-riemann-sod-minbee-npN`, `check-riemann-sod-minbee-stats-npN`, `check-riemann-sod-minbee-error-npN` | The same with the minbee-limited `wavespeed` coefficient (baselines rho 5.7e-3, u 1.02e-2, p 4.9e-3; measured 4.67e-3, 5.66e-3, 2.81e-3) |
| `gemina-run-lax-liu-3-npN`, `check-lax-liu-3-npN` | Lax–Liu configuration 3 at $64^2$: L1 differences from the stored reference (a $256^2$ run averaged to $64^2$) below the baselines (rho 5.3e-2, u and v 4.3e-2, p 6.0e-2; measured 5.21e-2, 3.92e-2, 6.00e-2) |
| `gemina-run-<example>-npN`, `check-<example>-npN` | the `tracer-advection` and `hodge-laplacian` examples through the driver: the final error within about 1.5 times the measured one, conserved invariants, the Poisson errors (a 0-form, and a mixed 1-form through the Hodge-dual route), a heat flow that decays and (with SLEPc) the eigenvalue errors and residuals |
| `validate-*` | `gemina-run --validate` on every file in `configs/` |
| `workflows-pytest` | the Python workflow tests, including a real refinement sweep through `gemina-run` and the checks of the Riemann reference data |

GoogleTest files:

| File | Checks |
|---|---|
| `test_config.cpp` | YAML access, error paths, strict keys, `set`, `clone`, registries |
| `test_tableaux.cpp` | every tableau: explicitness, row sums, order conditions up to 4 (and that the next order fails), linear order of the stability polynomial, the imaginary-axis bound and its sharpness, SSPRK(10,4) against Ketcheson's Butcher form, Shu–Osher/Butcher consistency |
| `test_integrators.cpp` | observed temporal order of every integrator on $y' = -y$ (linear order) and $y' = -y^3$ (nonlinear order) |
| `test_scalar_fields.cpp` | profiles, periodic images, n-form discretization integrates exactly |
| `test_maxwell.cpp` | Born–Infeld bracket skew and energy rate zero for random states (periodic, walls, inhomogeneous media); the Maxwell gradient exact; quadrature and collocation tables; staggered coefficients, stability limits; observed temporal order of every staggered and energy-conserving method against the exact semi-discrete plane-wave solution; $dB$ and the interior $dD$ at round-off for every method with walls and media; restart when the state changes between steps; energy drift at solver tolerance; second-order spatial convergence of the plane wave and the cavity; configuration errors |
| `test_shallow_water.cpp` | Lie–Poisson bracket skew and energy rate zero for random states, every reconstruction, both momentum options, Coriolis, dry and moist with a tracer; diamond terms are exact pairing adjoints of the transport; at $w = u$ the transport is DecLib++'s `LieDerivative` and `adjoint-fiber` momentum advection is its `LieFiber::Adjoint` form, on periodic and bounded meshes; skew and energy rate zero on bounded meshes; the two momentum options agree at second order; Taylor test of the Hamiltonian (with topography); $m = h u$ from the initial condition; mass conserved to round-off; a 1D run; double-vortex energy conserved by the energy-conserving integrator; the moist run conserves water and mass to round-off and energy to its time error; split configuration errors; Strang splitting is second order |
| `test_moist_shallow_water.cpp` | the moist entropy's gradient is the temperature and the affinity of condensation; `curl-form` and `lie-poisson` conserve it with `entropy-conserving` edge values, which keep a uniform buoyancy; `phase-change` is symmetric, positive and degenerate on the energy for random functionals, relaxes to saturation and conserves the water and energy of every cell; the tendency is the sum of its terms and matches its linearization; `saturation-adjustment` reaches saturation at the energy and water of the cell, one iteration is the published update, and small steps converge to the relaxation; split runs conserve energy and raise the entropy; `rain-formation`; configuration errors |
| `test_compressible_euler.cpp` | Taylor tests of the Hamiltonian and entropy; the viscous regularization symmetric, positive and degenerate for random states (1D/2D, periodic and walls, every coefficient, stress and heat flux); the tendency is the exact discrete Laplacian of mass and momentum; the symmetric face stress damps odd–even modes and spares rigid rotations; the right-hand side conserves energy and mass and produces entropy; open boundaries close the energy and mass budgets; uniform flow is steady with open faces; walls reflect and the entropy never decreases; the energy-conserving integrator conserves energy and produces entropy; configuration errors |
| `test_problems.cpp` | the test problems of the [plan](https://github.com/celdredsandia/GEMINA-DEC/blob/main/plans/mtswe-maxwell-test-problems.md): the cone, linear and per-axis Gaussian profiles; current time derivatives against finite differences and a Ricker pulse that moves no charge; the electrostatic potential is static to round-off (the flux discretization is not); charge relaxation, uniform current and the damped cavity have only time error; the layered cavity's evanescent fundamental and second-order convergence at a material jump; the zonal flow's thermal balance (closed form and $(\eta^2 s)' = -2\eta f u$ for the Galewsky jet on a beta plane) and second-order convergence of the steady moist jet; the lake-at-rest pressure balance; the geostrophic adjustment's Fourier series and second-order convergence; the saturated lakes conserve energy and water and start with zero tendency under `initial_relative_humidity` |
| `test_graph.cpp` | the tendency graphs of `MetriplecticSystem` keep the numbers of the hand-written code they replaced, through fingerprints (`tests/fingerprints.hpp`, `tests/data/graph-*.yaml`: norms and pairings with decomposition-independent generic forms, recorded while both existed) on one example configuration of every kind (types of brackets, energy, entropy, forcings, tracers and mesh boundaries), and so do the energies and their gradients (`maxwell`, `thermal-shallow-water`, `compressible-euler` for every equation of state) and the `dissipative-em` tendencies; every term alone and together adds up to the whole, as do the bracket part at the state's own gradients and a partitioned bracket's group tendencies; hand-written nodes compute once per evaluation and name themselves when a Jacobian is asked of them; frozen-linear nodes are exact in their arguments, frozen in their coefficients and computed once per change of their inputs; the boundary energy rate as a scalar node; Taylor remainders of the energy graphs; every `configs/maxwell` and `configs/shallow-water` example has no hand-written component, and neither has any example configuration (one of each kind), so each has a linearization; the periodic Maxwell model's linearization is its tendency, implicit midpoint conserves its energy and is second order; implicit methods name a hand-written component (a test-only forcing, `tests/hand_written_forcing.hpp`); `rhs` timings through the graphs (printed). Regenerate the fingerprints with `GEMINA_WRITE_FINGERPRINTS=1` only when a change of numbers is intended |
| `test_gate.cpp` | tracer mass conserved to round-off for every reconstruction, uniform and rotating flows, in 1, 2 and 3 dimensions; fifth-order WENO convergence; configuration mistakes are `ConfigError`s |
| `test_advection_fields.cpp` | the velocity fields (divergence, speed bounds, the vortex's flow map and its Jacobian against finite differences, periodic flows known at multiples of the period), form profiles and their coefficients, exact solutions by pullback (start at the initial form, translate, rotate 1-forms, keep densities under rotation, solve the advection equation with the fiber terms of tangent and cotangent bundles) |
| `test_advection.cpp` | `prescribed-advection` on periodic grids: convergence of every degree and orientation in 1D, 2D (both grid mappings) and 3D with both velocity representations, WENO5 order, a compressible flow over one period (NaN errors in between), mass conservation in compressible and time-dependent flows, upwind monotone and centered not, solid-body rotation, trivial bundles component by component, vector- and covector-valued forms in a vortex, smooth upwind switches, a time-dependent velocity, the tendency as one expression graph whose Jacobian matches finite differences |
| `test_advection_open.cpp` | `prescribed-advection` on open grids and with the transport options: translation across an open box at the periodic orders (1D every reconstruction, 2D every degree, orientation and representation), zero inflow empties a box (also of dual-hosted densities, and a transmissive face gives the same run), solid-body rotation through an open box beats the periodic error, vector and covector forms rotating on an open box, dual-hosted forms, a segment's own inflow state, the tendency affine in the state with its linearization as the linear part; the adjoint fiber term in a vortex and on an open box; density-weighted velocities of order 2 and 4, advected densities explicit and implicit, Newton with the exact Jacobian for centered; the skew form conserves energy with implicit midpoint, converges, changes energy on an open box by exactly the boundary terms (SAT) and keeps the inflow vertices at the data (strong); implicit methods follow a time-dependent velocity at their orders and step beyond the explicit limit; configuration mistakes |
| `test_run_kinds.cpp` | exactly one run block and its keys; `essential`/`natural` faces only for `hodge-laplacian` and the transport types only for the others; steady Poisson problems of second order in 1D, 2D and 3D (mixed faces, Neumann and periodic with the constants as kernel, the dual host); the steady state is the heat flow's fixed point, and the implicit heat flow on both hosts goes to it; the generic steady path (Newton on the tendency) on advection with inflow; box spectra of the Laplacian against the exact eigenvalues (residuals below 1e-9, second order); normalized modes, the `/spectrum` table and the modes in `fields.h5`; the non-Hermitian spectrum of upwind advection; implicit midpoint damps a discrete mode by its eigenvalue's amplification factor |
| `test_hodge_laplacian.cpp` | `hodge-laplacian` on k-forms (ported from HodgeLaplacianDEC): the form basis, exterior-calculus identities of the manufactured forms and their homogeneous traces, their Laplacian against DecLib++'s on periodic grids; the boundary plan and the Hodge-dual route, whose Laplacians are conjugate by the star; the harmonic forms (the Poincaré count, in the kernel); the composed operator equal to DecLib++'s; the declared traces equal to the hand-built affine parts (primal and mixed); twisted problems as the stars of straight ones; second-order source convergence of $u$, $du$, $\delta u$ for every degree, orientation, mapping and boundary set in 1D and 2D, a 3D subset and every boundary mechanism (with the half-cell and corner exceptions); primal, composed and mixed formulations agree, and so do the two mappings; configuration errors; the heat flow of a 1-form relaxes to the discrete steady state (helpers in `hodge_case.hpp`) |
| `test_hodge_eigen.cpp` | eigen runs of `hodge-laplacian`: exact box spectra (Betti numbers, no cut eigenspace), primal and mixed spectra agree, and in 1D and 2D for every degree, orientation, mapping, boundary set and formulation the zero modes are the harmonic forms, every exact eigenvalue appears once and they converge at second order |

The compressible Euler error checks need numpy and h5py and are not registered without them.

Run one test with `./build/tests/gemina-tests --gtest_filter='Gate*'`, and
the Python tests with `python -m pytest workflows/tests` (the end-to-end test
uses `$GEMINA_RUN` or `build/gemina-run`, and is skipped when neither exists).

Tests must pass on 1, 2 and 4 ranks; use grids with at least 4 cells per
axis per rank.

CI builds DecLib++ `main` at the commit of the moment, not a pinned commit, so
that a DecLib++ change that breaks GEMINA-DEC shows at once. It runs on every
push and pull request, and every night on `main` (build and tests only), which
catches a DecLib++ change when GEMINA-DEC itself did not change. The job
summary names the DecLib++ commit, every `run-metadata.yaml` records it as
`declib_git_hash`, and the verification report's front page shows it. When CI
turns red without a GEMINA-DEC change, compare the DecLib++ commits of the last
green and the first red run. To build against a DecLib++ branch that is not
merged yet, start the `CI` workflow by hand with the input `declib_ref`.

CI also runs the job `riemann-reference`, which regenerates the 1D Riemann
reference data with Julia and compares it with the committed files (see
{doc}`../user-guide/reference-solutions`).

## Documentation

The `Docs` workflow (`.github/workflows/docs.yml`) builds this site on every
pull request with warnings as errors and publishes it to GitHub Pages from
`main`. The C++ API pages come from the Doxygen comments in `include/` (Doxygen
XML, then Breathe and Exhale), and the Python API pages from the docstrings of
`gemina_workflows`. Build it locally with

```
pip install -r docs/requirements.txt   # and Doxygen
sphinx-build -W --keep-going -b html docs docs/_build/html
```

`GEMINA_SKIP_DOXYGEN=1` reuses the XML of an earlier run. Doxygen's warnings go
to `docs/_build/doxygen/warnings.log`; an undocumented parameter of a public
header shows up there.
