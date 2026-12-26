# TODO

The tables list every open item once, by category and then by urgency. An item's number links to its
details further down.

- **Kind**: **New** unlocks something GEMINA-DEC cannot do today. **Fix** repairs, speeds up or cleans up
  something it already does.
- **Urgency**: **Now** is under way, blocks other planned work, completes the v1 plan, or gives a wrong answer
  with no known workaround. **Next** limits accuracy, robustness, speed or the reach of a model in use.
  **Later** is narrow, optional, or has to wait for something else.
- **Waits on**: what has to happen first. Empty means it can start today.

## Now

| | Item | Kind | Waits on |
|---|---|---|---|
| [D1](#d1) | Adjoints, tangent linear models and Hessian-vector products of a whole run | New | answers to the plan's questions, [PR 33](https://github.com/celdredsandia/GEMINA-DEC/pull/33) |
| [N1](#n1) | Magnetohydrodynamics (MHD) | New |  |
| [E6](#e6) | `toro-5` shocks sit ahead of the exact positions at every resolution | Fix |  |

## All items by category

### Differentiation, learning and optimization

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [D1](#d1) | Adjoints, tangent linear models and Hessian-vector products of a whole run | New | **Now** | answers to the plan's questions, [PR 33](https://github.com/celdredsandia/GEMINA-DEC/pull/33) |
| [D2](#d2) | Data-driven components: learned Hamiltonians, forcings, materials and dissipation coefficients, and their training | New | Next | D1 for training; [PR 39](https://github.com/celdredsandia/GEMINA-DEC/pull/39) |
| [D3](#d3) | PDE-constrained optimization over initial conditions, coefficients and network weights | New | Next | D1 for gradients; [PR 41](https://github.com/celdredsandia/GEMINA-DEC/pull/41) |
| [D4](#d4) | Shallow water with mixing ratios: only an approximate linearization | Fix | Next |  |
| [D5](#d5) | WENO advection of 0- and 1-forms, vector fields and F/rho: only approximate derivatives | Fix | Later | DecLib++ |
| [D6](#d6) | Exact derivatives of the nodes still frozen (viscosity coefficients, whole-flux limiters, expanding faces) | Fix | Later | frozen by choice |

### New models

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [N1](#n1) | Magnetohydrodynamics (MHD) | New | **Now** |  |
| [N2](#n2) | Compressible Euler with gravity | New | Next |  |
| N3 | Curl-form compressible Euler and MHD, and curl forms in 1D and 3D | New | Next | DecLib++ (TRiSK is 2D only) |
| [N4](#n4) | Hodge wave equation in first-order form | New | Later |  |
| [N5](#n5) | Advection-diffusion | New | Later |  |
| [N6](#n6) | Wave-diffusion | New | Later | the exact equation |
| [N7](#n7) | Rotating 3D Lie–Poisson models | New | Later |  |
| N8 | Tracers of intermediate degree | New | Later |  |

### Shallow water

Plan for the curl form and the irreversible processes: `plans/TODO-curl-form-thermal-shallow-water.md`. The
plan file is kept now that the work is finished; what is left of it is in this list.

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [S4](#s4) | `lie-poisson` next to slip walls converges at first order | Fix | Next |  |
| [S20](#s20) | The converged bounded step does not settle with coupled reactions where a water runs out | Fix | Later |  |
| [S22](#s22) | `lie-poisson`: upwind depth in the pressure force jumps where the cross-flow is zero | Fix | Next |  |
| [S7](#s7) | Relative vorticity output for the `lie-poisson` models | New | Next |  |
| [S15](#s15) | Implicit steps of the curl form are slow | Fix | Next | DecLib++ |
| [S8](#s8) | `shallow-water-viscosity`: no-slip walls and mapped meshes | New | Later |  |
| [S9](#s9) | Curl form: Lie transport next to `straight-on-primal` walls | New | Later | DecLib++ |
| [S10](#s10) | Curl form: `interior-product` vorticity is slow and noisy on the Galewsky jet | Fix | Later |  |
| [S11](#s11) | Curl form: `v_wall` takes B_S from one cell only | Fix | Later |  |
| [S12](#s12) | Thermal lake at rest is not exactly balanced with WENO transport | Fix | Later |  |
| S13 | Thermal shallow water with the `viscous-regularization` bracket | New | Later |  |
| [S16](#s16) | `kinetic_energy: hollingsworth` is less than first order along `straight-on-primal` walls | Fix | Later | DecLib++ |
| [S18](#s18) | Curl form: open faces with `step_limiter`, viscosity, diffusion and the Lie options | New | Later |  |
| [S19](#s19) | Curl form: open faces of several types or with flow faster than the waves | New | Later |  |
| [S21](#s21) | Curl form: waves along `straight-on-primal` walls have order 1.5 | Fix | Later | DecLib++ |

### Compressible Euler

Three groups: runs that stop, runs that finish with too large an error, and new capabilities.

**Runs that stop**

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [E1](#e1) | Explicit methods fail on strong temperature jumps (Toro 3 and 4, stationary contact, LeBlanc) | Fix | Next |  |
| [E2](#e2) | Positivity near vacuum: the viscous regularization's updates are not limited | Fix | Next |  |
| [E3](#e3) | Problems with extreme data fail in the first steps (Noh, peak, blast waves, Mach 20 shock, Mach 2000 jet) | Fix | Next |  |
| [E4](#e4) | WENO5 transport stops most slow-shock runs | Fix | Next |  |
| [E5](#e5) | Compression switch: rarefactions ripple and Toro 2 fails | Fix | Later |  |

**Runs that finish with too large an error**

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [E6](#e6) | `toro-5` shocks sit ahead of the exact positions at every resolution | Fix | **Now** |  |
| [E7](#e7) | `energy-conserving` with `solver: sweeps`: some steps end unconverged; limits not yet measured | Fix | Next |  |
| [E8](#e8) | `entropy-viscosity` misses shocks and contacts: a stationary shock drifts, contacts oscillate | Fix | Next |  |
| [E9](#e9) | Noise near slow shocks and ripples behind 2D waves | Fix | Next |  |
| [E10](#e10) | Inflow faces emit density disturbances of 1-2% | Fix | Next | E18 |
| [E11](#e11) | WENO3 and WENO5 reach only second order on a smooth wave | Fix | Next |  |
| [E12](#e12) | Too much dissipation in smooth regions (Shu–Osher, Titarev–Toro) | Fix | Next |  |
| [E13](#e13) | Slow convergence on Lax's tube and the modified Sod problem | Fix | Later |  |
| [E14](#e14) | Low-dissipation limiters make the slow shock worse, and Jameson's switch oscillates | Fix | Later |  |
| [E15](#e15) | `entropy-viscosity` coefficient is amplified round-off where the initial field is uniform | Fix | Later |  |
| [E16](#e16) | `velocity-gradient` momentum advection: heuristic weight at open boundaries | Fix | Later |  |
| [E17](#e17) | `viscous-regularization` leaves the normal viscous stress out at walls | Fix | Later |  |
| [E24](#e24) | `convex_limiter` with `low_order_substeps`: round-off decides the factor of a cell in a strong shock | Fix | Later |  |
| [E25](#e25) | `viscous-regularization`: second derivatives are noise between cells of almost equal states | Fix | Later |  |

**New capabilities**

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [E18](#e18) | Characteristic (non-reflecting) open boundaries | New | Next |  |
| [E19](#e19) | Equations of state beyond the Grüneisen family (Peng–Robinson, tabulated), and phase transitions | New | Later |  |
| [E20](#e20) | Upwind or WENO transport with Gibbs–Duhem face means | New | Later |  |
| [E21](#e21) | `entropy-dissipation`: larger time steps, WENO5 jumps, guaranteed positivity | New | Later |  |
| [E22](#e22) | `convex_limiter`: guaranteed wave speeds, and open faces in the low-order update | New | Later |  |
| [E23](#e23) | `expanding_faces`: proved bounds, momentum upwinding, mapped grids | New | Later | DecLib++ for block and directional stencils |

### Maxwell and dissipative electrodynamics

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [X1](#x1) | Absorbing or transmissive boundaries | New | Next |  |
| X2 | Maxwell in 1D and 2D (TE and TM reductions) | New | Next |  |
| X3 | Born–Infeld (nonlinear) Hamiltonian for the `born-infeld` bracket | New | Next |  |
| [X9](#x9) | Maxwell: a choice of Hodge star in the energy, with conducting walls as an essential condition | New | Next |  |
| [X10](#x10) | Maxwell: errors of E instead of D, and exact solutions on mapped grids | New | Next |  |
| [X11](#x11) | `dissipative-em`: a choice of Hodge star, weights and placement of the forces | New | Next | X9; DecLib++ for forces at quadrature points |
| [X4](#x4) | Split integrator: explicit Maxwell part, implicit dissipative part | New | Later |  |
| [X5](#x5) | Dissipative electrodynamics: more physics (relaxation force on any layout, tensor coefficients, Ohm's law) | New | Later | DecLib++ for the wedge |
| [X6](#x6) | Fourier's law for heat conduction (`temperature_power` option) | New | Later |  |
| [X7](#x7) | Material interfaces off the vertex planes give first-order errors | Fix | Later |  |
| [X8](#x8) | The damped cavity's `error_B` stops falling at 2e-9 | Fix | Later |  |

### Prescribed advection and Hodge Laplacian

What is left of moving AdvectionModelDEC and HodgeLaplacianDEC here
(`plans/advection-and-hodge-laplacian-models.md`, steps 0 to 10, done; both repositories reached parity, with
the deviations listed in the plan's steps 4, 7 and 8).

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [A1](#a1) | Archive the two old repositories | Fix | Next | Chris (a repository setting) |
| [A15](#a15) | Prescribed advection: open boundaries and divergence-free fluxes on mapped meshes | New | Next | DecLib++ (inflow walls) |
| [A16](#a16) | Prescribed advection: an interpolated velocity leaks through slip walls | Fix | Next |  |
| [A17](#a17) | Prescribed advection: Z weights amplify round-off on rough grids | Fix | Next |  |
| [A3](#a3) | DecLib++ operators the two models wait for | New | Later | DecLib++ |
| [A4](#a4) | Inflow data as parameters of the graph | New | Later |  |
| [A5](#a5) | `transmissive` faces let nothing in; `undershoot`/`overshoot` ignore inflow data | Fix | Later |  |
| [A7](#a7) | Mixed formulation in time, and a matrix-free primal solve | New | Later |  |

### Hodge Laplacian study

What the study of Hodge stars (`plans/hodge-laplacian-study.md`) needs from the `hodge-laplacian` model, in the
order of `plans/hodge-laplacian-prerequisites.md`. The details of A6 and A8 are in the section before.

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [A12](#a12) | Hodge Laplacian: one error norm for all stars, eigenvalue labels, cost | New | Next |  |
| [A6](#a6) | Hodge Laplacian: exact layered spectrum and self-convergence of eigenvalues | New | Next |  |
| [A8](#a8) | Eigen runs: targets inside the spectrum, figures of modes and spectra | New | Next |  |
| [A10](#a10) | Hodge Laplacian: natural wall data for the `pam` and `full` stars | New | Later | DecLib++ |
| [A11](#a11) | Hodge Laplacian: full tensor coefficients | New | Next |  |

### Thermal shallow water study

What the study of both forms (`plans/thermal-shallow-water-study.md`) needs and nothing above covers. Its section C.1 also
names the older items to finish first: S22, S7 and S4 here, and two in DecLib++.

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [H1](#h1) | Statistics of both forms: momentum, circulation, potential vorticity, buoyancy variance, grid-scale noise | New | Next | S7 for `lie-poisson` |
| [H2](#h2) | Test problems: steady thermal vortex, unstable thermal vortex, thin jet held by topography | New | Next |  |
| [H3](#h3) | Eigen runs: the fastest growing modes | New | Next |  |
| [H4](#h4) | Curl form on mapped meshes | New | Next | DecLib++ for WENO in physical space |
| [H5](#h5) | Choice of Hodge star in the shallow water energy, and `lie-poisson` on non-orthogonal meshes | New | Next |  |
| [H6](#h6) | `lie-poisson`: face values that conserve the total momentum of shallow water | New | Later |  |

### Mapped meshes

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [G1](#g1) | A uniform flow is not exactly steady | Fix | Next | DecLib++ |
| [G2](#g2) | Strong shocks fail with `entropy-dissipation` (Quirk's duct, polar Sedov) | Fix | Next |  |
| [G3](#g3) | No dissipation at some boundary faces (2-4% artefacts in polar Noh) | Fix | Later |  |
| [G4](#g4) | Three times the cost of a rectilinear mesh; approximate volumes in the Python reader | Fix | Later | DecLib++ |

### Time integration and solvers

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [T1](#t1) | Newton's difference increment in the energy-conserving step suits numbers near one only | Fix | Next |  |
| [T2](#t2) | Preconditioner for `energy-conserving` with Newton | Fix | Next |  |
| [T3](#t3) | Implicit methods with WENO reassemble their preconditioner at every Newton iteration | Fix | Next |  |
| [T4](#t4) | Energy-conserving methods read inflow data of the step start, not of each collocation point | Fix | Next |  |
| [T5](#t5) | Fully implicit Gauss–Legendre Runge–Kutta methods | New | Later |  |
| [T6](#t6) | Blanes–Moan RKN splittings | New | Later |  |
| [T7](#t7) | Shadow energies at the method's order, and for nonlinear partitioned systems | New | Later |  |
| T8 | Composition coefficients chosen for the energy-conserving base | New | Later |  |
| [T9](#t9) | Compositions report only their last sub-step's solver statistics | Fix | Later |  |
| [T10](#t10) | Implicit Runge–Kutta methods refuse `maxwell` with a Hodge star whose E is a solve | Fix | Later |  |

### Speed and code structure

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [P2](#p2) | Lie–Poisson stages assemble the frozen Jacobians every time | Fix | Next | DecLib++ |
| [P3](#p3) | Moving inflow re-discretizes the whole grid at every stage | Fix | Next |  |
| [P4](#p4) | Time steps as expression graphs | Fix | Later | a design |
| [P5](#p5) | `dissipative-em` right-hand side is 1.4 times the hand-written one | Fix | Later | a new measurement |
| [P6](#p6) | `maxwell` right-hand side is 1.25 times the hand-written one | Fix | Later | a new measurement |
| [P7](#p7) | Per-fiber statistics still read vectors on the host | Fix | Later |  |
| [P8](#p8) | The equation of state's functions run on the host only | Fix | Later |  |

### Workflows, verification and output

| | Item | Kind | Urgency | Waits on |
|---|---|---|---|---|
| [W1](#w1) | Euler tests still missing: Sedov on a Cartesian grid, Gresho, implosion, carbuncle, Taylor–Green, Guderley | New | Next |  |
| [W2](#w2) | Euler problems without a reference solution | New | Later |  |
| [W3](#w3) | Maxwell problems without a reference solution | New | Later |  |
| [W4](#w4) | Convergence-rate and comparison helpers on top of `collect` | New | Later |  |
| [W5](#w5) | Figures of k-forms and bundles in the report | New | Later |  |
| W6 | `gemina-run --print-schema`, generated from the registries | New | Later |  |
| [W7](#w7) | One definition of the 1D Riemann problems | Fix | Later |  |

## Details

### Differentiation, learning and optimization: details

- <a id="d1"></a>**D1. Adjoints, tangent linear models and Hessian-vector products of a whole run**
  <br>Discrete, following PETSc TSAdjoint, on DecLib++'s differentiable operators. The plan is
  `plans/TODO-adjoints.md` in [PR 33](https://github.com/celdredsandia/GEMINA-DEC/pull/33); its section K
  holds the open questions. Steps of the Runge-Kutta methods and of `energy-conserving` with sweeps have a tangent and an adjoint
  in the state (`StepTape`, step 8 of `plans/bounded-transport-with-sources.md`), which can be the plan's recorded step. D2 (training through the model) and D3 (gradients) build on it.
- <a id="d2"></a>**D2. Data-driven components: learned Hamiltonians, forcings, materials and dissipation
  coefficients, and their training**
  <br>On DecLib++'s learned expressions ([DecLib++ PR 109](https://github.com/celdredsandia/DecLib/pull/109)). The
  plan is `plans/TODO-data-driven-components.md` in [PR
  39](https://github.com/celdredsandia/GEMINA-DEC/pull/39); its section L holds the open questions.
- <a id="d3"></a>**D3. PDE-constrained optimization over initial conditions, coefficients and network
  weights**
  <br>`gemina-optimize`, with TAO and ROL behind one solver interface and native Adam, SOAP and Shampoo that work
  under MPI. The plan is `plans/TODO-pde-constrained-optimization.md` in [PR
  41](https://github.com/celdredsandia/GEMINA-DEC/pull/41); its section P holds the open questions.
- <a id="d4"></a>**D4. Shallow water with mixing ratios: only an approximate linearization**
  <br>Shallow water with mixing ratios: the bounded mixing ratios keep the domain-mean epsilon of the WENO presets
  fixed (approximate linearization); without them the presets' epsilon has its chain rule (piecewise, dense
  once assembled: Newton applies it matrix-free, Picard assembles the frozen weights). With mixing ratios
  Newton is Jacobian-free again, and its finite-difference products lose most digits on the state's values
  (1e12 to 1e15, SI units integrated over cells; about 20 iterations per stage on the dry double vortex before
  it had the exact product, against 7 for `jacobian: picard`): use `jacobian: picard` there.
- <a id="d5"></a>**D5. WENO advection of 0- and 1-forms, vector fields and F/rho: only approximate
  derivatives**
  <br>Prescribed advection with the WENO3 and WENO5 presets is approximate for 0- and 1-forms, vector fields,
  `velocity.density` (F/rho) and the cotangent bundle's adjoint fiber term: DecLib++ gives the domain-mean
  epsilon its chain rule only for n-forms on pencils, so the other forms keep it fixed (five tracer examples).
  `advected-density-2d` (F/rho(alpha), density order 4) has piecewise first derivatives and approximate second
  derivatives. DecLib++ work.
- <a id="d6"></a>**D6. Exact derivatives of the nodes still frozen (viscosity coefficients, whole-flux
  limiters, expanding faces)**
  <br>Exact derivatives of the frozen nodes left: the metric brackets' viscosity coefficients (the face viscosity
  of `viscous-regularization` with the entropy viscosity, a ratio limiter or `compression`; the scale, WENO3 weights and wall weights of `entropy-dissipation`), kept
  frozen by Chris's choice (plan `plans/differentiable-metric-brackets.md`, finished); the whole-flux limiters
  (`target: guermond-popov`, the convex limiter), kept frozen by the same choice; and the Gibbs–Duhem
  face values with `expanding_faces` (the blend with the upwind-biased reconstructions and its compression
  switch). Every other part of Euler is exact or piecewise: with a `constant` or `wavespeed` viscosity (also with `jameson` or `second-difference`) every
  viscous-regularization example is piecewise (`Graph.EulerLinearizationsAreExactUpToTheFrozenViscosity`).
  With the entropy viscosity the linearization preconditions Jacobian-free Newton–Krylov (5 or 6 iterations
  per `sdirk2` step on `lax-liu-1` at $16^2$, against 13 to 30 for `jacobian: picard`).

### New models: details

- <a id="n1"></a>**N1. Magnetohydrodynamics (MHD)**
  <br>The last system of the v1 plan (`plans/v1-design-and-implementation-plan.md`) without a model; there it
  comes on the Lie–Poisson bracket first.
- <a id="n2"></a>**N2. Compressible Euler with gravity**
  <br>A geopotential in the Hamiltonian. Rayleigh–Taylor and hydrostatic balance tests need it.
- <a id="n4"></a>**N4. Hodge wave equation in first-order form**
  <br>The Hodge wave equation in first-order form (`sigma_t = delta mu`, `mu_t = -(d sigma + delta rho)`, `rho_t =
  d mu` for `mu = u_t`, `sigma = delta u`, `rho = d u`), a Poisson-bracket model with `H = 1/2 (|sigma|^2 +
  |mu|^2 + |rho|^2)`, so the staggered and energy-conserving integrators apply.
- <a id="n5"></a>**N5. Advection-diffusion**
  <br>Advection-diffusion (`alpha_t + L_X alpha = -nu L_w alpha`), with implicit-explicit time stepping, on the
  `prescribed-advection` and `hodge-laplacian` models.
- <a id="n6"></a>**N6. Wave-diffusion**
  <br>Wave-diffusion (the wave equation with a Hodge Laplacian diffusion term; the exact equation is to be fixed).
- <a id="n7"></a>**N7. Rotating 3D Lie–Poisson models**
  <br>Rotating 3D Lie–Poisson models (the bracket takes `coriolis: [2 Omega]` in 3D, but no 3D Hamiltonian uses it
  yet).

### Shallow water: details

- <a id="s4"></a>**S4. `lie-poisson` next to slip walls converges at first order**
  <br>Thermal shallow water next to slip walls converges at first order: the steady channel jet
  (`moist-w2-channel.yaml`, M1b) has `error_m` 4.3e-2 and 2.2e-2 at 64x32 and 128x64, on the beta plane and
  the f-plane alike, against second order without walls.
- <a id="s7"></a>**S7. Relative vorticity output for the `lie-poisson` models**
  <br>A relative vorticity output field for the `lie-poisson` shallow water models (the Galewsky jet's main plot);
  `curl-form` writes one.
- <a id="s8"></a>**S8. `shallow-water-viscosity`: no-slip walls and mapped meshes**
  <br>Walls are free slip. Both forms use the axes of the grid; `moist-diffusion` is refused on mapped meshes too,
  although its fluxes would only need the metric of the faces, and so is the coupling of `phase-change` to the flow.
- <a id="s9"></a>**S9. Curl form: Lie transport next to `straight-on-primal` walls**
  <br>Needs `vector_field_jacobian` and mixing ratios for forms on cut dual cells (gap 3 of the plan).
- <a id="s10"></a>**S10. Curl form: `interior-product` vorticity is slow and noisy on the Galewsky jet**
  <br>`vorticity.scheme: interior-product` on the Galewsky jet: with the smooth switch it takes ten times as long
  as `edge: weno5` at 128 x 96 cells (160 s against 16 s), and waves on an unperturbed jet still grow a
  hundred times larger; with the sign switch the jet breaks up at once. Next to `straight-on-primal` walls it
  needs a rule for the flux along the walls.
- <a id="s11"></a>**S11. Curl form: `v_wall` takes B_S from one cell only**
  <br>`v_wall` takes the wall value of B_S from the cell beside the wall. Where the buoyancy varies along a wall
  and B_S across it this is a first-order term; an extrapolation from two cells would remove it (measured with
  20% variation: order 1.8 in L2, so it does not dominate).
- <a id="s12"></a>**S12. Thermal lake at rest is not exactly balanced with WENO transport**
  <br>Thermal lake at rest: no variant is exactly balanced with WENO transport; variant a (s constant, h + b
  constant) would need scale-consistent face values S_f = s0 h_f.
- <a id="s15"></a>**S15. Implicit steps of the curl form are slow**
  <br>`assemble()` of DecLib++'s `TriskPhi` and `TriskQ` with one argument fixed falls back to one product per
  column, so an implicit step of the curl form takes 2 s at 32^2 cells (2 Newton and 15 linear iterations; the
  Lie–Poisson form takes 0.3 s) and grows with the square of the cells.
- <a id="s16"></a>**S16. `kinetic_energy: hollingsworth` is less than first order along `straight-on-primal` walls**
  <br>The cross average of DecLib++'s `PhiScheme::Hollingsworth` scales with the square root of the star weights,
  halved at the wall, which gives a uniform flow the speeds 1.21 and 0.85 in the first two rows. The channel jet
  has order 0.8 in v and 0.7 in h from 128 to 256 cells; the other kinetic energies are second order (study
  `tswe-kinetic-energy`).
- <a id="s18"></a>**S18. Curl form: open faces with `step_limiter`, viscosity, diffusion and the Lie options**
  <br>`curl-form` refuses `step_limiter`, `transport.scheme: lie` and `vorticity.scheme: interior-product` next to `transmissive`
  and `inflow` faces, and `shallow-water-viscosity` and `moist-diffusion` take slip walls only. The limiter needs the
  boundary flux in its donor-cell step; the metric brackets need a flux of momentum, heat and vapour through the face, or
  none.
- <a id="s20"></a>**S20. The converged bounded step does not settle with coupled reactions where a water runs out**
  <br>`phase-change` with `coupling: {reactions: c}` and `sweeps: converged`: the rate of the cross term goes with
  the square root of the cloud or rain, whose slope has no bound in cells where one of them runs out, at any `tau`, with the caps
  and for c > 0 without them too. Bounds and energy hold all the same. Where both are present everywhere it settles in 13 sweeps.
  Use three sweeps. A fix needs a cross term that ends linearly. The same root gives the derivatives of a bounded stage
  entries without a bound in such cells, as do caps with `odd_correlations`.
- <a id="s22"></a>**S22. `lie-poisson`: upwind depth in the pressure force jumps where the cross-flow is zero**
  <br>The transport of a density and the pressure force share the face value of the density, as energy conservation asks. Its
  upwind side follows the sign of the velocity through the face. In the transport the value is multiplied by that velocity, in the force it is
  not, so the force probably jumps where the velocity is zero, as across a zonal jet. On the double Galewsky jet with `weno3` on 64 x 48 cells
  `ssprk3` and `rk4` differ by 7% in the momentum after 12800 s, no less with a third of the step, and by 2e-4 with a fifteenth; after a day the cloud differs by a third. With
  `weno5` the difference is 3e-4, on 128 x 96 cells 1e-4, with `centered` 3e-6; it is there without the limiter, moisture sources and the
  perturbation of the jet. A smooth switch, as the smooth weights of the curl form's vorticity (`weno_upwind`), is the first thing to try.
  Until then use `weno5` for jets along the grid.
- <a id="s19"></a>**S19. Curl form: open faces of several types or with flow faster than the waves**
  <br>A face has one type and one state, and an exterior state with |u| > sqrt(s h) is an error: such a face takes all
  values or none from outside instead of one. The condition is exact for waves normal to the face; oblique waves reflect in part (a round
  hump of 10 m leaves 0.1 m in the box, `tswe-open-waves`), which a sponge or a higher-order condition would lower.

- <a id="s21"></a>**S21. Curl form: waves along `straight-on-primal` walls have order 1.5**
  <br>With `half_cells: corrected` steady flows along walls and open faces are second order, but the first rows of edges
  along a wall keep a first-order error where the flow converges at the wall. A Kelvin wave has order 1.4 in v, with 12 times the
  error of `twisted-on-primal` at 64 cells and twice that of `half_cells: compatible` (`tswe-walls`), and a uniform potential vorticity
  changes in the four cells beside the wall. No local antisymmetric operator without these errors is known (DecLib++'s `TODO.md`).

### Compressible Euler: details

- <a id="e1"></a>**E1. Explicit methods fail on strong temperature jumps (Toro 3 and 4, stationary contact,
  LeBlanc)**
  <br>With strong temperature jumps: with explicit methods Toro's tests 3 and 4, the stationary contact and
  LeBlanc's tube fail in the first step (heat conducted into a cold cell changes its entropy density by an
  amount whose exponential overflows). They run with `energy-conserving` and `solver: sweeps`; an explicit
  method that runs them is open.
- <a id="e2"></a>**E2. Positivity near vacuum: the viscous regularization's updates are not limited**
  <br>Positivity near vacuum: Lax–Liu configuration 3 in a closed box stops with a nonpositive temperature (the
  corner state expands away from both walls); a density and temperature limiter, or a positivity-preserving
  step size. The transport part now has one (`bound: positive`, `mixing_ratios: {s: {carrier: rho}}`); the
  viscous regularization's updates are not limited, and with it plain and limited WENO5 both fail on LeBlanc
  within 20 steps (the regularization's tangent overshoot in s; see the invariant-domain branch's graph
  viscosity and energy coordinates). Also open: `lower: initial` (global sigma bounds from the initial state).
- <a id="e3"></a>**E3. Problems with extreme data fail in the first steps (Noh, peak, blast waves, Mach 20
  shock, Mach 2000 jet)**
  <br>Problems of `problems-general.toml` that fail in the first steps with the generated configuration, which
  uses `ssprk3` (a cell reaches a nonpositive temperature, reported by the Gibbs–Duhem face means; the 1D ones
  run with `energy-conserving` and `solver: sweeps`, the 2D/3D ones were not tried with it): the contact with
  density ratio 10^4, the Noh problems (ideal gas and Noble–Abel; the stiffened-gas one runs), the peak
  problem, the Mach 20 stationary shock, the Woodward–Colella blast waves (ideal gas and JWL) and the vacuum
  problem below 100 cells (all of it with `wavespeed`); in 2D/3D the same happens to Noh's implosion at the
  usual p0 = 1e-6 (the studies use 1e-2), to the Mach 80 jet at cfl 0.3 (it runs at 0.1) and to the Mach 2000
  jet at every cfl tried (0.05 to 0.3).
- <a id="e4"></a>**E4. WENO5 transport stops most slow-shock runs**
  <br>With WENO5 transport and the tanh upwind switch (width 0.1): 301 of the 350 slow-shock runs of the viscosity
  comparison stop with a nonpositive temperature (42 centered), all of them at 50 cells; only plain
  `wavespeed` runs it at 200 and 400 cells with its centered error. The upwind switch is not the cause: the
  sign switch and tanh widths 0.01 to 1 fail in the same runs. Untried: WENO3, a smaller `weno_epsilon`
  (default 1), WENO5 on some channels only.
- <a id="e5"></a>**E5. Compression switch: rarefactions ripple and Toro 2 fails**
  <br>With the compression switch: expansions get no viscosity, so rarefactions ripple and the double rarefaction
  (Toro test 2) fails; a small floor in expansion is untried.
- <a id="e6"></a>**E6. `toro-5` shocks sit ahead of the exact positions at every resolution**
  <br>`toro-5` shocks sit ahead of the exact positions at every resolution (worse with WENO5 than centered
  transport), and the slow shock fails at 50 cells with WENO5.
- <a id="e7"></a>**E7. `energy-conserving` with `solver: sweeps`: some steps end unconverged; limits not yet
  measured**
  - Unconverged steps: at `max_iterations` on the stationary shocks (10 to 17% of the steps at 200 cells, 6 to
    12% with `anderson: 3`) and, without `anderson`, on LeBlanc's tube (6%).
  - Stability: three sweeps are unstable above a CFL number of about 1, and the converged iteration has not
    been run there.
  - Limited faces: the flux is not of bracket form (it mixes in the low-order flux of the start of the step).
  - `low_order_substeps`: the entropy bound is that of a neighbourhood as wide as the number of substeps (a
    sharper bound needs a low-order update that is not subcycled).
  - `adaptive`: it follows max(|u| + c) of the state before the step, with no reserve for speeds that grow
    within it and no step rejection. `low_order_violations` stays nonzero with it on Titarev–Toro (about one
    cell per step) and on the blast waves, so the step size is not its cause there. LeBlanc's tube with
    `entropy-viscosity` at fixed `cfl: 0.3` has not been rerun with it.
  - `anderson`: measured in 1D only; its depth and the three plain sweeps are not tuned.
  - `expanding_faces`: the low-order update of the step leaves its bounds on most 1D problems (a few cell
    updates each), and the converged iteration fails on the contact of density ratio 10^4.
  - Not measured in 2D/3D.
  - Only `compressible-euler` offers the cell energy balance (`Hamiltonian::restore_local_energy`).
  - No strong-stability theory for the collocation methods with more than one stage.
- <a id="e8"></a>**E8. `entropy-viscosity` misses shocks and contacts: a stationary shock drifts, contacts
  oscillate**
  - With `entropy-viscosity` the Mach 5 stationary shock leaves its place from 100 cells on (density error 8.9
    at 400 cells) and the Mach 2 error stalls at 2.3e-2; `wavespeed` converges at first order on both.
  - With the `entropy-viscosity` coefficient: oscillations at contacts and behind shocks on the 1D Riemann
    problems (Sod at 200 and 400 cells), with undershoots of the specific entropy; the residual does not
    switch the viscosity on there.
  - Entropy-viscosity residuals of the specific entropy and of rho (sigma - sigma_0)^2 see shocks only through
    their entropy jump (third order in the strength), so shocks are under-damped (Sod at 400 cells: L1 u
    5.5e-2 against 1.4e-2 with the energy residual); the residual lists (`[energy, specific-entropy]`) take
    the larger and fix that on Sod (L1 rho 5.1e-3).
- <a id="e9"></a>**E9. Noise near slow shocks and ripples behind 2D waves**
  <br>Upstream noise near slow shocks (`toro-5`, `slow-shock` run with large errors) and grid-scale ripples behind
  the waves of the 2D Lax–Liu problems; an entropy-viscosity residual that sees them, or higher-order
  transport with limiting.
- <a id="e10"></a>**E10. Inflow faces emit density disturbances of 1-2%**
  <br>Inflow faces emit density disturbances of 1-2% (the wall-reflection run of the boundary study), from the
  startup and while running.
- <a id="e11"></a>**E11. WENO3 and WENO5 reach only second order on a smooth wave**
  <br>WENO3 and WENO5 transport converge at second order on the smooth entropy wave, also with `velocity_order:
  4`; find which part of the discrete Lie–Poisson bracket limits the order.
- <a id="e12"></a>**E12. Too much dissipation in smooth regions (Shu–Osher, Titarev–Toro)**
  <br>Shu–Osher's post-shock density wave is damped (L1 density error about 1 at 400 cells) and the Titarev–Toro
  density does not converge at 20 to 400 cells; both need less dissipation in smooth regions.
  Jameson's switch lowers the Shu–Osher error to 0.73 at 400 cells, and `fourth-order-regularization` next to it
  lowers the velocity and pressure errors by 15% and 19% (density 2%); it damps the Titarev–Toro wave, which is a few cells long.
- <a id="e13"></a>**E13. Slow convergence on Lax's tube and the modified Sod problem**
  <br>Slow convergence on Lax's tube and the modified Sod problem (L1 orders 0.1 to 0.4 at 100 to 400 cells,
  against about 0.6 on Sod); the contact and the sonic rarefaction are smeared more than the viscous
  regularization's h scaling suggests.
- <a id="e14"></a>**E14. Low-dissipation limiters make the slow shock worse, and Jameson's switch oscillates**
  - Every low-dissipation coefficient or limiter raises the slow shock's error (0.25 to 0.32 with plain
    `wavespeed`, 0.4 to 1.8 with limiters).
  - With the minbee-limited `wavespeed` coefficient: the slow shock is worse than with the plain coefficient
    (L1 density error 0.85 against 0.32 at 400 cells, growing with resolution) and fails at 50 to 200 cells
    with WENO5; with centered transport the velocity order of Toro test 1 drops to 0.32 from 200 to 400 cells.
  - With Jameson's switch: the lowest L1 errors of the viscosity comparison, but oscillations behind shocks
    (Sod at 100 cells: u overshoots by about 15%). `fourth-order-regularization` next to it halves the excess variation of the
    density on Sod at 400 cells and makes the slow shock's density error 4 times smaller (as small as with
    `second-difference`), but some oscillation stays; a larger `switch_scale` is not tried.
- <a id="e15"></a>**E15. `entropy-viscosity` coefficient is amplified round-off where the initial field is
  uniform**
  <br>`entropy-viscosity` coefficient: the residual is normalized by max |q - mean q| of the cells, which is
  round-off where q is uniform (Noh's initial energy), so the coefficient there is round-off amplified (up to
  c_max h lambda) and not invariant under rotations of the grid; a floor relative to |mean q|.
- <a id="e16"></a>**E16. `velocity-gradient` momentum advection: heuristic weight at open boundaries**
  <br>Open boundaries with `velocity-gradient` momentum advection: the boundary term's weight 1/2 on the momentum
  fiber term is a heuristic, not derived from the closed bracket.
- <a id="e17"></a>**E17. `viscous-regularization` leaves the normal viscous stress out at walls**
  <br>The stress divergence in the wall cells is then consistent only because the viscosity vanishes with the grid
  size; a constant physical viscosity needs the slip-wall mode of `FaceStrain`, as `shallow-water-viscosity`
  has it.
- <a id="e18"></a>**E18. Characteristic (non-reflecting) open boundaries**
  <br>Also the likely cure for E10.
- <a id="e19"></a>**E19. Equations of state beyond the Grüneisen family (Peng–Robinson, tabulated), and phase
  transitions**
  <br>General equations of state: Peng–Robinson and other cubic equations whose specific heat depends on the
  temperature are outside the Grüneisen family of `EquationOfState` (e = e_c(rho) + c_v T); tabulated
  (SESAME-like) equations of state; a general-EOS `simple-wave` and acoustic wave; the Gibbs–Duhem inversion
  below the van der Waals critical temperature relies on the starting density staying on its branch (phase
  transitions are not modelled).
- <a id="e20"></a>**E20. Upwind or WENO transport with Gibbs–Duhem face means**
  <br>Gibbs-Duhem face means with upwind or WENO transport: the identity rho_f [mu] + s_f [T] = [p] fixes the face
  values, so `face_means: gibbs-duhem` needs centered transport and all upwinding is in the metric brackets;
  open and slip-wall boundary faces keep the centered values.
- <a id="e21"></a>**E21. `entropy-dissipation`: larger time steps, WENO5 jumps, guaranteed positivity**
  <br>`entropy-dissipation`: explicit steps need CFL about 0.1 with coefficient 1 (an implicit or local-time-step
  treatment of the bracket); WENO5 reconstructed jumps; positivity of rho and T is not guaranteed (Toro test 3
  still fails, as it does with every metric bracket).
- <a id="e22"></a>**E22. `convex_limiter`: guaranteed wave speeds, and open faces in the low-order update**
  <br>`target: guermond-popov` with `convex_limiter`: a guaranteed bound of the wave speeds of each face's Riemann
  problem in place of max(|u| + c) (a strong shock moving into a quiet state is faster; `low_order_violations`
  counts the cells this costs); the boundary terms of open faces in the limiter's low-order update.
- <a id="e23"></a>**E23. `expanding_faces`: proved bounds, momentum upwinding, mapped grids**
  <br>`expanding_faces` of the Lie-Poisson bracket: the momentum defect is bounded per face (`defect_bound`) but
  its sum over time is only measured; the convex limiter's low-order update is not the local Lax-Friedrichs
  one on the cells of expanding faces, so its bounds are not proved there (`low_order_violations` counts
  failures); the one-sided values need DecLib++'s pencil stencil (the block and directional stencils take no
  bound or mixing ratio); no upwinding of the momentum face value (m_f = rho_f mean(u)).
  <br>Mapped grids: the expansion rate and the one-sided values divide by the flux of the field (1, ..., 1)
  through a face, which is its area only on rectilinear grids and vanishes on faces along that direction (there
  the one-sided values count as zero). The face's area and a unit field along its normal would be right.
- <a id="e24"></a>**E24. `convex_limiter` with `low_order_substeps`: round-off decides the factor of a cell in a strong shock**
  <br>`riemann-toro-3-energy-conserving-large-step` on 32 cells with a fixed step: the kinetic energy after the first
  step is 2.481 on a domain of length 1 and, over the length, 2.529 on lengths 0.3 and 0.7. The flow is the same, only the round-off
  of the cell volumes differs. A relative change of $10^{-14}$ in the left pressure changes nothing. Not looked into further.
- <a id="e25"></a>**E25. `viscous-regularization`: second derivatives are noise between cells of almost equal states**
  <br>The secant (BFGS) update of the face mobility divides by the product of two jumps. Where the jumps are
  round-off, its second derivatives are round-off over round-off (`detail::secant_update` only leaves out faces whose
  jumps are zero or almost orthogonal). Seen with a wave that is uniform along a diagonal; values and first derivatives are
  fine. A smooth switch to the mean mobility for small jumps would cure it.

### Maxwell and dissipative electrodynamics: details

- <a id="x1"></a>**X1. Absorbing or transmissive boundaries**
  <br>Today the only walls are conducting.
- <a id="x4"></a>**X4. Split integrator: explicit Maxwell part, implicit dissipative part**
  <br>Dissipative electrodynamics: a split integrator that advances the Maxwell part with Yee or Störmer–Verlet
  and the metric bracket with an implicit (energy-conserving) step.
- <a id="x5"></a>**X5. Dissipative electrodynamics: more physics (relaxation force on any layout, tensor
  coefficients, Ohm's law)**
  <br>Dissipative electrodynamics: a DecLib++ wedge of straight and twisted forms for the polarization-relaxation
  force a_s ^ dH (it identifies dual faces with primal edges, which only the Yee layout allows); tensor
  (anisotropic) and spatially varying coefficients; port-Hamiltonian boundaries; the electromagnetic momentum
  balance; a current that depends on the state (Ohm's law outside the bracket) in staggered methods.
- <a id="x6"></a>**X6. Fourier's law for heat conduction (`temperature_power` option)**
  <br>Dissipative electrodynamics: a `temperature_power` option, since with hat coefficients the heat conduction
  is c T_t = div(C_qq T grad T), not Fourier's law (which needs C_qq = kappa/T).
- <a id="x7"></a>**X7. Material interfaces off the vertex planes give first-order errors**
  <br>Maxwell: a material interface off the vertex planes gives first-order errors with an erratic constant
  (matched slab at 0.4 < x < 0.6); a cut-cell or averaged star would fix it.
- <a id="x8"></a>**X8. The damped cavity's `error_B` stops falling at 2e-9**
  <br>Maxwell: the damped cavity's `error_B` stops at 2e-9 below dt = 0.005 with internal energy
  (`maxwell-dissipative-temporal`), presumably the heating that the linear exact mode leaves out; check
  against a run without `internal_energy`.
- <a id="x9"></a>**X9. Maxwell: a choice of Hodge star in the energy, with conducting walls as an essential
  condition**
  <br>The `maxwell` Hamiltonian, its initial conditions and its potential use the diagonal star in every place, so the
  model runs only on orthogonal grids and at second order. Wanted: the `hodge_star` block that `hodge-laplacian`
  has. Stars that couple wall edges to interior ones need E from (P M P) E = P D: with E = P star D the energy is
  conserved but the order falls to one or less on a wavy grid. Constant `epsilon` and `mu` must be plain factors,
  since `high-order` stars take no `Material`. Plan: `plans/maxwell-study.md`, gaps 1, 1a, 2 and 6 (step 1).
- <a id="x10"></a>**X10. Maxwell: errors of E instead of D, and exact solutions on mapped grids**
  <br>`error_D` compares values whose meaning depends on the star. On the annulus `error_D` and `error_B` are
  reported but mean nothing: the exact solutions assume a box, and nothing refuses them there. Wanted: errors of
  the fields E and B in one norm, box modes on maps of the box to itself, and modes of the annulus. Plan:
  `plans/maxwell-study.md`, gaps 4 and 5 (steps 1 and 4).
- <a id="x11"></a>**X11. `dissipative-em`: a choice of Hodge star, weights and placement of the forces**
  <br>The metric bracket uses the diagonal star, whatever the energy uses. A non-diagonal star with the temperature
  in its weights keeps symmetry and degeneracy but lets the fields feel T; forces at quadrature points
  (M = R^T Q R) keep every property, and need the factors R and Q from DecLib++ (its `TODO.md`, section 3). Plan:
  `plans/maxwell-study.md`, section E and gap 9 (steps 6 and 7).

### Prescribed advection and Hodge Laplacian: details

- <a id="a1"></a>**A1. Archive the two old repositories**
  <br>Archiving the two repositories, once their last commits (a README that points here and the BSD 3-Clause
  license that Chris chose, plan L.17) are merged; archiving is a repository setting, so it is Chris's step.
- <a id="a3"></a>**A3. DecLib++ operators the two models wait for**
  <br>DecLib++ items the two models wait for, in DecLib++'s `TODO.md`: a WENO5 outflow closure of full order (and
  one for the cut cells of dual-hosted forms), the skew form for k >= 1 and for dual-hosted forms on open
  grids, a higher-order fiber term, `BoundaryHodgeStar` with a material, saving a material in a checkpoint,
  and a direct natural condition for dual-hosted forms.
- <a id="a4"></a>**A4. Inflow data as parameters of the graph**
  <br>`prescribed-advection`: the inflow data enter as a copy of the state with exterior values; as DecLib++
  `with_exterior_values` nodes ([DecLib++ PR 136](https://github.com/celdredsandia/DecLib/pull/136), merged)
  the data become a parameter of the graph, and strong inflow an `impose_inflow` node instead of
  `constrain()`.
- <a id="a5"></a>**A5. `transmissive` faces let nothing in; `undershoot`/`overshoot` ignore inflow data**
  <br>`prescribed-advection`: `transmissive` faces let nothing in (no zero-gradient exterior state), and
  `undershoot`/`overshoot` measure against the initial range even where inflow data bring other values.
- <a id="a6"></a>**A6. Hodge Laplacian: exact layered spectrum and self-convergence of eigenvalues**
  <br>What is left of the material coefficients: spectra with variable coefficients in the verification report (an
  analysis of eigenvalues that takes the finest run as reference; the unit tests check it), and an exact layered 1D
  spectrum as a reference. The Hodge Laplacian study needs both: `plans/hodge-laplacian-prerequisites.md`, pull
  request 8. Also open: exact spectra with constant coefficients on annuli and sheared boxes, and the model's
  statistics as scalar graph nodes.
- <a id="a7"></a>**A7. Mixed formulation in time, and a matrix-free primal solve**
  <br>`hodge-laplacian`: the mixed formulation in time (a DAE: `sigma` is algebraic), and a matrix-free primal
  solve option (HodgeLaplacianDEC's `matrix_free`).
- <a id="a8"></a>**A8. Eigen runs: targets inside the spectrum, figures of modes and spectra**
  <br>Eigen runs: a `target` that pairs the exact eigenvalues with the discrete ones nearest it (now
  `max_eigenvalue_error` is given only when the target lies below the spectrum), and `declib.post` figures of
  the modes and spectra.
- <a id="a15"></a>**A15. Prescribed advection: open boundaries and divergence-free fluxes on mapped meshes**
  <br>The model refuses inflow and transmissive faces on mapped meshes; DecLib++ runs them (`reports/advection/`). Slip walls
  work, but on an annulus the largest error of a 1-form hosted on the dual complex stays the same under refinement, in the
  cut cells at the circles (0.17 and 0.13 with 16 and 32 cells across; second order inside). The density bounds need
  fluxes that are divergence-free to round-off, as `d` of a stream function or vector potential. Plan:
  `plans/advection-prerequisites.md`, pull requests 7 and 8.
- <a id="a16"></a>**A16. Prescribed advection: an interpolated velocity leaks through slip walls**
  <br>On open boxes the normal velocity on a slip wall is exactly zero only where the transported form reads it without
  interpolation: a flux velocity with forms on the primal complex of the twisted forms (the default for densities), or a
  vector velocity with those on the other mapping. Otherwise it is interpolated from values on both sides of the wall and
  is small but not zero. With `deformation` at 32 x 32 cells a density then loses about 1e-5 of its mass per period with velocity
  order 4 and 2e-3 with order 2, and `d` of a closed 1-form grows to 0.01 in five steps at 16 x 16 cells (order 4). Remedy to
  try: exterior values of the velocity beyond slip walls that make the interpolated normal component vanish (an odd
  reflection does, but lowers the order of the velocity in the first row to two; fitting only the outermost value keeps it).

- <a id="a17"></a>**A17. Prescribed advection: Z weights amplify round-off on rough grids**
  <br>A constant density on the `rough` grid with `geometric_carrier: true` and a flux velocity is an exact solution of the scheme,
  but with `weno7-z` round-off grows to 0.1 by t = 2, with `weno5-z` more slowly and with `teno6` slower still (Courant number
  0.4; `weno5`, `mp5` and `weno5-z-bvd` stay at 1e-14). The epsilon of these weights is 1e-40, so round-off counts as a jump. With
  DecLib++'s `EpsilonScale::DomainMean`, as `weno5` has it, `weno5-z` and `teno6` are stable and `weno7-z` grows to 2e-10 by t = 4 (32 x 32
  cells). To do: a key for the scale (`weno_epsilon` works once it is `DomainMean`), what the scale costs in accuracy at flat
  points, and what is left with `weno7-z`. Runs: stage `grids_drift` of `reports/advection/code/model_runs.py`.

### Hodge Laplacian study: details

- <a id="a10"></a>**A10. Hodge Laplacian: natural wall data for the `pam` and `full` stars**
  <br>`hodge_star: {scheme: high-order}` with `variant: pam` or `full` is refused with natural data that are not zero:
  DecLib++ has no boundary star for them, which `natural_load` needs. Every other star takes them. The orders of the
  two fall to 2 and 3 next to walls anyway (`plans/hodge-laplacian-prerequisites.md`, section C.4).
- <a id="a11"></a>**A11. Hodge Laplacian: full tensor coefficients**
  <br>`coefficients` takes scalars and diagonal tensors; DecLib++'s `Material` also takes full symmetric
  tensors, which the non-diagonal stars accept. Needed for anisotropy at an angle to the grid, and for the
  check that a mapped grid with unit weights and a uniform grid with the pulled-back tensor have the same
  spectrum. Plan: `plans/hodge-laplacian-prerequisites.md`, pull request 8.
- <a id="a12"></a>**A12. Hodge Laplacian: one error norm for all stars, eigenvalue labels, cost**
  <br>`error_weighted_*` uses the inner product of the star in use, so errors of two stars are measured with
  two rulers. Wanted: a common norm (the order-6 MGD mass matrix), errors near walls and away from them,
  labels harmonic, exact or coexact for each eigenvalue, angles between eigenspaces, the whole spectrum of a
  small grid, and the cost (nonzeros, setup and solve time, iterations). Plan:
  `plans/hodge-laplacian-prerequisites.md`, pull request 6.

### Thermal shallow water study: details

- <a id="h1"></a>**H1. Statistics of both forms: momentum, circulation, potential vorticity, buoyancy variance, grid-scale
  noise**
  <br>`curl-form` reports some of them, `lie-poisson` none. Also the smallest kinetic energy of a cell, for stars that are not
  diagonal, and the share of the variance above two thirds of the largest wavenumber. Plan: sections E.4 and F.4.
- <a id="h2"></a>**H2. Test problems: steady thermal vortex, unstable thermal vortex, thin jet held by topography**
  <br>P4, P9 and P10 of the plan's section E.1. The first is an exact nonlinear solution on every mesh, the second is that
  of arXiv:2411.08064, the third tests the Hollingsworth instability at any ratio of wave speed to flow speed.
- <a id="h3"></a>**H3. Eigen runs: the fastest growing modes**
  <br>`eigen` finds the eigenvalues nearest a real target; growth rates need those with the largest real part, about a base state
  that a constant force holds steady. The full spectrum of a small dense matrix is enough ($16^2$ to $24^2$ cells). For schemes
  without an exact linearization: time steps with a rescaled perturbation. Plan: section F.3.
- <a id="h4"></a>**H4. Curl form on mapped meshes**
  <br>`curl-form` refuses every `mesh.geometry` but `rectilinear`. DecLib++ tests its TRiSK operators on a perturbed periodic map and an
  annulus sector; the bracket, `v_wall`, the limiter and the initial circulations are to be checked. Orthogonal meshes first.
  Walls with `twisted-on-primal` need a diagonal star and so an orthogonal mesh.
- <a id="h5"></a>**H5. Choice of Hodge star in the shallow water energy, and `lie-poisson` on non-orthogonal meshes**
  <br>The energy uses the diagonal star for the velocity and for the densities. `lie-poisson` therefore stops on `perturbed-line` with a DecLib++
  error instead of a configuration error, and the same is expected on `wavy`. Three points to settle on paper first: plan, section D.3.
- <a id="h6"></a>**H6. `lie-poisson`: face values that conserve the total momentum of shallow water**
  <br>Without rotation and topography the total momentum of a perturbed jet ($16^2$ cells, 20 steps of `rk4`) changes by 1.4e-5 of
  $\sum|m|$ with `centered` and 3.9e-4 with `weno5`. The pressure part is exact with arithmetic means; the rest comes from the mean of
  $hu$ against the product of the means, which the face value $\bar h\bar u$ of the momentum would remove.
  `face_means: gibbs-duhem` does this for `compressible-euler` only.

### Mapped meshes: details

- <a id="g1"></a>**G1. A uniform flow is not exactly steady**
  <br>Mapped meshes (`mesh.geometry`): a uniform flow is not exactly steady (DecLib++ evaluates the Jacobian at
  face centres; no discrete geometric conservation law). On the annulus the error converges; on the perturbed
  grid line it is proportional to the amplitude and does not fall with the cells (the piecewise bilinear map's
  Jacobian jumps across the moved plane).
- <a id="g2"></a>**G2. Strong shocks fail with `entropy-dissipation` (Quirk's duct, polar Sedov)**
  <br>Mapped meshes: `entropy-dissipation` needs `linearization: path` and reconstructed face means on strong
  shocks (Quirk's Mach 6 duct fails in the first step with the mean linearization or the Gibbs-Duhem face
  means), and polar Sedov (p0 = 1e-2) fails with either linearization ("no state on the path"); the Sedov
  blast needs p0 = 1e-2 with the viscous regularization (at 1e-5 the Gibbs-Duhem face means find no state).
- <a id="g3"></a>**G3. No dissipation at some boundary faces (2-4% artefacts in polar Noh)**
  <br>Mapped meshes: the viscous regularization has no wall term (no mirror stress), so polar Noh leaves 2-4%
  artefacts next to the slip-wall rays; the entropy-variable dissipation's wall term skips the slip-wall
  segments of mixed faces, and neither bracket dissipates on transmissive or inflow faces.
- <a id="g4"></a>**G4. Three times the cost of a rectilinear mesh; approximate volumes in the Python reader**
  <br>Mapped meshes cost about three times a rectilinear cell-stage (DecLib++'s interior products build their
  quadrature plans at every application); the face means are an assembled matrix, the Lie derivatives are not.
  Python's reader takes the volumes of 3D perturbed-line cells as the reference volumes.

### Time integration and solvers: details

- <a id="t1"></a>**T1. Newton's difference increment in the energy-conserving step suits numbers near one only**
  <br>`energy-conserving` with `solver: newton` takes PETSc's default increment, which is lost in round-off for states in SI
  units: 4 to 7 times more iterations, and none of the Galewsky jet's steps converge
  (`docs/user-guide/models.md`, "Solver iterations with scales"). `-mat_mffd_type ds` cures most of it. Make it the default
  in the solver, and give the matrix the options prefix `ec_`, which DecLib++ does not pass on (only
  the unprefixed option works).
- <a id="t2"></a>**T2. Preconditioner for `energy-conserving` with Newton**
  - `energy-conserving` with `solver: newton`: precondition the stacked stage system (it runs unpreconditioned
    GMRES), for example with the stage-diagonal blocks of a linearization.
  - An assembled frozen-bracket Jacobian would do as well (the Lie–Poisson bracket's frozen blocks are
    assembled matrices already).
- <a id="t3"></a>**T3. Implicit methods with WENO reassemble their preconditioner at every Newton iteration**
  <br>`DiagonallyImplicitRK` with WENO transport: lag the assembled Picard preconditioner across stages and steps
  (it is reassembled at every Newton iteration).
- <a id="t4"></a>**T4. Energy-conserving methods read inflow data of the step start, not of each collocation
  point**
  <br>The exterior state is that of the last right-hand side.
- <a id="t5"></a>**T5. Fully implicit Gauss–Legendre Runge–Kutta methods**
  <br>Fully implicit Gauss–Legendre Runge–Kutta methods for a `LinearizableSystem` (the collocation code of
  `energy-conserving` is the place to start: its Newton solver already solves the stacked stages as one
  DecLib++ `NonlinearProblem`).
- <a id="t6"></a>**T6. Blanes–Moan RKN splittings**
  <br>They need the second group's tendency to be linear in the first.
- <a id="t7"></a>**T7. Shadow energies at the method's order, and for nonlinear partitioned systems**
  <br>Shadow energies of the compositions that match H to the method's order (the polynomial form differs from H
  by O(dt^2); the ratio gamma/beta of its two polynomials needs a linear solve), and shadow energies of
  staggered methods on nonlinear partitioned systems (modified Hamiltonians truncated at some order).
- <a id="t9"></a>**T9. Compositions report only their last sub-step's solver statistics**
  <br>They should be summed over the step.
- <a id="t10"></a>**T10. Implicit Runge–Kutta methods refuse `maxwell` with a Hodge star whose E is a solve**
  <br>They assemble the linearization, which is dense there (`hodge_star` with a mass matrix M, or walls). Written in E
  the step (M_eps + h^2 d^T M_mu d) E = ... is sparse and has no inner solve
  (`plans/maxwell-study.md`, gap 8). `energy-conserving` works meanwhile.

### Speed and code structure: details

- <a id="p2"></a>**P2. Lie–Poisson stages assemble the frozen Jacobians every time**
  <br>Faster Lie–Poisson stages: DecLib++ assembles the frozen Jacobian matrices every stage (about 60–80 ms per
  step at 64^2 on one rank).
- <a id="p3"></a>**P3. Moving inflow re-discretizes the whole grid at every stage**
  <br>Moving inflow segments re-discretize their exterior state on the whole grid at every stage time; only the
  boundary layer is needed. On a mapped grid the quadrature makes this most of polar Noh's run time.
- <a id="p4"></a>**P4. Time steps as expression graphs**
  <br>Time steps as DecLib++ expression graphs (a stage or a whole step as one `ComposedOperator` over the model's
  tendency graph): the integrators stay whole-state vector programs for now (plan section M.8); graphs may
  open optimizations (fused stages). DecLib++'s stencil language, which this waited for, is in; its plan
  leaves time steppers out, to explore later.
- <a id="p5"></a>**P5. `dissipative-em` right-hand side is 1.4 times the hand-written one**
  <br>The `dissipative-em` graph recomputes the wedges of its weights as separate nodes: its `rhs` is about 1.4
  times the hand-written one at $8^3$ (measured under load); fusing the weight chain into one kernel (the
  stencil DSL) would remove it. Measured node by node; generated kernels are DecLib++'s default since
  2026-12-20, so measure again first.
- <a id="p6"></a>**P6. `maxwell` right-hand side is 1.25 times the hand-written one**
  <br>The `maxwell` energy's graph gradient applies both Hodge stars twice (the reverse sweep of $\tfrac12\langle
  D, \star D\rangle$ forms $\tfrac12(\star D + \star^T D)$): periodic Maxwell's `rhs` is about 1.25 times the
  hand-written one at $16^3$; a symmetric-operator rule in DecLib++'s pairing node would remove it. Measured
  node by node; generated kernels are DecLib++'s default since 2026-12-20, so measure again first.
- <a id="p7"></a>**P7. Per-fiber statistics still read vectors on the host**
  <br>The statistics' per-fiber reductions (`FormMeasures`) still read the vectors on the host (what is left of
  section M of `plans/advection-and-hodge-laplacian-models.md`, steps G1 to G7, done).
- <a id="p8"></a>**P8. The equation of state's functions run on the host only**
  <br>On a GPU build the nodes that call them are evaluated on the host. Kokkos-callable equations of state would
  remove that.

### Workflows, verification and output: details

- <a id="w1"></a>**W1. Euler tests still missing: Sedov on a Cartesian grid, Gresho, implosion, carbuncle,
  Taylor–Green, Guderley**
  <br>2D/3D problems of the test-problem survey (`plans/euler-test-problems.md`).
- <a id="w2"></a>**W2. Euler problems without a reference solution**
  <br>Exact Riemann solutions for non-convex equations of state (composite waves such as the BZT rarefaction
  shock, now a fine-grid reference). No reference yet for the double Mach reflection, the jets, the bow shock
  over a cylinder (only Billig's stand-off correlation) and Sedov's blast (the similarity solution is not
  evaluated, only its shock radius).
- <a id="w3"></a>**W3. Maxwell problems without a reference solution**
  <br>Maxwell test problems without a C++ reference: Python evaluators for the Hertzian dipole (point-dipole
  fields before the first reflection), the thermoelectric relaxation (linear Fourier solution) and the
  linearized heat conduction decay (their studies in `suite.yaml` check only conservation and balances).
- <a id="w4"></a>**W4. Convergence-rate and comparison helpers on top of `collect`**
  <br>Convergence-rate and comparison helpers on top of `collect` (`gemina_workflows.euler` reads compressible
  Euler fields with h5py; a general reader via `declib.post`).
- <a id="w5"></a>**W5. Figures of k-forms and bundles in the report**
  <br>Figures of k-forms and bundles drawn with `declib.post` in the report (the advection studies have tables and
  convergence plots only).
- <a id="w7"></a>**W7. One definition of the 1D Riemann problems**
  <br>The `riemann-1d` initial condition takes its problems from `tools/riemann/problems.toml`, so runs and
  reference data share one definition.

## Keeping this list

- Add an item as one table row, in its urgency's place, with the evidence (numbers, configurations, what was
  tried) under the same number in the details. A title says what is missing or wrong in plain words.
- When an item is done, delete its row and its details. Numbers are not reused or shifted, so a gap is fine.
- An item under **Now** is also in the first table.
