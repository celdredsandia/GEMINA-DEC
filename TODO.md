# TODO

## Framework

- [ ] Blanes–Moan RKN splittings (they need the second group's tendency to be linear in the first)
- [ ] Energy-conserving methods: an assembled frozen-bracket Jacobian (the Lie–Poisson bracket's frozen
      blocks are assembled matrices already) and a preconditioner for Newton,
      and composition coefficients chosen for the energy-conserving base
- [ ] Shadow energies of the compositions that match H to the method's order (the polynomial form
      differs from H by O(dt^2); the ratio gamma/beta of its two polynomials needs a linear solve), and
      shadow energies of staggered methods on nonlinear partitioned systems (modified Hamiltonians
      truncated at some order)
- [ ] Integrator statistics summed over a step (a composition reports its last sub-step's solver data)
- [ ] The hand-written loops left in the models (`cmake/host-loop-allowlist.txt`, checked by the
      `no-host-loops` test): the Gibbs–Duhem face quadrature of `lie-poisson` (a node with
      second-order jets of its inputs), the limiters, sensors and low-order substeps of `entropy-dissipation` and
      `viscous-regularization` (frozen and frozen-linear nodes), and `compressible-euler`'s per-cell
      equation-of-state evaluations. Chris chose (2026-12-13) to keep them until the stencil DSL
      (DecLib++ PR 99) can express them, rather than add a face-kernel API to DecLib++; the equation
      of state needs Kokkos-callable kernels first
- [ ] Exact derivatives of the frozen nodes left: the metric brackets' viscosity coefficients (the face
      viscosity of `viscous-regularization`; the scale, WENO3 weights and wall weights of
      `entropy-dissipation`), kept frozen by Chris's choice (plan
      `plans/differentiable-metric-brackets.md`, finished); the whole-flux limiters (`target:
      guermond-popov`, the convex limiter), kept frozen-linear by the same choice; and the Gibbs–Duhem
      face values with `expanding_faces` (the blend with the upwind-biased reconstructions and its
      compression switch). Every other part of Euler is exact or piecewise: with a `constant`
      viscosity and no limiter every viscous-regularization example is piecewise
      (`Graph.EulerLinearizationsAreExactUpToTheFrozenViscosity`). With the entropy viscosity the
      linearization preconditions Jacobian-free Newton–Krylov (5 or 6 iterations per `sdirk2` step on
      `lax-liu-1` at $16^2$, against 13 to 30 for `jacobian: picard`)
- [ ] Shallow water with mixing ratios: the bounded mixing ratios keep the domain-mean epsilon of the
      WENO presets fixed (approximate linearization); without them the presets' epsilon has its chain
      rule (piecewise, dense once assembled: Newton applies it matrix-free, Picard assembles the frozen
      weights). With mixing ratios Newton is Jacobian-free again, and its finite-difference products
      lose most digits on the state's values (1e12 to 1e15, SI units integrated over cells; about 20
      iterations per stage on the dry double vortex before it had the exact product, against 7 for
      `jacobian: picard`): use `jacobian: picard` there
- [ ] Prescribed advection with the WENO3 and WENO5 presets is approximate for 0- and 1-forms, vector
      fields, `velocity.density` (F/rho) and the cotangent bundle's adjoint fiber term: DecLib++ gives
      the domain-mean epsilon its chain rule only for n-forms on pencils, so the other forms keep it
      fixed (five tracer examples). `advected-density-2d` (F/rho(alpha), density order 4) has piecewise
      first derivatives and approximate second derivatives. DecLib++ work
- [ ] The `dissipative-em` graph recomputes the wedges of its weights as separate nodes:
      its `rhs` is about 1.4 times the hand-written one at $8^3$ (measured under load); fusing the
      weight chain into one kernel (the stencil DSL) would remove it
- [ ] The `maxwell` energy's graph gradient applies both Hodge stars twice (the reverse sweep of
      $\tfrac12\langle D, \star D\rangle$ forms $\tfrac12(\star D + \star^T D)$): periodic
      Maxwell's `rhs` is about 1.25 times the hand-written one at $16^3$; a symmetric-operator rule in
      DecLib++'s pairing node would remove it
- [ ] Time steps as DecLib++ expression graphs (a stage or a whole step as one `ComposedOperator`
      over the model's tendency graph): the integrators stay whole-state vector programs for now
      (plan section M.8); graphs may open optimizations (fused stages) once the stencil DSL
      (DecLib++ PR 99) has landed
- [ ] `gemina-run --print-schema` generated from the registries
- [ ] Characteristic (non-reflecting) open boundaries. Moving inflow segments re-discretize their
      exterior state on the whole grid at every stage time (only the boundary layer is needed; on a
      mapped grid the quadrature makes this most of polar Noh's run time); the
      energy-conserving integrators read the exterior state of the last right-hand side (the step
      start), not of each collocation point
- [ ] Tracers of intermediate degree
- [ ] Fully implicit Gauss–Legendre Runge–Kutta methods for a `LinearizableSystem` (the collocation
      code of `energy-conserving` is the place to start: its Newton solver already solves the
      stacked stages as one DecLib++ `NonlinearProblem`)
- [ ] `energy-conserving` with `solver: newton`: precondition the stacked stage system (it runs
      unpreconditioned GMRES), for example with the stage-diagonal blocks of a linearization
- [ ] `DiagonallyImplicitRK` with WENO transport: lag the assembled Picard preconditioner across
      stages and steps (it is reassembled at every Newton iteration)

## Models

- [ ] Born–Infeld (nonlinear) electrodynamics Hamiltonian for the `born-infeld` bracket
- [ ] Maxwell in 1D and 2D (TE and TM reductions)
- [ ] Dissipative electrodynamics: a DecLib++ wedge of straight and twisted forms for the
      polarization-relaxation force a_s ^ dH (it identifies dual faces with primal edges, which
      only the Yee layout allows); tensor (anisotropic) and spatially varying coefficients;
      port-Hamiltonian boundaries; the electromagnetic momentum balance; a current that depends on
      the state (Ohm's law outside the bracket) in staggered methods
- [ ] Dissipative electrodynamics: a split integrator that advances the Maxwell part with Yee or
      Störmer–Verlet and the metric bracket with an implicit (energy-conserving) step
- [ ] Maxwell boundary conditions beyond conducting walls (absorbing or transmissive)
- [ ] Open boundaries with `velocity-gradient` momentum advection: the boundary term's weight 1/2 on
      the momentum fiber term is a heuristic, not derived from the closed bracket
- [ ] Thermal shallow water next to slip walls converges at first order: the steady channel jet
      (`moist-w2-channel.yaml`, M1b) has `error_m` 4.3e-2 and 2.2e-2 at 64x32 and 128x64, on the
      beta plane and the f-plane alike, against second order without walls
- [ ] Thermal lake at rest: no variant is exactly balanced with WENO transport; variant a
      (s constant, h + b constant) would need scale-consistent face values S_f = s0 h_f
- [ ] A relative vorticity output field for the `lie-poisson` shallow water models (the Galewsky
      jet's main plot); `curl-form` writes one
- [ ] Maxwell test problems without a C++ reference: Python evaluators for the Hertzian dipole
      (point-dipole fields before the first reflection), the thermoelectric relaxation (linear
      Fourier solution) and the linearized heat conduction decay (their studies in `suite.yaml`
      check only conservation and balances)
- [ ] Maxwell: the damped cavity's `error_B` stops at 2e-9 below dt = 0.005 with internal energy
      (`maxwell-dissipative-temporal`), presumably the heating that the linear exact mode leaves
      out; check against a run without `internal_energy`
- [ ] Maxwell: a material interface off the vertex planes gives first-order errors with an
      erratic constant (matched slab at 0.4 < x < 0.6); a cut-cell or averaged star would fix it
- [ ] Dissipative electrodynamics: a `temperature_power` option, since with hat coefficients the
      heat conduction is c T_t = div(C_qq T grad T), not Fourier's law (which needs C_qq = kappa/T)
- [ ] Rotating 3D Lie–Poisson models (the bracket takes `coriolis: [2 Omega]` in 3D, but no 3D
      Hamiltonian uses it yet)
- [ ] Compressible Euler with strong temperature jumps: with explicit methods Toro's tests 3 and 4, the
      stationary contact and LeBlanc's tube fail in the first step (heat conducted into a cold cell
      changes its entropy density by an amount whose exponential overflows). They run with
      `energy-conserving` and `solver: sweeps`; an explicit method that runs them is open
- [ ] Compressible Euler, problems of `problems-general.toml` that fail in the first steps with the
      generated configuration, which uses `ssprk3` (a cell reaches a nonpositive temperature, reported by
      the Gibbs–Duhem face means; the 1D ones run with `energy-conserving` and `solver: sweeps`, the 2D/3D
      ones were not tried with it): the contact with density ratio 10^4, the Noh problems (ideal gas and Noble–Abel; the
      stiffened-gas one runs), the peak problem, the Mach 20 stationary shock, the Woodward–Colella blast
      waves (ideal gas and JWL) and the vacuum problem below 100 cells (all of it with `wavespeed`); in
      2D/3D the same happens to Noh's implosion at the usual p0 = 1e-6 (the studies use 1e-2), to the
      Mach 80 jet at cfl 0.3 (it runs at 0.1) and to the Mach 2000 jet at every cfl tried (0.05 to 0.3)
- [ ] `viscous-regularization` leaves the normal viscous stress out at walls. The stress divergence in the wall
      cells is then consistent only because the viscosity vanishes with the grid size; a constant physical viscosity
      needs the slip-wall mode of `FaceStrain`, as `shallow-water-viscosity` has it
- [ ] Compressible Euler: with `entropy-viscosity` the Mach 5 stationary shock leaves its place from 100
      cells on (density error 8.9 at 400 cells) and the Mach 2 error stalls at 2.3e-2; `wavespeed` converges
      at first order on both
- [ ] Compressible Euler: Shu–Osher's post-shock density wave is damped (L1 density error about 1 at 400
      cells) and the Titarev–Toro density does not converge at 20 to 400 cells; both need less dissipation
      in smooth regions
- [ ] General equations of state: Peng–Robinson and other cubic equations whose specific heat depends on
      the temperature are outside the Grüneisen family of `EquationOfState` (e = e_c(rho) + c_v T); tabulated
      (SESAME-like) equations of state; a general-EOS `simple-wave` and acoustic wave; the Gibbs–Duhem
      inversion below the van der Waals critical temperature relies on the starting density staying on its
      branch (phase transitions are not modelled)
- [ ] Reference solutions: exact Riemann solutions for non-convex equations of state (composite waves
      such as the BZT rarefaction shock, now a fine-grid reference), and 2D/3D problems of the test-problem
      survey still missing: Sedov on a Cartesian grid, Gresho, implosion, carbuncle, Taylor-Green,
      Guderley; no reference solution yet for the double Mach reflection, the jets, the bow shock over
      a cylinder (only Billig's stand-off correlation) and Sedov's blast (the similarity solution is not
      evaluated, only its shock radius)
- [ ] Compressible Euler: `toro-5` shocks sit ahead of the exact positions at every resolution (worse
      with WENO5 than centered transport), and the slow shock fails at 50 cells with WENO5
- [ ] Compressible Euler: upstream noise near slow shocks (`toro-5`, `slow-shock` run with large errors)
      and grid-scale ripples behind the waves of the 2D Lax–Liu problems; an entropy-viscosity residual
      that sees them, or higher-order transport with limiting
- [ ] Compressible Euler: WENO3 and WENO5 transport converge at second order on the smooth entropy
      wave, also with `velocity_order: 4`; find which part of the discrete Lie–Poisson bracket limits
      the order
- [ ] Compressible Euler: slow convergence on Lax's tube and the modified Sod problem (L1 orders 0.1 to
      0.4 at 100 to 400 cells, against about 0.6 on Sod); the contact and the sonic rarefaction are
      smeared more than the viscous regularization's h scaling suggests
- [ ] Compressible Euler positivity near vacuum: Lax–Liu configuration 3 in a closed box stops with a
      nonpositive temperature (the corner state expands away from both walls); a density and
      temperature limiter, or a positivity-preserving step size. The transport part now has one
      (`bound: positive`, `mixing_ratios: {s: {carrier: rho}}`); the viscous regularization's
      updates are not limited, and with it plain and limited WENO5 both fail on LeBlanc within 20
      steps (the regularization's tangent overshoot in s; see the invariant-domain branch's graph
      viscosity and energy coordinates). Also open: `lower: initial` (global sigma bounds from the
      initial state)
- [ ] Compressible Euler, `target: guermond-popov` with `convex_limiter`: a guaranteed bound of the wave
      speeds of each face's Riemann problem in place of max(|u| + c) (a strong shock moving into a quiet
      state is faster; `low_order_violations` counts the cells this costs); the boundary terms of open
      faces in the limiter's low-order update
- [ ] `energy-conserving` with `solver: sweeps`: steps that end unconverged at `max_iterations` on the
      stationary shocks (10 to 17% of the steps at 200 cells, 6 to 12% with `anderson: 3`) and, without
      `anderson`, on LeBlanc's tube (6%); on limited faces
      the flux is not of bracket form (it mixes in the low-order flux of the start of the step); with
      `low_order_substeps` the entropy bound is that of a neighbourhood as wide as the number of substeps
      (a sharper bound needs a low-order update that is not subcycled); three sweeps are unstable above a
      CFL number of about 1, and the converged iteration has not been run there; `adaptive` follows
      max(|u| + c) of the state before the step, with no reserve for speeds that grow within it and no
      step rejection; `low_order_violations` stays nonzero with `adaptive` on Titarev–Toro (about one
      cell per step) and on the blast waves, so the step size is not its cause there; LeBlanc's tube
      with `entropy-viscosity` at fixed `cfl: 0.3` has not been rerun with `adaptive`; `anderson` is
      measured in 1D only, and its depth and the three plain sweeps are not tuned; not measured in
      2D/3D; only `compressible-euler` offers the cell
      energy balance (`Hamiltonian::restore_local_energy`); no strong-stability theory for the collocation
      methods with more than one stage; with `expanding_faces` the low-order update of the step leaves
      its bounds on most 1D problems (a few cell updates each) and the converged iteration fails on the
      contact of density ratio 10^4
- [ ] Compressible Euler, `expanding_faces` of the Lie-Poisson bracket: the momentum defect is
      bounded per face (`defect_bound`) but its sum over time is only measured; the convex limiter's low-order update is not the local
      Lax-Friedrichs one on the cells of expanding faces, so its bounds are not proved there
      (`low_order_violations` counts failures); the one-sided values need DecLib++'s pencil stencil (the
      block and directional stencils take no bound or mixing ratio); no upwinding of the momentum
      face value (m_f = rho_f mean(u)); not on mapped grids
- [ ] Compressible Euler with the minbee-limited `wavespeed` coefficient: the slow shock is worse than
      with the plain coefficient (L1 density error 0.85 against 0.32 at 400 cells, growing with
      resolution) and fails at 50 to 200 cells with WENO5; with centered transport the velocity order
      of Toro test 1 drops to 0.32 from 200 to 400 cells
- [ ] Compressible Euler entropy-viscosity residuals of the specific entropy and of rho (sigma - sigma_0)^2
      see shocks only through their entropy jump (third order in the strength), so shocks are under-damped
      (Sod at 400 cells: L1 u 5.5e-2 against 1.4e-2 with the energy residual); the residual lists
      (`[energy, specific-entropy]`) take the larger and fix that on Sod (L1 rho 5.1e-3)
- [ ] Compressible Euler with the compression switch: expansions get no viscosity, so rarefactions
      ripple and the double rarefaction (Toro test 2) fails; a small floor in expansion is untried
- [ ] Compressible Euler with Jameson's switch: the lowest L1 errors of the viscosity comparison, but
      oscillations behind shocks (Sod at 100 cells: u overshoots by about 15%); a larger `switch_scale`
      or a fourth-difference term as in JST
- [ ] Compressible Euler: every low-dissipation coefficient or limiter raises the slow shock's error
      (0.25 to 0.32 with plain `wavespeed`, 0.4 to 1.8 with limiters)
- [ ] Compressible Euler with WENO5 transport and the tanh upwind switch (width 0.1): 301 of the 350
      slow-shock runs of the viscosity comparison stop with a nonpositive temperature (42 centered), all
      of them at 50 cells; only plain `wavespeed` runs it at 200 and 400 cells with its centered error.
      The upwind switch is not the cause: the sign switch and tanh widths 0.01 to 1 fail in the same runs.
      Untried: WENO3, a smaller `weno_epsilon` (default 1), WENO5 on some channels only
- [ ] Compressible Euler with the `entropy-viscosity` coefficient: oscillations at contacts and behind
      shocks on the 1D Riemann problems (Sod at 200 and 400 cells), with undershoots of the specific
      entropy; the residual does not switch the viscosity on there
- [ ] Compressible Euler inflow faces emit density disturbances of 1-2% (the wall-reflection run of
      the boundary study), from the startup and while running; a characteristic inflow condition
- [ ] Gibbs-Duhem face means with upwind or WENO transport: the identity rho_f [mu] + s_f [T] = [p]
      fixes the face values, so `face_means: gibbs-duhem` needs centered transport and all upwinding
      is in the metric brackets; open and slip-wall boundary faces keep the centered values
- [ ] `entropy-dissipation`: explicit steps need CFL about 0.1 with coefficient 1 (an implicit or
      local-time-step treatment of the bracket); WENO5 reconstructed jumps; positivity of rho and T is
      not guaranteed (Toro test 3 still fails, as it does with every metric bracket)
- [ ] Mapped meshes (`mesh.geometry`): a uniform flow is not exactly steady (DecLib++ evaluates the
      Jacobian at face centres; no discrete geometric conservation law). On the annulus the error
      converges; on the perturbed grid line it is proportional to the amplitude and does not fall with
      the cells (the piecewise bilinear map's Jacobian jumps across the moved plane)
- [ ] Mapped meshes: the viscous regularization has no wall term (no mirror stress), so polar Noh
      leaves 2-4% artefacts next to the slip-wall rays; the entropy-variable dissipation's wall term
      skips the slip-wall segments of mixed faces, and neither bracket dissipates on transmissive or
      inflow faces
- [ ] Mapped meshes: `entropy-dissipation` needs `linearization: path` and reconstructed face means on
      strong shocks (Quirk's Mach 6 duct fails in the first step with the mean linearization or the
      Gibbs-Duhem face means), and polar Sedov (p0 = 1e-2) fails with either linearization ("no state
      on the path"); the Sedov blast needs p0 = 1e-2 with the viscous regularization (at 1e-5 the
      Gibbs-Duhem face means find no state)
- [ ] Mapped meshes cost about three times a rectilinear cell-stage (DecLib++'s interior products
      build their quadrature plans at every application); the face means are an assembled matrix, the
      Lie derivatives are not. Python's reader takes the volumes of 3D perturbed-line cells as the
      reference volumes
- [ ] `entropy-viscosity` coefficient: the residual is normalized by max |q - mean q| of the cells, which
      is round-off where q is uniform (Noh's initial energy), so the coefficient there is round-off
      amplified (up to c_max h lambda) and not invariant under rotations of the grid; a floor relative
      to |mean q|
- [ ] Compressible Euler with gravity (a geopotential in the Hamiltonian), and the thermal shallow water
      model with the viscous regularization
- [ ] Faster Lie–Poisson stages: DecLib++ assembles the frozen Jacobian matrices every stage (about
      60–80 ms per step at 64^2 on one rank)
- [ ] MHD
- [ ] Curl-form (CF) bracket, thermal shallow water in 2D: `curl-form` runs with both grid mappings on
      periodic grids and with slip walls, with centred, APVM and WENO edge values and Lie transport
      and four kinetic energies (steps 1 to 4 of `plans/TODO-curl-form-thermal-shallow-water.md`). Left: open
      boundaries (step 5). The plan file is kept when the work is finished (marked finished, not
      deleted)
  - [ ] Irreversible processes for `curl-form` and `lie-poisson` (section Q of the same plan): the moist
        entropy and phase changes (step 6) and viscosity, conduction and diffusion (step 7) are done; left:
        the cross effects between them and an ideal-gas-like entropy (step 8)
  - [ ] Bounds and exact energy together for `curl-form` and `lie-poisson` shallow water (section R of the same
        plan, step 9): `energy-conserving` with `solver: sweeps` refuses these models; it needs a limiter of the
        edge values inside the step and another way to close the energy. Asks of DecLib++: the limited edge
        ratio as a node, next to `FaceBound` and `RatioBounds`
  - [ ] `shallow-water-viscosity`: no-slip walls (walls are free slip), and mapped meshes (both forms use
        the axes of the grid; `moist-diffusion` is refused there too, although its fluxes would only need the
        metric of the faces)
  - [ ] `curl-form` next to `straight-on-primal` walls is inconsistent for a depth gradient normal to
        the wall (order 1.5 to 1.8 in L2, first order at the wall in h; `tswe-walls` in the report): the
        depth of a half cell belongs a quarter cell inside. The fix belongs to DecLib++'s operators
        (its `TODO.md`)
  - [ ] `v_wall` takes the wall value of B_S from the cell beside the wall. Where the buoyancy varies
        along a wall and B_S across it this is a first-order term; an extrapolation from two cells
        would remove it (measured with 20% variation: order 1.8 in L2, so it does not dominate)
  - [ ] `vorticity.scheme: interior-product` on the Galewsky jet: with the smooth switch it takes ten times
        as long as `edge: weno5` at 128 x 96 cells (160 s against 16 s), and waves on an unperturbed jet still
        grow a hundred times larger; with the sign switch the jet breaks up at once. Next to
        `straight-on-primal` walls it needs a rule for the flux along the walls
  - [ ] Tracers and water with the TRiSK transport have centred ratios to h on the edges, also when h and S are
        upwinded (the ask of DecLib++ below); `lie` upwinds them
  - [ ] Ask of DecLib++: `assemble()` of `TriskPhi` and `TriskQ` with one argument fixed. They fall back to one
        product per column, so an implicit step of the curl form takes 2 s at 32^2 cells (2 Newton and
        15 linear iterations; the Lie–Poisson form takes 0.3 s) and grows with the square of the cells
  - [ ] Ask of DecLib++: the cross average of `PhiScheme::Hollingsworth` next to `straight-on-primal` walls. Its
        scaling with the square root of the star weights, halved at the wall, gives a uniform flow the speeds 1.21
        and 0.85 in the first two rows, so `kinetic_energy: hollingsworth` is first order along such walls
        (study `tswe-kinetic-energy`)
  - [ ] Later asks of DecLib++ (gaps 3 and 4): `vector_field_jacobian` and mixing ratios for forms on
        cut dual cells (Lie transport next to `straight-on-primal` walls); the ratio of a second
        density to the edge depth in `MassFluxRatio` (upwinded moisture on the TRiSK path)
- [ ] Curl-form compressible Euler and MHD, and curl forms in 1D and 3D (the TRiSK operators are 2D
      only)
- [ ] Left from moving AdvectionModelDEC and HodgeLaplacianDEC here as the `prescribed-advection` and
      `hodge-laplacian` models (`plans/advection-and-hodge-laplacian-models.md`, steps 0 to 10, done;
      both repositories reached parity, with the deviations listed in the plan's steps 4, 7 and 8):
  - [ ] Archiving the two repositories, once their last commits (a README that points here and the
        BSD 3-Clause license that Chris chose, plan L.17) are merged; archiving is a repository
        setting, so it is Chris's step
  - [ ] Figures of k-forms and bundles drawn with `declib.post` in the report (the advection
        studies have tables and convergence plots only)
  - [ ] DecLib++ items the two models wait for, in DecLib++'s `TODO.md`: a WENO5 outflow closure of
        full order (and one for the cut cells of dual-hosted forms), the skew form for k >= 1 and for
        dual-hosted forms on open grids, a higher-order fiber term, `BoundaryHodgeStar` with a
        material, saving a material in a checkpoint, and a direct natural condition for
        dual-hosted forms
  - [ ] `hodge-laplacian`: mapped meshes (the manufactured forms and exact spectra assume a
        rectilinear box), and the model's statistics as scalar graph nodes. Material coefficients
        are done (step 8); left there: variable-coefficient spectra in the verification report (an
        eigenvalue self-convergence analysis; the unit tests check it), a material version of
        DecLib++'s boundary Hodge stars, and an exact layered 1D spectrum as a reference
  - [ ] `hodge-laplacian`: the mixed formulation in time (a DAE: `sigma` is algebraic), and a
        matrix-free primal solve option (HodgeLaplacianDEC's `matrix_free`)
  - [ ] Eigen runs: a `target` that pairs the exact eigenvalues with the discrete ones nearest it (now
        `max_eigenvalue_error` is given only when the target lies below the spectrum), and
        `declib.post` figures of the modes and spectra
  - [ ] `prescribed-advection`: the inflow data enter as a copy of the state with exterior values;
        as DecLib++ `with_exterior_values` nodes (DecLib++ PR 136) the data become a parameter of
        the graph, and strong inflow an `impose_inflow` node instead of `constrain()`
  - [ ] `prescribed-advection`: WENO5 with `moving` inflow data onto the dual complex
        (`advection-inflow-dual-2d` in the verification report) is second order for 0- and 1-forms at
        AdvectionModelDEC's step size (64 to 128 cells). The spatial error alone is fifth order
        (0-form: 4.0e-5, 1.3e-6 at 32 and 64 cells with a step 16 times smaller); the rest is the order
        reduction of Runge-Kutta methods with time-dependent boundary data (Carpenter, Gottlieb,
        Abarbanel and Don 1995): the stages take the exact data g(t + c_i dt), SSPRK(10,4) has stage
        order 1, and the error falls like dt^2. AdvectionModelDEC does the same: with the plane wave
        sin(2 pi x) it measures 1.56e-5, 3.83e-6 (order 2.02) against GEMINA-DEC's 1.5e-5, 3.8e-6. Its
        own study measured 3.8 and 2.2 only because its `sine` is sin(2 pi (x + y)), which changes in
        time at 0.4 of the rate under the velocity (1, -0.6), so its time error is about 50 times
        smaller. Fix: stage-consistent boundary data, g_i = sum_k alpha_ik g_k + dt sum_k beta_ik
        dg/dt(t_k) (the exterior values stepped with the state, dg/dt = -L_X of the exact solution for
        `moving` data), through a System hook for dg/dt in the explicit RK and DIRK integrators
  - [ ] `prescribed-advection`: `transmissive` faces let nothing in (no zero-gradient exterior
        state), and `undershoot`/`overshoot` measure against the initial range even where inflow
        data bring other values
- [ ] Left from moving all of GEMINA-DEC onto DecLib++ expressions and solvers (section M of
      `plans/advection-and-hodge-laplacian-models.md`, steps G1 to G7, done): the statistics'
      per-fiber reductions (`FormMeasures`) still read the vectors on the host. The hand-written
      loops of the frozen nodes and time steps as graphs are under Framework
- [ ] After that plan, on its `hodge-laplacian` and `prescribed-advection` models:
  - [ ] the Hodge wave equation in first-order form (`sigma_t = delta mu`,
        `mu_t = -(d sigma + delta rho)`, `rho_t = d mu` for `mu = u_t`, `sigma = delta u`, `rho = d u`),
        a Poisson-bracket model with `H = 1/2 (|sigma|^2 + |mu|^2 + |rho|^2)`, so the staggered and
        energy-conserving integrators apply
  - [ ] advection-diffusion (`alpha_t + L_X alpha = -nu L_w alpha`), with implicit-explicit time
        stepping
  - [ ] wave-diffusion (the wave equation with a Hodge Laplacian diffusion term; the exact equation
        is to be fixed)

## Workflows

- [ ] Convergence-rate and comparison helpers on top of `collect` (`gemina_workflows.euler` reads
      compressible Euler fields with h5py; a general reader via `declib.post`)
- [ ] The `riemann-1d` initial condition takes its problems from `tools/riemann/problems.toml`, so runs
      and reference data share one definition
