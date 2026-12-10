# TODO

## Framework

- [ ] Adjoints, tangent linear models and Hessian-vector products of a whole run (discrete, following
      PETSc TSAdjoint), on DecLib++'s differentiable operators: planned in `TODO-adjoints.md`, whose
      section K holds the open questions. PDE-constrained optimization follows it and is not planned yet
- [ ] Blanes–Moan RKN splittings (they need the second group's tendency to be linear in the first)
- [ ] Energy-conserving methods: an assembled frozen-bracket Jacobian (the Lie–Poisson bracket's frozen
      blocks are assembled matrices already) and a preconditioner for Newton,
      and composition coefficients chosen for the energy-conserving base
- [ ] Shadow energies of the compositions that match H to the method's order (the polynomial form
      differs from H by O(dt^2); the ratio gamma/beta of its two polynomials needs a linear solve), and
      shadow energies of staggered methods on nonlinear partitioned systems (modified Hamiltonians
      truncated at some order)
- [ ] Integrator statistics summed over a step (a composition reports its last sub-step's solver data)
- [ ] `gemina-run --print-schema` generated from the registries
- [ ] Time-dependent inflow data (inflow ghosts are the initial condition, fixed in time), and
      characteristic (non-reflecting) open boundaries
- [ ] Tracers of intermediate degree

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
- [ ] A relative vorticity diagnostic or output field for the shallow water models (the Galewsky
      jet's main plot)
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
- [ ] Compressible Euler with strong temperature jumps: Toro's tests 3 and 4, the stationary contact and
      LeBlanc's tube fail in the first step (heat conducted into a cold cell changes its entropy density
      by an amount whose exponential overflows); options are an implicit or IMEX treatment of the entropy
      channel, or limiting the entropy update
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
- [ ] Compressible Euler mass channel does not conserve momentum: it updates m by u_i (dY)_i, leaving
      sum_f [u]_f Y_f, an O(1) momentum defect at shocks in the vanishing-viscosity limit (1.3% of the
      total momentum on a periodic shock tube); use the momentum-invariant force
      [a_rho] + mean(u).[a_m] - mean(a_s)/mean(T) [mu] (docs/theory/weak-solutions.md)
- [ ] Compressible Euler momentum is not locally conservative: the diamond terms leave a discrete
      Gibbs-Duhem defect (cubic in the face jumps for centered transport, quadratic for upwind), so
      Lax-Wendroff fails at fixed shock width; face means with rho_f [mu] + s_f [T] = [p] and
      m_f = rho_f mean(u) would make it exact (docs/theory/weak-solutions.md)
- [ ] Compressible Euler with gravity (a geopotential in the Hamiltonian), and the thermal shallow water
      model with the viscous regularization
- [ ] Faster Lie–Poisson stages: DecLib++ assembles the frozen Jacobian matrices every stage (about
      60–80 ms per step at 64^2 on one rank)
- [ ] MHD
- [ ] Curl-form (CF) versions, once DecLib++ provides the PV and KE wedge products

## Workflows

- [ ] Convergence-rate and comparison helpers on top of `collect` (`gemina_workflows.euler` reads
      compressible Euler fields with h5py; a general reader via `declib.post`)
- [ ] The `riemann-1d` initial condition takes its problems from `tools/riemann/problems.toml`, so runs
      and reference data share one definition
