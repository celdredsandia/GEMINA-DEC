# GEMINA-DEC: new moist TSWE and Maxwell test problems

Dec 8, 2026 · Chris Eldred · exported from the [Claude Doc](https://claude.ai/artifact/FABX4cWtbe6gqNPXUG4N24) on 2026-12-11

## Summary

This memo recommends 5 new moist thermal shallow water (MTSWE) initial conditions and 14 new Maxwell ones. Each comes with a setup, what it stresses, and a reference solution or source. Ten of the Maxwell problems have closed-form exact solutions. Seven are also exact for the discrete spatial operator once the discrete wavenumber is used, so only the time error remains.

- **MTSWE.** Planar analogues of Williamson case 2 (M1), Williamson case 5 (M2) and the Galewsky jet (M3), as asked. Two cheap extras: a thermal-moist lake at rest over topography for well-balancing (M4), and moist geostrophic adjustment (M5). M1 and M4 are exact steady states. The thermal balance used for M1 to M3 is closed-form for any zonal jet (formula in the next section).
- **Maxwell.** The problems cover all four combinations asked for: inviscid or dissipative, with or without a source. "Viscous" means the `dissipative-em` processes here: Ohmic and thermoelectric conduction, heat conduction, and magnetization and polarization relaxation (the last two are the second-derivative, viscosity-like terms).
- **Missing features.** The cheapest set unlocks most problems. For MTSWE: a `linear` coriolis profile (beta plane), a balanced-jet IC helper, a shared moisture initialisation, an exact-solution hook for steady ICs, and vorticity and equivalent-buoyancy diagnostics. For Maxwell: an electrostatic IC from a potential, damping keys on `cavity-mode`, half-integer `sine` wavenumbers and one more current time shape, plus Python reference evaluators. Nothing here needs a new DecLib++ operator.

Recommended first batch, which needs only small IC and config work:

1. **M1** planar moist W2 steady state, doubly periodic f-plane.
2. **M3b** moist double Galewsky jet, doubly periodic f-plane.
3. **M4** thermal-moist lake at rest.
4. **X4** current sheet in vacuum.
5. **X7** charge relaxation in a conductor.
6. **X12** uniform current in a conductor.
7. **X10** damped cavity mode.
8. **X2** Yee dispersion sweep (configs only).

M2 and M3a need the beta-plane channel (a `linear` coriolis profile and coriolis next to slip walls, which nothing has verified yet).

## What exists today

The inventory is from GEMINA-DEC main at 9c62447.

| Model | Initial conditions and configs | Exact reference | Relevant features |
| --- | --- | --- | --- |
| Moist TSWE | `double-vortex` (`double-vortex-moist.yaml`: f-plane, doubly periodic, 5000 km box, `zeta` sets the saturation deficit) | None (not gradient-wind balanced) | `moist-thermal-shallow-water` Hamiltonian (passive Qv, Qc, Qr). `three-way-physics` forcing with q\_sat = q0 H0 / (h+b) exp(20(1 - s/g)). `split` integrator. `topography` profile. `coriolis` takes a number or a scalar profile. Per-axis `periodic`, slip walls. `mixing_ratios` with `bound: positive` |
| Dry TSWE | `double-vortex`, `density-wave`, `shallow-water-gaussian` (1D/2D) | None | as above |
| Maxwell, inviscid | `plane-wave` (periodic), `cavity-mode` (PEC box), `dielectric-cavity` (Gaussian eps, sine mu) | Plane wave and cavity mode, uniform medium only | 3D only, Yee layout. `epsilon` and `mu` profiles (`constant`, `gaussian`, `cosine-bell`, `sine` with integer wavenumbers, `step`). PEC walls. Staggered and EC integrators |
| Maxwell, dissipative | `dissipative-plane-wave` | Exact damped mode (constant hat coefficients, no thermoelectric). The overdamped branch already picks the slow real root | `dissipative-em`: C\_qq, C\_qj, C\_jj, C\_HH, C\_EE, scalar constants only, `hat` or `ottinger` T-scaling. Internal energy u = c T0 exp(s/c), so u = cT |
| Maxwell, sourced | `driven-cavity` (Gaussian pulse in a PEC box) | None (budgets only) | `current` forcing: amplitude g(t) profile(x) direction, one fixed direction. Time shapes `constant`, `sine`, `gaussian-pulse`. Q\_J and W\_J accumulators. Order-4 J-derivative terms |

So moist runs have no exact or balanced reference today. Maxwell has no exact sourced solution and no dissipative test that involves charge, heat conduction or thermoelectricity.

## MTSWE: shared setup choices

Every MTSWE problem below uses the same planar geometry, the same balance formula and the same moisture initialisation. Each choice is a proposal and can be changed.

**Model as implemented.** H = ∫ |m|²/(2h) + hS/2 + Sb, with S = hs and s the buoyancy. The momentum equation is

```latex
u_t + (u\cdot\nabla)u + f\,\hat z\times u = -s\nabla h - \tfrac{h}{2}\nabla s - s\nabla b .
```

The moisture densities Qv, Qc and Qr are passive. `three-way-physics` exchanges them and heats S by β2 = gL per unit of condensed vapour.

**Planar geometry (choice).** The planar problems map the sphere's mid-latitudes onto a tangent plane at φ\_ref = 45°, with a = 6.37122e6 m and Ω = 7.292e-5 s⁻¹.

| Quantity | Value | Origin |
| --- | --- | --- |
| f0 | 2Ω sin 45° = 1.0313e-4 s⁻¹ | f at 45° |
| β (beta-plane runs) | 2Ω cos 45° / a = 1.6186e-11 m⁻¹ s⁻¹ | df/dy at 45° |
| Lx | 2πa cos 45° = 2.8306e7 m | length of the 45° circle |
| Ly, channel | πa/2 = 1.0008e7 m (equator to pole) | walls at y = 0 and Ly |
| Ly, doubly periodic | 2.0016e7 m | two channels stacked |
| Grids | 128×64 to 1024×512 (channel), 128² to 1024² (periodic) | Δx ≈ 220 km to 28 km |

On the beta plane f = f0 + β(y - y\_ref), with y\_ref = Ly/2, stays between 2.2e-5 and 1.8e-4 s⁻¹ across the channel. A beta plane cannot be doubly periodic, so the doubly periodic variants use the f-plane.

**Thermal geostrophic balance (derived here).** For a zonal flow u(y), let Φ(y) = ∫₀^y f(y') u(y') dy'. A state is steady when (h²s)' = -2hΦ'. For any depth profile h(y) the buoyancy is then s = (s0 H0² - 2∫₀^y hΦ' dy')/h². With the choice h = H0 - Φ/g this has a closed form:

```latex
h(y) = H_0 - \frac{\Phi(y)}{g}, \qquad s(y) = g\left(1 + \delta\,\frac{H_0^2}{h(y)^2}\right).
```

δ = 0 gives the dry steady state. δ > 0 makes the buoyancy higher where the fluid is thinner (a choice; δ < 0 gives the opposite sense, and other depth profiles work through the general formula). Over topography the formula balances the free surface η = h + b, and the depth is η - b. Uniform U0 on the f-plane gives Φ = f0 U0 y. On the beta plane it gives Φ = U0(f0 y + β(y² - 2y y\_ref)/2). A jet profile needs 1D quadrature of Φ, as Galewsky et al. did.

**Moisture initialisation (choice).** qv = (1 - ξ) q\_sat(h + b, s), with Qc = Qr = 0. ξ = 0 starts the air saturated and ξ = 1e-3 starts it just below, the two variants of [Hartney et al.](https://arxiv.org/html/2409.07182v2). The IC must use the forcing's q0, H0, g and L. Today those keys are duplicated between `double-vortex` and `three-way-physics`, so a shared block is proposed below.

**Discrete saturation (choice to make).** Discretizing Qv as the cell integral of h qv leaves about half the cells supersaturated by O(Δx²) when ξ = 0, and they condense in the first step. The proposed option `discrete: true` sets Qv\_i = h̄\_i (1 - ξ) q\_sat(h̄\_i + b\_i, S̄\_i/h̄\_i) from the discrete cell means, so the physics starts exactly at the requested saturation. M1 and M4 should run both ways.

**Physics parameters.** q0 = 0.007 for M1 and M2 and q0 = 0.0027 for M3, the values Hartney et al. used on the sphere. L = 10 (so β2 ≈ 98 m s⁻²), γ\_r = 1e-3, q\_precip = 1e-4, and τ equal to the physics step. H0 in q\_sat is the IC's mean depth.

**Integrator and transport.** The defaults follow `double-vortex-moist.yaml`: `split` (Lie) with RK4 sub-cycles of the brackets, then one Euler step of the physics. Transport is WENO3 or WENO5, with `mixing_ratios: {Qv, Qc, Qr: {carrier: h, bound: positive}}` so the water stays nonnegative.

**Diagnostics for every problem.** `total_water` already exists. The others are proposed:

- the equivalent-buoyancy content ∫(S - β2 Qv). The physics changes S and Qv by β2 times the same amount cell by cell, so this is conserved to round-off by physics and brackets together. It is a sharper check than total water.
- cloud and rain totals ∫Qc and ∫Qr.
- the dry energy budget, where the change of H equals the latent heating work.
- relative vorticity output (M3's main plot).
- errors against the initial state for the steady problems.

## MTSWE problems

### M1. Planar moist thermal geostrophic steady state (Williamson case 2)

A zonal flow in thermal geostrophic balance, with vapour at or just below saturation, should stay exactly steady.

- **M1a, doubly periodic f-plane (first choice).** Lx × Ly = 2.8306e7 × 2.0016e7 m, f = f0. The flow is u = U0 sin(2πy/Ly) with U0 = 20 m/s, so Φ = -(f0 U0 Ly/2π) cos(2πy/Ly), an amplitude of 6571 m²/s². H0 = 3e4/g = 3059 m (W2's Φ₀), so h runs from 2389 to 3729 m. With δ = 0.05, s/g runs from 1.034 to 1.082.
- **M1b, channel.** Periodic in x, slip walls at y = 0 and Ly = 1.0008e7 m, uniform U0 = 20 m/s, on the f-plane and on the beta plane. h falls by f0 U0 Ly/g = 2105 m across the channel, centred on H0.
- **M1c, diagonal.** M1a rotated onto a square L × L box with L = 2.8306e7 m: the flow depends on (x + y)/√2, with period L/√2 = 2.0016e7 m (the same as M1a), and runs along (1, -1)/√2.
- **Moisture.** q0 = 0.007, with ξ = 0 and ξ = 1e-3, each with `discrete` on and off. 5 days, as in Hartney et al.
- **Stresses.** Whether the collocated momentum, the Coriolis term and the diamond terms balance a sheared thermal state. Whether saturation adjustment stays off: any truncation error that lifts qv above q\_sat condenses. M1b adds Coriolis next to slip walls, which nothing has verified yet. M1c adds grid anisotropy, since M1a and M1b are aligned with the grid.
- **Reference.** Exact: the initial state at every time. Hartney et al. report second-order L2 convergence for all four of their formulations. Expect the transport order here. ∫Qc should stay at zero for ξ = 1e-3. For ξ = 0 it should vanish with resolution, and stay at round-off only with `discrete: true` if the balance is discretely exact (it is not expected to be).

### M2. Planar moist flow over an isolated mountain (Williamson case 5)

A balanced uniform westerly hits a conical mountain and sheds a Rossby wave train, with clouds forming where the flow converges and cools.

- **Setup.** Beta-plane channel (f-plane as a variant), U0 = 20 m/s, δ = 0.05. The free surface η = h + b follows the balance formula, with mean 5960 m (W5's). The depth is h = η - b.
- **Mountain.** b = b0(1 - r/R) for r < R, with b0 = 2000 m and R = πa/9 = 2.224e6 m (W5's π/9 radius). It is centred at x\_c = 0.75 Lx and y\_c = πa/6 = 3.336e6 m (W5's 30°N). The smallest depth is about 4400 m on the summit and 4630 m at the north wall.
- **Moisture.** q0 = 0.007, ξ = 0. q\_sat depends on h + b, so the mountain acts on the moisture only through the flow it drives. 15 days, as in W5.
- **Stresses.** The topographic force s∇b with variable buoyancy. Transport of moisture over a steep slope with a kink at the summit and the rim. Positivity of Qc and Qr at cloud edges. The coupling of latent heating back into the dynamics. Rossby waves reflecting off the channel walls.
- **Reference.** None exact. Self-convergence against a 1024×512 run (Richardson extrapolation of norms at day 15), and dry, thermal and moist runs side by side. Budgets: total water and the equivalent-buoyancy content to round-off, and the dry energy change equal to the latent heating work. The channel walls change the wave train against the sphere, so compare only with the planar runs. A smooth variant uses the existing `cosine-bell` topography in place of the cone.

### M3. Planar moist Galewsky jet

A balanced, barotropically unstable mid-latitude jet, nudged by a localized height bump, rolls up into vortices by day 5 to 6. Moisture condenses in the vortex cores and heats them.

- **Jet.** Galewsky's profile mapped with y = aφ, in the same shape: u = U\_max exp\[(4 + 1/(η(η - 1)))/Δ²\] for 0 < η < 1, with η = (y - y0)/(y1 - y0), zero elsewhere. U\_max = 80 m/s, y0 = πa/7 = 2.859e6 m, y1 = 5πa/14 = 7.148e6 m, Δ = 3π/14. The jet is centred at πa/4 = 5.004e6 m.
- **M3a, beta-plane channel.** One jet, as on the sphere. Φ is integrated numerically, and H0 is set so that the mean depth is 10 km (Galewsky's choice).
- **M3b, doubly periodic f-plane (first choice).** Ly = 2.0016e7 m holds an eastward jet centred at Ly/4 and its mirror image, a westward jet, centred at 3Ly/4. ∫u = 0, so Φ is periodic. The bump perturbs only the eastward jet. This needs no new geometry feature.
- **M3c, diagonal double jet.** M3b on a square box with L = 2.8306e7 m, along (x + y)/√2. This is the grid-imprinting test: an aligned jet without a bump stays zonal on a rectilinear grid by symmetry, until round-off breaks it.
- **Perturbation.** h' = ĥ exp(-(Δx/α')²) exp(-((y - y2)/β')²), with ĥ = 120 m, α' = a cos 45°/3 = 1.502e6 m, β' = a/15 = 4.247e5 m, y2 = πa/4, and Δx the periodic distance to Lx/2. Choice: s and the relative humidity are kept, so S and Qv follow the perturbed h.
- **Moisture.** q0 = 0.0027 (Hartney et al.'s jet value), ξ = 0, δ = 0.05. 6 days, with vorticity at day 6 as in Galewsky et al.
- **Stresses.** The timing of the instability is very sensitive to numerical dissipation and grid noise. Sharp cloud edges in vortex filaments test the positivity of the mixing ratios. Latent heating changes PV in the cores. M3c measures anisotropy.
- **Reference.** None exact for the perturbed jet. Run without the bump, the jet is an exact steady state, which checks balance for 6 days. Otherwise compare self-converged vorticity at day 6 (a 2048-wide run), dry against moist, and the budgets above. A related planar moist study, of a Bickley jet on the f-plane in a moist-convective model, is [Lambaerts, Lapeyre and Zeitlin (2011)](https://hal.archives-ouvertes.fr/hal-01119312).

### M4. Thermal-moist lake at rest over topography

A fluid at rest over a mountain with saturated air must stay at rest. This checks well-balancing in a few minutes of compute.

- **Setup.** Doubly periodic, the `double-vortex` box (5e6 m, f = 6.147e-5), h0 = 750 m. The mountain is a Gaussian, b = 0.2 h0 exp(-r²/w²), with w = 5e5 m. Three exact rest states:
  1. **M4a:** s = s0 constant and h + b = h0 (the constant-buoyancy lake at rest of [Kurganov, Liu and Zeitlin](https://ar5iv.labs.arxiv.org/html/1911.09277), eq. 1.6).
  2. **M4b:** b = 0, h varying (a sine of 10% amplitude) and h²s constant (their eq. 1.7).
  3. **M4c:** h = h0 constant and s = s0 exp(-2b/h0). Derived here: at rest the momentum equation needs s∇(h + b) + (h/2)∇s = 0.
- **Moisture.** qv = q\_sat, ξ = 0, with `discrete: true`. 1 day.
- **Stresses.** The discrete balance of the diamond terms T\_h⁺(S/2) + T\_S⁺(h/2 + b). M4a balances exactly if S and h get scale-consistent face values (S\_f = s0 h\_f). WENO's nonlinear weights are scale invariant only when `weno_epsilon` scales with the data. M4b and M4c leave an O(Δxᵖ) residual, unless S\_f is chosen to cancel it (for M4c, S\_f = -(h0²/2)\[s\]/\[b\]). At rest the upwind side is undefined, so the tie-breaking of the upwind, WENO and tanh switches matters.
- **Reference.** Exact: u = 0. Report max |u| and the cloud formed against Δx, for each transport scheme.

### M5. Moist geostrophic adjustment of a height anomaly

A localized bump released from rest radiates inertia-gravity waves and leaves a geostrophic vortex. Latent heating changes the vortex the bump leaves behind.

- **Setup.** Doubly periodic f-plane, f = 1e-4, H0 = 750 m, so the deformation radius is Ld = √(gH0)/f = 858 km. The box is 1e7 m. The bump is Gaussian, h' = εH0 exp(-r²/Ld²), with ε = 0.01 (linear) and ε = 0.2 (nonlinear). s is uniform, with a thermal variant that perturbs s too. Moisture is saturated (ξ = 0), q0 = 0.002.
- **Stresses.** Inertia-gravity wave dispersion and phase error, and the end state of the PV inversion. The moist runs add the response of the physics to fast waves, including the τ = Δt choice.
- **Reference.** Dry with ε = 0.01: the linearized f-plane equations solved exactly mode by mode (FFT), valid at every time to O(ε²). This is also the gravity-wave IC and shallow-water convergence study listed in `TODO.md`. Moist runs have no exact reference: compare with the dry run and self-converge. Precedent: moist-convective adjustment in Bouchut, Lambaerts, Lapeyre and Zeitlin (2009, JFM), and thermal adjustment in Kurganov, Liu and Zeitlin.

## Maxwell problems

The 14 problems fill all four quadrants with exact references. Most of them run on 4 to 16 cells across, so they are cheap enough for CI.

| ID | Problem | Quadrant | Reference | New feature needed |
| --- | --- | --- | --- | --- |
| X1 | Electrostatic equilibrium | Inviscid, source-free | Exact static; discretely exact with a potential IC | `electrostatic` IC |
| X2 | Yee dispersion and invariants sweep | Inviscid, source-free | Discrete dispersion relation, closed form | None (configs) |
| X3 | Pulse through a dielectric slab (Fresnel) | Inviscid, source-free | Exact 1D, by characteristics | Python reference |
| X4 | Current sheet in vacuum | Inviscid, sourced | Exact, retarded integral with images | 1D Gaussian profile |
| X5 | Driven cavity resonance | Inviscid, sourced | Exact forced oscillator; discretely exact | Half-integer `sine` |
| X6 | Hertzian dipole pulse | Inviscid, sourced | Point-dipole fields for r ≫ w, before reflections | Python reference |
| X7 | Charge relaxation in a conductor | Dissipative, source-free | Exact, pointwise T too; discretely exact | `electrostatic` IC |
| X8 | Overdamped (diffusive) plane wave | Dissipative, source-free | Exact mode (existing IC) | None (config) |
| X9 | Thermoelectric (Seebeck) relaxation | Dissipative, source-free | Exact to linear order | IC with `temperature` only |
| X10 | Damped cavity mode | Dissipative, source-free | Exact mode; discretely exact | Damping keys on `cavity-mode` |
| X11 | Heat conduction in an adiabatic box | Dissipative, source-free | Linearized decay, exact final state | None; `temperature_power` for Fourier |
| X12 | Uniform current in a conductor | Dissipative, sourced | Exact ODE solution, discretely exact | None (config) |
| X13 | Oscillating current sheet in a conductor (skin effect) | Dissipative, sourced | Exact periodic state | 1D Gaussian profile |
| X14 | Driven damped cavity (resonance curve) | Dissipative, sourced | Exact Lorentzian; discretely exact | Half-integer `sine` |

**Shared choices.**

- **Units.** ε = μ = 1 (so c = 1), heat capacity c\_v = 1 and T0 = 1 unless stated. Coefficients are `hat` and constant.
- **Quasi-1D problems.** Maxwell is 3D only (1D and 2D reductions are in `TODO.md`), so X3, X4, X9, X11 and X13 run on N × 4 × 4 periodic meshes. This is a choice: one cell across is untested with DMStag's stencil width.
- **Integrators.** Inviscid problems run `yee`, `stormer-verlet` (orders 2 and 4), `leapfrog-me4` and the energy-conserving method. Dissipative problems run the energy-conserving method, the only one that takes a metric bracket today. Sourced problems on the energy-conserving method use `forcings: midpoint`.
- **"Discretely exact"** means the reference is the semi-discrete solution in closed form: the continuum formula with the discrete wavenumber K\_h² = Σ (2/Δx\_a)² sin²(k\_a Δx\_a/2). This works because the face-flux discretization of a divergence-free single mode is discretely divergence-free, so it is an eigenvector of the discrete curl-curl. Those problems isolate the time error, and the continuum reference measures the spatial error.
- **Budgets on every run.** Energy (H + U + ΣW\_J), `charge_balance`, `entropy_production` ≥ 0 and ‖dB‖.

### Inviscid, source-free

**X1. Electrostatic equilibrium.** A periodic unit box holds the charge ρ = ρ0 sin(2πx) sin(2πy) sin(2πz). Then φ = ρ/(ε|k|²), E = -∇φ and B = 0, and the exact solution is static. Two discretizations, to compare:

- **Face fluxes of E (today's path).** This E is not exactly in the range of the discrete gradient, so an O(Δx²) B appears and oscillates.
- **Proposed `potential` option.** E on each edge is minus the difference of φ at its end vertices. Then dE = 0 exactly and B stays at round-off forever.

It stresses IC consistency, the gradient null space and `charge_drift`. A PEC variant uses sine modes with φ = 0 on the walls, which exercises the walls' surface charge.

**X2. Yee dispersion and invariants sweep.** `plane-wave` along (n,0,0), (n,n,0) and (n,n,n) with n = 1 to 8, on 16³ to 64³ cells. It also runs a stretched box (Δx ≠ Δy ≠ Δz) and every inviscid integrator at CFL 0.1 to 0.57. For Yee the measured phase after N steps must match

```latex
\frac{\sin^2(\omega\Delta t/2)}{(c\Delta t)^2} = \sum_a \frac{\sin^2(k_a\Delta x_a/2)}{\Delta x_a^2}
```

to round-off. The implicit midpoint (one-stage energy-conserving) method gives tan(ωΔt/2) = K\_h cΔt/2. `leapfrog-me4` and the order-4 compositions have closed forms from their stability polynomials. A second variant starts random fields in a PEC box (B built as dA so that dB = 0) and runs 10⁵ steps, checking energy (or the shadow energy), ‖dB‖ and charge drift. It stresses every star, sign and CFL limit, and the anisotropy of the error. It needs configs and a Python formula, nothing more.

**X3. Pulse through a dielectric slab (Fresnel).** A periodic box of Lx = 4 on N × 4 × 4 cells, with ε = 4 for 1.5 < x < 2.5 (the existing `step` profile) and ε = 1 elsewhere. The right-moving pulse is E\_z = exp(-((x - 0.75)/0.1)²) with H\_y = -E\_z. The E coefficients at the first face are R = -1/3 and T = 2/3. The exact 1D solution is a finite sum of reflected and transmitted copies, generated by a characteristic tracer in Python (exact for piecewise-constant media, including the periodic images). Choice: the interfaces sit on primal face planes. Tangential E on edges that lie in the interface plane needs ε averaged over the dual face for second order. A point sample of a `step` profile at the interface gives first order, so check how the material star samples profiles. It stresses the material star at a jump, the order at interfaces, and energy conservation in inhomogeneous media.

### Inviscid, with a source

**X4. Current sheet in vacuum.** The quasi-1D box of X3 with ε = 1 carries J = g(t) P(x) ẑ, with P a Gaussian in x only (width 0.05) and g either `gaussian-pulse` (centre 0.3, width 0.1) or a smoothly ramped sine. div J = 0, so no charge appears. With η = √(μ/ε), the exact solution, summed over periodic images, is

```latex
E_z(x,t) = -\frac{\eta}{2}\int P(x')\,g\!\left(t-\frac{|x-x'|}{c}\right)dx', \qquad H_y(x,t) = \frac{1}{2}\int \operatorname{sign}(x-x')\,P(x')\,g\!\left(t-\frac{|x-x'|}{c}\right)dx'.
```

It stresses the half-step placement of J in Yee, and it measures the order of the order-4 J-derivative terms against an exact solution (the 4.0 so far came from self-convergence). It also checks `forcings: midpoint` and W\_J.

**X5. Driven cavity resonance.** A PEC unit cube driven by J = J0 sin(ω\_d t) sin(πx) sin(πy) ẑ, the shape of the (1,1,0) mode's E\_z. This needs half-integer `sine` wavenumbers. div J = 0. The mode amplitude obeys ä + ω0²a = -(J0ω\_d/ε) cos(ω\_d t). Its solution from rest is a = -(J0ω\_d/ε)(cos ω\_d t - cos ω0 t)/(ω0² - ω\_d²), and a = -(J0/2ε) t sin(ω0 t) at resonance. The sampled mode is a discrete eigenvector, and J's face fluxes are proportional to it, so the semi-discrete solution is the same oscillator with ω\_h. Driving at the continuum ω0 then beats with period 2π/|ω0 - ω\_h|, a direct reading of the dispersion error. It stresses the secular growth, the phase error of forced steps, and J on wall edges.

**X6. Hertzian dipole pulse.** A PEC box \[-1, 1\]³ on 64³ to 128³ cells carries J = g(t) exp(-r²/w²) ẑ, with w = 0.05 and g = `gaussian-pulse`. div J ≠ 0, so the pulse leaves a static dipole p(t) = π^{3/2} w³ ∫g dt ẑ. The reference is the time-domain point-dipole field (static, induction and radiation terms at retarded time, Jackson ch. 9). It holds for r ≫ w and before the first wall reflection: on the shell 0.3 < r < 0.7, up to t ≈ 2 - r. It stresses 3D radiation and its isotropy on the grid, `charge_balance` with a non-solenoidal current, and the static field left behind. A Ricker (derivative of a Gaussian) time shape would leave no net charge, and is proposed as an option.

### Dissipative, source-free

**X7. Charge relaxation in a conductor.** X1's state with conductivity C\_jj = σ = 10, so τ = ε/σ = 0.1. The exact solution is E = E0(x) e^{-t/τ} with B = 0, and the free charge decays at the same rate. With C\_qq = 0 and u = cT, each point heats as cΔT = (ε|E0|²/2)(1 - e^{-2t/τ}). With the `potential` IC and uniform coefficients, every edge obeys E' = -(σ/ε)E exactly, because the Ohmic term C\_jj ⋆E uses the same diagonal star as D = ε⋆E. So only the time error remains, and the total heat equals the initial electric energy times (1 - e^{-2t/τ}). The temperature at each vertex has a discrete closed form (half of each adjacent edge's Joule heat) and differs from the continuum by O(Δx²). A stiff variant with σ = 1e4 checks that the energy-conserving method stays stable far beyond explicit limits (σΔt/ε ≈ 2). It stresses Ohmic charge transport (`charge_balance` should follow the exact decay) and pointwise Joule heating.

**X8. Overdamped (diffusive) plane wave.** `dissipative-plane-wave` with `wavenumbers: [1, 0, 0]` and `conductivity: 50`. The two roots are then real, and the IC already picks the slow one, magnetic diffusion with λ ≈ -|k|²/(μσ). A second variant uses C\_EE alone in its overdamped range. The reference is exact, and discretely exact with K\_h. It stresses the quasi-static (eddy-current) limit, stiffness and Newton iteration counts. It needs only a config.

**X9. Thermoelectric (Seebeck) relaxation.** A periodic quasi-1D box starts with no fields and T = T0(1 + θ sin(2πx/L)), with θ = 1e-3 (linear) and θ = 0.1 (nonlinear). Coefficients: C\_jj = 1, C\_qq = 1e-2 and C\_qj = 0.05, plus the boundary case C\_qj² = C\_qq C\_jj. The current is longitudinal, curl E = 0 and B stays zero. To linear order:

```latex
\varepsilon\,\dot E = -C_{jj}E - C_{qj}\,\partial_x T, \qquad c\,\dot T = T_0\left(C_{qq}\,\partial_{xx}T + C_{qj}\,\partial_x E\right).
```

This is a 2×2 linear system per Fourier mode, solved exactly. On times much longer than ε/C\_jj, E settles to the Seebeck field -(C\_qj/C\_jj)∂xT, and T decays with the reduced conductivity C\_qq - C\_qj²/C\_jj. The nonlinear run checks entropy production ≥ 0 and the energy budget. It stresses the Onsager cross coupling, the edge weight matrix at the edge of positive semidefiniteness, and charge moved by a thermoelectric current. No test covers this today: the plane-wave exact mode is invalid with thermoelectric coupling and nonuniform T.

**X10. Damped cavity mode.** `cavity-mode` with C\_jj, C\_HH and C\_EE in a PEC box. The decay rate is the plane wave's λ with |k|² = Σ(πm\_a/L\_a)². For a cavity mode, tangential E and E\* already vanish on the walls, where the bracket gives zero weight, so the mode stays exact (discretely exact with K\_h). The temperature has no closed form, but the total heat equals the energy lost. It stresses the wall treatment of the metric bracket and the adiabatic walls. It needs the damping keys of `plane-wave` copied onto `cavity-mode`.

**X11. Heat conduction in an adiabatic box.** No fields, C\_qq only. With `hat` coefficients the code solves c T\_t = div(C\_qq T∇T) = (C\_qq/2)∇²(T²), a porous-medium-type equation. Fourier's law would need C\_qq = κ/T, which no coefficient option gives, so a `temperature_power` option is proposed. Two checks:

- **Linearized decay.** T = T0(1 + θ sin(2πx/L)) with θ = 1e-3 decays at the rate C\_qq T0 k²/c, to O(θ).
- **Exact end state.** In a PEC box with any initial T(x), the walls are adiabatic and u = cT is linear in T. So the final state is the uniform mean of T(x), and the entropy gain is c∫ln(T∞/T(x)) dV, exactly.

It stresses the entropy channel on its own, adiabatic walls and the entropy production.

### Dissipative, with a source

**X12. Uniform current in a conductor.** A periodic box on 4³ cells, C\_jj = σ, J = J0 ẑ with a `constant` time shape, starting with no fields. With τ = ε/σ:

```latex
E_z = -\frac{J_0}{\sigma}\left(1-e^{-t/\tau}\right), \qquad T = T_0 + \frac{J_0^2}{\sigma c}\left[t - 2\tau\left(1-e^{-t/\tau}\right) + \frac{\tau}{2}\left(1-e^{-2t/\tau}\right)\right].
```

The state is uniform, so space is exact and only the time error remains. A `sine` variant reaches the AC state E = -J0 Re\[e^{iωt}/(σ + iωε)\]. It stresses forcing plus metric bracket in the energy-conserving method, the budget H + U + ΣW\_J = const, and the time order of forced dissipative steps.

**X13. Oscillating current sheet in a conductor (skin effect).** X4's box with C\_jj = σ and J = J0 sin(ωt) P(x) ẑ, with ω = 8π and σ = 8, so the skin depth √(2/(μσω)) is about 0.1. Writing E = Re\[Ê e^{iωt}\], the periodic state solves Ê'' - κ²Ê = iωμĴ, with κ² = iωμ(σ + iωε). The periodic Green's function gives it in closed form:

```latex
\hat E(x) = i\omega\mu\int G(x-x')\,\hat J(x')\,dx', \qquad G(x) = -\frac{\cosh\big(\kappa(L/2-|x|)\big)}{2\kappa\,\sinh(\kappa L/2)}.
```

Compare after the transient (about 10τ): amplitude, phase, the mean power balance ⟨-J·E⟩ = ⟨σE²⟩, and the local heating rate σ|Ê|²/2. It stresses the resolution of the skin depth (8 or more cells per depth), phase error in a lossy medium, and long forced runs.

**X14. Driven damped cavity (resonance curve).** X5 with C\_jj (and separately C\_HH or C\_EE). The mode obeys ä + γȧ + ω0²a = -(J0ω\_d/ε) cos(ω\_d t), with γ = σ/ε for Ohmic loss. The steady amplitude is (J0ω\_d/ε)/√((ω0² - ω\_d²)² + γ²ω\_d²). Sweeping ω\_d traces the resonance curve, with Q = ω0/γ, and the mean W\_J rate must equal the Joule heating. The reference is discretely exact with ω\_h, so the measured peak position reads the dispersion error directly. It stresses long-time forced steady states and the interplay of dissipation and dispersion.

## Missing features

Every gap is in GEMINA-DEC or in its Python workflows, and none needs a new DecLib++ operator. They are sorted by how many problems each one unlocks.

| Feature | Where | Unlocks | Size |
| --- | --- | --- | --- |
| Python reference evaluators (balanced profiles, image sums, dipole fields, Fresnel tracer, oscillator and Fourier-mode solutions) | `gemina_workflows`, like `riemann` | M1, M4, M5, X1–X14 | Medium |
| Thermal-geostrophic zonal-flow IC: uniform, sine, Galewsky and double jet, diagonal option, numerical Φ, δ, Galewsky bump | `shallow_water_fields.cpp` | M1, M2, M3 | Medium |
| Shared moisture initialisation (ξ, `discrete`), reading q0, H0, g and L from the `three-way-physics` block | IC plus forcing | M1–M5 | Small |
| Exact-solution hook for steady ICs (errors against the initial state) | `ShallowWaterFields` | M1, M3 (no bump), M4 | Small |
| `electrostatic` IC with a `potential` option (E = -dφ on edges) | `maxwell_fields.cpp` | X1, X7 | Small |
| `linear` scalar profile (or a `beta_plane` key on `coriolis`) | `scalar_fields.cpp` | M1b, M2, M3a | Small |
| Coriolis next to slip walls: verify the channel (M1b is that test) | `lie-poisson` | M1b, M2, M3a | Small if it passes |
| Equivalent-buoyancy content ∫(S - β2Qv), ∫Qc and ∫Qr statistics | `three-way-physics` | M1–M5 | Small |
| Relative vorticity in the field output | shallow water output | M3 | Small |
| Damping keys on `cavity-mode` | `maxwell_fields.cpp` | X10, X14 | Small |
| Half-integer `sine` wavenumbers (or a `cavity` shape) | `scalar_fields.cpp` | X5, X14 | Small |
| Per-axis widths for `gaussian` (a 1D profile) | `scalar_fields.cpp` | X4, X13 | Small |
| `cone` topography shape | `scalar_fields.cpp` | M2 (the smooth `cosine-bell` variant needs nothing) | Small |
| Maxwell IC with a `temperature` and no fields | `maxwell_fields.cpp` | X9, X11 | Small |
| Ricker and ramped-sine time shapes for `current` | `current.cpp` | X4, X6 (optional) | Small |
| `temperature_power` coefficient law (C/T^p), so that Fourier conduction (p = 1) is available | `dissipative-em` | X11 (the Fourier variant) | Small |
| Check of how the material star samples a `step` profile at an interface | `maxwell` and DecLib++ material stars | X3 | Investigation |
| Spatially varying `dissipative-em` coefficients (already in `TODO.md`) | `dissipative-em` | A lossy slab variant of X3, not required | Medium |
| 1D and 2D Maxwell (already in `TODO.md`) | model | Cheaper X3, X4, X9, X11, X13 (they run quasi-1D in 3D now) | Medium |
| Absorbing Maxwell boundaries (already in `TODO.md`) | model | Longer X6 runs | Large |

## Proposed implementation order

Three pull requests, each with configs, user-guide sections, Python references and verification-report entries:

1. **Maxwell exact suite.** X1, X2, X4, X7, X8, X10, X12 first: the `electrostatic` IC, `cavity-mode` damping, the 1D Gaussian, and the references. Then X3, X5, X6, X9, X11, X13, X14.
2. **MTSWE periodic suite.** The zonal-flow IC, moisture initialisation, steady exact hook and diagnostics, with M1a, M1c, M3b, M3c, M4 and M5.
3. **Beta-plane channel.** The `linear` profile and channel verification, with M1b, M2 and M3a.

The convergence sweeps (M2 and M3 up to 1024 cells wide) are long runs, so they go to GitHub CI as the project's workflow note says.

## Sources

- [Hartney et al., Exploring forms of the moist shallow water equations using a new compatible finite element discretisation (arXiv 2409.07182)](https://arxiv.org/html/2409.07182v2): moist thermal W2, W5 and Galewsky on the sphere, q\_sat form, q0 values, ξ variants.
- [Zerroukat and Allen (2015), A moist Boussinesq shallow water equations set for testing atmospheric models, JCP 290](https://www.osti.gov/scitech/biblio/22465627): origin of the three-state physics and the moist test set.
- [Galewsky, Scott and Polvani (2004), Tellus 56A](https://eps.unm.edu/people/faculty/profile/docs/j.1600-0870.2004.00071.x.pdf): the jet, its balance and perturbation.
- Williamson et al. (1992), JCP 102: cases 2 and 5.
- [Kurganov, Liu and Zeitlin, A well-balanced central-upwind scheme for the thermal rotating shallow water equations (arXiv 1911.09277)](https://ar5iv.labs.arxiv.org/html/1911.09277): thermal lake-at-rest families used in M4.
- [Lambaerts, Lapeyre and Zeitlin (2011), Moist versus dry barotropic instability in a shallow-water model of the atmosphere with moist convection, JAS](https://hal.archives-ouvertes.fr/hal-01119312): planar moist jet instability.
- Bouchut, Lambaerts, Lapeyre and Zeitlin (2009), Phys. Fluids 21: moist-convective geostrophic adjustment.
- Jackson, Classical Electrodynamics, 3rd ed., ch. 9: time-domain dipole fields (X6).
- Taflove and Hagness, Computational Electrodynamics, 3rd ed., ch. 4: Yee numerical dispersion (X2).
- Chris's notes on dissipative electromagnetics and `dissipative_em.hpp`: the bracket, coefficients and walls used in X7 to X14.

The inventory was read from GEMINA-DEC main at 9c62447. The formulas marked "derived here" (the thermal balance, M4c, X9's linear system, X11's end state, X12) were checked by hand, not yet in code.
