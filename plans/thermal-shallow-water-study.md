# Plan: a detailed study of thermal shallow water, curl form and Lie–Poisson

2026-12-23. A plan, not documentation. The to-do items of section C.1 are written and all five stages are done (sections M to R). The optional items follow in the sections after these. First read against GEMINA-DEC `da75903` and
DecLib++ `ee7c734`; sections C, H and K were revised on 2026-12-26 against `ada9a4d` and `6c964a9`, and section C.1 is new. "Measured" marks numbers obtained for this plan, with the programs listed in section L;
other numbers are cited.

Chris asked for a comparison, for both the curl form (CF) and the Lie–Poisson form (LP), of reconstructions and
limiters for the transport, of Hodge stars with their kinetic and potential energies, and of explicit SSP and
energy-conserving SSP time integrators, on rectilinear and mapped grids, with and without boundaries. The measures are
accuracy, efficiency, stability (above all the Hollingsworth instability) and the properties each scheme keeps.

## A. Summary

- **Five questions** decide what is run (section B). The result is a recommended configuration per form and use, a table of
  which scheme keeps which property, and new defaults where the evidence supports them. A TeX report and Beamer
  slides present the scheme and the results (section H.1).
- **A full factorial is out of reach** (tens of thousands of combinations), so the study has five stages: exact
  properties, linear stability, screening one factor at a time, finalists on every grid and boundary, and cost
  (section G). About 3,350 runs and spectra, an estimated 25 to 35 core hours without kernel compilation.
- **Hollingsworth needs harder tests than the documentation has.** The user guide says that the curl form does not have the
  instability. That is right for a uniform flow on a uniform grid. Measured here, it fails for a sheared jet in thin layers and,
  weakly, for a flow oblique to a stretched grid (section F). The literature reports the depth-weighted TRiSK
  scheme unstable on spherical grids.
- **A large part of the comparison cannot run today.** CF refuses every mapped grid. LP runs on the annulus but on no non-orthogonal
  grid. The Hodge stars are fixed to the diagonal one. Section C lists what is missing, section C.1 the to-do items to finish
  first and section H the pull requests.
- **Steps 1 to 3 need nothing from DecLib++ beyond its open pull request 236** and already answer the property, stability and transport questions on
  uniform grids. Mapped grids and stars follow.

## B. Questions and what is expected

Each expectation is there to be refuted. A result against it is a finding.

1. **Transport.** Which reconstruction and limiter for $h$, $S$, tracers, $q$ (CF) and $m$ (LP)?
   *Expected:* on smooth flows everything above first order is limited to second order by the rest of the scheme, so WENO7 or
   TENO buys smaller errors only at fronts. Dissipation of $q$ matters more to CF than that of $h$ and $S$.
2. **Hodge stars and energies.** What do higher-order stars and the four kinetic energies buy?
   *Expected:* order 4 stars make linear gravity waves fourth order and reduce their dispersion error. The full equations stay
   second order, because $R$, $W$ and $\Phi$ (CF) and the face velocities (LP) are.
   The gain is then a constant, against a wider stencil or a solve per evaluation.
3. **Time stepping.** When is an energy-conserving step with bounds worth more than an explicit SSP step?
   *Expected:* the energy error of SSPRK3 is far below the spatial error in short runs. The energy-conserving step
   pays off in long runs, through its bounds, or where its larger steps make up for its cost.
4. **Stability.** Which combinations grow noise at the grid scale, at which depth and on which grid?
   *Expected:* CF grows where the grid or flow is not uniform and $c/U$ is small. LP has no such cancellation to lose, but its gradients span two cells,
   so its weak point is the undamped odd–even mode.
5. **Properties.** Which hold to round-off, on which grid and next to which boundary? Section E lists the expected table.

**CF against LP** runs through all five: every table has both, at equal cells and at equal cost.

## C. What works today and what is missing

Probed with `gemina-run --validate` on 2026-12-24; the runs marked "runs" also took five steps. Rows on the new grids, reconstructions and SSPRK were
read from the code on 2026-12-26 and not run.

| | CF | LP |
|---|---|---|
| Uniform periodic, channel, box | yes, both mappings | yes; walls on `twisted-on-primal` only, first order |
| Open faces | yes, not with `lie` or `step_limiter` | yes, not with `step_limiter` |
| Annulus (orthogonal) | **refused** | runs, also open, with `step_limiter` or with mixing ratios |
| Perturbed grid line (not orthogonal) | **refused** | **fails**: the Hamiltonian's diagonal star needs an orthogonal grid |
| Stretched, orthogonal | **refused** (as every mapped grid) | not run yet |
| `wavy`, `sheared`, `rough` (not orthogonal) | **refused** | **fails** for the same reason |
| Reconstructions | TRiSK: centred, upwind, WENO3, WENO5; with `lie` all of LP's | centred 2, 4, 6, upwind, WENO3, WENO5, WENO5-Z, WENO7-Z, BVD, TENO6, MP5, PPM, slope limiters |
| Limiters with explicit methods | `bound`, `mixing_ratios`, with `transport.scheme: lie` | `bound`, `mixing_ratios` |
| Limiters with `energy-conserving` | `step_limiter` | `step_limiter` |
| `step_limiter` with SSPRK | yes, since PR 112 | yes, since PR 112 |
| Kinetic energies | four | one, cell by cell |
| Hodge stars | **diagonal only, no key** | **diagonal only, no key** |
| `velocity_order: 4` | with `lie` | periodic only, with `adjoint-fiber` |

Gaps, with where they belong:

| | Gap | Where |
|---|---|---|
| 1 | LP reports no vorticity, potential vorticity, circulation or total momentum (S7 in `TODO.md`); neither form reports noise at the grid scale | GEMINA |
| 2 | `eigen` runs find the eigenvalues nearest a real target; growth rates need those with the largest real part | GEMINA |
| 3 | **Closed** by the advection study: keys for DecLib++'s reconstructions and `geometric_carrier` | |
| 4 | **Closed** by the Hodge Laplacian study: grids `stretched`, `wavy`, `sheared`, `rough` | |
| 5 | CF on mapped grids. DecLib++ tests its TRiSK operators on a perturbed periodic map and an annulus sector; the bracket, `v_wall`, the limiter and the initial circulations are to be checked | GEMINA |
| 6 | A choice of star in the Hamiltonian, for the velocity and for the densities | GEMINA |
| 7 | Walls on `twisted-on-primal` need a diagonal star, and so an orthogonal grid | DecLib++ (kept as a limit) |
| 8 | TRiSK's own WENO works in index space and has no variants; for them CF uses `transport.scheme: lie` | DecLib++ (kept as a limit) |
| 9 | `hollingsworth` with a star other than the diagonal one, or with $\beta = 1/4$ on non-uniform grids, is not derived | DecLib++ (measured first) |

### C.1 To-do items to finish before the study

From `TODO.md` here and in DecLib++, read on 2026-12-26. Numbers such as S22 are those of `TODO.md` here.

**Needed: results would be missing or misleading without them**

| Item | Why | Before |
|---|---|---|
| S22: LP's upwind depth in the pressure force jumps where the cross-flow is zero | P2, P8 and P10 are jets along the grid, exactly this case. The error would be read as one of the reconstruction or the integrator | step 1 |
| S7: vorticity output for LP | half of the property table and of the noise measures compare vorticity | step 1 |
| S4: LP converges at first order next to slip walls | the wall error would hide every other difference between CF and LP on G4 and G5 | step 7 |
| DecLib++ pull request 236 (the TRiSK operators and transport run generated kernels; exact WENO derivatives) | changes the cost of CF, and gives exact linearizations for the growth rates | step 2 |
| DecLib++ section 6, "the reconstructions in `TriskQ` and `MassFluxRatio`" | CF's WENO works in index space, so on G2 to G4 it would be compared at a disadvantage with LP's | step 4 |

**Worth finishing: there is a way around them**

| Item | Way around |
|---|---|
| T1: Newton's difference increment | set `-mat_mffd_type ds`, or use `scales`; only the `newton` reference needs it |
| DecLib++ pull request 238 (bounds of the TRiSK edge values) | limit CF with `step_limiter` or `lie` |
| DecLib++ section 2, "transport on mapped grids without a generated kernel" | keep walls on mapped grids out of stage 5, where the cost would be that of the missing kernel |
| DecLib++ section 9, "more eigenproblems" (add: eigenvalues with the largest real part) | the full spectrum of a small dense matrix |
| S18: open faces with `lie` (CF) and with `step_limiter` (LP; done for CF) | G7 without limiters for LP |

**Added to `TODO.md` for the study, as H1 to H6**

| Work | Gap | Step |
|---|---|---|
| H1: Momentum, circulation, potential vorticity, buoyancy variance and grid-scale noise as statistics of both forms (done; the circulation of each wall in CF only, of LP the total) | 1 | 1 |
| H2: Test problems P4, P9 and P10 (done) | | 1 |
| H3: Growth rates in `eigen` runs | 2 | 2 |
| H4: CF on orthogonal mapped grids (done: `stretched` and `annulus`; the others need H5) | 5 | 4 |
| H5: Choice of Hodge star in the shallow water energy; it also lets LP run on non-orthogonal grids | 6 | 5 |
| H6: Momentum-conserving face values of LP | | 6 |

**Answered by the study itself, so not to be done first:** DecLib++'s "stability of the cross weight 1/4 off uniform periodic grids" and G1 (how far a uniform
flow is from steady on mapped grids).

**Known defects that stay, reported as such:** S9, S10, S11, S12, S16, S19 and S21, G4, DecLib++'s APVM on non-orthogonal maps and its TRiSK wall closure with a star that is not
diagonal. S15 (slow implicit steps) does not matter, because the study uses no implicit Runge–Kutta method.

## D. What is compared

One **baseline** per form. Each factor is varied alone from it; the pairs that are expected to interact are crossed (last table).
`*` marks what needs a gap closed.

- **CF baseline:** `twisted-on-primal`, `depth`, `buoyancy` and `vorticity.edge: weno5` with smooth weights,
  `combinatorial`, diagonal stars, SSPRK3.
- **LP baseline:** `weno5` for all variables, `adjoint-fiber`, `velocity_order: 2`, diagonal stars, SSPRK3.

### D.1 Transport

| Factor | CF | LP |
|---|---|---|
| Centred | `ratio-of-means`, `mean-of-ratios`; orders 4, 6 with `lie` | orders 2, 4, 6 |
| Upwind-biased | `upwind`, `weno3`, `weno5`; `lie` with `weno5`, WENO5-Z, WENO7-Z, TENO6, MP5 | `upwind`, `weno3`, `weno5`, WENO5-Z, WENO7-Z, TENO6, MP5 |
| TVD | `lie` with MC and Koren | MC, Koren |
| Vorticity or momentum | `centered`, `apvm`, `weno3`, `weno5` (`smooth`; `sign` as a known failure) | $m$ centred with $h, S$ upwinded, and the reverse; `velocity-gradient` |
| Velocity order | 2, 4 | 2, 4 |

The advection study ranks them on its own problems. Its finalists (WENO7-Z, TENO6, MP5, WENO5-Z with and without BVD) are used here, without repeating its
comparison.

CF carries the Coriolis part and the relative vorticity separately (Chris, 2026-12-25). `vorticity.edge` is varied for the relative part;
`coriolis_edge` is `centered`, `centered4` or `combined`, the last because a uniform potential vorticity
stays uniform only when both parts have the same edge value.

### D.2 Limiters

| Limiter | With | Settings |
|---|---|---|
| none | all | |
| `bound: positive` | LP; CF with `lie` | `bound_kappa` 2 |
| `mixing_ratios` | LP; CF with `lie` | `local`, `global`, `relaxed` |
| `step_limiter` | `energy-conserving`; SSPRK | `positive`, `local`, `global` |

Since PR 112 the explicit SSP methods take the `step_limiter` too, so that the limiter can be compared apart from the integrator.

### D.3 Hodge stars and energies

The energy is $\sum_c \frac{h_c}{|c|}K_c + \sum_c S_c\,(\tfrac12(\star h)_c + b_c)$. The stars enter in two places,
chosen separately:

- **The velocity star** (CF only), in $K = \tfrac12\Phi(v, \star v)$ and in the mass flux.
- **The density star**, in the potential energy (both forms). LP's kinetic energy $|m|^2/2h$ uses it to turn cell
  integrals into point values.

| Star | Grids | Note |
|---|---|---|
| diagonal | orthogonal | baseline |
| `HighOrder`, `Full`, orders 4 and 6 | rectilinear, periodic | cell integrals on both sides |
| `HighOrder`, `Sbp`, orders 4 and 6 | rectilinear and orthogonal, walls | norm-weighted dual values |
| Galerkin, order 2 (Whitney) | all | the first choice on `wavy` |
| collocation, `Mass`, order 4 | all | the high-order choice on `wavy` |

Kinetic energies of CF: `combinatorial`, `metric` (differs on mapped grids only), `blended` with 0.75 and 0.625,
`hollingsworth` with 1/4 and 1/3.

Three points to settle on paper before any code:

1. **What survives.** The mass flux and the Bernoulli function stay exact derivatives of the energy for any star, so energy is
   conserved with every one. A symmetric density star keeps the lake at rest with uniform buoyancy, since $\star(s_0h) = s_0\star h$. The lake
   with uniform pressure $hS/2$ (`ratio-of-means`) is balanced only by the diagonal star.
2. **Positivity.** With a star that is not diagonal, $\sum_c h_cK_c$ is not obviously positive where $h$ varies strongly. The alternative is a
   square of reconstructed point values. The smallest $K_c$ is recorded in every run.
3. **What the derivatives mean.** With a high-order star $\delta H/\delta h$ is a weighted value and not a point value, and the bracket differences
   it as one. This decides whether LP can gain an order at all.

### D.4 Time integrators

| Method | Role |
|---|---|
| `ssprk3`, `ssprk43`, `ssprk104` | explicit SSP: SSP coefficients 1, 2, 6 for 3, 4, 10 stages |
| `rk4` | not SSP; reference for smooth flows |
| `energy-conserving`, `solver: sweeps`, 3 sweeps, `close_energy: velocity` | the practical energy-conserving SSP step |
| the same, `converged`, with `anderson: 0` and `5` | exact energy without the correction of the velocity |
| the same, 3 sweeps, `close_energy: none` | what the correction does to vorticity and circulation |
| `energy-conserving`, `solver: newton` | reference without a limiter |

The energy-conserving step is second order in time and SSPRK3 is third order, so both are compared at equal step and at equal error.

### D.5 Grids and boundaries

| | Grid | Boundaries | CF mapping | CF star |
|---|---|---|---|---|
| G1 | uniform | periodic | both | all |
| G2 | `stretched` in one or two directions, ratio 2 | periodic, box | both | diagonal, `Sbp` |
| G3 | `wavy`, amplitudes 0.05 and 0.1 | periodic | both | Galerkin, collocation |
| G4 | annulus | periodic in angle, two curved walls | both | diagonal, `Sbp` |
| G5 | uniform | channel, box | both | diagonal, `Sbp` |
| G6 | `wavy` | box | `straight-on-primal` only (gap 7) | Galerkin |
| G7 | uniform | `inflow`, `transmissive` | `twisted-on-primal` | diagonal |

LP uses `twisted-on-primal` throughout. The perturbed grid line is a stress test of the finalists: its Jacobian jumps, so no convergence is expected.

### D.6 Pairs that are crossed

| Pair | Why |
|---|---|
| kinetic energy × vorticity edge value | both sides of the Hollingsworth cancellation |
| kinetic energy × velocity star | the cross average uses the star's weights |
| reconstruction × limiter | a limiter can remove the gain of a high order |
| limiter × integrator | bounds hold per stage or per step |
| star × grid | the reason for the Galerkin and collocation stars |

## E. Test problems and measures

### E.1 Problems

| | Problem | Status | What it shows |
|---|---|---|---|
| P1 | random smooth states, one tendency | unit-test tooling exists | properties, to round-off |
| P2 | steady thermal jet; the same at 45° | exists (`zonal-flow`) | order, balance, alignment with the grid |
| P3 | geostrophic adjustment, Kelvin wave, gyre | exist | dispersion, walls; exact for the linearized equations |
| P4 | steady thermal vortex | exists (`thermal-vortex`) | one exact nonlinear solution on every grid |
| P5 | buoyancy patch, smooth and sharp, with a tracer | exists | fronts, bounds |
| P6 | lakes at rest a, b, c over topography | exist | balance |
| P7 | double vortex, 1 day; 20 days for stability | exists | mature nonlinear flow |
| P8 | Galewsky jet, perturbed and unperturbed, 6 days | exists | noise, false instability |
| P9 | thermal instability of a vortex | exists (`thermal-vortex` with `profile: gaussian`; arXiv:2411.08064, section 5.2; also 2511.20181) | long run with fine buoyancy filaments, known to break centred schemes |
| P10 | uniform-depth jet held by topography | exists (`zonal-flow` over `topography`; the idea of Peixoto et al.) | Hollingsworth at any $c/U$ |
| P11 | open channel jet, patch leaving | exist | open faces |
| P12 | moist double vortex | exists | finalists only: water stays non-negative |

P4 is a swirl $u_\theta(r)$ with compact support at uniform depth $H$ and
$s'(r) = \frac{2}{H}\left(\frac{u_\theta^2}{r} + f u_\theta\right)$, since the pressure term is $\frac1h\nabla\frac{h^2s}{2} = \frac H2\nabla s$. With $f = 0$ it can also be carried by a
uniform flow. The same flow then runs on the periodic, stretched, wavy and walled grids, and centred on the hole on the annulus.

### E.2 Accuracy

Relative L2 and maximum errors of $h$, $s$, the velocity and the potential vorticity at 32, 64 and 128 cells, with
observed orders. Finalists also run at 256. P7 to P9 have no exact solution. They use self-convergence and the difference between the CF and the LP
result on the finest grid. For CF against LP the velocity is compared at the cell centres.

### E.3 Efficiency

Error against wall time, wall time per simulated day at the largest stable step, tendency evaluations or sweeps per step, and time per cell and step.
Largest stable step: bisection in `cfl` on P7, checked against the spectral radius of the linearization, since `cfl` means something
different for CF and LP (their grid-scale waves differ in speed). Compile time of kernels is reported apart: it dominates short first runs.

First numbers (measured, one core of the session's machine, double vortex, 20 steps, kernels cached; single runs, so read them to about 20%):

| Scheme | $64^2$, ms per step | $128^2$, ms per step |
|---|---|---|
| CF centred, SSPRK3 | 4 | 15 |
| CF WENO5, SSPRK3 | 12 | 31 |
| CF WENO5 with `apvm`, SSPRK3 | 12 | 39 |
| CF `lie` WENO5 with mixing ratios, SSPRK3 | 15 | 44 |
| CF WENO5, 3 sweeps, `local` limiter | 17 | 65 |
| LP centred, SSPRK3 | 3 | 6 |
| LP WENO5, SSPRK3 | 10 | 35 |
| LP WENO5, 3 sweeps, `local` limiter | 30 | 98 |

### E.4 Properties

Expected for uniform periodic grids. Stage 1 fills in this table for every grid, boundary and scheme.

| Property | CF | LP | Measured by |
|---|---|---|---|
| Mass, buoyancy, tracers | exact | exact | exists |
| Energy, in space | exact, every option | exact, every option | exists |
| Energy, in time | `energy-conserving` | `energy-conserving` | exists |
| Total vorticity $\sum(dv + f)$ | exact | not expected | CF exists; LP* |
| Vorticity equation follows from the velocity equation ($d\,d = 0$; no curl of a gradient) | exact for uniform $s$ and centred depth | not expected | new* |
| Uniform potential vorticity stays uniform (uniform $s$) | exact with centred depth and one edge value for both parts of $q$; lost with upwinded depth | not expected | unit test; statistic* |
| Uniform buoyancy stays uniform | exact if $h$ and $S$ share a scheme | exact if they share a scheme or with mixing ratios | exists |
| Buoyancy variance $\sum S^2/h$ | exact with `mean-of-ratios`; decays when upwinded | not expected centred | CF exists; LP* |
| Potential enstrophy | not conserved; must not grow when $q$ is upwinded | not conserved | CF exists; LP* |
| Total momentum ($f = 0$, flat bottom) | not expected | almost (below) | new* |
| Circulation of each wall | exact up to the baroclinic source | not expected | CF exists; LP* |
| Lake at rest: uniform $s$; uniform $hS/2$ | exact; exact with `ratio-of-means` | to the order of the scheme | exists |
| Bounds on $s$ and $q/h$ | `mixing_ratios`, `step_limiter` | the same | exists |
| Steady geostrophic modes of the linearized equations | to be measured | to be measured | eigenvalues* |

The involution constraint here is $d(dv) = 0$, trivial in two dimensions. Its useful consequences are the rows on vorticity. LP evolves
momentum, so for LP they are measured as errors with an order.

*LP momentum.* With centred face values the pressure part telescopes exactly, because $\bar h[S] + \bar S[h] = [hS]$. The rest leaves
a defect cubic in the jumps, since $\overline{hu} \ne \bar h\bar u$. Measured on a perturbed jet ($16^2$ cells, 20 steps, $f = 0$): the total momentum changes by $1.4\times10^{-5}$ of $\sum|m|$ centred
and $3.9\times10^{-4}$ with WENO5. Face values $\hat m = \bar h\bar u$ make it exact: `face_means: gibbs-duhem` (section S).

## F. Stability and the Hollingsworth instability

### F.1 What is known

- The instability comes from $\nabla K$ and the vorticity flux not cancelling on the grid. It grows fastest at small equivalent depth, where $c = \sqrt{sh}$ is
  below the flow speed $U$ (Hollingsworth et al. 1983; Bell, Peixoto and Thuburn 2017).
- With the depth inside the vorticity flux, as in CF, GEMINA-DEC and DecLib++ found all kinetic energies neutral about a uniform flow
  on a uniform grid. **Confirmed** (measured, $32^2$ waves, $c/U$ from 1 down to 0.02, three flow angles): below $2\times10^{-12}\,U/\Delta x$. The same program in
  height coordinates reproduces DecLib++'s growth of 0.22 at $c/U = 0.1$, and zero with $\beta = 1/4$.
- Peixoto, Thuburn and Bell (2018) report the *depth-weighted* TRiSK scheme **unstable on the sphere's quasi-uniform grids**, more slowly
  than in height coordinates. At 1 m depth its e-folding time is about 6.5 days with rotation, and 1.6 days at 0.1 m. Gassmann's energy slows the growth and does not remove it.
  They found other depth-weighted schemes, on rectangular grids, stable on the plane.

### F.2 What the uniform-flow analysis misses (measured)

A jet $u = U\sin(2\pi y/L)$ at uniform depth on a uniform periodic $N^2$ grid, centred CF, $fL/U = 10$, held steady by a constant
force that stands for topography. Largest growth rate in units of $U/L$:

| $c/U$ | Kinetic energy | CF, $N$ = 16, 32, 48 | Height coordinates, $N$ = 16, 32, 48 |
|---|---|---|---|
| 5 | `combinatorial` | 3.7e-4, 1.6e-4, 8.0e-5 | 1.6e-2, 1.7e-2, 1.7e-2 |
| 5 | `hollingsworth` | 2.9e-4, 1.4e-4, 7.4e-5 | 2.1e-3, 6.0e-4, 3.4e-4 |
| 1 | `combinatorial` | 0, 3.0e-2, 1.3e-3 | 0.24, 0.28, 0.28 |
| 1 | `blended` | 3.3e-3, 2.5e-3, 1.2e-2 | 0.07, 0.11, 0.11 |
| 0.3 | `combinatorial` | 0.13, 0.028, 0.022 | 2.1, 2.3, 1.9 |
| 0.1 | `combinatorial` | **8.1, 7.0**, 1.6 | 2.3, 5.1, 6.6 |
| 0.1 | `blended` | **6.6, 4.9**, 0.02 | 1.0, 2.5, 3.6 |
| 0.1 | `hollingsworth` | **5.6, 2.4**, 0.05 | 0.28, 0.33, 0.21 |

- **At $c/U \ge 0.3$** CF with `combinatorial` grows between nine and two hundred times more slowly than height coordinates. With
  `hollingsworth` the two forms are closer, and equal at $c/U = 1$, $N = 32$.
- **At $c/U = 0.1$** CF grows as fast as height coordinates on coarse grids, with every kinetic energy, and then falls quickly with the cells.
- **The fast growth at $c/U = 0.1$ is numerical.** The modes behind every CF rate above 1 in the table do not vary along the jet. For such modes
  the continuous linearized equations with uniform buoyancy conserve $\int \frac{f}{f - U'}u'^2 + v'^2 + c^2h'^2\,dy$ (with $H = 1$), which is positive here since $f = 10$ and
  $|U'| \le 2\pi$. The continuous jet is therefore neutral to them.
- **The small rates** belong to modes that vary along the jet. Their continuous growth rate was not computed, so part of them may be
  physical. That comparison is the first task of stage 2.

On a stretched orthogonal grid (cell heights varying by ±30%) a uniform flow along the grid is neutral. At 45° and $c/U = 0.1$ it grows at 3 to 6e-3 $U/\Delta x$ at $16^2$; at $32^2$ one of
four cases still grows (`combinatorial`, $f = 0$, 2.9e-4).

These programs cover the centred scheme with diagonal stars only. The prototypes are independent of DecLib++, so stage 2 repeats the cases with
GEMINA-DEC's own linearization.

### F.3 What stage 2 does

1. **Spectra** of the linearized tendency at $16^2$ and $24^2$ cells: dense for these sizes, or the eigenvalues of largest real part (gap 2).
   Where the linearization is approximate (WENO in LP), growth is measured by the rescaled time stepping of Peixoto et al. instead.
2. **Base flows:** uniform at three angles, P10, the thermal jet and P4; $c/U$ = 5, 1, 0.3, 0.1; with and without rotation.
3. **Schemes:** the CF kinetic energies crossed with the edge values of $q$ and with the stars; LP with both momentum options and its transports.
4. **Grids:** G1 to G3, both CF mappings, then a channel.
5. **Reference:** the continuous growth rate of each base flow, from a spectral discretization in $y$, subtracted from the discrete one.
6. **Nonlinear check:** the ten fastest and ten slowest growing cases run P10 and P8 for 30 days.

Height coordinates stay in the prototype as the positive control: a test that does not find that instability is not a test.

**When a scheme counts as stable:** its growth beyond the continuous rate is below $0.05\,U/L$ at $c/U \ge 0.3$, falls under refinement, and leaves P8
without perturbation straight for six days. At $c/U = 0.1$ the rates are reported without a threshold. The numbers 0.05 and 0.3 are proposals (question 3).

### F.4 Other instabilities to look for

- **LP's odd–even modes.** Its pressure gradient does not see a wave of two cells, and in a skew bracket no upwinding removes
  energy from it. Measure: the share of the variance at the grid scale over time (`noise_*`: what a filter of fourth order removes, since a cut in the spectrum needs a periodic uniform grid), and the zero eigenvalues of the linearization.
- **Growth of buoyancy variance** with centred transport on P9.
- **Fronts and sign switches:** `weno_upwind: sign` on a jet along the grid is the known failure that the noise measure must find.
- **Energy without dissipation of energy.** All schemes conserve energy, so a cascade ends at the grid scale. The spectra of P7 and P9 show
  where it goes. Metric brackets stay off, except for one run per form with `shallow-water-viscosity` as a reference.

## G. Stages

| Stage | Content | Runs (estimate) | Decides |
|---|---|---|---|
| 1. Properties | P1 and P6, every valid combination of D, all grids, 1 and 4 ranks | 600, seconds each | which schemes break a promise; bugs first |
| 2. Linear stability | section F.3 | 1,000 spectra | which kinetic energies and edge values go on |
| 3. Screening | one factor at a time and the crossed pairs, on G1 (P2, P4, P5, P7, P9) | 750 | at most four finalists per form |
| 4. Finalists | 8 schemes × 3 integrators × G1 to G7 × the problems that fit | 900 | the recommendation |
| 5. Cost | finalists at their largest stable step, three repeats, one machine | 100 | error against time |

- **Estimate:** a run of one simulated day at $128^2$ takes 620 steps, 20 to 60 s on one core with the rates of E.3. A 256² run costs about
  eight times as much. Stage 3 is then about 7 core hours, stage 4 about 15 and all stages 25 to 35. Mapped grids are counted as up to three times as expensive, as for the Euler runs.
  First compilations add 5 to 15 s per new combination.
- **Where:** on GitHub CI through the report tooling, as separate dispatched runs per stage. Stage 5 needs one quiet machine, since CI runners differ.
- **A scheme leaves** when it breaks an expected exact property, fails F.3's criterion, or is beaten in error *and* cost by another scheme on every problem of its stage.
  The reason is recorded. Known failures (`sign`, `upwind`) stay as controls and never count as finalists.

## H. Order of work

One pull request per step, each with tests, documentation, its study pages and its chapters of the report (section H.1).

| Step | Content | Needs |
|---|---|---|
| 0 | The to-do items of section C.1 marked for steps 1 and 2: S22, S7, DecLib++ pull request 236 | |
| 1 | Diagnostics for both forms: vorticity, potential vorticity, circulation, momentum, buoyancy variance, grid-scale noise, smallest $K$ (gap 1); initial conditions P4, P9, P10; **stage 1 on uniform grids** | 0 |
| 2 | Growth rates in `eigen` runs, the rescaled time stepping, the continuous reference (gap 2); **stage 2 on uniform grids** | 1 |
| 3 | **Stage 3, transport, limiters and integrators** (the keys and the limiter for SSPRK exist now) | 1 |
| 4 | TRiSK's reconstructions in physical space (DecLib++); CF on orthogonal mapped grids (gap 5); stages 1 and 2 there | 1, 2 |
| 5 | Stars for velocity and densities (gap 6), after the three points of D.3; CF and LP on `wavy`; **stage 3, stars** | 4 |
| 6 | Momentum-conserving face values of LP; S4 | 1 |
| 7 | **Stages 4 and 5**, the recommendation, changed defaults, and a correction of the user guide's paragraph on the instability; final report and slides | all |

The `scales` block is used from step 2 on, since it makes $c/U$ and $f$ explicit.

**Results.** The report gets a section "Thermal shallow water study": the property table, growth rates over $c/U$, error against wall time, and one
page per stage. CI on `main` keeps a small subset (one resolution less, finalists only, under ten minutes); the full pages come from dispatched runs, as for
the Euler viscosity comparison. The recommendation also goes into the user guide.

### H.1 Report and slides

Asked for by Chris on 2026-12-23: a TeX report with the details of the numerical scheme and the results, and Beamer slides that summarize both.
They are written along with the steps, not at the end.

```
reports/thermal-shallow-water/
  report.tex    slides.tex    references.bib
  macros.tex    notation, shared by both
  generated/    tables (.tex) and figures (.pdf) written from the study's results
```

**Report** (about 40 to 60 pages, `article`):

| Chapter | Content | Written in step |
|---|---|---|
| 1. Summary | the recommended configurations and what they rest on | 7 |
| 2. Continuous model | thermal shallow water in both forms, brackets, Hamiltonian, Casimirs, boundary conditions | 1 |
| 3. Discrete spaces | the two meshes and mappings, where each variable lives, mapped grids, boundary forms | 1, mapped grids in 4 |
| 4. Curl form | the bracket with $R$, $W$, $\Phi$ and $Q$; edge values of $q$; face values of $h$ and $S$; walls and open faces; stencils written out on the uniform grid | 1 |
| 5. Lie–Poisson form | the bracket, transport of $m$, $h$ and $S$ as Lie derivatives and their adjoints, momentum options, walls | 1 |
| 6. Energies and Hodge stars | kinetic and potential energies, every star, the exact derivatives, positivity | 1, completed in 5 |
| 7. Reconstructions and limiters | formulas and parameters of everything in D.1 and D.2 | 3 and 6 |
| 8. Time integrators | SSPRK methods, the energy-conserving step with sweeps, the bounds and SSP coefficients | 3 and 6 |
| 9. Properties | statements with short proofs for what holds exactly, next to the measured table of E.4 | 1, completed in 5 |
| 10. Stability | linear analysis, growth rates against $c/U$, nonlinear checks | 2, mapped grids in 4 |
| 11. Results | accuracy, screening, finalists on all grids and boundaries, cost | 3 to 7 |
| 12. Limits and open questions | what failed, what was not tested | 7 |
| Appendix | test problems with all constants; configuration keys for each scheme; versions, machine and commands of every run | 1 to 7 |

**Slides** (about 20 to 25, 16:9, for a talk of half an hour): the question and the two forms (3), the scheme (6), what is conserved (2), Hollingsworth (4),
accuracy and limiters (4), mapped grids and boundaries (3), cost and recommendation (2). A first version with the scheme, the properties and the stability results comes with step 2.

**Rules**

- **No number is typed by hand.** A command added to the workflow tooling writes `generated/` from the statistics files of the runs; report, slides and the
  verification pages use the same data. The commits of GEMINA-DEC and DecLib++ stand on the title page.
- **The equations follow the code.** Chapters 4 to 8 start from `docs/theory/` and are checked against the source. The discrete formulas of chapters 4 and 5 are
  also checked by a small independent program on a $16^2$ grid against GEMINA-DEC's tendency, as `lin.py` does now for the centred curl form.
- **Preliminary results are marked.** The growth rates of section F come from prototypes. They are replaced by GEMINA-DEC's own in step 2.
- **Build:** `latexmk -pdf` with standard packages only. The PDFs are not committed: a CI job, triggered by changes in `reports/` only, builds both and keeps them as
  artifacts, and `reports/**` joins `plans/**` in the ignored paths of the long CI job.
- The studies of the advection, Maxwell and Hodge Laplacian models get the same two documents, one directory each in `reports/`. The
  CI job and the export command are shared; those of the advection and Hodge Laplacian studies are in `reports/` already and are reused where they fit.

## I. Risks

- **CF on non-orthogonal grids may be only first order or unstable.** That is a result, but step 5 stops there and reports before
  stage 4 spends runs on it.
- **High-order stars may cost a solve per tendency.** The stars are taken in their sparse direction. If the density star needs the other one, it is dropped from the finalists.
- **Kernel compilation:** the many combinations of stage 1 may take longer to compile than to run. It runs grouped, with CI's kernel cache.
- **Where a flow converges at a wall LP has order 1.3 in m (S23), and waves along `straight-on-primal` walls to 1.5 in CF (S21).** Such defects hide differences between
  schemes, so walls enter in stage 4 only, and interior errors are reported apart from those next to walls.

## J. Not in this plan

The sphere; moisture beyond P12; tuning of metric brackets; implicit methods; the potential-enstrophy and doubly
conserving vorticity fluxes, which DecLib++ does not have; one-dimensional runs.

## K. Questions, with recommendations

None blocks steps 1 to 3.

1. **Should SSPRK get the `step_limiter`?** Settled: PR 112 added it.
2. **How far should the high-order stars go?** Recommended: stars only, reported as smaller errors at second order. A fourth-order CF needs
   new $R$, $W$ and $\Phi$ operators in DecLib++ and would be its own plan.
3. **Is the stability criterion of F.3 right?** Recommended: judge down to $c/U = 0.3$ and only report 0.1. Models with many thin layers would need the stricter one.
4. **Is one non-orthogonal grid enough?** Recommended: yes, `wavy`. The quasi-uniform spherical grids of the literature are out of reach of a structured planar mesh.
5. **Should open boundaries take part?** Recommended: finalists only (G7). LP has no `step_limiter` there yet (S18).

## L. Sources

Programs of this plan, in the project files folder `tswe-study/` (not in the repository): `lin.py` (uniform flow), `jet.py`
(sheared jet), `stretch.py` (stretched grid).

- Hollingsworth, Kållberg, Renner, Burridge, *An internal symmetric computational instability*, Q. J. R. Meteorol. Soc. 109 (1983).
- Bell, Peixoto, Thuburn, [*Numerical instabilities of vector-invariant momentum equations on rectangular C-grids*](https://ore.exeter.ac.uk/repository/handle/10871/24089), Q. J. R. Meteorol. Soc. 143 (2017).
- Peixoto, Thuburn, Bell, [*Numerical instabilities of spherical shallow-water models considering small equivalent depths*](https://pedrosp.ime.usp.br/papers/Peixoto2017-QJRMS.pdf), Q. J. R. Meteorol. Soc. 144 (2018).
- Eldred, Bauer, [*An interpretation of TRiSK-type schemes from a discrete exterior calculus perspective*](https://arxiv.org/abs/2210.07476).
- [*Energy and entropy conserving compatible finite elements with upwinding for the thermal shallow water equations*](https://arxiv.org/abs/2411.08064): thermal balance, thermal instability and double vortex.
- [*High order tracer variance stable transport with low order energy conserving dynamics for the thermal shallow water equations*](https://arxiv.org/abs/2511.20181): the same instability; noise and growing variance without upwinding.
- [*An entropy stable discontinuous Galerkin method for the spherical thermal shallow water equations*](https://arxiv.org/abs/2310.16237).
- DecLib++: `tools/studies/trisk-hollingsworth/`, `tools/studies/extrusion-reconstructions/FINDINGS.md`, `docs/theory/hodge-star-constructions.md`.
- Here: `TODO-curl-form-thermal-shallow-water.md`, `mtswe-maxwell-test-problems.md`, `bound-preserving-energy-conserving-stepping.md`, `non-dimensional-models.md`.

## M. Stage 1: what is conserved

2026-12-26. 1,487 short runs of 64 schemes on periodic, stretched, channel, box, stretched box and annulus grids, none failed.
Details: `reports/thermal-shallow-water/report.tex`; data: `reports/thermal-shallow-water/data/`; runner: `reports/thermal-shallow-water/code/runs.py`.

- **As expected in section E.4, and on every grid:** mass, buoyancy, energy; for CF the total vorticity and the circulation of walls up to
  the baroclinic source; bounds with `mixing_ratios` and `step_limiter`.
- **Refuted.** LP keeps a lake of uniform buoyancy at rest exactly, not to the order of the scheme. CF keeps a uniform buoyancy also with an
  upwinded depth and a centred buoyancy. A lake with uniform $hS$ rests with `ratio-of-means` only if the product of the discrete values is uniform. The
  potential enstrophy grows slowly also with an upwinded $q$ (uniform buoyancy, 20 steps: $10^{-4}$ with WENO5, $3\times10^{-4}$ centred), except with
  `apvm` and the `hollingsworth` kinetic energies.
- **Leaves the study:** different reconstructions of $h$ and $S$, except an upwinded depth with a centred buoyancy in CF.
- **Fixed:** the topography is now the mean over a cell, as $h$ is. With point values a lake over a mountain moved at 0.07 m/s in both forms.
- **Not covered:** uniform potential vorticity (unit tests only), steady geostrophic modes (stage 2), open boundaries.

## N. Stage 2: growth of small disturbances, on uniform grids

2026-12-26. 1,144 linearizations of 45 schemes on uniform flows and a jet, $c/U$ = 5 to 0.1, up to $48^2$ cells. Details: section 10 of the report; data:
`reports/thermal-shallow-water/data/growth-*.csv`; runner: `reports/thermal-shallow-water/code/growth.py`. New keys `eigen.which: fastest-growing` and `eigen.write_matrix`.

- **The equations have no growing disturbance of the jet of section F.2** for waves that fit into the box, so all growth is numerical. The rates of centred CF confirm the table there.
- **Uniform flow:** every scheme is neutral, except LP with a momentum reconstructed differently from $h$ and $S$.
- **Jet, CF:** nearly neutral for $c/U \ge 0.3$ if everything is centred, with every kinetic energy. WENO5 for $h$ and $S$ grows at 0.8 $U/L$ at $c/U = 1$ (`hollingsworth` 1/3: 0.3 to 0.5).
- **Jet, LP:** grows with every reconstruction, 0.1 to 0.6 $U/L$ at $c/U = 5$ and 1 to 2 at $c/U = 1$, not less on finer grids for centred schemes. So by the criterion of F.3 no LP scheme
  counts as stable without dissipation. The face values of section S do not change this.
- **The cause for LP** is the Coriolis force: pointwise in the cell, while the pressure force is a mean over the faces, so they leave $fU(1-\cos^2(\theta/2))h'$ of a disturbance. The new option
  `coriolis_force: balanced` gives both the same means and does no work. Centred LP then grows at 0.012 at most for $c/U = 5$ and 0.1 to 0.24 at $c/U = 1$; energy and mass stay exact on every grid, and
  steady jets have half the error, a tenth between walls. It needs centred $h$ and $S$ (the momentum may have WENO5). For a jet at 45 degrees to the grid it doubles the error; stage 3 compares both. `balanced` is the default since 2026-12-27; the runs of the study set the force explicitly.
- **Left for later:** the amount of dissipation that stops the growth, stretched grids, walls and the annulus, jets with a varying buoyancy, other rotation rates, 30-day runs.

## O. Stage 3: accuracy and screening, on the uniform periodic box

2026-12-27. 56 schemes, jets, vortices, patches, the double vortex for 2 and 20 days and the thermal instability of a vortex. Details: section 11 of the report; data:
`reports/thermal-shallow-water/data/accuracy-*.csv`; runner: `reports/thermal-shallow-water/code/accuracy.py`.

- **The buoyancy and the vorticity need upwinded reconstructions.** Centred ones leave 19 to 34 % of the variance of the buoyancy at the scale of the grid after 20 days, WENO5 at most 0.3 %. This outweighs the growth rates of
  stage 2: no WENO run became noisy.
- **LP needs `velocity_order: 4`.** It halves the error of the double vortex. With it `coriolis_force: pointwise` is 4 to 6 times more accurate than `balanced` for steady flows on a periodic grid, so set it there: `balanced` is the default since 2026-12-27.
- **Out:** centred buoyancy, `apvm` (order 0.5 with a mean flow), the `hollingsworth` energies (errors 1.4 to 9 times larger), first order, WENO3, TENO6, MP5, PPM.
- **Finalists.** CF: `lie` WENO5-Z and WENO7-Z, TRiSK WENO5, `lie` WENO5 with mixing ratios, all with WENO5 for $q$. LP: WENO5, WENO5-Z, WENO7-Z, and WENO5 with mixing ratios, with `velocity_order: 4`.
- **Not done:** integrators and limiters beyond stage 1, the Hodge stars (H5), thin layers ($c/U \le 1$) with a developed flow. The reference of the double vortex is uncertain by 1.6 %.
- `growth.py` has no WENO-Z schemes: their weights have no usable derivative at a uniform depth.

## P. Stage 4: other grids, walls, time steps and thin layers

2026-12-27. The finalists on a stretched grid, a channel, a box, both stretched, and the annulus; four time steps; layers with $c/U$ of 1, 0.5 and 0.1. Details: section 12 of the
report; data: `reports/thermal-shallow-water/data/grids-*.csv`; runner: `reports/thermal-shallow-water/code/grids.py`.

- **Every finalist has order two on every grid, walls included.**
- **LP had no face velocity of order 4 between walls** (section R has it now). With order 2 its error of the double vortex in a box is 2.5 times that of CF. It needs `coriolis_force: balanced` there: 10 times
  (sine jet) and 750 times (uniform jet) more accurate than `pointwise`.
- **CF fails in thin layers with an upwinded depth**, at $c/U = 0.1$ with each of three kinetic energies. LP with the balanced force is stable and the most accurate there.
- **`ssprk3` is enough** up to a Courant number of 0.8. Energy-conserving steps keep the energy to round-off but have order two in time, which shows in the error.
- **Recommendation:** CF with WENO5 for $h$, $S$ and $q$ where the waves are faster than the flow; LP with WENO5, a velocity of order 2 and the balanced force for thin layers. Table: section 13.5 of the report.
- **Not done:** `wavy` grids (gap 7, H5), open boundaries (G7), Hodge stars (H5).

## Q. Stage 5: cost

2026-12-27. The double vortex over two days, in the periodic and the closed box, each scheme at 0.9 of its largest stable step, one core of a quiet machine. Details: section 13 of the report; data:
`reports/thermal-shallow-water/data/cost-*.csv`; runner: `reports/thermal-shallow-water/code/cost.py`. The largest step was found by bisection in the Courant number and not checked against the spectral radius.

- **CF gives more accuracy for its cost.** LP takes steps 1.5 times larger (Courant number 1.2 to 1.5 against 0.8), but each costs three to four times as much. An error of 5 % takes LP 2.3 times as long in the periodic box and more than ten
  times as long between walls, where it had no velocity of order 4 (section R).
- **Cheapest finalists:** TRiSK's WENO5 in CF, WENO5-Z with `velocity_order: 4` in LP.
- **Time steps:** `ssprk3` and `ssprk43` are equal, `ssprk104` costs 1.2 to 1.8 times as much at equal error, three energy-conserving sweeps 4 to 9 times. The step limiter costs more than mixing ratios.
- **Not done:** the cost on mapped grids and in thin layers.

## R. Two cures: thin layers in CF, walls in LP

2026-12-29. Chris asked for the two items that the study had left, H8 and H9. Both are in the brackets, and the runs of stages 3 to 5 that they change are recomputed. Details: sections 4, 5 and 11 to 13 of the report.

- **CF: `transport.buoyancy: ratio-weno5`** upwinds the ratio $S/h$ on a mass flux whose depth is chosen on its own. With `depth: centered` the steady jet at $c/U = 0.1$ keeps its form (error of $h$ 0.11 % on $64^2$ cells) and the
  buoyancy has no noise. In all other flows the errors are those of WENO5 for $h$ and $S$, within half a point. With an upwinded depth the jet still breaks up. With DecLib++'s fused kernels its steps cost 18 to 37 % less than those of WENO5 for $h$ and $S$.
- **LP: `velocity_order: 4` next to walls.** The velocities of the first three cells are combined before they are interpolated, with weights for which a constant and a linear force are exact. The error of the double vortex in the
  box falls from 24 to 10.5 % on $64^2$ cells (CF: 8.8 %), steady vortices are 1.5 to 5 times more accurate than in CF. It needs `coriolis_force: pointwise`: with `balanced` a jet along a wall is 400 times less accurate.
- **Cost between walls:** LP takes 5 times as long as CF for an error of 5 %, before more than 10 times. WENO7-Z is the scheme to take there; the kernels of WENO5 are slow (H10).
- **Recommendation now:** CF with centred $h$ and WENO5 for $S/h$ and $q$ for any speed of the waves. In LP the order of the velocity and the Coriolis force go together: 4 with `pointwise`, 2 with `balanced`.

## S. Total momentum in LP

2026-12-29. Chris asked for all the optional work that was left; this is H6. Details: section 4 of the report.

- **`face_means: gibbs-duhem` works in shallow water.** The face value of the momentum is $\bar h\,\bar u$, in the flux and in the force. In a random state the update of the total momentum is zero to round-off, with face velocities
  of order 2 and 4, and along the walls of a channel. A carried vortex on $24^2$ cells changes it by 2e-15 in 20 steps, before 1e-7.
- **It costs no accuracy:** the errors of the jets, the vortices and the patches are those of centred LP to three digits.
- **It needs centred $h$, $S$ and $m$**, because the pressure force adds up for no other face values, so it has the grid noise of centred LP in developed flows. On stretched grids the momentum is not exact with any scheme. In energy-conserving steps it changes by an
  amount that falls with the step (2.2e-6 and 2.7e-7 with 20 and 40 steps over the same time).

## T. Hodge stars and bent grids

2026-12-29. H5. Details: the section on Hodge stars of the report; data: `reports/thermal-shallow-water/data/stars.csv`; runner: `reports/thermal-shallow-water/code/stars.py`.

- **`hamiltonian.hodge_star: {velocity, density}`** chooses the matrices of the kinetic and the potential energy. The brackets do not change, so energy, mass, buoyancy and circulation stay exact. CF now runs on `wavy` and the other grids that are not orthogonal.
- **No star raises the order.** In CF other operators are second order. In LP no energy gives a bracket of order four, because $\partial H/\partial\bar m$ and $\partial H/\partial\bar h$ as point values are not the derivatives of one function unless $u/h$ is uniform.
- **Fourth-order stars make the error of developed flows much smaller.** Double vortex on $64^2$ cells: CF with `galerkin`, order 4, for the velocity 4.4 % (diagonal 7.9 %), LP with `velocity_order: 4` and `collocation`, order 4, for the densities 3.2 % (9.2 %).
  The same on the stretched grid, the bent one and, for LP, between walls. The error of a steady vortex falls by a quarter in CF and doubles in LP.
- **A density star brings CF nothing**, and in LP with a velocity of order 2 little. On bent grids it sets a lake over a mountain in slow motion.
- **`hollingsworth` needs the diagonal star**; `blended` and `metric` change the errors by less than 5 %.

## U. Growth of small disturbances in LP

2026-12-29. H7. Details: the section on stability of the report; data: `growth-jet.csv`, `growth-viscosity.csv` and the lines with a velocity of order 4 in `accuracy-*.csv` and `grids-*.csv`; runner: `code/growth.py`.

- **`coriolis_force: balanced` now follows `velocity_order: 4`.** Its flux is that of the transport's own face velocity and its force the transpose, next to walls too. The errors of steady flows are 40 % lower than with the means of order 2 and a jet along a wall is as accurate as with
  `pointwise`; the other steady flows keep 1.3 to 5 times the error of `pointwise`. In a thin layer the jet has two thirds of its error and none of its noise in the depth; a velocity of order 2 is still the best there.
- **Means of the mass over more than two cells make disturbances grow faster**, although they match the face values of $h$ and $S$ better. The means stay at two cells.
- **Viscosity stops what is left where the waves are as fast as the flow or faster:** $3\cdot10^{-4}$ to $10^{-3}\,UL$. At $c/U = 0.3$ it does so for centred fields only; WENO5 for $h$ and $S$ keeps growing with ten times as much, in both forms.
- **Not done:** jets with a varying buoyancy, other rotation rates, the annulus and walls.

## V. Open sides

2026-12-29. Details: the section on open sides of the report; data: `openings.csv`; runner: `code/openings.py`. 108 runs, six flows on $32^2$ and $64^2$ cells.

- **CF is the better form at open sides:** second order with `inflow`, a third to a quarter of the error of LP for steady flows, a tenth or less for a disc of buoyancy, and a tenth of its reflections (0.12 against 1.5 m of a hump of 10 m).
- **LP needs `adjoint-fiber` and a velocity of order 2.** `velocity-gradient`, and so `velocity_order: 4`, is not consistent in the cells beside an open side (`TODO.md`, E16): 0.5 to 0.7 % for a uniform flow with either number of cells, unstable behind a `transmissive` side.
- **`transmissive` sides have no memory:** in five days the jet drifts by about 1 % in CF. `inflow` with a known state keeps it.
- **Not done:** open sides on stretched and mapped grids and stars of order 2 there (S18 for limiters in LP).

## W. Cost and recommendation with the stars of order 4

2026-12-29. Details: the section on cost of the report. The errors in the periodic box are now taken against the reference of the Hodge stars (uncertain by 0.4 %, before 1.6 %), and all times are measured again, five rounds, with DecLib++'s stored partial results in long adjoint kernels (H10).

- **Time to 5 % for the double vortex, periodic box:** CF 3.2 s, with `galerkin` of order 4 for the velocity 2.3 s; LP 5.1 s at best, WENO7-Z with `collocation` of order 4 for the densities 2.0 s. On $128^2$ cells the latter has an error of 1.0 %, half that of all others.
- **Between walls:** CF 6.4 s, LP 30 s, with the star 8.7 s. The star of CF is not timed there.
- **WENO5 is no longer slower than WENO7-Z between walls** in LP (H10 done).
- **The machine was noisy:** the median of the repeats is 14 % above the best. Smaller differences mean little.

## X. Velocities of order 4 at open sides in LP

2026-12-30. Replaces what section V says about LP. Details: the section on open sides of the report; 132 runs in `openings.csv`. `TODO.md`, E16, is done.

- **The defect:** the bracket's velocity gradient was one-sided beside an open side, so its transpose took the flux through the side out of three cells, and the boundary term added it to the last one. It now has half the difference to the cell inside, and the boundary term the half to the exterior state, for `velocity-gradient` as for `adjoint-fiber`. A uniform flow is steady to round-off.
- **Order 4 needs its own differences in the first two cells:** $(-8 w_g - w_0 + 10 w_1 - w_2)/16$ and $(w_g - 10 w_0 + 10 w_2 - w_3)/16$, for the transport and the force. Weights that only sum to 1 left reflections of 13 % that did not fall with the cell width; weights without the exterior value left a force 1/16 off and first-order errors.
- **It works with `adjoint-fiber` too,** which was refused before.
- **With `inflow` sides, WENO5 and order 4** the jet has a third and the uniform flow a twentieth of the error of order 2: the level of CF or better. Discs stay ten times worse than in CF.
- **Behind `transmissive` sides take order 2** (`TODO.md`, E18). **Do not take WENO7-Z at open sides:** it grows in inflow corners, with order 2 as well (`TODO.md`, E26).
- **Fixed on the way:** in the corners of a curved grid order 4 changed the energy (about $10^{-6}$ in a random state), because the maps of the two axes beside the sides do not commute there and the momentum took them in the wrong order.

## Y. Characteristic open sides in LP, and WENO7-Z there

2026-12-30. Replaces what sections V and X say about waves, `transmissive` sides and WENO7-Z. Details: the section on open sides of the report; 168 runs in `openings.csv`. `TODO.md`, E18, E26 and E10, are done.

- **New: `open_condition: characteristic`** of `lie-poisson` (default `central`), for shallow water and the compressible Euler equations. The face takes the outgoing wave from the last cell and the incoming one from outside. The deviation is taken from the exterior state *in the cell itself*, not from the ghost: a steady flow with gradients or a bottom has none, and is not damped.
- **Waves leave:** 0.14 m (order 2) and 0.09 m (order 4) of a hump of 10 m are left on $64^2$ cells; before 1.5 m, and with order 4 growth to hundreds of metres. CF: 0.12 m.
- **The jet gains too:** with `inflow` sides and order 4 the error is half that of CF. Behind a `transmissive` side it is 0.03 % with order 2 and 0.35 % with order 4, before 0.1 % and 7 %; CF 0.9 to 1.7 %.
- **Discs of buoyancy do not change:** ten times the error of CF or more, because the side takes first-order upwind values. That is the weak point left at open sides in LP.
- **WENO7-Z was unstable where a flow enters.** Without exterior values DecLib++ reads zeros beyond the side; the weights turned away from them to a pure downwind stencil in the first face and a centred one in the second. These faces now take the stencils of WENO5 (DecLib pull request 272).
- **E10 was a wrong diagnosis:** in the wall-reflection run the inflow face keeps the state to round-off. The 2 % disturbance are waves of two cells' length that the start at the wall emits and that travel against the flow with the group speed $u + c$ of the centred transport.
- **Changing the default** to `characteristic` would change every verification run with open sides; not done.

## Z. Values in the faces of open sides in LP

2027-01-01. Replaces what sections V, X and Y say about discs. Details: the section on open sides of the report; 228 runs in `openings.csv`.

- **The defect:** the term of an open side took the densities and the momentum of the cell on the upwind side, half a cell away from the face, for the flux and for the force. A disc at uniform pressure then also felt a pressure force.
- **New: `open_values: faces`** of `lie-poisson` (default `cells`): a limited third-order extrapolation where the flow leaves, and the exterior state in the face, from its cells on both sides, where it enters.
- **Discs are of third order** with WENO5: the error of $S$ falls from $3.1\cdot10^{-4}$ to $1.6\cdot10^{-5}$ where a disc leaves $64^2$ cells and from $1.1\cdot10^{-3}$ to $1.0\cdot10^{-5}$ where it enters; CF has $1.9\cdot10^{-5}$ and $6.1\cdot10^{-5}$.
- **Nothing else changes:** jets, uniform flows and waves have the errors of before to 1 %. Shocks leave without overshoots in the tests.
- **Defaults:** with `open_condition` this is the second option that every run with an open side should set; see [the plan for what is left](thermal-shallow-water-remaining.md).

## AA. Defaults at open sides, and open sides on other grids

2027-01-02. Step 1 of [the plan for what is left](thermal-shallow-water-remaining.md) (S29, S27). Replaces the numbers for discs and the sentence on defaults in section Z. Details: the section on open sides of the report; 344 runs in `openings.csv`.

- **A defect behind `inflow` sides:** in the first face inside, WENO5 and WENO7 have one cell upstream and took the others from downstream. Waves of two cells grow there when the flow is faster than about half the waves, in a box as in a ring, with every option of the sides. Discs that crossed a ring sector ended with errors of 10 to 19 % on $32^2$ cells, and the runs stopped on $64^2$ cells. A linear model in one dimension has the same growth, at a rate that doubles with the number of cells.
- **The cure, part of `open_values: faces`:** the mean of the two cells in that face, for the transport and the force. The bracket stays skew. Discs in the ring sector then have errors of $3\cdot10^{-5}$ to $4\cdot10^{-5}$ on $64^2$ cells, a quarter of those of CF or less. The price is second order in that face: in the box discs have $3.4\cdot10^{-5}$ (leaving) and $3.6\cdot10^{-5}$ (entering), 2 and 3.4 times the numbers of section Z.
- **Other grids:** order 2 on stretched grids for every flow. Wavy grids take `transmissive` sides only, in LP only, and have order 1 to 1.5. In a ring a velocity of order 4 leaves more of the hump on $64^2$ cells than on $32^2$ behind `transmissive` sides (S28).
- **Defaults in shallow water:** `open_condition: characteristic` and `open_values: faces`.
- **Compressible Euler keeps the old ones.** 383 pairs of runs of the verification suite's shock tubes with 100 cells (`ci` configurations), with the old options and with both new ones: no run fails that finished before, and 294 pairs agree to $10^{-4}$. With `entropy-viscosity`, standing and slow shocks, which drift anyway (E8), change a lot: `slow-shock` has 2 to 10 times the error in three studies and two thirds of it in a fourth; `stationary-shock-m5` and `-m20` have 2 and 8 times the error in one study, and `stationary-shock-m5` has 1/20 of it in another. Of the others most change by less than 1 %, some errors fall by 5 to 40 %, and a few rise by up to 38 % (Titarev–Toro and the slow shock with the fourth-order bracket). The 2D problems were not compared. The growth behind `inflow` sides exists in a gas too (E27).
