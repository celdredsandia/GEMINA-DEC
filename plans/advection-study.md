# Plan: a detailed study of the advection model

2026-12-24. A plan, not documentation. **Status 2026-12-27:** all six stages are done (sections M to R).
Section R lists what is left. The plan was read against GEMINA-DEC `da75903` and
DecLib++ `ee7c734`. "Measured" marks numbers obtained for this plan with a small probe of DecLib++'s operators
(section K); other numbers are cited.

Chris asked for a detailed study of the advection model (`prescribed-advection`) that compares a variety of reconstructions and
limiters for arbitrary $k$-forms, on rectilinear and mapped grids, with and without boundaries.

## A. Summary

- **The niche.** DecLib++ has already compared its reconstructions for densities (`tools/studies/extrusion-reconstructions/FINDINGS.md`).
  The literature on transporting $k$-forms tests smooth or periodic 1-forms in 2D and has no limiters. Discontinuous forms with $0 < k < n$,
  forms on mapped grids, and forms that cross a boundary are open in both. This study fills that gap and does not repeat the rest.
- **Limiters do not mean the same thing for every degree.** Only $0$-forms and densities ($n$-forms) have a maximum principle. For
  $0 < k < n$ the study measures what a limiter does instead. Measured already: superbee raises the largest component of a moving 1-form
  loop by 24 %, and `bound: positive` makes the error of a moving *0-form* disc 2.7 times larger (section C).
- **On mapped grids a constant form does not stay constant** for $k \ge 1$. DecLib++ repairs this for densities only. On a
  jittered grid the error for 1-forms did not converge with any scheme that was refined.
- **Walls hide the reconstruction.** On an open box, WENO5-Z, TENO6, MP5 and PPM have the same maximum error. Interior and boundary errors
  are therefore reported apart.
- **GEMINA is the bottleneck, not DecLib++.** The model exposes 4 reconstructions and one useful limiter, and refuses open boundaries on mapped
  meshes, which the operator already handles. Section D lists the gaps.
- **Size.** Six stages, about 4,500 runs, an estimated 40 core hours without kernel compilation. Eight pull requests (section H); the first three
  need nothing new from DecLib++ and answer the questions on rectilinear grids.

## B. Questions and what is expected

Each expectation is there to be refuted. A result against it is a finding.

1. **Does the ranking of reconstructions known for densities hold for every degree?**
   *Expected:* mostly. For closed forms it must follow the degree below: the scheme computes $\alpha_t = -d\, i_X\alpha$, so if $\alpha = d\psi$, then
   $\psi_t = -i_X d\psi$ is the same scheme for $\psi$ (exactly for a 0-form $\psi$, up to a gauge term above that). A closed 1-form is transported exactly as its potential is, and its
   overshoots are those of the slopes of $\psi$. A non-closed form adds the term $i_X d\alpha$, reconstructed at degree $k+1$.
2. **What does a limiter do when $0 < k < n$?**
   *Expected:* no scheme keeps component bounds. Dissipative ones overshoot little, compressive ones (superbee, BVD) more.
3. **How much accuracy does a mapped grid cost, and why?**
   *Expected:* with a flux velocity, second order for every scheme; with a vector velocity, more. Loss of the constant
   form dominates on grids whose map is not smooth.
4. **What do boundaries cost?**
   *Expected:* the closure next to an open face sets the maximum error, and forms hosted on the dual complex lose the most because of
   their cut cells. In $L^1$, and away from the boundary, the interior scheme decides.
5. **Which scheme gives a requested error most cheaply?**
   *Expected:* order 5 to 7 on pencils with velocity order 4. Blocks and velocity order 6 do not pay in 3D.
6. **Which structure survives?**
   *Expected:* on every grid $d L_X = L_X d$, closedness, circulations over periodic cycles, and total mass, all to round-off, with
   every nonlinear scheme. Energy decays with upwind-biased schemes and is not conserved by any of them.

**The result** is a recommended reconstruction and limiter per degree and grid, a table of which scheme keeps which property, and new defaults
where the evidence supports them.

## C. What was measured for this plan

2D, straight forms (twisted for the density bounds), both hostings (**p**: on the primal complex, **d**: on the dual one). Grids: box, a smooth wavy map (amplitude 0.05), a quarter
annulus, and a grid with every vertex displaced randomly by up to a quarter cell ("jittered").

**What runs.** 19 schemes on 6 grids with $k = 0, 1, 2$ and both hostings. All combinations run, also on mapped grids with walls and inflow data, except:

| Refused by DecLib++ | Where |
|---|---|
| mixing-ratio and volume bounds | 1-forms (0-forms accept the option; what it does there was not checked); densities hosted on the dual complex next to walls |
| block and directional stencils | dual-hosted forms on grids with walls |
| `geometric_carrier` | dual-hosted forms, $k \ge 1$, on mapped grids with walls |

**Constant forms under a constant velocity.** The exact tendency is zero. Largest $|L_X\alpha|\,h$ on primal-hosted forms, 32² cells:

| | wavy, periodic | annulus with walls | jittered |
|---|---|---|---|
| $k=0$, every scheme | 0 | 0 | 0 |
| $k=1$, WENO5 / upwind / superbee | 1e-4 / 5e-3 / 5e-3 | 4e-6 / 5e-4 / 1e-5 | 1.0 / 1.0 / 1.0 |
| $k=2$, WENO5 / upwind / superbee | 2e-4 / 4e-3 / 4e-3 | 4e-6 / 4e-6 / 4e-6 | 0.5 / 0.8 / 0.8 |
| $k=1$ twisted, WENO5 without / with `geometric_carrier` | 3e-4 / 3e-4 | 1e-5 / 1e-5 | 1.0 / **1.0** |
| $k=2$ twisted, WENO5 without / with `geometric_carrier` | 3e-5 / **1e-12** | 4e-13 / 2e-13 | 0.4 / **8e-15** |

On the wavy grid and the annulus the straight forms' errors fall under refinement (16² to 64²). On the jittered grid they do not (WENO5, upwind and centred were refined). Dual-hosted forms on the
annulus are worse (4e-4 with WENO5), because of the cut cells at the walls. On the box the constant is exact everywhere.

Straight and twisted forms differ here, on the same cells and with the same scheme. A flux velocity is a twisted form: it lives on the faces of the cells of a twisted density, but on the
other complex for a straight one. Orientation is therefore a factor of its own on mapped grids.

**Order of $L_X$ for smooth forms, 32² to 64² cells.**

- *Periodic box:* every scheme has its design order in the maximum norm, for every $k$ and hosting; TVD limiters drop to first order for $k \ge 1$, and PPM is at 2.3 to 3.1 for primal-hosted $k \ge 1$.
- *Wavy, periodic, flux velocity:* second order for WENO7-Z and TENO6, whatever the velocity order. This is a documented limit of
  DecLib++'s flux velocities on curved maps; vector velocities keep the order.
- *Open box:*

| Rate | $k=0$ p, d | $k=1$ p | $k=1$ d | $k=2$ p | $k=2$ d |
|---|---|---|---|---|---|
| maximum norm, WENO5-Z = TENO6 = MP5 = PPM | 3.0 | 2.0 | **1.0** | 2.0 | 2.0 |
| maximum norm, WENO7-Z | 3.9 | 3.1 | **1.0** | 2.9 | 1.9 |
| $L^1$, WENO5-Z | 4.2, 4.3 | 3.1 | 2.5 | 3.1 | 3.1 |
| $L^1$, WENO7-Z | 5.0, 5.1 | 4.5 | 2.3 | 4.2 | 3.2 |

**Moving jumps.** Periodic box, 64² cells, velocity (1, 1), one period, SSPRK3. *Loop:* $\alpha = d\max(0.3 - r, 0)$, a closed 1-form with a jump; relative $L^1$ error, energy over initial energy,
largest component over the initial one. *Patch:* a disc of $dx + \tfrac12 dy$, not closed. *Disc:* a 0-form jump.

| Scheme | loop $L^1$ | loop energy | loop max | patch $L^1$ | disc $L^1$ |
|---|---|---|---|---|---|
| centred | 0.509 | 0.987 | 1.51 | 0.449 | 0.484 |
| upwind | 0.829 | 0.248 | 0.51 | 0.637 | 0.651 |
| WENO5 | 0.127 | 0.918 | 1.02 | 0.133 | 0.159 |
| WENO5-Z | 0.115 | 0.915 | 1.00 | 0.123 | 0.154 |
| WENO7-Z | 0.095 | 0.934 | 1.00 | 0.103 | 0.132 |
| TENO6 | 0.091 | 0.946 | 1.01 | 0.095 | 0.121 |
| MP5 | 0.099 | 0.938 | 1.01 | 0.101 | 0.125 |
| PPM | 0.113 | 0.924 | 1.01 | 0.116 | 0.146 |
| MC limiter | 0.183 | 0.882 | 1.03 | 0.175 | 0.206 |
| superbee | 0.131 | 0.999 | **1.24** | 0.117 | 0.151 |
| WENO5-Z with BVD | **0.073** | 0.945 | 1.00 | 0.087 | 0.119 |
| WENO5, `bound: positive` | **0.583** | 0.498 | 0.93 | 0.285 | **0.433** |

- Superbee also raises the largest component of the patch by 16 %, but not that of the 0-form disc.
- $|d\alpha|$ of the loop stays below 1e-16 with every scheme, also the nonlinear ones.
- `bound: positive` limits the components of the form that is *reconstructed*. For a 0-form $f$ that is $df$, which has both signs, so the limiter damages even a
  nonnegative $f$. It is meant for densities. GEMINA should refuse or warn elsewhere (question 3).

One velocity, one resolution and one time step: these numbers choose what to study and are not results.

## D. What works today and what is missing

GEMINA's model has exact solutions (pullback along the flow map) for every degree and bundle, four families of
divergence-free velocities and one compressible one, inflow, transmissive and slip-wall faces, and 16 studies in the report. They check orders for smooth data, on rectilinear grids.

| | Gap | Where |
|---|---|---|
| 1 | Keys for DecLib++'s other schemes. Today `reconstruction` is `centered`, `upwind`, `weno3` or `weno5`. Missing: centred 4 and 6, WENO-Z, WENO7, TENO, MP5, PPM, slope limiters, BVD, epsilon and indicator choices, stencils, `geometric_carrier` | GEMINA |
| 2 | Density bounds: the ratio keys do nothing in this model because it has no carrier. Missing: `MixingRatio::volume()` with neighbourhoods, and a tracer carried by a density | GEMINA |
| 3 | Open boundaries on mapped meshes: refused with a `ConfigError` | GEMINA |
| 4 | Grids: only `annulus` and `perturbed-line` exist. Missing: `stretched` (orthogonal, non-uniform), `wavy` (smooth, not orthogonal, periodic or box), `jittered` | GEMINA; the maps exist in DecLib++ |
| 5 | Error norms, energy and component ranges on mapped meshes: no `FormMeasures` there, so no convergence study is possible | GEMINA |
| 6 | Initial data: forms $d\psi$ from a potential, exact to round-off; slotted cylinder; Jiang–Shu profile. Jumps need cell integrals accurate to better than the scheme's error | GEMINA |
| 7 | Diagnostics for every degree (section F.2) | GEMINA |
| 8 | Discrete fluxes that are divergence-free to round-off (from a stream function or vector potential), for the density bounds. Both `representation: flux` and `vector` exist | GEMINA, to be checked first |
| 9 | Stage-consistent inflow data (A2 in `TODO.md`): moving data reduce every scheme to second order in time | GEMINA |
| 10 | Data that disagree with the initial value at an inflow wall never enter, for primal-hosted forms with $k < n$: the wall's own cells follow the time derivative of the data and are not damped towards it (found with the report, section "Open boundaries") | DecLib++ or a penalty term in GEMINA |
| 11 | Figures of $k$-forms in the report (W5) | GEMINA |
| 12 | Constant forms on mapped grids for $0 < k < n$; closures at outflow and in cut cells; the speed of `LieDerivative` on mapped grids (9 to 14 times the box with vector velocities, open sides or jitter) | DecLib++ |

Gaps 1 and 4 are shared with the shallow water study (`thermal-shallow-water-study.md`, PR 87) and the study of the Hodge
Laplacian that is being planned. Whichever starts first adds them, once.

## E. What is compared

### E.1 Reconstructions

DecLib++'s study has already removed the dominated schemes (mapped weights, TENO7, minmod, van Leer and others). What stays:

| Group | Schemes | Role |
|---|---|---|
| Controls | upwind, centred 2, WENO3 | known failures; upwind is today's default |
| Linear | centred 4, 6 | no dissipation; smooth data only |
| Weighted | WENO5 (the best option GEMINA has today), WENO5-Z, WENO7-Z, TENO6 | main candidates |
| Limited | MC, superbee, MP5, PPM | "limiter" in the TVD and monotonicity-preserving sense |
| Sharpening | WENO5-Z with BVD | best on jumps; 2.3 to 2.5 times the cost of WENO5 |
| Truly multidimensional | block WENO5, block with Barth–Jespersen limiting | finalist stage only: 3.4 times the cost in 2D, 23 times in 3D |

That is 14 pencil schemes and 2 block schemes. WENO-CU6, CWENO, TENO5 and TENO8, Koren, and the directional and sector stencils are left to a later sweep unless a
result calls for them.

### E.2 Limiters, by degree

| Degree | Guarantee that exists | Compared |
|---|---|---|
| $k = 0$ | local range, with DecLib++'s `Monotone` (new on 2026-12-24) | none; `Monotone`; `SmoothExtrema` |
| $0 < k < n$ | none known, in DecLib++ or in the literature searched | the limited reconstructions of E.1, judged by F.2; `bound: positive` as a documented failure |
| $k = n$ | positivity; local or global range of the density for divergence-free flow | none; `positive`; volume ratio `local` with neighbourhoods `axis`, `star`, `block`; `relaxed`; `global`; the flux limiter of a step, at two Courant numbers |
| $k = n$, tracer | range of the mixing ratio, for any flow | ratio to the carrying density, the same bounds |

Density bounds are crossed with WENO5, WENO5-Z, MP5 and WENO5-Z with BVD only.

For $0 < k < n$ one idea is worth a test, for **closed** forms: limit the potential $\psi$ with `Monotone` instead of $\alpha = d\psi$. By question B.1 this is the
same scheme for 1-forms, so a closed one inherits the bound on its potential. It says nothing on the components of $\alpha$.

### E.3 Forms

Every $k$ from 0 to $n$ in 1D, 2D and 3D. Orientation and hosting (set by `grid_mapping`) give four cases per degree. On uniform boxes stage 1 checks whether
two of them suffice; on mapped grids all four run in stages 1 and 2 (section C), and the finalists use the two of `twisted-on-primal`, GEMINA's default for fluids. Bundle-valued forms (vector and covector fields) take part with
the finalists, because their components are transported by the same scheme plus a fiber term of second order.

### E.4 Grids and boundaries

| | Grid | Boundaries |
|---|---|---|
| G1 | uniform box | periodic |
| G2 | uniform box | inflow and outflow; slip walls |
| G3 | `stretched`*, ratio 2 | periodic; inflow and outflow |
| G4 | `wavy`*, amplitudes 0.05 and 0.1 | periodic |
| G5 | `wavy`* | inflow and outflow* |
| G6 | annulus | slip walls, periodic in angle; a sector with inflow and outflow* |
| G7 | `jittered`*, quarter cell | periodic |

`*` needs a gap closed. G7 is a stress test: no convergence is expected for $k \ge 1$ (section C), and the size of the error is the result. The perturbed grid line
serves the same purpose with one bad plane and stays a unit test.

### E.5 Held fixed, or varied alone

- **Time integrator:** SSPRK3 for jumps; SSPRK(10,4) with small steps for orders, so that space errors dominate. The CFL number is varied alone (stage 3): the limiters' guarantees and
  the compressive schemes depend on it.
- **Lie derivative:** `cartan`. `skew` only for $k = 0$, where DecLib++ has it on open grids.
- **Velocity order:** 2, 4 and 6 with one scheme; then 4 on G1 and G2. On mapped grids flux and vector velocities are compared at order 4.

## F. Test problems and measures

### F.1 Problems

| | Problem | Degrees | Grids | Tests |
|---|---|---|---|---|
| P1 | constant form, constant velocity | all | all | steadiness |
| P2 | smooth product of sines, translated | all | G1 to G5 | order |
| P3 | sine with critical points (Henrick, Aslam and Powers) | all, in 1D and 2D | G1 | order at extrema |
| P4 | Jiang–Shu profile, translated for 10 periods | 0, 1 in 1D | G1, G3 | jumps, long times |
| P5 | loop $d\psi$ with $\psi = \max(R - r, 0)$, velocity not aligned with the grid | 1 in 2D; 1, 2 in 3D | G1 to G7 | closed form with a jump |
| P6 | patch: a disc of a constant form | $0 < k < n$ | G1 to G7 | jump that is not closed |
| P7 | slotted cylinder, cone and cosine bell in solid rotation | $0$, $n$; as $d\psi$ for $k = 1$ | G1, G2, G6 | the classical comparison |
| P8 | reversing deformation, back to the initial form at $t = T$ | all | G1, G4 | filaments, mixing |
| P9 | loop and disc that leave through an open face, and enter through one | all | G2, G5, G6 | closures, reflections |
| P10 | compressible flow | $n$, tracer; $k = 1$ | G1, G4 | positivity, ratio bounds |

P5 in 2D uses the field-loop set-up of the magnetohydrodynamics literature ($R = 0.3$, domain $2 \times 1$, velocity (2, 1)), so that
the energy decay can be compared with published constrained-transport results. In 3D the 2-form is $d$ of a 1-form potential: magnetic induction in a given flow.

### F.2 Measures, for every degree

- **Error:** $L^1$, $L^2$ and $L^\infty$ of the difference of the cochains divided by cell measure, weighted with dual volumes. This needs no Hodge star, so it is the
  same on every grid. Reported for all cells, for cells more than four away from a boundary, and for the rest.
- **Range:** largest and smallest component against the exact range at that time, including inflow data (A5 in `TODO.md`); undershoot of a sign.
- **Structure:** $\max|d\alpha|$ of closed forms; $\|d L_X\alpha - L_X d\alpha\|$; circulations over the periodic cycles; for densities, the change of mass minus the boundary flux.
- **Dissipation:** energy over initial energy, against the exact value, and total variation in 1D.
- **Mixing** (P8): the filament and mixing diagnostics of Lauritzen et al. for correlated tracers.
- **Cost:** wall time per step, and error against wall time at equal error, not only at equal resolution.

Orders are judged from three resolutions; a rate from a jump is reported and never required.

## G. Stages

| Stage | Content | Runs (estimate) | Decides |
|---|---|---|---|
| 1. Properties | P1 and the structure measures; 16 schemes, 7 grids, all four cases of each $k$, one step; 1 and 4 ranks for a subset | 1,300 | bugs first; what may be compared once |
| 2. Smooth accuracy | P2, P3; 14 schemes, all $k$ in 2D, G1 to G4, 32² to 128² | 1,300 | orders; velocity type and order |
| 3. Jumps and limiters | P4 to P7, G1, 14 schemes, 64² and 128²; the bounds of E.2; CFL numbers | 800 | at most 5 finalists per degree |
| 4. Finalists | 5 finalists, all grids with and without boundaries, P5 to P10, 128² and 256²; bundles | 800 | the recommendation |
| 5. 3D | 3 finalists, $k = 0$ to 3, G1, G2 and G4, P2, P5 and P8, 32³ and 64³ | 200 | whether 2D conclusions carry over |
| 6. Cost | finalists, three repeats, one quiet machine | 100 | error against time |

- **Estimate.** A period at 64² cells took 0.7 s on one core in the probe. That gives about 6 s at 128² and 45 s at 256²; mapped grids are counted as three times as expensive, and 64³ as two to
  three minutes. Stage 2 needs small steps and takes about 10 core hours, stage 4 about 18, stage 5 about 9, and all stages about 40. Compiling kernels comes on top and is not included.
- **Where.** On GitHub CI through the report tooling, one dispatched run per stage. Stage 6 needs one machine.
- **A scheme leaves** when it breaks a property expected to be exact, or is beaten in error *and* cost by one other scheme on every problem of its stage. The reason is
  recorded. Controls stay throughout.
- **Finalists are chosen per degree.** If the same ones win for all degrees, that is a result (question B.1).

## H. Order of work

**Superseded in part (2026-12-24):** [advection-prerequisites.md](advection-prerequisites.md) has the detailed plan of steps 1, 2, 4 and 5. The grids of step 4 are built by the Hodge Laplacian study (PR 90).

One pull request per step, on Chris's go, each with tests, documentation and its study pages.

| Step | Content | Needs |
|---|---|---|
| 1 | Keys for DecLib++'s reconstructions and for density bounds (gaps 1, 2); the check on `bound: positive`; shared by all models that call `make_transport_scheme` | |
| 2 | Measures for every degree, interior and boundary errors apart (gap 7); initial data (gap 6); **stage 1 on G1, G2** | 1 |
| 3 | **Stages 2 and 3 on G1, G2**; first findings | 2 |
| 4 | Grids `stretched`, `wavy`, `jittered` (gap 4), measures on mapped meshes (gap 5), fluxes from a potential (gap 8); **stages 1 and 2 there** | 2 |
| 5 | Open boundaries on mapped meshes (gap 3); stage-consistent inflow data (gap 9), the inflow wall (gap 10) | 4 |
| 6 | **Stage 4**, with figures of forms (gap 11) | 3, 5 |
| 7 | **Stage 5** (3D) | 6 |
| 8 | **Stage 6**, recommendations, changed defaults, theory and user guide | 6, 7 |

DecLib++'s gaps (gap 12) are not steps here. The study measures how much they matter and records them in `TODO.md`; the most useful outcome would be evidence on whether constant
forms with $0 < k < n$ on mapped grids are worth an operator of their own.

**Report and slides** (Chris, 2026-12-23). The study is written up as a LaTeX report with the numerical scheme and the results, `reports/advection/report.tex`, and as Beamer slides, `reports/advection/slides.tex`.
Their first edition has the scheme and results of DecLib++'s operators in 2D. Steps 3, 4, 6, 7 and 8 each update both. Tables and figures come from the data files, so an update is a rerun and a revision of the text.

**Verification report.** It gets a section "Advection study" with the property table, one page per stage, and error against wall time. CI on `main` keeps a small subset
(finalists, one resolution less, under ten minutes). The recommendation goes into the user guide's section on transport, and the theory page gains what limiters mean for each degree.

## I. Risks

- **Compile time.** Each new combination of scheme, degree and grid type compiles kernels. A cold CI run took over an hour before. Stages run separately, so that the kernel cache survives.
- **The exact solution may limit the error.** Cell integrals of jumps and of mapped cells must be better than the best scheme. Step 2 tests this by doubling the quadrature.
- **The boundary closure hides the scheme.** Hence the split errors, and problems whose features cross the interior first.
- **Too much to read.** Every page opens with its conclusion, and tables show finalists and controls only; the rest is in the data files.

## J. Not in this plan

- New schemes, closures or limiters in DecLib++.
- Advection with diffusion (N5), nonlinear transport, and transport inside the Lie–Poisson models, beyond handing them the recommendation.
- Semi-Lagrangian, implicit-in-time and discontinuous Galerkin transport.
- Repeating DecLib++'s dispersion, Jacobian and density studies.

## K. Questions, with recommendations

None blocks steps 1 to 3.

1. **Is the short list of E.1 right?** Recommended: yes, 14 pencil schemes and 2 block schemes, reduced to 5 finalists per degree.
2. **Wait for `Monotone` and the relaxed bounds of DecLib++'s local-bounds plan?** Recommended: no. Start now, and rerun the 0-form and density rows of stage 3 when they land.
3. **What should GEMINA do with `bound: positive` on forms that are not densities?** Recommended: a `ConfigError` that says why. This would break configurations that use it, if there are any.
4. **Fix the inflow order reduction (A2) as part of the study?** Recommended: yes, in step 5. Without it, moving inflow hides every scheme above second order unless the step is tiny. It was deferred on 2026-12-13.
5. **How much 3D?** Recommended: finalists only, up to 64³.
6. **Bundle-valued forms?** Recommended: finalists only. The request names $k$-forms.
7. **Change the defaults?** This model's is `upwind`. Recommended: change it at the end of the study; for the fluid models only after their own checks.

## L. Sources

**Programs.** The probe, its raw output and its build file are in the project files under `advection-study/`: `support.txt` (what runs), `fs*.txt`, `jit*.txt` and `tw.txt`
(constant forms), `ordmax.txt` and `ordl1.txt` (orders), `loop.txt` and `pos.txt` (moving jumps). They used DecLib++ `ee7c734`, one thread.

**In the repositories.** DecLib++: `tools/studies/extrusion-reconstructions/FINDINGS.md`, `plans/TODO-local-bounds-limiting.md`. GEMINA-DEC: `docs/theory/advection.md`, `TODO.md`
(A2, A3, A5, G1, W5), `plans/thermal-shallow-water-study.md` (PR 87).

**Literature.**

- Transport of discrete forms: [Mullen et al., 2011](https://arxiv.org/pdf/0912.1177) (1-forms in 2D, periodic, upwind and WENO7);
  [Heumann and Hiptmair](https://arxiv.org/pdf/1001.1031) and their [stabilized Galerkin methods for magnetic advection](https://www.numdam.org/articles/10.1051/m2an/2013085/) (1-forms in 2D).
- Field loop and constrained transport: [Fromang et al., 2006](https://arxiv.org/pdf/astro-ph/0607230), after Gardiner and Stone;
  [Teyssier et al., 2006](https://arxiv.org/pdf/astro-ph/0601715) (kinematic dynamos); [high-order constrained transport](https://arxiv.org/pdf/1711.07439).
- Transport tests and mixing diagnostics: [Lauritzen et al., 2012](https://gmd.copernicus.org/articles/5/887/2012/).
- Constant states on curvilinear grids: [free-stream preserving WENO](https://arxiv.org/pdf/1811.06325) and [a later variant](https://arxiv.org/pdf/2101.05886).
- Order reduction with inflow data: Carpenter, Gottlieb, Abarbanel and Don, 1995.

The search for this plan found no theory of limiters for $0 < k < n$. It was a search, not a survey.

## M. What stages 1 to 3 found on the uniform periodic box

2026-12-25. About 2,500 runs, an hour on four cores in a cloud session instead of CI. Details, tables and figures: section 6 of `reports/advection/report.tex`;
data: `reports/advection/data/model-*.csv`; runner: `reports/advection/code/model_runs.py`.

- **Stage 1.** Constant forms stay constant and closed forms closed, to round-off, for all schemes and degrees in 1D to 3D. Of the four cases per degree two suffice on
  a uniform box: forms on the same complex have identical errors. One and four processes agree in all digits stored.
- **Stage 2.** Every scheme has its order for every degree on a sine. On the critical sine (P3) 0-forms lose one to three orders with WENO5-Z, WENO7-Z and TENO6, because
  the scheme reconstructs $df$, which is flat there; WENO5 and MP5 do not. In a flow with shear velocity order 2, the default, makes WENO7-Z no better than WENO5;
  order 4 is enough.
- **Stage 3.** The answer to question B.1 is yes: the same schemes lead for every degree. **Finalists for all degrees: WENO7-Z, TENO6, MP5, WENO5-Z, WENO5-Z with BVD**, with WENO5
  as reference and upwind and superbee as controls. WENO3, MC, PPM and the centred schemes leave.
- **Bounds.** All of them hold to round-off. For densities the global bound and the flux limiter go on; among the local bounds of volume ratios the block neighbourhood is
  the most accurate. For 0-forms `Monotone` costs 27 to 39 % on the slotted cylinder, and `SmoothExtrema` restores smooth peaks.
- **Step.** After ten periods the error of SSPRK3 dominates above a Courant number of about 0.4.

What was done differently: the runs were local, not on CI; blocks took part in stage 1 only; P2 and P3 ran with velocity orders 2 (4 and 6 for the centred schemes), which is exact for
their constant velocity; the comparison of bounds has one more row, `smooth-extrema` for densities. $L^\infty$ rates of 1-forms in the vortex are not yet asymptotic at 128².

`velocity_order` defaults to 4 since then (Chris, 2026-12-25). In a vortex, whose fluxes by quadrature are not exactly divergence-free, the density bounds are exceeded by up to
3e-7 with either order (A15; since 2026-12-30 the fluxes are `d` of the stream function and have no divergence).

## N. What stages 1 to 3 found with walls, inflow and outflow

2026-12-25. About 1,500 runs on open boxes and between slip walls (grid G2), two hours on four cores. Details: section 7 of `reports/advection/report.tex`; data:
`reports/advection/data/model-walls_*.csv`; the stages `walls_...` of the runner.

- **Stage 1.** Constant forms with their own inflow data stay constant to round-off. Closed forms that leave stay closed, except with the centred schemes, which read exterior values at
  outflow walls too, and to 6e-6 only with WENO5. Between slip walls an interpolated velocity broke closedness and mass slightly (TODO A16, fixed since: `close_slip_walls()`).
- **Stage 2.** 0-forms keep their order up to the wall. 1-forms and densities on the primal complex are third order there, fifth with WENO7-Z, whose largest error is 400 times smaller. On the
  dual complex they are second order with every scheme, because of the cut cells. TENO6 loses its order near walls and carries the error inside.
- **Stage 3.** Forms enter and leave cleanly with all upwind-biased schemes, and the ranking is that of the periodic box. On the dual complex 1-forms overshoot by 7 to 20 % in the cut cells.
- **Bounds.** All of them hold at inflow and outflow walls, after a repair in DecLib++ (its pull request 237): bounded 0-forms on dual vertices had read inflow data with the wrong weight.
- Data that jump need `stage_data: exact`; the stage-consistent default overshoots there.

What was done differently: on the dual complex only WENO5 and WENO7-Z ran the orders at 128², since these runs have no generated kernels; the discs that enter have a constant velocity.

**Next:** the periodic grids G3, G4 and G7 in the model (section O).

## O. What stages 1 to 3 found on stretched, wavy and rough grids

2026-12-26. About 3,000 runs on five periodic grids (G3, G4 in three forms, G7), four hours on four cores. Details: section 8 of `reports/advection/report.tex`; data:
`reports/advection/data/model-grids_*.csv`; the stages `grids_...` of the runner.

- **Stage 1.** Closed forms stay closed on every grid, and constant 0-forms are exact. Constant 1-forms and densities converge on smooth grids and do not on the rough one. The geometric
  carrier makes constant densities exact, on the rough grid only with a flux velocity.
- **Stage 2.** A flux velocity makes every scheme second order. With a vector velocity fifth-order schemes keep their order; WENO7-Z and TENO6 fall to that of the velocity, four, for
  1-forms and densities. On the rough grid only 0-forms converge.
- **Stage 3.** The ranking of the box holds on smooth grids, and both forms of the velocity give the same errors for jumps. On the rough grid a flux velocity makes 1-forms 1.8 to 5 times worse.
- **Bounds.** All of them hold on every grid. On the rough grid the flux limiter needs the carrier to be as good as the global bound.
- **Round-off.** On the rough grid WENO7-Z, WENO5-Z and, weakly, TENO6 amplified round-off on a constant density with the carrier (TODO A17, fixed since: DecLib++ scaled the densities twice in the smoothness indicators, its pull request 263). With the repair constants hold with every scheme, and WENO5, WENO5-Z and TENO6 are more dissipative there. MP5 is the choice on such grids.

What was done differently: the orders end at t = 0.25; the finest grids ran with fewer schemes where no generated kernels exist (vector velocities on maps, the rough grid); a stage `grids_drift` was added.

**Next:** stage 4, long runs and the finalists in the harder flows, then three dimensions.

## P. What stage 4 found: the finalists in long runs and harder flows

2026-12-26. 577 runs with WENO5 and the five finalists (P5 to P10 and bundles), five to six hours on four cores. Details: section 9 of
`reports/advection/report.tex`; data: `reports/advection/data/model-finalists_*.csv`; the stages `finalists_...` of the runner.

- **Filaments** (reversing deformation, periods 1 to 4). TENO6 has the smallest errors for every degree, on the box, between slip walls and on every smooth
  grid, and overshoots most (up to 30 %). MP5 and WENO7-Z follow. On the rough grid the schemes come closer together and MP5 is within 10 % of the best.
- **Ten crossings.** WENO7-Z is the steadiest: smallest errors for the 0-form and the loop at 128², and nearly the smallest for the density. BVD loses its lead: its loop error
  triples, and its density overshoots by 71 %. A long run with BVD needs a bound.
- **TENO6 is not safe for smooth 1-forms on mapped grids.** Centred transport of 1-forms is unstable on the wavy grid (order six grows by 1e28 in ten crossings), and TENO6 has
  too little dissipation where data are smooth. Its error ends six times above WENO5's. Step, order and form of the velocity do not matter; WENO7-Z is stable (stage `finalists_growth`).
- **Compressible flow.** WENO7-Z is the most accurate for smooth forms, 15 to 20 times better than WENO5 on the box. `positive` holds and costs little.
- **256² cells.** The ranking stays, and WENO7-Z passes MP5.
- **Bounds.** They hold in filaments too. The flux limiter costs 4 to 7 % and makes BVD more accurate.
- **Vector and covector fields.** Second order when smooth, with every scheme, because DecLib++'s velocity gradient was. Since 2026-12-30 it is fourth order, the runs were repeated, and WENO7-Z converges at 5.4 to 5.7 (since 2027-01-02 also for a flux on a mapped grid, next to walls, and for the adjoint fiber term on periodic grids). Discs rank as scalar forms do.
- **A bug.** TENO6 could divide zero by zero where data are constant up to round-off, since negative round-off in the smoothness indicators made
  all of them zero at once. WENO-CU6 had the same weakness. Fixed in DecLib++ (pull request 239).

What was done differently: open boundaries were left to section N; the mapped grids ran at 64² only, and at 256² only WENO5, WENO7-Z and MP5. The mixing
diagnostics for two correlated tracers were left out, because the model has no initial profile that is a nonlinear function of another tracer.

**Next:** stage 5, three dimensions, with the finalists WENO7-Z, TENO6 and MP5.

## Q. What stage 5 found: three dimensions

2026-12-26. 281 runs with WENO5, WENO7-Z, TENO6 and MP5, for all four degrees, up to 64³ cells on the box and 32³ on the wavy grid. Details: section 10 of
`reports/advection/report.tex`; data: `reports/advection/data/model-solids_*.csv`; the stages `solids_...` of the runner.

- **What two dimensions showed carries over.** Closed 1-forms and 2-forms stay closed on every grid, so a magnetic field stays free of divergence. Constant 1-forms and 2-forms are lost
  on rough grids (1 % and 2 % after a step). Every scheme has its order on the box for all degrees; on the wavy grid a vector velocity keeps it and a flux gives second order.
- **Jumps.** TENO6 has the smallest errors for a ball, and WENO7-Z for closed forms at 64³. 0-forms are the hardest and densities the easiest, with 1-forms and 2-forms between.
- **Thin sheets.** TENO6 has the smallest errors, 22 to 40 % below WENO5 at 32³ and up to 43 % at 64³, with MP5 close behind and WENO7-Z between. Slip walls change nothing. On the wavy grid
  the errors are 37 to 110 % larger. Forms enter and leave through open walls cleanly.
- **Bounds** hold to round-off for 0-forms and densities. The flux limiter costs up to 6 %, the global bound up to 26 %, the bounds of 0-forms 6 to 21 %.
- **TENO6 is not safe for smooth 1-forms on mapped grids** in three dimensions either: at 32³ its error after five crossings is eight times that of WENO7-Z. Centred transport of 2-forms is unstable there too.

What was done differently: transport on wavy grids and with walls has no generated kernels and is about ten times slower, so the runs with walls took WENO5 and WENO7-Z only, the thin sheets on
the wavy grid WENO7-Z and TENO6, and at 64³ TENO6 has degrees 0 and 1 and MP5 degree 0. A deformation of period 3 winds the ball into a sheet too thin for 32³ cells and says nothing.
The time-dependent velocity was integrated over the cells anew in every stage and took most of the time of these runs; the model now integrates it once and scales it.
MP5 took three to five times as long as WENO5 in the thin sheets though it costs the same for smooth data. Section R measures it there too.

**Next:** stage 6, error against cost on a quiet machine.

## R. What stage 6 found: error against time

2026-12-27. 684 runs of error against time with WENO5, WENO5-Z, WENO7-Z, TENO6 and MP5 (and BVD in 2D), for every degree in 2D and 3D, and 132 of the time of a step with bounds, on mapped
grids and between walls; three repeats of each. Details: section 11 of `reports/advection/report.tex`; data: `reports/advection/data/model-cost_*.csv`; the stages `cost_...` of the runner.

Repeated on 2026-12-30 with item A19 done (walls and MP5's limiter); the numbers are the new ones.

- **Smooth forms.** WENO7-Z needs at most 17 % of the time of WENO5 for the same error.
- **Filaments and sheets.** MP5 needs 6 to 16 % of it, less than every other scheme for every degree. TENO6 needs 9 to 70 %: it has the smallest errors on a given grid, but costs three times as much as WENO5 in 3D.
- **WENO5-Z is faster and more accurate than WENO5** for every degree on smooth grids. It stays behind for smooth 0-forms with flat points, and is much less accurate than MP5 for densities on rough grids.
- **MP5** takes 0.4 to 0.7 times as long as WENO5, smooth or not. Before, it took 1.5 to 2.2 times as long in filaments and sheets: its kernel had thousands of nested branches. DecLib++ now limits
  the value with minima and maxima.
- **BVD** costs four to eight times as much as WENO5 and does not pay for it.
- **Periodic mapped grids** now cost what the box costs: DecLib++ generates kernels for them since its pull requests 236 and 241. Slip walls cost 1.3 to 3.8 times as much; before
  they cost 4 to 14 times as much, since the model integrated the velocity over the faces anew at every stage. The first edition blamed DecLib++'s kernels, wrongly.

What was done differently: no quiet machine was at hand. Two runs went side by side on a shared one; repeats differ by 14 % in the median. In 3D the grids end at 48³ for 0-forms and densities and at 32³ for the others.

**Left.** Chris made `weno5-z` the default reconstruction of `prescribed-advection` (2026-12-27), in place of the first-order `upwind`; `weno7-z` would need a wider stencil than the default mesh has.
The brackets of the other models keep `upwind`, since the study did not cover them. On rough grids name `mp5`. The user guide says which scheme to take for what. The items the study left to the codes
were A15 to A19 of `TODO.md`; what remains of A15 and A18 is there. Since 2027-01-02 a flux velocity is fourth order on mapped grids, like a vector; the runs of this study predate that.
