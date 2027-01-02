# Plan: a detailed study of the Maxwell model

2026-12-24. A plan, not documentation. Steps 1 to 4 and stage 4 are done (section D has the state, `reports/maxwell-study/` the results). Read against GEMINA-DEC `da75903` and DecLib++ `ee7c734`.
"Measured" marks numbers obtained for this plan with a small probe of DecLib++'s operators or a small GEMINA run (section M); other
numbers are cited, and "expected" marks what the study has to check.

Chris asked for a detailed study of the Maxwell model that compares a variety of Hodge stars and time stepping methods, on rectilinear and mapped
grids, with and without boundaries, and that also covers the dissipative Maxwell equations and the options for discretizing their metric bracket.

## A. Summary

- **Two different studies.** Without dissipation the problem is linear, and star and integrator can be judged by eigenvalues, stability limits and work.
  With dissipation the state gains an entropy, the bracket depends on the temperature, and the question is which weight keeps which property.
- **The star must be chosen as a pair.** One step applies a star to $D$ (giving $E$) and one to $B$ (giving $H$). Every non-diagonal star is sparse in one
  direction and a solve in the other, so the usual choice needs one Krylov solve per step. Making both directions sparse is safe at order 2 with the metric-averaged star.
  With the Galerkin mass stars it falls back to second order with larger errors, and at higher order with walls it loses energy conservation (section C).
- **First candidates, from the measurements:** `Full` on uniform periodic boxes (no solve), `Sbp` on rectilinear and orthogonal grids, collocation on other
  mapped grids, Galerkin differences (MGD) as the accuracy reference, and the diagonal and metric-averaged stars as the second-order baselines.
- **The metric bracket does not carry over to a non-diagonal star by itself.** Today the electric field does not feel the temperature when
  the conductivity is constant, as in the continuum. With a non-diagonal star the obvious weights lose that. Placing the force at quadrature points
  keeps it, together with symmetry, degeneracy and positivity (section E, checked on a 1D prototype).
- **GEMINA needs code first.** When this was written the energy and the bracket had the diagonal star hard-coded, and there were no exact solutions on mapped grids
  (both closed since, except the bracket's star); splitting cannot combine a staggered method with the metric bracket. Section D lists the gaps.
- **Size.** Seven stages, about 1,100 runs, a rough 60 core hours; eight pull requests (section I). The first three answer the questions without dissipation on
  rectilinear grids.

## B. Questions and what is expected

Each expectation is there to be refuted.

1. **Which star gives a requested error most cheaply?** *Expected:* order 4 beats order 2 on smooth fields even with a solve per step; order 6 pays only on
   periodic or very smooth problems.
2. **How much of that survives a mapped grid, a wall, a material jump?** *Expected:* smooth maps keep the order, walls cost some stars an order or more (measured: `Full` falls to 3) and others none, and
   a jump in the material reduces every star to second order at best.
3. **Must the time integrator match the star?** *Expected:* yes. With a second-order integrator the time error soon dominates an order-4 star, so
   order-4 staggered methods are the natural partners. At order 2 the space and time errors of Störmer–Verlet partly cancel, which flatters it on uniform grids.
4. **When do implicit methods pay?** *Expected:* only when a few small cells set the step (an annulus with a small inner radius, strong stretching, a high contrast in the medium), or with stiff dissipation.
5. **Which invariants survive which combination?** *Expected:* $dB = 0$ and the charge $dD$ to round-off for every star, grid and integrator, because $dd = 0$ does not see
   the star. Energy needs a symmetric pair of stars; with a Krylov solve it holds to the solver tolerance.
6. **Which form of the metric bracket is most accurate and robust, and does it matter?** *Expected:* the placement of the weight matters at strong temperature contrasts and
   for high-order stars. For small contrasts the choices differ by $O(h^2)$.
7. **Which integrator handles stiff dissipation and still conserves energy?** *Expected:* the energy-conserving midpoint method conserves, but rings when
   $\sigma\,\Delta t/\varepsilon \gg 2$, where its amplification factor tends to $-1$. An L-stable method damps, but does not conserve energy exactly. A split with an exact Ohmic step could do both.

**The result** is a recommended star, integrator and bracket form per type of grid and boundary, a table of which combination keeps which property, and new
defaults where the evidence supports them.

## C. What was measured for this plan

### C.1 Star pairs

3D, Yee layout, unit cube (the annulus: a quarter ring, $1 < r < 2$), one core. For each star the probe builds $B_t = -dE$, $D_t = dH$ with $E = \star D$ and
$H = \star B$ and reports:

- **energy**: whether $|dH/dt|$ vanishes at a random state (yes: at most 3e-14 relative);
- **eigenvalue error** of one exact mode, from its Rayleigh quotient, on the larger grid, with the order between the two grids. The quotient is close to the discrete eigenvalue, not equal to it;
- **limit**: the largest stable $c\,\Delta t/h$ of leapfrog, $h = 1/N$;
- **solve**: Krylov solves for the two stars of a step.

"both sparse" means that the metric of the edge pair sits on the dual side (`sparse_from[1] = Dual`), so neither star needs a solve.

| Star | Uniform, periodic (8 to 10 cells) | Uniform, conducting walls (14 to 18) | Limit (periodic) | Solve | Energy |
|---|---|---|---|---|---|
| diagonal (Yee) | 3.3e-2, 2.0 | 2.5e-3, 2.0 | 0.577 | no | yes |
| Whitney | 3.3e-2, 2.0 | 2.5e-3, 2.0 | 0.333 | yes | yes |
| Whitney, both sparse | 9.4e-2, 1.9 | 1.3e-2, 2.0 | 1.000 | no | yes |
| discrete geometric | 3.3e-2, 2.0 | 2.5e-3, 2.0 | 0.408 | yes | yes |
| discrete geometric, both sparse | 9.4e-2, 1.9 | 1.3e-2, 2.0 | 1.000 | no | yes |
| `Pam` 4 | 1.5e-2, 1.7 | 1.9e-3, 1.6 | 0.424 | no | yes |
| `Full` 4 | 1.7e-3, 3.9 | 3.1e-4, 3.0 | 0.509 | no | yes |
| `Sbp` 4 = collocation 4 | 1.4e-3, 3.9 | 3.7e-5, 4.7 | 0.495 | yes | yes |
| MGD 4 | 1.6e-4, 5.8 | 8.2e-8, 6.1 | 0.352 | yes | yes |
| MGD 4, both sparse | 4.9e-2, 1.1 | 4.9e-3, 2.0 | 0.805 | no | yes |
| collocation 4, cross-paired, both explicit | 1.4e-3, 3.9 | **1.1e-2, 1.0** | 0.495 | no | **periodic only** |
| MGD 4, cross-paired, dual side | 4.6e-4, 5.7 | **3.3e-2, 1.0** | 0.291 | no Krylov | **periodic only** |
| `Full` 6 | 1.0e-4, 5.9 | 2.3e-4, 3.0 | 0.476 | no | yes |
| `Sbp` 6 = collocation 6 | 8.2e-5, 5.9 | 5.2e-7, not yet regular | 0.465 | yes | yes |
| MGD 6 | 9.8e-7, 9.6 | 5.9e-12, 11.6 | 0.358 | yes | yes |

On a uniform box the metric-averaged star is the diagonal one. The other two grid types (stretched: $x + 0.1\sin 2\pi x$ per axis; wavy: $\xi + 0.04\prod_b\sin 2\pi\xi_b$):

| Star | Stretched, periodic (10 to 14) | Annulus, walls (10 to 14) | Wavy, periodic (10 to 14) | Wavy, walls (14 to 18) | Limit on wavy, periodic |
|---|---|---|---|---|---|
| diagonal | 2.6e-2, 1.9 | 4.0e-3, 2.0 | refused | refused | – |
| Whitney | 3.0e-2, 2.0 | 4.3e-3, 2.0 | 2.0e-2, 2.0 | 3.2e-3, 2.0 | 0.319 |
| discrete geometric | 2.5e-2, 1.8 | 4.8e-3, 2.0 | 1.7e-2, 1.9 | 2.6e-3, 2.0 | 0.386 |
| metric-averaged | 2.6e-2, 1.9 | 4.0e-3, 2.0 | 1.6e-2, 2.0 | 2.5e-3, 2.0 | 0.541 |
| metric-averaged, both sparse | 2.6e-2, 1.9 | 4.0e-3, 2.0 | 1.3e-2, 2.1 | 1.0e-3, 2.1 | 0.520 |
| `Sbp` 4 | 1.5e-3, 3.8 | 7.7e-5, 5.1 | refused | refused | – |
| collocation 4 | 1.5e-3, 3.8 | 7.7e-5, 5.1 | 6.4e-5, 4.2 (12 to 18) | 6.8e-5, 4.9 (10 to 14) | 0.458 |
| collocation 4, `Split` | 9.7e-4, 3.8 | not run | 4.4e-4, 3.7 (8 to 12) | 3.5e-5, 2.5 (10 to 14) | 0.465 |
| collocation 4, cross-paired, both explicit | 1.5e-3, 3.8 | not run | 6.4e-5, 3.4 (12 to 18) | not run | 0.439 |
| MGD 4 | 5.5e-4, 5.4 | 2.9e-7, 6.2 | 2.7e-4, 5.4 (8 to 12) | 1.2e-5, 5.6 (10 to 14) | 0.343 |
| collocation 6 | 8.2e-5, 5.7 (12 to 18) | not run | 6.9e-6, 5.6 (12 to 18) | not run | 0.429 |

`Pam` and `Full` are refused on every map. Limits are power iterations of 20 to 150 steps, so they may be a few percent high.

What this says:

1. **"Both sparse" is only right when the pairing is the identity.** The mass matrix from the dual side returns weighted values, not edge integrals, and the derivative
   then acts on the wrong quantity. At order 2 with the metric-averaged star this does not happen. With Whitney, discrete geometric and MGD stars it costs a factor of 3 to 5 in
   error at order 2, and all of the gain at order 4.
2. **The cross-paired star on the primal side gives the same eigenvalues as its mass star** (equal to three digits for MGD 4 and collocation 4 with walls): the two are the same scheme in other
   variables. With walls the cross pairing as probed does not show the conserved energy (rate 1e-2), and the mass form does. The study therefore uses the mass form.
3. **Walls break the explicit high-order pairs**, for collocation as DecLib++'s study found (`tools/studies/cross-paired-collocation/FINDINGS.md`, 7.4 to 7.6) and, measured
   here, for MGD too.
4. **`Pam` is second order** in this use, since its edge values are point values. `Full` is the one to compare.
5. **Cost of the solves.** Time for both stars, $14^3$ cells, wavy with walls: metric-averaged both sparse 0.5 ms ($18^3$), collocation 13 ms, MGD 174 ms. On the uniform box MGD needs 3 ms ($18^3$), because
   its solve is exact there. These are single timings on a busy machine: only the orders of magnitude count.

These are eigenvalue errors on small grids for one mode. They choose what to run and are not results.

**Added after the first time-dependent runs** (`reports/maxwell-study/`, first edition):

6. **Eigenvalue errors flatter high order.** They scale like the square of the field error. On the wavy grid with walls and $14^3$ cells, collocation 4 is 60 times better than the metric-averaged star in the
   eigenvalue, but 4.5 times better in the fields. In that case the metric-averaged star from the dual side with Störmer–Verlet reaches the same error in *less* time than collocation 4. Expectation B.1 fails there.
7. **Walls must be imposed before the star is inverted.** GEMINA's formula $E = P\star D$ is right for the diagonal star. For a star that couples wall edges to interior edges it conserves energy but falls to first order or
   less on the wavy grid. The right form solves $(P M_1 P)E = P D$. The table with walls above describes that form. For a star from the dual side it needs a solve for the wall values, so "both sparse" is not free of solves on `wavy` with walls.

### C.2 What GEMINA runs today

| | Uniform box | Annulus | Perturbed line |
|---|---|---|---|
| Maxwell, Störmer–Verlet | yes | yes; shadow energy to 5e-15, $dB$ and charge to 1e-18 | refused: the diagonal star needs an orthogonal grid |
| `dissipative-em`, `energy-conserving` | yes | yes; energy to 7e-15 | refused, same reason |
| `error_D`, `error_B` | yes | **reported but meaningless**: the exact solutions assume a box, and nothing refuses them | – |

Splitting: `dissipative-em` in one group and `model` in the other runs with Runge–Kutta or diagonally implicit methods. With `stormer-verlet` for the Maxwell group it is refused
("staggered integrators do not support metric brackets"), although that group has none, and with `energy-conserving` for the bracket's group too.

One-core times without compilation: Störmer–Verlet 0.47 s ($16^3$) and 3.6 s ($32^3$) per 100 steps; with all four dissipative processes at $16^3$ and $\Delta t = 0.02$, 0.35 s per step
(energy-conserving, one stage) and 1.5 s per step (`sdirk2`).

## D. What is missing

**State on 2026-12-26.** Gaps 1, 1a, 2 (the part in GEMINA) and 3 to 6 are closed: the grids, the `hodge_star` block of `maxwell`
([PR 124](https://github.com/celdredsandia/GEMINA-DEC/pull/124)), and the errors of $E$ and $B$ with the annulus modes
([PR 128](https://github.com/celdredsandia/GEMINA-DEC/pull/128)). Together these are the code of step 1 and of step 4.
Stages 1 and 2 have been run on all grids together, so steps 2 and 4 are done, with these departures from the plan: Galerkin differences of order 6 are left out on
mapped grids and those of order 4 stop at $14^3$ cells there (run time); the finalists are diagonal, Whitney, metric-averaged from the dual side, `Full` 4, collocation 4 and 6,
and Galerkin 4.

**State on 2026-12-27.** Stage 3 (step 3) is done, with these departures: `averaged` on the wavy grid joins the diagonal star and collocation 4 and 6; two grids with a few small cells were
added for question B.4; the split methods wait for step 8. Answers: the integrator must match the star (B.3), and the partner of a high-order star is `leapfrog-me4`, not a splitting. No implicit method
pays without dissipation, not even with cells 17 times smaller than the mean (B.4), because its Krylov iterations grow with the step. That needs gap 8 together with a preconditioner before it can be judged fairly.

Stage 4 is done too, on P6 (50 crossings of a periodic box, not mapped), P7 ($10^5$ steps, once $2\cdot10^4$, from a cavity mode and round-off instead of random fields), P8 and P9, with exact solutions. The Hertzian dipole and the interface on a
curved grid line are left out. It found that the metric-averaged and collocation stars were first order with a jump of the material on a grid plane; they now average the two sides.
It also found that the Blanes–Moan splittings were second order with a source, and corrected that.

**State on 2026-12-28.** Stage 6 (step 6) is done with W0 and W1 on the finalists, on G1, G2, G4 and G5: D2 and D3 for each process, D5, D6 and a hot spot of one cell. Answers: at a uniform temperature every process has the order of the star.
W1 falls to second order as soon as $T$ varies, which the damping itself causes, but stays more accurate than W0 up to a temperature contrast of about 100. It stays the default. Heat conduction is of second order with every star. Entropy grew in every run.
Left out: W2 (not always positive) and W3 (no gain over W1 in E.2), which GEMINA does not have; W4 (step 7, needs DecLib++); a jump in conductivity, since the coefficients are numbers; and damping on the annulus, which has no exact solution in GEMINA yet.

Stage 5 (step 5) is done too: the pairs of stage 3 on a box, the wavy grid and a ring, on one core of a quiet cloud machine. The time is that of the steps alone, from the difference of two runs. High order pays at errors of a few percent on periodic grids and at every error on the ring.
On the wavy grid with walls the metric-averaged star with Störmer–Verlet is about twice as fast as collocation 4 down to 5e-4. The second-order stars win on a box with walls above 7e-4.

**State on 2026-12-29.** Stage 7 (step 8), the last, is done. Gap 7 is closed: `split` takes staggered methods for the waves, `energy-conserving` for the bracket alone, and the new `exact-ohmic` for conduction (split (c) of section G).
Answers: the split with `exact-ohmic` is 65 to 130 times cheaper than an energy-conserving step at the same error and second order, but RK4 is as fast and more accurate while $\sigma\Delta t/\varepsilon$ is below about 0.1. At 0.4 every split is wrong by 7 % or more, because $E$ is gone after the bracket's step and $B$ no longer diffuses.
Unsplit energy-conserving methods work to about $\sigma\Delta t/\varepsilon = 4$, SDIRK2 beyond. `leapfrog-me4` has a lower stability limit in a split, 3.23 instead of 5.69. The step that could do better, conduction solved together with the drift, is T11 in `TODO.md`.
Left out: the implicit methods with stars whose $E$ is a solve (T10, done since: `MaxwellStage`), and an exact step for the other processes.

**State on 2026-12-30.** Step 7 is done, in another form than planned (TODO X11). Instead of the factors of a star, DecLib++ gives its mass matrix with a weight at every vertex (`WeightedMass`): $M = \sum_v M_v$ with $M_v \ge 0$. `temperature: vertices` in `dissipative-em` gives every part the temperature of its vertex,
which cancels exactly. The fields then don't depend on $T$ and keep the order of the star. The runs are in the report, "The temperature at the vertices". Polarization relaxation keeps W1, and heat conduction is still of second order.

**Conductors, 2026-12-30.** T11 is done: `leapfrog-ohmic` solves the conduction in the step of $D$, by the midpoint rule (default) or exactly, and keeps the diffusion of $B$ for any $\sigma\Delta t/\varepsilon$. `conductivity` in `dissipative-em` takes a profile. Runs: `run_conductors.py`; report, "Good conductors, and a conductivity that varies in space". Left: the other processes in that step (T12).

| | Gap | Where |
|---|---|---|
| 1 | A `hodge_star` block in the `maxwell` energy: scheme, order, variant, which side is sparse, solver tolerance; and the same options for $E$ and $H$ separately. The initial condition and the forcing must use the same star, since with a mass star $D$ holds weighted values, not dual-face fluxes | `src/functionals/maxwell.cpp` (four places say `HodgeScheme::Diagonal`), `current` |
| 1a | Walls as an essential condition, $(P M_1 P)E = P D$, for every star that couples wall and interior edges (C.1, point 7); a test against an exact mode, since energy conservation does not detect the error | `src/functionals/maxwell.cpp` |
| 2 | `HighOrder` stars refuse any `Material`, also a constant one. Constant $\varepsilon$, $\mu$ must be plain factors; varying ones need collocation or a Galerkin star | GEMINA for constants; DecLib++ `TODO.md`, section 3, for the rest |
| 3 | Grids `stretched` and `wavy` | GEMINA; shared with the studies of advection (PR 88), shallow water (PR 87) and the Hodge Laplacian |
| 4 | Exact solutions as physical fields on every grid: the box modes under a map of the box to itself, and the annulus modes of section F. Refuse box solutions on the annulus | GEMINA |
| 5 | Errors of $E$ and $B$, not of $D$ and $B$: $D$ has different meanings for different stars. Norms on mapped meshes | GEMINA; the norms are also gap 5 of PR 88 |
| 6 | Largest stable step from the star: `cfl` refers to the shortest edge, and the limits of C.1 differ by a factor of three. Estimate the largest eigenvalue at the start and report it | GEMINA |
| 7 | Split with a staggered method for the Maxwell group and an implicit or exact step for the bracket (X4) | GEMINA |
| 8 | An implicit step in $E$: $(M_1 + \tfrac{\Delta t^2}{4} d^T M_2 d)E = \dots$ has no inner solve, while the present implicit methods would solve with the star inside each Krylov iteration | GEMINA |
| 9 | The bracket's star, weights and force placement (section E). **Done**: `hodge_star` in `dissipative-em` (default: the energy's stars) with the weight W1, and Fourier's law (`heat_law: fourier`). W4 as `temperature: vertices`, with DecLib++'s `WeightedMass` | `src/brackets/dissipative_em.cpp` |
| 10 | Cross-paired stars change the pairing of the state, and `MetriplecticSystem` always uses the topological one. Needed only for the explicit order-4 and order-6 pairs on periodic mapped grids | GEMINA, optional (question 6) |
| 11 | References in Python for the dissipative problems X9 and X11 (W3) | GEMINA |

## E. The metric bracket

### E.1 The structure to keep

The bracket is a sum over processes of $(\Lambda(a), W \Lambda(g))$ with forces $\Lambda_q = a_s dT - T da_s$, $\Lambda_j = a_s E - T a_D$, $\Lambda_H = a_s dE - T da_D$ and $\Lambda_E = a_s dH - T da_B$. Five
properties, and what each needs:

| | Property | Needs |
|---|---|---|
| S1 | symmetric (Onsager) | $W$ symmetric |
| S2 | conserves energy: $\Lambda(dH) = 0$ | both terms of a force use the *same* mean of a 0-form |
| S3 | entropy does not fall | $W$ positive semidefinite |
| S4 | fields do not feel $T$ when the $\hat C$ are constant (without thermoelectric coupling) | the mean of $T$ in the force cancels the $1/T$ in the weight |
| S5 | consistent and of the star's order for smooth $T$ | accurate means |

S1 to S3 hold for any positive weights, so every option below is thermodynamically admissible. S4 and S5 are where they differ.

### E.2 A non-diagonal star

With a diagonal star each dof has its own weight $\hat C|\star_{ii}|/\overline T_i$ and S4 is exact. With a mass matrix $M = R^T Q R$ ($R$ takes the dofs to quadrature points,
$Q > 0$ diagonal) the options for Ohmic conduction are:

| | Weight or force | S1, S2 | S3 | S4: relative error of $D_t$ at 10 %, 50 % and 99 % temperature contrast |
|---|---|---|---|---|
| W0 | diagonal star in the bracket only | yes | yes | exact with respect to that star, but second order |
| W1 | $\overline T^{-1/2} M\, \overline T^{-1/2}$ | yes | yes | 6e-4, 2e-3, 6e-3 |
| W2 | $\tfrac12(\overline T^{-1}M + M\overline T^{-1})$ | yes | **not guaranteed**: a $2\times2$ block of the Whitney mass matrix turns indefinite at a temperature ratio between 60 and 70 | 6e-4, 2e-3, 6e-3 |
| W3 | material star $R^T (Q/T) R$ | yes | yes | 5e-4, 2e-3, 5e-3 |
| **W4** | **force at the quadrature points:** $\Lambda_q = (R_0 a_s)(R E) - (R_0 T)(R a_D)$ with weight $\hat C Q/(R_0 T)$ | yes | yes | **exact (2e-16)** |

Measured on a 1D prototype (32 cells, order-4 deconvolution, stretched grid, temperature that alternates from vertex to vertex; `metric_weights.py`). W4 works because the temperature is one number per
quadrature point and cancels there. It needs the factors of the star, not only its matrix:

- `Sbp` and collocation on orthogonal grids are $S^T Q S$ already.
- Collocation with `Split` or `Collocated`, and Galerkin stars, are sums of small positive blocks per point, which works the same way with one temperature per point. The `Averaged` stencil has no such form on non-orthogonal grids.
- DecLib++ does not give out these factors. Its `WeightedMass` does the sum with a weight per vertex, also for the `Averaged` stencil while that is diagonally dominant (state on 2026-12-30).

**Processes differ.** Ohmic conduction, heat conduction and $\hat C_{HH}$ act on edges and faces of the primal complex, where the mass stars $M_1$, $M_2$ are sparse and factor. Polarization
relaxation $\hat C_{EE}$ acts on dual faces, where the star is $M_1^{-1}$: dense and without local factors. Options there: the star from the dual side (sparse, second order except when periodic), or W0.

### E.3 The other choices

| Choice | Today | Compared with |
|---|---|---|
| Mean of $T$ in the **weight** (free: S1 to S3 do not care) | arithmetic, which gives S4 | geometric and harmonic. For heat conduction the edge force is $T_1T_2[1/T]$ up to sign, so the weight $\kappa\lvert\star\rvert/(T_1T_2)$ gives **Fourier's law** with flux $\kappa\,dT$ exactly. That closed X6 (`heat_law: fourier`) |
| Mean of the 0-form in the **force** (must be the same in both terms) | cup product: edge ends; two opposite corners of a face | four corners of a face; order-4 interpolation (W4) |
| Placement | edges and faces, one force per dof | quadrature points (W4); whole cells, with one temperature per cell |
| Polarization relaxation | dual face identified with its primal edge | a force on dual faces with a proper wedge, once DecLib++ has one (X5) |
| Coefficients | constant numbers, `hat` or `ottinger` | profiles, averaged over the dual volume, harmonically or arithmetically, at a jump in conductivity |
| Walls | zero weight on wall edges, adiabatic | the same with stars that couple wall edges to interior ones: P first, then the star; check S2 |
| Internal energy | one entropy per dual cell | kept |

Not everything is crossed. E.2 is run for Ohmic conduction and $\hat C_{HH}$ with three stars, then the winner and W0 for all processes. Each choice of E.3 is varied alone from today's bracket.

## F. Grids, boundaries and problems

### F.1 Grids and boundaries

| | Grid | Boundaries | Stars |
|---|---|---|---|
| G1 | uniform box | periodic | all |
| G2 | uniform box | conducting walls on every side; on one axis only | all except the cross-paired |
| G3 | `stretched`*, cell ratio about 4 | periodic; walls | all except `Pam`, `Full` |
| G4 | `wavy`*, amplitudes 0.04 and 0.08 | periodic | non-orthogonal ones |
| G5 | `wavy`* | walls | non-orthogonal ones |
| G6 | annulus sector | walls | orthogonal ones, and the general ones as a check |
| G7 | full annulus | walls in $r$; periodic in $\theta$ and $z$ | same; the only grid with a hole, so with harmonic fields |

`*` needs gap 3. "Boundary" means a perfect conductor, the only one GEMINA has. Absorbing and driven boundaries (X1) are another project (question 3).

The model is 3D only. Fields that do not depend on $z$ run on $N\times N\times m$ cells with $m$ as small as the star allows (4 at order 4, 6 at order 6, when periodic).

### F.2 Problems without dissipation

| | Problem | Grids | Tests | Exact |
|---|---|---|---|---|
| P1 | oblique plane wave | G1, G3, G4 | order, phase error, anisotropy over angles | yes |
| P2 | cavity mode (1,1,1), all three components of $E$ | G2, G3, G5 | walls | yes |
| P3 | annulus modes $E_z = R(r)\sin(m\theta)$ from Bessel functions, and the mode with $H_z$ | G6 | curved walls | yes, new |
| P4 | coaxial wave $E_r = \cos(kz)\cos(\omega t)/r$ and $H_\theta$ | G7 | both polarizations, tangential $H$ at walls | yes, new |
| P5 | static fields: $E = -d\varphi$; $E_r \propto 1/r$; $B_\theta \propto 1/r$ | G2, G5, G7 | nothing may move; harmonic parts stay | yes |
| P6 | broadband pulse over 50 box lengths | G1, G3, G4 | dispersion | yes |
| P7 | random divergence-free fields, $10^5$ steps at 95 % of the stable step | G4, G5, G6 | late-time instability, the classical failure of non-orthogonal schemes with unsymmetric stars | invariants |
| P8 | layered cavity, slabs (X3, X15 to X18), jump on and between vertex planes (X7) | G1, G2; interface on a curved grid line on G6 | materials | yes; G6: new |
| P9 | current sheet and driven cavity (X4, X5) | G1, G2 | the source with a mass star | yes |

### F.3 Problems with dissipation

| | Problem | Tests | Exact |
|---|---|---|---|
| D1 | charge relaxation (X7 of the test list), overdamped wave (X8) | stiffness, $\sigma\Delta t/\varepsilon$ from 0.1 to 100 | yes |
| D2 | damped plane wave and cavity, each process alone and all together | orders in space per process, S4 with a nonuniform $T$ | yes |
| D3 | D2 on `wavy`, and the annulus mode with damping | mapped grids | yes: same decay rates |
| D4 | skin effect (X13), driven damped cavity (X14) | sources and dissipation | yes |
| D5 | heat conduction, Fourier's law (nonlinear in $s$, linear in $T$): cosine profile between adiabatic walls | weight means; contrasts from 1 % to a factor of 100 | yes, new |
| D6 | thermoelectric relaxation | Onsager coupling | linear Fourier solution (gap 11) |
| D7 | hot spot in a conductor with a jump in conductivity, rough $T$ | S3, positivity of $T$, W1 to W4 apart | refined run |
| D8 | closed box to equilibrium | final state: uniform $T$ with $c\,T V$ equal to the initial energy less what static fields keep | yes: from energy conservation |

D8 is a strong test for all of S2, S3 and the integrator at once, and it needs no linearization.

### F.4 Measures

- **Error** of $E$ and $B$ in $L^2$ and maximum norm; phase and amplitude error of a mode apart; interior and wall cells apart.
- **Invariants:** energy, shadow energy, $\max|dB|$, interior charge, and on G7 the circulations around the hole. With dissipation: energy, entropy production per process and its sign, smallest $T$.
- **Stability:** estimated largest eigenvalue; the measured largest stable step.
- **Structure of the bracket:** residuals of S1, S2 and S4 at a random state, and the smallest eigenvalue of the bracket on a small grid.
- **Cost:** wall time, star applications, Krylov iterations; error against time at equal error. Memory for the assembled stars.

## G. Time integrators

| Group | Methods | Role |
|---|---|---|
| Staggered, order 2 | `stormer-verlet`; `yee` once, to confirm that it is the same | baseline |
| Staggered, order 4 | `leapfrog-me4`, `stormer-verlet` order 4, `yoshida4`, `blanes-moan-prk4` | partners of the order-4 stars; all keep a shadow energy |
| Staggered, order 6 | `kahan-li6`, `blanes-moan-prk6` | partners of the order-6 stars |
| Energy-conserving | $s = 1$ and $s = 2$ (Gauss) | exact energy; the reference with dissipation |
| Implicit | `implicit-midpoint` (for linear Maxwell it is the $s = 1$ method), `sdirk2`, `sdirk3` | small cells, stiffness |
| Explicit Runge–Kutta | `rk4`, `ssprk3`, `kinnmark-gray` 5 stages | controls; the only explicit ones that take the bracket today |
| Split (gap 7) | Strang: staggered Maxwell with (a) energy-conserving, (b) `sdirk2`, (c) exact Ohmic step whose heat closes the energy | dissipative problems |

Notes that shape the runs:

- **Fair comparison** is error against star applications and time, each method at its own best step, not at one CFL number. Star applications count because the solves dominate for non-diagonal stars.
- **Order-4 modified-equation methods** apply the stars three times as often as Störmer–Verlet, but allow a longer step. Whether that pays with a solve per star is an open point of question B.3.
- **Solver tolerance** is a factor: energy with a Krylov star at 1e-6, 1e-9 and 1e-12, over $10^4$ steps.
- **Split (c):** for constant $\hat C_{jj}$ and a diagonal star, $E$ decays as $e^{-\sigma\Delta t/\varepsilon}$ on each edge and the lost field energy goes into $s$ at its two ends. Energy is exact, entropy grows, and there is no step limit. For a mass star the exponential acts on $M_\varepsilon^{-1}M_\sigma$, which is a number again when $\sigma/\varepsilon$ is constant.

## H. Stages

| Stage | Content | Runs (estimate) | Decides |
|---|---|---|---|
| 1. Operators | the 25 star pairs of the probe on G1 to G7: symmetry, energy rate, largest eigenvalue, lowest eigenvalues on three grids, 1 and 4 ranks. No time stepping | 250 evaluations | what is admissible; 6 finalists |
| 2. Stars in time | finalists on P1 to P5, time error made negligible, $16^3$ to $64^3$ (thin grids to $128^2$) | 250 | orders per grid and boundary |
| 3. Integrators | G groups 1 to 5 with the diagonal star, then with one order-4 and one order-6 star; P1, P2; 4 step sizes | 200 | partners of each star |
| 4. Hard cases | P6 to P9: long times, materials, sources; solver tolerance | 120 | robustness |
| 5. Work | the 5 best pairs of star and integrator, error against time, three repeats, one quiet machine | 60 | the recommendation |
| 6. Bracket | S1 to S5 for W0 to W4 and each choice of E.3; D2, D5, D7 | 130 | form of the bracket |
| 7. Dissipative time stepping | D1 to D8 with the implicit, energy-conserving and split methods; mapped grids and walls | 120 | integrator with dissipation |

- **Estimate.** Störmer–Verlet with the diagonal star takes about 30 s per 100 steps at $64^3$, extrapolated from C.2. Per application, collocation costs roughly 20 to 50 times a diagonal star, and MGD on a mapped grid several hundred times. MGD therefore stops at $32^3$ on mapped
  grids. The total of about 60 core hours is rough, and does not include kernel compilation.
- **Where.** On GitHub CI through the report tooling, one dispatched run per stage; stage 5 on one machine.
- **A star or method leaves** when it breaks a property expected to be exact, or is beaten in error *and* cost by one other on every problem of its stage. The reason is recorded. The diagonal star and Störmer–Verlet stay throughout.
- **Eigenvalues are shared.** The Hodge Laplacian study that is being planned covers the 1-form eigenvalues of each single star. Stage 1 adds only what is specific to Maxwell: pairs with one side each, the largest eigenvalue, walls as constraints.

## I. Order of work

One pull request per step, on Chris's go, each with tests, documentation and its study pages.

| Step | Content | Needs |
|---|---|---|
| 1 | `hodge_star` in the `maxwell` energy, initial conditions and `current` (gaps 1, 1a, 2); errors of $E$ (gap 5); step estimate (gap 6). The existing Maxwell tests over all admissible stars | |
| 2 | **Stages 1 and 2 on G1, G2** | 1 |
| 3 | **Stage 3**; implicit step in $E$ (gap 8) if the implicit methods are otherwise too slow to compare | 1 |
| 4 | `stretched` and `wavy` (gap 3, unless another study has added them), exact fields on mapped grids (gap 4); **stages 1 and 2 on G3 to G7** | 1 |
| 5 | **Stages 4 and 5**, with the recommendation for the non-dissipative model | 2 to 4 |
| 6 | The bracket: choices of E.3, star and weights W0 to W3 (gap 9); D5 and D6 references (gap 11); **stage 6** except W4 | 1 |
| 7 | W4: star factors in DecLib++ and the force at quadrature points; **the rest of stage 6** | 6, question 1 |
| 8 | Split with staggered methods and the exact Ohmic step (gap 7); **stage 7**; defaults, theory page, user guide | 4, 6 |

Steps 6 and 8 do not wait for 7: W0 with the best Maxwell star is a complete, second-order fallback.

All new operators stay nodes of the expression graph, so that tangents, adjoints and the implicit methods keep working. The `scales` block for Maxwell (step 4 of `non-dimensional-models.md`) touches the same constructor as
step 1 here; whichever comes second adapts.

**Report and slides.** `reports/maxwell-study/` holds a LaTeX report (`report.tex`: the scheme and the results) and Beamer slides (`slides.tex`). The first edition has the scheme and results from
a separate test program and from today's GEMINA. Steps 2 to 8 each end with an update of both, in which GEMINA's results replace those of the test program.

**Verification report.** It gets a section "Maxwell study" with the table of properties, one page per stage, and error against time. CI on `main` keeps a small subset (under ten minutes). `TODO.md` items that this would close: X4, X6, X8 and
part of X5 and W3; X7 gets a measurement for every star.

## J. Risks

- **Nested solves.** An implicit integrator with a Krylov star solves inside a solve. Gap 8 avoids it for the linear model. With dissipation only the Ohmic part fits that form.
- **High-order means may undo the positivity of $T$ at quadrature points.** An order-4 interpolation of a rough $T$ can be negative. W4 then falls back to the two-point mean there. The mean appears in both terms of the force, so S2 survives.
- **Small grids flatter high order.** MGD and `UniformDual` layouts are pre-asymptotic below 20 to 50 cells. Orders are taken from three grids.
- **Rayleigh quotients are not eigenvalues.** C.1 uses one mode. Stage 1 solves the eigenproblem.
- **Compile time.** Each star and grid type compiles kernels; stages run apart so that the cache survives.

## K. Not in this plan

- Absorbing, impedance or driven boundaries (X1), 2D reductions (X2), nonlinear media and Born–Infeld energy (X3).
- New stars or wall closures in DecLib++, tensor materials, local time stepping, unstructured or multi-block grids, re-entrant corners.
- Coupling to fluids or particles.

## L. Questions, with recommendations

None blocks steps 1 to 5.

1. **May the bracket place its forces at quadrature points (W4)?** It is the only option found that keeps all five properties with a non-diagonal star, but it needs DecLib++ to give out the factors of its stars. Recommended: yes,
   after step 6 has shown how much W0 and W1 lose in practice.
2. **Must the bracket use the energy's star?** Recommended: no. A separate `hodge_star` key in `dissipative-em` that defaults to the energy's; the study tests both.
3. **Do "boundaries" include absorbing or open ones?** Recommended: no, conducting walls only. Absorbing layers deserve their own plan.
4. **Fourier's law as the default for heat conduction?** Recommended: offer it as an option first (E.3), decide after stage 6. Changing the default changes existing results.
5. **Are thin 3D grids enough instead of 2D models (X2)?** Recommended: yes. They test the 3D code, at 4 to 6 times the cost of 2D.
6. **Include the explicit cross-paired pairs, which work only on periodic grids?** Recommended: in stage 1 only. In GEMINA they would need a second pairing (gap 10) for a case without walls.

## M. Sources

**Programs.** `maxwell_star_probe.cpp` (C.1), `metric_weights.py` (E.2) and their raw output are in the project files under `maxwell-study/`. They used DecLib++ `ee7c734`, one thread.

**In the repositories.** DecLib++: `docs/theory/hodge-star-constructions.md`, `docs/user-guide/linear-operators.rst`, `tools/studies/cross-paired-collocation/FINDINGS.md`, `examples/collocation_maxwell.cpp`.
GEMINA-DEC: `docs/theory/discrete-brackets.md`, `docs/theory/shadow-energy.md`, `plans/mtswe-maxwell-test-problems.md` (X1 to X19), `TODO.md`.

**Literature.** The first two were read for this plan, in summary only. Öttinger is the source named in the code; the last two are cited from DecLib++'s study.

- [Kapidani and Vázquez, 2023](https://arxiv.org/pdf/2302.04979): spline Maxwell with explicit leapfrog; unit-cube cavity and a quarter coaxial cable; energy and both Gauss laws; order-4 errors level off because leapfrog is second order.
- [Conservative and dissipative discretisations of GENERIC systems, 2025](https://arxiv.org/pdf/2511.23266): time discretization that keeps energy and entropy through averaged gradients; notes that Gauss-type methods are A-stable but not L-stable.
- [Öttinger, 2010](https://ar5iv.labs.arxiv.org/html/1001.0899): dissipative electromagnetism, the source of the bracket.
- Schuhmann and Weiland, 1998; Gedney and Roden, 2000: late-time instability of non-orthogonal schemes and the symmetric star that removes it.
- [Kormann and Sonnendrücker, 2025](https://arxiv.org/abs/2511.05032): dual-grid stars of high order, with energy conservation on uniform grids.
