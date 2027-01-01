# Plan: what the advection study needs first

2026-12-24. A plan, not documentation. Number 1 is written ([DecLib++ PR 233](https://github.com/celdredsandia/DecLib/pull/233)) and so is number 3 (in [PR 88](https://github.com/celdredsandia/GEMINA-DEC/pull/88), with this plan); the rest is not started. Read against GEMINA-DEC `ff9c760` and DecLib++ `c5ce544`.

**What Chris asked for.** Add the items to the `TODO.md` files that the study in [advection-study.md](advection-study.md) needs and that they did not have, and plan the work on the
missing and the needed ones. The study's plan says what to compare; this one replaces the short descriptions of its steps 1, 2, 4 and 5 by a work plan.

## Result

1. **Nine pull requests, two in DecLib++ and seven in GEMINA-DEC, then four optional ones in DecLib++.** Numbers 3 and 4 (scheme keys, measures) are enough to start the study on periodic boxes.
2. **The inflow wall has a small fix, tested in a prototype** (section B). A2 should follow it directly: alone it lowers SSPRK3 to second order for primal-hosted forms too, when the data move.
3. **A2's remedy works.** With stage-consistent data SSPRK3 is third order again for 0-forms on both complexes and for primal-hosted 1-forms.
4. **The slow mapped grids are understood** (section C), and current DecLib++ already runs one case at full speed: a flux velocity on a periodic grid given by a formula.
5. **Local bounds of 0-forms exist now** in DecLib++. They cost WENO5 4 % in error on a moving disc, so the study can compare them.

## A. The items

| Item | What | Status | Pull request |
|---|---|---|---|
| DecLib++, section 5 | Inflow data never reach the cells in an inflow wall | written, off the list | 1 |
| DecLib++, section 2 | Transport on mapped grids without a generated kernel | added | 2 |
| A13 | Keys for DecLib++'s reconstructions and bounds | written, off the list | 3 |
| A14 | Error norms and diagnostics for every degree, also on mapped meshes; initial forms from potentials | written, off the list | 4 |
| A2 | Time-dependent inflow data drop WENO5 to second order | written, off the list | 5 |
| [A5](../TODO.md#a5) | `transmissive` faces let nothing in; ranges ignore inflow data | was there | 6 |
| [P3](../TODO.md#p3) | Moving inflow re-discretizes the whole grid at every stage | was there | 6 |
| [A15](../TODO.md#a15) | Open boundaries on mapped meshes; divergence-free fluxes there | done; left: slip walls that cut dual cells | 7 and 8 |
| [W5](../TODO.md#w5) | Figures of k-forms | was there | 9 |
| [G5](https://github.com/celdredsandia/GEMINA-DEC/pull/90) | Grids `stretched`, `wavy`, `sheared`, `rough` (jittered) | written in PR 90 | that plan's 5 |

The Hodge Laplacian study builds the grids (`hodge-laplacian-prerequisites.md` in PR 90), and this plan waits for them from number 7 on. [G4](../TODO.md#g4) (mapped meshes cost three times a rectilinear one) should shrink with number 2; measure it again then.

**Not needed for the study**, and left where they are: the skew form for $k \ge 1$, block stencils with cut cells, references (well-balanced forms), and the derivatives of the limiters.

## B. The inflow wall and the data at the stages

**Cause.** A primal-hosted form with $k < n$ has cells in the wall, such as the wall vertices of a 0-form. DecLib++ computes $d\alpha$ on the first exterior cells from the exterior values alone, and these hold the *data's* value on the wall. With
upwind in 1D, $\dot f_0 = -u\,(g(0) - g(-h))/h$: the form's own $f_0$ is not in it. `prescribed-advection` passes its data the same way (`set_exterior_values` in `set_inflow()`) and sets the wall values itself
only for `lie_form: skew`, so it should have the same defect. That was read in the code, not run.

**Fix.** Take the form's own value on the wall: $\dot f_0 = -u\,(f_0 - g(-h))/h$. The wall value then relaxes to the data.

**Test 1:** a constant form with inflow data zero in a channel. What is left at $t = 2$ (exact: 0), $k = 0$ and $k = 1$ alike, 32 cells:

| | now | with the fix | a density, for comparison |
|---|---|---|---|
| upwind | 1.0 | 7e-6 | 4e-6 |
| WENO5 | 1.0 | 7e-9 | 3e-9 |

**Test 2:** a smooth form in an open box, data from the exact solution, WENO5 with velocity order 4. Largest relative error at $t = 1$.

| Form | Cells | now | fix alone | stage data alone | both |
|---|---|---|---|---|---|
| *steps small enough to show the error in space* | | | | | |
| 0-form, primal | 32, 64 | 1.7e-4, 5.2e-6 | 2.0e-4, 6.3e-6 | | |
| 1-form, primal | 32, 64 | 2.9e-4, 3.7e-5 | 2.7e-4, 3.6e-5 | | |
| *SSPRK3 with Courant number 0.8* | | | | | |
| 0-form, primal | 64, 128 | 4.0e-5, 5.0e-6 | 1.6e-4, **3.3e-5** | 4.2e-5, 5.1e-6 | 4.0e-5, 5.1e-6 |
| 1-form, primal | 64, 128 | 6.1e-5, 9.9e-6 | 9.7e-5, **2.1e-5** | 5.9e-5, 7.4e-6 | 5.4e-5, 6.8e-6 |
| 0-form, dual | 64, 128 | 1.6e-4, **3.3e-5** | same | 4.0e-5, 5.0e-6 | same |
| 1-form, dual | 64, 128 | 1.6e-3, **3.8e-4** | same | 1.5e-3, 3.7e-4 | same |

- The fix keeps the order in space.
- With the fix the wall cells follow the data read at the stage times, which costs an order in time, as it does for dual-hosted 0-forms today. Stage-consistent data give it back.
- Dual-hosted 1-forms stay at second order for another reason: the closure of the cut cells (number 10).

**Stage-consistent data.** The data at the stages are those the Runge–Kutta method would itself produce from $g$ and its time derivatives (Carpenter, Gottlieb, Abarbanel and Don, 1995). For SSPRK3 they are
$g$, $g + \Delta t\,g'$ and $g + \tfrac{\Delta t}{2} g' + \tfrac{\Delta t^2}{4} g''$. The test used these formulas.

## C. Mapped grids

Time of one $L_X$ with WENO5 in ms, 64² cells, one core, for $k = 0$, $1$, $2$:

| Grid and velocity | DecLib++ `ee7c734` | DecLib++ `c5ce544` |
|---|---|---|
| box, flux | 0.25, 0.53, 0.24 | 0.19, 0.37, 0.19 |
| wavy, periodic, flux | 2.2, 4.5, 2.2 | **0.19, 0.39, 0.19** |
| wavy, periodic, vector | 2.2, 4.8, 3.5 | 2.2, 4.7, 2.3 |
| wavy with open sides, flux | 3.4, 4.7, 2.3 | 2.4, 4.8, 2.3 |
| jittered, flux | 3.6, 7.3, 3.5 | 2.5, 5.2, 2.5 |
| density with the geometric carrier, wavy with open sides | 0.31 | 0.27 |

**Cause.** The fast cases run generated kernels. The others run DecLib++'s general kernel, which clears a scratch array for up to 14 velocity samples at every face, where velocity order 2 uses one. Clearing memory took 53 % of
all instructions of a profiled run. An experiment with room for 5 samples ran 2.0 to 2.3 times faster.

## D. Pull requests

### 1. DecLib++: the inflow wall

- `derive_exterior()` in `src/operators/derived.cpp` reads the form's owned values on the wall cells of primal-hosted forms.
- The derivatives and transposes in $\alpha$ gain that term. This is most of the work: `derive_exterior_transpose()`, the graph nodes with exterior values, and the lowered statements at walls.
- Tests: a constant leaves through each wall, for $k < n$ in 1D, 2D and 3D on 1, 2 and 4 ranks; the exactness tests of Jacobians and adjoints with exterior values; the order test of section B.
- Document that data at stage times now cost an order for primal-hosted forms as well.
- **Risk:** other users of exterior values change with it. The mass equation of the shallow water models transports densities, which are not affected; check every caller of `set_exterior_values` in GEMINA-DEC with primal-hosted forms of degree below $n$.

### 2. DecLib++: kernels on mapped grids

- First the small step: size or clear the scratch of the general kernel by the samples in use. Expected gain about 2.
- Then lower the missing cases: vector velocities, walls, and WENO with physical smoothness measures (polynomial maps).
- The audit of DecLib++'s stencil plan (its step 8) will lower the transport operators anyway, and its pull requests 225 and 226 are open. The second part belongs there, with these three cases first.
- Done when WENO5 costs at most twice the box on every grid of the table above.

### 3. GEMINA-DEC: keys for schemes and bounds (A13)

- `transport.reconstruction`: add `centered4`, `centered6`, `weno5-z`, `weno7-z`, `teno6`, `mc`, `superbee`, `mp5`, `ppm`, `weno5-z-bvd`; `stencil: block`; `geometric_carrier`.
- `transport.bound`: `positive` for densities only (a `ConfigError` elsewhere, question 3 of the study's plan), `monotone` and `smooth-extrema` for 0-forms.
- Bounds of a plain density: `density_bounds: {lower, upper, rule: local | relaxed | smooth-extrema | global, neighbourhood: axis | star | block}`. A tracer's bounds stay in `mixing_ratios`.
- `flux_limiter: {lower, upper, rule}` for DecLib++'s flux limiter, which limits for the Euler steps of an SSP method and is refused with other integrators. At Courant number 0.5 it is the most accurate bound measured (section E); at 0.8 the worst.
- Every model that calls `make_transport_scheme` gets the keys; each refuses what it cannot use.
- Tests: each key builds the DecLib++ scheme of that name; halo widths; refusals.
- **As written:** also `koren`, `barth-jespersen` (the limiter of block stencils) and `ratio_neighbourhood` for mixing ratios. `density_bounds` and `flux_limiter` belong to `prescribed-advection`; the other models refuse them as unknown keys. A run whose tracers
  are not all of the kind that a bound needs is refused, so forms of different degrees need separate runs. The integrators give the flux limiter the size of each stage's Euler step (`System::set_euler_step()`), a fraction $1/C$ of the step for a method with SSP
  coefficient $C$: `ssprk104` keeps the bounds at Courant number 3 in the test. `lie-poisson` still applies `bound: positive` to the momentum too, whose components have both signs; the thermal shallow water study should check what that costs.

### 4. GEMINA-DEC: measures and initial forms (A14)

- One measure for all grids: differences of cochains divided by cell measure, weighted with dual volumes ($L^1$, $L^2$, largest), for all cells, the interior and the rest. No Hodge star is needed, so it works on mapped meshes.
- Ranges, $\max|d\alpha|$, energy, and the change of mass minus the boundary flux, for every degree.
- Initial data $d\psi$ from a potential, exact to round-off; slotted cylinder; Jiang–Shu profile.
- Tests: the errors agree with today's on boxes; quadrature doubled does not change them.
- The report's program (`reports/advection/code/kform_study.cpp`) computes these, so its numbers are the check.
- **As written:** all of the above, with the cells near the walls set apart by `output.wall_layer`. The mass balance is one number, `mass_rate`, the total of the tendency. A potential goes into the initial data only; inflow data need values. Two repairs came
  with it: on an annulus the profiles and the rotation wrapped $y$ as if it were the periodic angle, and slip walls on a mapped mesh were refused, so the annulus with walls (part of number 7) runs already. The first run there shows second order for every form, except
  in the cut cells at the circles for 1-forms hosted on the dual complex, whose largest error does not fall (0.17, 0.13 at 16 and 32 cells across). The interior norm separates the two.

**After 3 and 4 the study's stages 1 to 3 can run on periodic boxes.**

### 5. GEMINA-DEC: stage-consistent inflow data (A2)

- A `System` hook for the time derivatives of the data; the explicit Runge–Kutta and SSP integrators build the data of each stage from their own coefficients, which reproduces the formulas of section B.
- `moving` data are exact solutions, so $g' = -L_X g$. On the ghost cells the first version takes differences in time of the exact data. DIRK methods follow the same rule.
- Can be written before number 1 for dual-hosted forms; primal-hosted ones need both.
- Tests: section B's table in GEMINA-DEC; `advection-inflow-dual-2d` becomes third order in time with SSPRK3, and its 0-forms fifth order at AdvectionModelDEC's step size with a method of enough order.

- **As written:** no time derivatives are needed. Each stage takes a fixed combination of the exact data at $p + 1$ times of the step, which is $\sum_m (A^m \mathbf 1)_i \Delta t^m g^{(m)}$ for the polynomial through them (`System::begin_stage()`, key `transport.stage_data`). Largest
  error of a 0-form with WENO5 in 1D, 64 and 128 cells: SSPRK3 1.0e-4, 1.2e-5 (was 1.1e-3, 2.6e-4); SSPRK(10,4) at Courant number 1.7 4.4e-6, 1.6e-7 (was 1.7e-4, 4.0e-5). With a bound the data stay those at the stage times. The metriplectic models keep them too.

### 6. GEMINA-DEC: boundary data that behave (A5, P3)

- `transmissive`: the exterior state copies the nearest interior values (zero gradient).
- `undershoot` and `overshoot` measure against the range of the initial *and* inflow data up to that time.
- P3: discretize moving data on the ghost layers and wall cells only. DecLib++'s `set_exterior_values` evaluates the whole grid; if it cannot be restricted, that is one more small DecLib++ change.

### 7. GEMINA-DEC: transport on the new grids (A15, first part)

- After G5. Fluxes as $d$ of a stream function or vector potential, divergence-free to round-off, which the density bounds need.
- Stages 1 and 2 of the study on `stretched`, `wavy`, `rough` and the annulus, periodic or with slip walls.

### 8. GEMINA-DEC: open boundaries on mapped meshes (A15, second part)

- Remove the refusal in the model's constructor; inflow segments, normal velocities and the boundary flux of the mass balance on mapped faces.
- Tests: a smooth form through an open wavy box and a quarter annulus; mass balance to round-off.
- Needs 1, 5 and 7. Number 2 makes its runs affordable but does not block it.

**7 and 8 are done (2026-12-30).** Findings:

- The flux of `uniform`, `solid-body`, `vortex` and `deformation` is `d` of the potential's cochain. A constant density in the vortex moved by 7e-6 to 1.4e-3 before, now by at most 1e-10.
- The data beyond a face need the inverse of the map (`DecContext::preimage()`), since the flow map takes physical points.
- On `rough` grids runs with inflow blew up by a factor of 1000 per step. DecLib++ read the grid's Jacobian from one-sided differences over seven points at walls, and its determinant had the wrong sign at some wall vertices. DecLib++ takes fewer points there now.
- Slip walls that cut dual cells keep two defects (the new text of A15 in `TODO.md`).

### 9. GEMINA-DEC: figures of forms (W5)

- `declib.post` draws the magnitude or a component of a form, side by side for several schemes, at the end time. Any time after 4.

## E. Better schemes, in DecLib++ (optional)

The study can measure these limits as they are. They are ordered by what they would gain.

| | Work | Evidence | First step |
|---|---|---|---|
| 10 | Inflow and outflow closures, cut cells first | walls set the largest error of WENO5, WENO5-Z, TENO6, MP5 and PPM alike, up to 10⁴ times the interior's; dual-hosted 1-forms are first order there | one-sided stencils on the cut cells, compared in `kform_study operator` |
| 11 | Flux velocities on curved maps | WENO7-Z drops to second order; with vector velocities it keeps its order | reconstruct the reference flux density at high order before dividing by $\det J$ |
| 12 | Bounds in cut cells and next to outflow walls | not possible today | step 5 of DecLib++'s `TODO-local-bounds-limiting.md` |
| 13 | Uniform 1-forms on rough grids | the error of a constant does not fall with the grid; the geometric carrier repairs densities only | research: decide after stage 2 whether it matters on smooth grids, where the error falls at second to third order |

**Bounds measured with current DecLib++** ($L^1$ error of a moving disc after one period of the box, 64² cells, WENO5):

| | none | positive | local (0-form: `Monotone`) | smooth extrema kept |
|---|---|---|---|---|
| 0-form | 0.159, range −0.019 to 1.023 | 0.433 | **0.165**, in range | 0.165, in range |
| density | 0.111, range −0.025 to 1.031 | 0.108 | 0.109, in range | 0.109, in range |

These runs have Courant number 0.8. The flux limiter for a step depends on it, and is in range both times:

| Density, box | no bound, 0.8 | local bounds (star), 0.8 | flux limiter, 0.8 | flux limiter, 0.5 |
|---|---|---|---|---|
| WENO5 | 0.111 | 0.109 | 0.160 | **0.105** |
| MP5 | 0.079 | 0.089 | 0.141 | **0.077** |
| WENO5-Z with BVD | 0.051 | 0.091 | 0.119 | **0.042** |

So the study's stage 3 must vary the Courant number together with the bound.

## F. Order

```
1 (inflow wall) ──► 5 (A2) ──► 6 (A5, P3) ──┐
3 (keys) ──► 4 (measures) ──► 9 (figures)   ├──► 8 (open mapped grids)
              G5 in PR 90's plan ──► 7 ─────┘
2 (mapped kernels): any time, best before 7
```

3 and 4 first, because they let the study start. 1 can go in parallel. Each pull request goes ahead on Chris's word and updates the `TODO.md` of its repository and, where it changes numbers, the report.

## G. Questions

None blocks numbers 1 to 4.

1. **Merge the inflow wall fix before A2 is ready?** Recommended: yes. Data that never enter are a wrong answer; an order less in time with moving data is a loss of accuracy. A2 follows directly.
2. **Do the second part of number 2 here or in DecLib++'s stencil plan?** Recommended: there, so that two threads do not lower the same operators.
3. **Take on number 10 before the study's stage 4?** Recommended: yes. Otherwise stage 4 mostly compares the same wall closure five times.

## H. Sources

The program and data are in `reports/advection/` (`kform_study wall` and `wave` with the tokens `ownwall` and `stage`; `data/cost-paths.csv`). The profile and the scratch experiment were one-off builds and are not stored.
