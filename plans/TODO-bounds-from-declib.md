# Plan: the bounds of DecLib++ that GEMINA-DEC does not use yet

Written 2027-01-02. **Status: decided on 2027-01-02 (section F); each pull request starts on Chris's go.** This file is a plan, not
documentation. DecLib++'s plan for local bounds (`plans/TODO-local-bounds-limiting.md` there, question 15) left the move of
GEMINA-DEC to its bounds to a plan of its own. This is that plan. Read against GEMINA-DEC `05f0443` and DecLib++ `bbf5d36`
plus five branches that are not merged yet (section B, last column).

Contents: A. Summary. B. What exists on both sides. C. What changes by itself. D. What to add. E. Order of work.
F. Decisions. G. Not in this plan.

## A. Summary

1. **Most of the move is done.** `bounded-transport-with-sources.md` put DecLib++'s flux limiter into every bounded step of the
   shallow water models, and the advection study has keys for the bounds of densities and 0-forms.
2. **The largest gap is a thin layer in rotation.** A layer a thousandth as deep as its neighbour speeds up without limit in
   the curl form: the Coriolis term of a thin edge multiplies the mass flux of a deep one. DecLib++ can now cap it with exact
   energy. Seven of eight test runs blew up without the cap and none of 24 with it (DecLib++'s study, not run in GEMINA-DEC).
3. **The curl form has no bound of its own for the thickness.** `step_limiter` bounds ratios to `h`, and ends the run if `h` runs out.
4. **Smaller gaps:** ratio bounds from the initial state, the better default neighbourhood, a limiter for 0-forms that knows
   the step, more reconstructions of ratios.
5. **Six pull requests**, each useful alone. The first two matter most.

## B. What exists on both sides

| DecLib++ | GEMINA-DEC today | Gap | DecLib++ on `main`? |
|---|---|---|---|
| `FluxLimiter`, `FaceValue`, `NeighbourExtremum` | `step_limiter` in `curl-form` and `lie-poisson`, with sources and sums | none | yes |
| the same at open sides | curl form only | [S18](../TODO.md#s18): planned in `thermal-shallow-water-remaining.md` (pull request #180), not here | yes |
| `LimitedFlux` | `flux_limiter` in `prescribed-advection` | none | yes |
| `FaceBound::Positive`, `Monotone`, `SmoothExtrema` | `bound` | none | yes |
| `MixingRatio` with `RatioBounds`, neighbourhoods | `mixing_ratios: {a: {carrier, lower, upper}}`, rule and neighbourhood in the scheme | bounds from the initial state (E2); default neighbourhood is `axis` | yes |
| `MixingRatio::volume()` | `density_bounds` in `prescribed-advection` | none | yes |
| `MassFluxRatioOptions::bound` | never set | **thickness of the curl form** | yes |
| `TriskQOptions::bound` | never set | vorticity; see G | yes |
| `TriskQOptions::depth_ratio`, `mass` | none | **thin layers in rotation** | no, branch `claude/thin-layers-with-rotation` |
| `LimitedRate` (`LieOptions::rate_limiter`) | none | 0-forms within a step | no, branch `claude/whole-rate-limits-of-0-forms` |
| TENO5 and limited slopes in `FaceValue`; values that enter through walls | `ratio-upwind`, `ratio-weno3`, `ratio-weno5` | more reconstructions of ratios | no, branch `claude/face-values-in-more-places` |
| `ReferenceState`, alone and with every bound | none | only models with gravity or a bottom need it (N2, S12) | with `volume()`: no, branch `claude/volume-carrier-with-reference` |

## C. What changes by itself

These follow from DecLib++'s `main` as soon as its pull requests merge, because CI builds that `main`.

1. **`reconstruction: upwind` with a bound.** Above velocity order 2 DecLib++ ignored `bound` and `mixing_ratios` for this
   scheme, and `velocity_order` is 4 by default in `prescribed-advection`. The bounds then hold, results change, and the scheme is
   nonlinear: `PrescribedAdvection::linear()` already asks the scheme (`is_linear_in_form()`), so implicit methods change to
   their nonlinear path by themselves. To check: tests and studies that compare with recorded numbers, and `is_linear` runs
   (`steady`, `eigen`).
2. **WENO next to walls of `straight-on-primal`.** `FaceValue` takes the cells that the wall cuts into its stencil instead of
   the mean of two cells. `ratio-weno5` and the tracers of the curl form become more accurate there; the numbers in the user
   guide and the thermal shallow water study for walls are then out of date.

Checked on 2027-01-02: GEMINA-DEC's tests pass unchanged against DecLib++ `63ff7e9`, which has all five branches (DecLib++ pull
requests #275 to #279). The verification report was not run, so recorded numbers of studies with bounds or walls may still move.

## D. What to add

### D.1 Thin layers in rotation (curl form)

`vorticity.depth_ratio` (0, the default: no cap; else at least 1, recommended 2). Each coefficient of the energy-conserving `TriskQ` is multiplied by

    min(1, kappa max(|eta_e|, |eta_e'|) / (max(h_e, h_e') max(|q_e|, |q_e'|)))

- **Two operators.** The bracket splits the term into the Coriolis part and the relative vorticity (`coriolis_`, `advected_`)
  when their edge values differ. Each node gets the mass as its fourth input and caps its own part. Each part stays antisymmetric, so the energy does.
- **The graph.** `h` is already an argument of the tendency. In a bounded stage the cap reads the state that the coefficients are
  taken from, as `q` does.
- **With `step_limiter`** a step stops when the outflow number needs too many substeps. That is how a layer that speeds up ends
  a run today; the cap removes the cause.
- **`lie-poisson`** has no such pair: its momentum is limited with `h`. To check with the same test, not assumed.
- **Limits:** where the cap acts, a uniform potential vorticity does not stay uniform, and next to `straight-on-primal` walls the
  circulation is not exact. Flows whose depth varies by less than `kappa` from cell to cell do not change.
- **Test:** a column of depth 0.5 on a layer of 1e-3, `f` = 2 and 10, both mappings, periodic and with walls, `ssprk3` and
  `energy-conserving` with sweeps: finishes, exact mass, energy to the time error or round-off, largest speed of the order of the waves.
- **Derivatives:** those of the active branch, in `h`, `v` and `S`; `Graph.*` and the step adjoint get a case.

### D.2 The thickness (curl form)

`transport.depth_bound: none | positive | local` (`none` is the default) sets `MassFluxRatioOptions::bound`.

- `positive` keeps `h >= 0` in every SSP stage for a sum of outgoing volume fluxes of at most half the cell; `local` keeps it in
  the range of its neighbours too, up to compression. Energy stays exact, since the same ratio multiplies the gradient.
- With `scheme: lie` the key is `bound`, as today. `depth: centered` needs the key as well: the centred depth can empty a cell.
- `step_limiter` takes `h` as given. With `positive` and an SSP method its error for an emptied cell cannot occur
  within the step condition; the sweeps of an implicit step have no such guarantee. The statistic `max_outflow_number` says whether the condition holds.
- The bound keeps an empty cell empty of pressure gradient too: models start from a thin layer, not from a dry bed. Wetting and
  drying is not in this plan.

### D.3 Ratio bounds from the initial state, and the default neighbourhood (Lie transport)

- `mixing_ratios: {s: {carrier: rho, lower: initial, upper: initial}}` records the smallest and largest ratio of the initial
  state, as `step_limiter`'s `global` does (`initialized()`), and works after a restart. This is the open half of the
  transport part of [E2](../TODO.md#e2).
- `ratio_neighbourhood` and `density_bounds.neighbourhood` default to `axis`, chosen when that was DecLib++'s default. DecLib++ has used `star`
  since: 9 to 11 % less error in its studies, same guarantee and time step, 1.15 times the cost of `axis` in 2D and 1.3 times in 3D. The default becomes `star`.
- A check of [S12](../TODO.md#s12): with `mixing_ratios: {S: {carrier: h}}` a uniform buoyancy gives `S_f = s0 h_f`, which is
  what variant a needs. If it is balanced, the item shrinks to the other variants.

### D.4 0-forms within a step (prescribed advection)

`rate_limiter: {lower, upper, rule, neighbourhood}` for 0-forms, next to `flux_limiter` for densities, with the same size of Euler step
(`set_euler_step()`) and the same refusals. In DecLib++'s rotation of shapes the L1 error is 0.28 against 0.36 with `bound: monotone` and
0.26 without a bound. It reads exterior values where the flow enters. The advection study's table of bounds gets the row.

### D.5 More reconstructions of ratios (curl form, step limiter)

`transport.buoyancy` and `transport.tracers` take `teno5` and limited slopes (`mc`, `koren`, `superbee`) besides WENO. They are first guesses for the
limited ratios: compare them in the moist double vortex before any becomes a recommendation. If none is better than `weno5`, keep only the keys
that the comparison used.

### D.6 Conclusions

"Which bound for which model" in the user guide, rows in the studies that the new options change, `TODO.md`.

## E. Order of work

| | Pull request | Needs from DecLib++ |
|---|---|---|
| 1 | Numbers in studies and the user guide that section C changes, if any (no test does) | its branches for upwind and face values |
| 2 | D.2, thickness bound | nothing |
| 3 | D.1, cap of the Coriolis term | the thin layer branch |
| 4 | D.3, bounds from the initial state, default neighbourhood | nothing |
| 5 | D.4, limiter for 0-forms | the 0-form branch |
| 6 | D.5 and D.6 | the face value branch |

2 and 4 can start today. Every new key gets a test of its refusals, of its bound to round-off on 1, 2 and 4 ranks, of energy and
mass, and a Taylor and an adjoint test.

## F. Decisions

Chris, 2027-01-02: as recommended for all four.

1. **The thickness bound is off by default.** The examples and studies with thin layers set `positive`. It changes nothing in
   cells far from empty, but each edge then costs a little more.
2. **The cap of the Coriolis term is off by default**, and 2 where it is used. A result that depends on a cap should say so.
3. **`ratio_neighbourhood` and `density_bounds.neighbourhood` change to `star`.** This changes the results of configurations with
   local bounds slightly. Studies that should keep `axis` write it out.
4. **`lower: initial` and `upper: initial` mean the initial state of the first run**, also after restarts: the two numbers go into the checkpoint.

## G. Not in this plan

- **Limiters and values at the open sides of shallow water** (S18, S19): the plan in pull request #180 has them.
- **The viscous updates of compressible Euler** (the other half of E2) and everything of its convex limiter: the metric brackets' updates are no
  transport, and DecLib++ has nothing for them beyond shared budgets.
- **A bound of the potential vorticity.** DecLib++ proves it only for the scheme `accurate`, which does not conserve energy; the curl
  form is built on the one that does.
- **Reference states with bounds.** They wait for gravity in the Euler model ([N2](../TODO.md#n2)).
- **Forms of degree between 0 and n**: no theory says what to bound.
- **Wetting and drying** with cells that are empty.
