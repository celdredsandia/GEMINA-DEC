# Plan: bounds for transport and sources in one unsplit step

Written 2026-12-24, asked for by Chris the same day. **Status: decided the same day (section N);
all nine steps are done (sections L.1 to L.9, with an addition in L.10), and the plan is kept as a record.** This file is a plan, not documentation. It says how one step that takes transport, diffusion,
phase changes and other sources together
keeps positivity and the other bounds of the solution, with explicit strong-stability-preserving (SSP) methods and with
the energy-conserving method. The model is moist thermal shallow water with its irreversible brackets, in the curl form
and the Lie–Poisson form.

**Requirement for every step.** A new operator is written in DecLib++'s stencil language or as value-wise expressions
that lower to it, and is differentiable in all its inputs, the time step included.

Contents: A. Summary. B. What exists. C. What is missing. D. The bounds. E. The limited stage. F. Explicit SSP methods.
G. The energy-conserving method. H. Derivatives. I. DecLib++. J. GEMINA-DEC. K. What was checked. L. Order of work.
M. Tests and studies. N. Decisions. O. Not in this plan. P. Sources.

## A. Summary

1. **One building block.** Everything rests on one *limited stage*: an Euler step of a given size from a given start,
   with coefficients taken at any state and any gradients. An SSP Runge–Kutta method calls it with the stage's own state;
   the energy-conserving method calls it with averaged gradients, once per sweep. Bounds are proved once, for the stage.
2. **Much of it is there.** With `solver: sweeps` GEMINA-DEC already limits transport, then diffusion, then phase
   changes, each by what the one before leaves, and the water stays non-negative. Explicit methods refuse the limiter,
   rain formation has to be split off, and the limiter's factors have no derivatives.
3. **Positivity is not enough.** With a condensation time shorter than the step, today's bounded step returns
   non-negative water and exact energy with a wrong answer: on `main`, `tau` = 60 s and a step of 847 s, three sweeps
   leave **3.1 times too much cloud**, and the entropy falls in 26 of 51 steps. The converged iteration does not converge in
   any step.
4. **The cure is a second kind of bound:** a source stops at its equilibrium. A phase change goes at most to saturation, an
   exchange of heat or vapour between two cells at most half way to equal values. Both are scalings of the bracket's
   coefficients, so energy and symmetry stay exact, and both make the entropy statement hold for every step size
   (section E.4). `tau: 0` then needs no split step.
5. **Derivatives need care.** Factors of the form `min(1, room / P)` are differentiable, but two habits of the present
   code make derivatives as large as 1e25 in cells without water. Writing the limited *flux* instead of the *factor*, and
   the rates without quotients, brings the largest one down from 5e25 to about 20 (section H).
6. **Sums of tracers can have bounds of their own.** Separate limiters let the total water leave its local range although
   each water variable keeps its own. An option (`sums`) limits a sum such as `Qv + Qc + Qr` as well, with exact energy and
   without loss of accuracy in the tests so far (section E.6).

## B. What exists

| Piece | Where | What it does |
|---|---|---|
| `StepLimiter` (`step_limiter`) | `brackets/step_limiter.*` | ratios `a / h` of all densities: donor cell plus Zalesak factors, bounds `positive`, `local`, `global` |
| `MetriplecticSystem::rhs_in_turn` | `system/metriplectic.cpp` | after the Poisson bracket, each metric bracket is told what is left in every cell |
| `limit_step` of `moist-diffusion`, `phase-change` | `brackets/` | one factor per edge or cell, for the water |
| `energy-conserving` with `solver: sweeps` | `time/energy_conserving.*` | announces its sweeps; `close_energy` scales the velocity |
| `ssprk2`, `ssprk3`, `ssprk43`, `ssprk104` and the two families | `time/tableaux.cpp`, `butcher_rk.cpp` | stored in Shu–Osher form with their SSP coefficients |
| `saturation-adjustment` | `time/saturation_adjustment.*` | backward Euler for the phase changes, in a split group of its own |
| `FluxLimiter`, `FaceValue`, `NeighbourExtremum` | DecLib++ `operators/flux_limiter.hpp` | stencil operators; the factors are computed by calls between graphs |
| Local bounds plan, step 4 | DecLib++ `plans/TODO-local-bounds-limiting.md` | decided, not started: the limited flux as a differentiable node with the time step as a scalar |

The limiter's theory for transport is in section R of `TODO-curl-form-thermal-shallow-water.md` and is not repeated.

## C. What is missing

| | Gap | Evidence |
|---|---|---|
| 1 | Phase changes and diffusion overshoot their equilibrium when the step is long compared to their time scale | A.3 and K.1; for conduction the prototype's `S` falls from 0.8 to 0.3 at a heat number of 0.6 and the entropy falls |
| 2 | `S` has no budget: condensation takes its latent energy from it and conduction moves heat out of a cell without a limit | read from the code (the limiters cover water only); the prototype's single stage with random data gives `S < 0` |
| 3 | SSP Runge–Kutta methods refuse `step_limiter` | `ConfigError` today; in the tables of the shallow water study plan (PR 87) |
| 4 | Forcings are outside the budget, so rain formation needs a split step | S17 of `TODO.md` |
| 5 | `tau: 0` needs a split step, first or second order in the coupling | `tendency_obstacle()` |
| 6 | The factors, donor values and held sides are parameters of the graph: their dependence on the state has no derivative | `StepLimiter::ratio`, `PhaseChangeBracket::expression` |
| 7 | The limiter runs as about twenty PETSc vector operations and several separate kernels per density and sweep | `step_limiter.cpp`; three sweeps cost 2.5 times `ssprk3` with it and 1.3 times without |

## D. The bounds

| Quantity | Bound | Kept by | Status |
|---|---|---|---|
| `h` | `> 0` | outflow number at most 1 | exists; an error otherwise |
| `Qv`, `Qc`, `Qr` | `>= 0` | budget over transport, diffusion, reactions, forcings | exists without forcings |
| `S` | `> 0` (the wave speed is `sqrt(s h)`; the ideal-gas-like entropy needs `ln s`) | the same budget | **new** |
| `S / h`, tracers | local range of the transported part, plus what the sources add | bounds of the transport stage | exists; the statement with sources is new |
| saturation | a phase change does not cross it | cap of E.3 | **new** |
| sums of tracers, e.g. total water | `positive`, `local` or `global` for the transported part | a second limiter on the sum (E.6), on request | **new** |
| temperature, vapour ratio | an exchange between two cells does not reverse their order | cap of E.3 | **new** |
| entropy | no source stage lowers it | follows from the two caps (E.4) | **new** |

A local maximum principle for `S / h` cannot hold with latent heating: a saturated cell warms above all its neighbours.
The right statement is that the transported part lies in the local range and the sources add a bounded amount.
Likewise vapour is *not* bounded by saturation after transport: mixing two saturated cells can supersaturate. The
phase change then works on what is there.

## E. The limited stage

### E.1 Definition

```
E(x0, dt; Y, g, sigma)  ->  x1
```

`x0` is the start, `dt` the size, `Y` the state that coefficients and high-order face values are taken from, `g` and
`sigma` the energy and entropy gradients. With the mass flux `M`, donor ratios `c_up` of `x0`, high-order ratios
`c^H(Y)`, diffusive edge fluxes `D_a` and sources `R_a`:

```
h1  = h0 - dt d~ M
aT  = a0 - dt d~ (c_up M) - dt d~ (theta_a (c^H - c_up) M)       transport,  aT >= 0
aD  = aT - dt d~ (phi_a D_a)                                     diffusion,  aD >= 0
a1  = aD + dt sum_r nu_ar psi_r R_r                              sources,    a1 >= 0
v1  = v0 - dt (Q M + d B_h + sum_a sigma_a d B_a) + viscosity    with sigma_a = c_up + theta_a (c^H - c_up)
```

`theta`, `phi`, `psi` are in [0, 1]. This is the order `rhs_in_turn` used before step 4, with `S` treated like the water and the
forcings among the sources. It is **unsplit**: every rate is evaluated at `Y`, and only the factors are decided in turn.
Where no factor is below 1 the stage is the plain Euler step and the order of the method is untouched.

### E.2 Positivity

For a cell with content `b >= 0` and requested losses `P >= 0` (outgoing fluxes, or sinks), taking `min(1, b / P)` of
each loss leaves at least 0, whatever the gains are. Applied to the three lines above in turn, with the donor-cell
result as the start (non-negative for an outflow number `dt sum_out M / h0 <= 1`), it gives `a1 >= 0` for **any** `Y`,
`g`, `sigma`: they only enter through fluxes and rates. So the bound holds for every stage and every sweep, converged or
not, and there is no condition on `dt / tau` or on the diffusion number.

Gains and losses are counted per species: rain formation and evaporation of cloud draw on the same cloud,
condensation on vapour and on `S`, which loses `(L / pi)` times the vapour that condenses.

**One joint factor instead of three in turn** was tried: all losses of a species share the donor-cell content. It is
simpler (one pass) and has the same bounds. It limits more under stress (mean transport factor 0.46 to 0.60 against 0.65
on random data) and makes no difference on the moist patch. The caps below need the content after transport anyway, so
the plan keeps *in turn*.

### E.3 Sources that stop at equilibrium

**Phase change.** Let `e*` be the vapour that condenses when the cell `(h1, SD, QvD, QcD)` goes to saturation at the
stage's `pi`, a few Newton iterations of one scalar equation, as in `PhaseChangeBracket::advance()`. The stage takes

```
dt J = dt J^H                         if it has the sign of e* and is no larger
     = e*                             if it is larger
     = 0                              if it has the other sign
```

- It is a factor in [0, 1] on the coefficient `Lambda`, so energy, water and the symmetry of the bracket are exact.
- Non-stiff cells take `J^H`: the order of the method stays (K.2). Stiff cells go to saturation: no instability for any
  `dt / tau`, and `tau: 0` is simply `dt J = e*`, inside the step.
- `e*` is itself limited by the cloud that is there (evaporation) and by `S > 0` (condensation). Rain evaporates by the
  same rule from what the cloud
  reaction leaves.
- With the coupling of reactions to the flow or to each other the factor of the pair is the smaller of the two, as now.

The alternative is an implicit reaction in every stage (backward Euler with `tau / dt`). It is as robust, but first order
in time also where the reaction is slow (measured 0.98 to 1.00 with `ssprk3`, and errors 45 times larger in the cloud at
`tau = 0.1`). Implicit–explicit SSP methods of higher order with no restriction from the stiff term exist, but need
derivatives of the source under a backward-in-time condition (Gottlieb, Grant, Hu and Shu, 2022), and modified Patankar
methods reach second and third order for production–destruction systems (Huang and Shu, 2019) but would have to be made
to fit the bracket. The cap needs neither.

**Exchange between two cells.** For an edge with `n` dimensions the flux of heat is limited to `1 / (2n)` of the amount
`q*` that would make the two temperatures equal, and that of vapour likewise. For the Zerroukat–Allen entropy `q*` has a
closed form, since `ln T = ln pi + alpha (s - g) / g`:

```
q*  = (ln T_1 - ln T_2) / ((alpha/g) (1/(pi_1 h_1) + 1/(pi_2 h_2))),       m* = (q_1 - q_2) / (1/h_1 + 1/h_2)
```

(per area, from the state after transport). For the ideal-gas-like entropy it is a scalar Newton solve. With cross
effects the coupled fluxes have a joint equilibrium; there the cap is the smaller factor of the pair, without the
proof of E.4.

### E.4 Entropy

*A capped source stage never lowers the entropy, for any `dt`.*

- **Phase change.** At fixed `h`, `pi` and total water the entropy of a cell is concave in the condensed amount `e` and
  its maximum is at saturation, `e*`. A step from 0 towards `e*` that does not pass it raises it.
- **Exchange.** Write the new state of a cell as the mean over its `2n` edges of "the cell after `2n` times the exchange
  on this edge alone". Each of these exchanges raises the entropy of its pair, being at most the exchange to the pair's
  maximum. The entropy of a mean is at least the mean of the entropies, so the sum over cells does not fall. At walls the
  missing edges are unchanged copies.
- **Viscosity** heats: `S` grows by `tau : grad u / pi >= 0`.

What is not covered is transport: its entropy error is that of the face values (section Q.4 of the curl-form plan), and a
limited face value is a blend with the donor cell, which raises entropy.

### E.5 `S` with local bounds

Transport keeps `S^T` between `c_min h1` and `c_max h1` as today. The later terms may leave that range in the direction the
physics asks for, and are limited by `S > 0` and the caps only. The statistics report both the range of `S / h` and the
largest change by sources, so that an overshoot of transport cannot hide behind heating.

### E.6 Bounds for sums of tracers

An option gives a weighted sum `Sigma = sum_a w_a a` of densities bounds of its own, for example the total water
`Qv + Qc + Qr`. The bounds are those of a single density: `positive`, `local` or `global`, for `Sigma / h`.

**Why separate limiters are not enough.** Each member stays in its own range, but their factors differ. In a cloud in air
with uniform total water the sum then moves by the difference: 0.2% in the prototype, at every cloud edge.

**The limiter.** All members use the same mass flux and donor cell, so the low-order sum is a donor-celled sum and lies in
its local range for an outflow number of at most 1. With the members' own limited fluxes `W_a = theta_a A_a`, on each face:

```
A_S   = sum_a w_a W_a                                  flux of the sum
D     = A_S - theta_S A_S                              what has to go; theta_S from the room of the sum, below and above
P     = sum of |w_a W_a| over members with the sign of A_S          (P >= |A_S| >= |D|)
W_a  <-  W_a (1 - |D| / P)                             for those members; the others stay
```

- **The sum is exact:** its flux becomes `theta_S A_S`, which is Zalesak's bounded flux.
- **The members keep their bounds:** their fluxes only shrink, and a smaller antidiffusive flux is always allowed.
- **Energy is exact:** the result is another factor in [0, 1] per member and face, thus another face ratio.
- **Not one common factor.** Scaling all members by `theta_S` bounds the sum too, but is wrong where the members cancel.
  With uniform total water `A_S` is round-off and there is no room, so the common factor removes the members' whole
  high-order flux: the error of the cloud triples and derivatives reach 1e6. The rule above takes away only as much as the
  sum has too much; there it is round-off, and the cloud keeps its accuracy (K.5).

**With sources.** Phase changes and rain formation exchange water among the members, so they leave the total water of a cell
as it is, whatever their factors. Vapour diffusion moves it, and gets the statement of E.5: the local range of the
transported part, plus diffusion. For a sum that a reaction changes, the same statement holds with the reaction.

**Rules.** A sum has at least two members, all transported with limits (`bounds: none` is refused); every density is in at
most one sum, since reducing a flux for one sum can break another. Weights may be negative, but then a sum's bounds do not
follow the members' and `positive` needs an initial state that satisfies it. In the sweeps of the energy-conserving method
`theta_a` and `theta_S` only decrease from the fourth sweep, while the shares `1 - |D| / P` are computed anew in each: holding those would break the sum. With `S` in a sum the held upwind sides
can differ between members, and the donor-celled sum is bounded only once they agree; such a sum is therefore refused
until that is solved.

## F. Explicit SSP methods

A method in Shu–Osher form is `u_i = sum_k alpha_ik (u_k + (beta_ik / alpha_ik) dt F(u_k))`. Each bracket becomes a
limited stage from `u_k`:

```
F_k = (E(u_k, dt_k; u_k, dH(u_k), dS(u_k)) - u_k) / dt_k,        dt_k = dt max_i (beta_ik / alpha_ik)
```

- **Bounds.** With a non-negative content at `u_k` and at `u_k + dt_k F_k`, every `u_k + s F_k` with `0 <= s <= dt_k`
  has it too (a mean of the two), so one evaluation serves all stages that use it, and `u_i` is a mean of admissible
  states. The condition is an outflow number of at most 1 for `dt_k`: `dt / 2` for `ssprk43`, `dt / 6` for `ssprk104`.
  Methods without a Shu–Osher form with `C > 0` are refused, with the reason.
- **Caps.** They hold for every stage with its own `dt_k`, and the entropy, being concave, of an SSP combination is at least
  the mean of the entropies of what it combines.
- **Order.** Limiting inside stages can cost order where it is active. Measured: `ssprk3` keeps order 3 without active
  factors and has 2.1 to 2.2 with the cap active in some cells. Limiting only the final combination of a
  Runge–Kutta step (Kuzmin, Quezada de Luna, Ketcheson and Grüll, 2022) avoids that, but the velocity equation needs the
  face ratio and the mass flux of the same evaluation, so the pairing that keeps the energy would be lost. Not planned.
- **Energy.** Explicit steps change it by the time error (2e-7 in the prototype over the run). `close_energy: velocity`
  is offered for them as well: it touches only the velocity, so all bounds stay, and `ssprk3` stays third order
  (measured 2.95 and 3.00). It is off by default for Runge–Kutta methods (N.3).

In code this is small: `ButcherRK` announces a step (`step_sweep(0, dt_k, u_k)`) before each evaluation and calls
`rhs_frozen` with the gradients at `u_k`.

## G. The energy-conserving method

A sweep is `E(x0, dt; (x0 + x^k)/2, gbar^k, sigmabar^k)`, as today. New:

- The caps use the content after the *sweep's* transport, so every sweep is bounded, conserves and does not cross
  equilibrium. The midpoint rule alone oscillates about saturation when `dt / tau` is large; the cap removes that.
- **Stiff convergence.** The plain iteration contracts by about `dt (1 + alpha L q_sat / (g pi)) / (2 tau)` for the
  reaction, so it
  diverges for stiff phase changes (A.3). Where the cap is active the reaction depends on `x^k` only through transport and
  `pi`, and the iteration is that of transport. Whether `converged` reaches its tolerance with cells that switch
  between capped and free was not known when this was written. They do flip; step 2 solved it without holding choices
  (section L.2).
- `psi`, `phi` and the factor of a sum (E.6) only decrease from the fourth sweep, as `theta` does. A capped rate counts
  through its factor.
- The energy closes with the velocity factor, forcings included when they do no work (rain formation does none).

## H. Derivatives

The whole step becomes a chain of expression graphs, so its tangent and adjoint follow from DecLib++'s, in the state, the
coefficients (`tau`, `kappa`, `D`, rates) and `dt`. The derivative is that of the active branch (`Piecewise`), as for WENO
weights and limiters. Three rules come out of the prototype:

1. **Limit the flux, not the factor.** `theta = min(1, b / P)` has derivatives of size `1 / P`, unbounded for an emptying
   cell. The product `theta A` with `|A| <= P` has derivatives of at most about 1 in `b`, `A` and `P`. So the DecLib++ node
   returns `theta A`, written `(A / P) b`.
2. **No quotients in the rates.** `m = min(1, q_c / (q_sat - q_v))` times `(q_sat - q_v)` is `min(q_c, q_sat - q_v)`.
   The present form, with its guard of 1e-30, gives derivatives up to 5e25 in cells without cloud, in a run whose values
   and directional derivatives look fine. Rewritten: 21.
3. **A factor belongs to its own species.** One factor for the edge fluxes of heat *and* vapour makes the heat flux depend
   on the content of an almost dry cell with a derivative of `1 / P` (5e12 in the energy-conserving step; 4 with separate
   factors). Uncoupled fluxes therefore get separate factors. Coupled ones (cross effects) need one factor to stay
   symmetric; their large derivatives in dry cells are a documented limit.

The limiter for sums follows rule 1: the removed flux `D W_a / P` has bounded derivatives, since `|D| <= P` and
`|w_a W_a| <= P`. Where the sum is exactly uniform the step has a kink (the bounds coincide), so differences do not converge to
the tangent there, as at any switch of a limiter; the derivative of the active branch stays of ordinary size (4).

For the energy-conserving method a fixed number of sweeps is differentiated sweep by sweep. The history (factors that
only decrease, held sides) is an input of each sweep and so part of the chain. A converged step is differentiated the same
way over the sweeps it took; the adjoint plan (PR 33, section D) decides how that is stored.

`linearization: frozen-weights` stays available for preconditioners: it holds all factors.

## I. DecLib++

*Step 3 built this differently (section L.3): `FluxLimiter` got the derivatives and the shared sinks, and there are no
`BoundedFlux` and `BoundedSink`.*

Step 4 of the local bounds plan (decided on 2026-12-23) already asks for the limited flux as a node with a derivative in
every input and the time step as a number in a `GlobalSpace`. This plan needs that step, with one addition: **sinks**.

1. **`BoundedFlux`** `(b, A, P) -> theta A`: face fluxes `A` limited so that no cell loses more than its content `b`, with
   `P` the other losses of the cell that share the content (zero for transport). Optional upper bound with its gains, for
   `local` and `global`
   bounds and for sums (E.6), which need no operator of their own: the sharing among members is value-wise on faces. A
   `StencilOperator`: the sums of both cells are formed inside the statement, one pass, no stored factors.
2. **`BoundedSink`** `(b, A, P) -> theta P`: the same factor for a cell sink.
3. **Time step** as a scalar of the graph (`component(dt, 0) * A`), so one operator serves every stage.
4. **`cap`**: an optional input with the largest factors, for the sweeps of G; and the factor itself as an output for
   statistics.
5. **Donor-cell substeps** as a graph (for outflow numbers above 1), with a fixed number per graph.
6. The relation of these to `FluxLimiter`: its `factors()` and `outflow()` stay as they are.

Saturation, the pair exchange and the rates are value-wise expressions and lower today. They are physics and stay in
GEMINA-DEC.

A probe of items 1 to 3 is in the project files (`probe.cpp`): two operators of 15 lines, joined with `d` and
the time step in one graph. It compiles to one kernel program, keeps the bound to 2e-16, and its derivatives in content,
flux, sink and `dt` agree with differences to 2e-10 or better and with their transposes to 1e-13 (one 3e-13), also with
empty cells.

On acceptance of this plan the first DecLib++ pull request also amends step 4 of the plan there.

## J. GEMINA-DEC

*Section L.4 says what step 4 did differently.*

**`BoundedStage`** (`system/bounded_stage.*`) replaces `rhs_in_turn` and the PETSc operations of `StepLimiter`: it builds
one graph

```
(x0, Y, g, sigma, dt, history)  ->  (x1 - x0) / dt, history, diagnostics
```

from what the components give:

| Component | Gives |
|---|---|
| Poisson bracket | mass flux, high-order ratios, the force of a face ratio |
| `moist-diffusion` | edge fluxes per species, equilibrium amounts of a pair |
| `phase-change` | rates per reaction, stoichiometry (which species each takes from and gives to, `S` included), the amount to equilibrium |
| forcing | the same as a reaction: `rain-formation` is cloud to rain with rate `k_r` |
| `shallow-water-viscosity` | its tendency; no budget |

- A new virtual, `std::vector<CellReaction> reactions(...)`, for metric brackets and forcings. A forcing without it is
  outside the budget and refused with `step_limiter`, as now.
- The checks that end a run (`h1 > 0`, too many substeps) stay outside of the graph, as reductions of a diagnostic.
- Round-off reserve (1e-14 of what moved) stays, now as terms of the graph.
- `Integrator::announces_sweeps()` becomes true for `ButcherRK` with a Shu–Osher form.
- A component outside of a limited stage keeps its present tendency, so explicit runs without `step_limiter` do not change.

**Keys**

```yaml
model:
  poisson_brackets:
    - type: curl-form                       # or lie-poisson
      step_limiter:
        default: {bounds: positive}
        per_variable: {S: {bounds: local}}
        sums:                               # optional; none by default
          total_water: {of: [Qv, Qc, Qr], bounds: local}    # or of: {Qv: 1, Qc: 1, Qr: 1} with weights
        equilibrium: cap                    # cap (default) | none: sources stop at their equilibrium
  metric_brackets:
    - {type: phase-change, condensation: {tau: 0.0}, rain_evaporation: {tau: 7200.0}}     # tau 0 inside the step
  forcings:
    - {type: rain-formation, rate: 1.0e-4, threshold: 1.0e-4}                             # inside the budget
timestepping:
  method: ssprk3                            # or energy-conserving with solver: sweeps
  ssprk3: {close_energy: none}              # none (default) | velocity
```

**Statistics:** `max_reaction_number` (`dt` over the reaction's own time) and `max_diffusion_number`; `capped_cells` and
`capped_edges`; mean factor per process; the
entropy change of the source stage; for each sum the range of its ratio and its mean factor. The two numbers tell a user
when a cap is doing the work of a smaller step: capped
cells are robust, not accurate.

## K. What was checked

In the project files folder, `bounded-sources/` (not in the repository). Prototype: 1D periodic curl form with
vapour, cloud, rain, conduction, vapour diffusion, both reactions and rain formation, all unsplit; JAX, so whole steps
are differentiated. Units with `H_0 = g = 1`; 100 cells, `dt` = 0.0029, gravity-wave Courant number about 0.3.

### K.1 Fast condensation

**GEMINA-DEC `main` (8505f5a).** `double-vortex-bounded-curl-form` on 32 x 32 cells for 12 hours, `dt` = 847 s,
rain evaporation at 6 `tau`; reference: `ssprk3` without limiter at a 40 times smaller step.

| `tau` | Step | Total cloud (reference) | Energy | Smallest cloud ratio | Entropy |
|---|---|---|---|---|---|
| 1200 s | 3 sweeps | 3.812e12 (3.811e12) | 2e-16 | 0 | rises |
| 1200 s | converged | 3.813e12 | 2e-16 | 0 | rises |
| 60 s | 3 sweeps | **1.166e13** (3.802e12) | 1e-16 | 0 | falls in 26 of 51 steps |
| 60 s | converged | 3.777e12 | 0 | 0 | falls in 8; no step converges |

**Prototype**, patch of supersaturated air, `tau` = 0.004 (`dt / tau` = 0.74; heating makes the reaction about three times
faster than `tau`). Relative L1 error of the cloud against 5000 steps:

| | no cap | cap | implicit reaction |
|---|---|---|---|
| `ssprk3` | 1.7, entropy falls | 0.14 | 0.18 |
| 3 sweeps | 2.4, entropy falls | 0.021 | 0.059 |
| 12 sweeps | 1.8, entropy falls | 0.035 | 0.070 |

As `tau` goes to 0 the capped step approaches the step with `tau: 0` (cloud within 1% at 1e-3 with `ssprk3`, 1.5% with
sweeps), with energy to 4e-15 and rising entropy.

### K.2 Order in time

Smooth positive fields, 64 cells, against 1600 steps; orders from 50 to 100 and from 100 to 200 steps.

| | `tau` = 0.1, no cap | `tau` = 0.1, cap | `tau` = 0.002, no cap | `tau` = 0.002, cap |
|---|---|---|---|---|
| `ssprk3` | 2.94, 3.00 | 2.11, 2.18 | unstable at 50 and 100 steps | 1.22, 1.57 |
| `ssprk3`, energy closed | 2.95, 3.00 | 2.12, 2.18 | the same | 1.22, 1.58 |
| `ssprk2` | 2.00, 2.00 | 2.00, 2.00 | the same | 1.34, 1.61 |
| 3 sweeps | 2.00, 2.00 | 2.00, 2.00 | fails | 1.53, 2.74 |

The error of the capped `ssprk3` at `tau` = 0.1 is still 9 to 21 times below that of the second-order methods.

### K.3 Conduction and diffusion

Heat number `alpha kappa dt / dx^2`; `alpha` enters because the temperature depends exponentially on `s`.

| Heat number | Pair cap | Smallest `S` of the run | Entropy | Error of `S`, `ssprk3` |
|---|---|---|---|---|
| 0.06 | off / on | 0.79 / 0.79 | rises / rises | 3.3e-5 / 3.3e-5 |
| 0.59 | off / on | 0.28 / 0.79 | falls / rises | 0.20 / 7.7e-4 |
| 5.9 | off / on | 0.16 / 0.79 | falls / rises | 0.25 / 5.1e-3 |

Without the cap three sweeps end in NaN at 0.59 and 5.9; with it they match `ssprk3`. Water is non-negative in all of the
runs that finish.

### K.4 Bounds and derivatives

- One stage from 2000 random states (half of the water cells empty, `dt` over each reaction's time from 0.01 to 100): water
  non-negative to 2e-17 up to an outflow number of 1, and negative at 1.3, as the theory says. Without a budget for `S` it
  reached
  -0.4 to -0.5. With `tau: 0` and only the cloud limiting `e*`, `S` became
  negative (-0.4 in later runs with `S` near 0): the limit by `S > 0` in E.3 is needed. The first prototype had it on
  evaporation instead of
  condensation; with the right side `S` stays positive in 4000 random states.
- Derivatives of three whole steps in state, `dt` and `kappa`: differences converge to the tangent at second order (2.5e-7
  at the smallest increment), and tangent and adjoint agree to 2e-13, for `ssprk3` and four sweeps with limiter, cap of
  the phase
  change and energy closure (the pair cap was not included).

### K.5 Bounds for total water

- One stage of transport from 4000 random states at an outflow number of 0.99, half of the water cells empty, half of the
  states with uniform total water: with the limiter for the sum the total stays in its local range to 9e-14 (in units of the
  saturation ratio scale `q_0`), without it far outside in cells that are almost emptied. No member is below 0 and water is
  conserved to 4e-16.
- 170 steps with cap, reactions and rain, no diffusion; error is relative L1 against 800 cells:

| Cloud in uniform total water, 100 cells | Total leaves its range by | Error of vapour, cloud, rain |
|---|---|---|
| `ssprk3`, separate limiters | 1.7e-3 | 0.0084, 0.030, 0.044 |
| `ssprk3`, sum limited, common factor | 1e-12 | 0.026, 0.089, 0.150 |
| `ssprk3`, sum limited as in E.6 | 2e-12 | 0.0085, 0.030, 0.044 |
| 3 sweeps, separate limiters | 1.7e-3 | 0.0084, 0.030, 0.044 |
| 3 sweeps, sum limited as in E.6 | 2e-12 | 0.0085, 0.030, 0.044 |

- 12 sweeps give the same picture, and so does a supersaturated patch (excess 7e-4 without, 5e-13 with, errors equal
  within 0.5%).
  Energy is exact to 5e-15.
- Derivatives of three whole steps with limiter, cap of the phase change and energy closure, from a state with non-uniform total: differences agree with the
  tangent to 3e-8
  and tangent with adjoint to 1e-13, largest derivative 3.7, with and without the limiter for the sum. From a uniform
  total: largest derivative 4 (`ssprk3`) and 7 (four sweeps); with a common factor 6e5 and 1e6.

**Not checked:** two dimensions, the Lie–Poisson form, walls, cross effects, the ideal-gas-like entropy, `local` bounds
together
with sources, convergence to a tolerance with caps, sums with weights other than 1, and cost.

## L. Order of work

One pull request per step, each from `main`, on Chris's go.

| Step | Where | Content | Done when |
|---|---|---|---|
| 1. Sources stop at equilibrium (done) | GEMINA-DEC | Cap of the phase change, pair cap of diffusion, budget for `S`, in today's `limit_step` graphs; `equilibrium` key; the numbers and counters | the runs of K.1 at `tau` = 60 s are within a few percent of the reference, entropy rises; results at `tau` = 1200 s unchanged where nothing is capped |
| 2. Iteration with caps (done) | GEMINA-DEC | Convergence of `converged` and `anderson` with capped cells, held choices if needed; `tau: 0` inside the step | iteration counts in the report; no unconverged steps in the moist studies |
| 3. Bounded flux and sink (done) | DecLib++ | Section I, items 1 to 4 and 6; amend step 4 of the local bounds plan | operator contract tests, both mappings, walls, 1D to 3D; derivatives bounded with empty cells |
| 4. One graph per stage (done) | GEMINA-DEC | `BoundedStage`, rates without quotients, separate factors; substeps (item 5) | the same numbers as before to 1e-12, exact derivatives of the stage, cost against today |
| 5. Sums of tracers (done) | GEMINA-DEC | The option `sums` of E.6 in the graph of the stage, its statistics and refusals | total water uniform to round-off with a cloud in it, in 2D and both forms; members, energy and accuracy as without; derivative ceiling |
| 6. Explicit SSP (done) | GEMINA-DEC | Stages of `ButcherRK`, `close_energy` | bounds for every SSP method at its limit; order 3 on smooth data |
| 7. Forcings in the budget (done) | GEMINA-DEC | `reactions()`, `rain-formation` (closes S17) | `tswe-bounded-moist` with rain unsplit |
| 8. Derivatives of a step (done) | GEMINA-DEC | Tangent and adjoint of an SSP step and of a step with a fixed number of sweeps, the energy closure included | Taylor and adjoint tests over several steps, with dry cells |
| 9. Studies and documentation (done) | GEMINA-DEC | Section M; theory page, user guide | report pages |

Step 1 goes first because it corrects a wrong answer that `main` gives today, and it needs nothing else. Its expressions move
into the graph of step 4 unchanged. Until step 4 its factors are frozen in derivatives, like those that are there now.
Step 3 can run at the same time as steps 1 and 2. Step 8 needs the recorded step of the adjoint plan (PR 33) only for
long runs; single steps can be tested without it.

### L.1 What step 1 did

- Cap of the phase change, pair cap, budget of `S`, key `equilibrium`, the four statistics, as in E.2 to E.4. For the
  `ideal-gas-like` family the pair's equilibrium is linear in `s` and needs no Newton solve.
- The part of a factor that comes from the budget only decreases from the fourth sweep; the part that comes from the
  equilibrium is found anew
  in each, as in the prototype. Holding it as section G proposed would keep a cell from saturation when its rate falls
  between sweeps.
- With cross effects the smaller of two caps would stop fluxes that run against their own gradient, which is what a cross
  effect is.
  So the shared factor is the one for which the entropy production of the pair or cell does not change its sign, to first order.
- `capped_cells` and `capped_edges` count what stopped on its way to equilibrium, not the small exchanges that rest
  because the transport
  turned their gradient around.
- The runs of K.1, 32 x 32 cells, three sweeps:

| `tau` | Caps | Total cloud (reference) | Entropy | Largest reaction number |
|---|---|---|---|---|
| 60 s | no | 1.166e13 (3.802e12) | falls in 26 of 51 steps | 25 |
| 60 s | yes | 3.807e12 | rises in every step | 21 |
| 1200 s | no | 3.812e12 (3.811e12) | rises | 1.0 |
| 1200 s | yes | 3.812e12 | rises | 1.0 |

- `sweeps: converged` gives the right cloud too (3.808e12) but does not reach its tolerance in 50 of 51 steps at 60 s: step 2.

### L.2 What step 2 did

- **Cause.** The rate in the middle of the step falls by `r / 2` per unit of what the previous sweep moved (`r`: reaction
  number). For `r > 2` a sweep jumps from all to nothing and back, and a cap only bounds the jump.
- **Fix.** Each sweep solves for the amounts per cell with the slope of the rate: a diagonal plus a rank-one matrix, in closed form
  (theory page, "Sources faster than the step"). The fixed point is the same. Nothing is held, so Anderson mixing works and
  the sweep is a differentiable map of the state. The factors that only decreased from the fourth sweep are gone for the reactions.
- With two fast reactions, where one runs out of water the other has to be solved for with what the first one really took.
- `tau: 0` works inside the step, for both entropy families: a sweep takes the distance to saturation.
- Runs of K.1, 32 x 32 cells, 51 steps of 847 s; no unconverged step, no negative water, entropy rises in every step:

| `tau` | Largest reaction number | Sweeps | With `anderson: 5` | Total cloud, converged | Three sweeps |
|---|---|---|---|---|---|
| 1200 s | 1.0 | 27 to 29 | 16 | 3.8129e12 | 3.8125e12 |
| 60 s | 21 | 29 | 16 | 3.8062e12 | 3.8056e12 |
| 1 s | 1240 | 29 | 16 | 3.8059e12 | 3.8053e12 |
| 0 | - | 29 | 16 | 3.8056e12 | 3.8051e12 |

- The report's `tswe-bounded-moist` has the counts on 64 x 64 cells: 19 sweeps with `tau` 1200 s, 20 with 60 s and with 0.
- **Diffusion** was left as it is: at a diffusion number of 0.5 the step settles; at 5.3 the plain iteration hits its limit in
  39 of 51 steps, Anderson mixing settles in 19 sweeps, and three sweeps are fine.
- **Left over:** coupled reactions (`coupling.reactions`) do not settle in cells where one of the two waters runs out, because the
  cross term goes with its square root. For a positive coupling that is so without caps too. (Cured since by a cross term that ends
  linearly, `c min(m_1, m_2)` in place of `c sqrt(m_1 m_2)`, and a cap on the sum, and for strong negative couplings by section L.10.)

### L.3 What step 3 did

- DecLib++ had most of section I by then (its pull requests 227 to 229): `FluxLimiter::factors()` as a node with
  derivatives in all inputs, `LimitedFlux`, the largest factors as an input, and the time step as a scalar of a graph.
- Its pull request 231 adds what was missing: `FluxLimiter::limit()`, in which losses and gains of a cell share the budget of
  the fluxes, and `DonorCellFlux`, the low-order flux with a fixed number of substeps. `BoundedFlux` and `BoundedSink` are dropped.
- Step 4 does not need pull request 231. `limit()` is for sources in one budget with the transport (step 7).

### L.4 What step 4 did

- `BoundedStage` (`system/bounded_stage.*`): one graph from the start, the end that the sweep starts from, the state and
  the gradients of the coefficients, `dt` and what is held, to the tendency and what the next sweep holds. A bracket gives
  its part in `stage_expression()`. `rhs_in_turn`, the four limiter graphs and the PETSc operations between them are gone.
- **Differences to section J.** Brackets give their fluxes and rates as expressions, not as lists of species and
  reactions; that waits for the forcings (step 7). The end of the step is an input as well, because the reactions of step 2
  read it. The number of substeps is fixed per graph, and a sweep that finds that it needs more is evaluated again. Values
  for the statistics are extra outputs.
- **Same numbers.** One step of three sweeps, 10 sets of processes in 3 forms, agrees with `main` to 1e-15 with the rates as
  they were. After three steps 23 of the 30 still do; the others (coupled and odd cross effects, one `ideal-gas-like`) differ by up to
  9e-2, as `main` does from itself when its start changes by 1e-15.
- **Rates without quotients** change results on purpose, by 1e-6 to 2e-4 after one step on 16 x 12 cells with
  water in patches. The distance to saturation in the switch of a reaction is now that of the averaged gradient, the same as in its
  rate. A cut at a distance of 0 inside the rate of `rain_evaporation` made the iteration alternate for `tau` = 1e-6 s,
  because a fast reaction ends next to it. So the cut comes after the solve for the amounts.
- **Derivatives** in all inputs, `dt` included: tangent and differences agree to better than 1e-6 with factors below 1,
  and the adjoint to 1e-12, in both forms. In cells without water the largest entry falls from 1e17 to
  the size of the fastest rate, `1 / tau`.
- **Limits.** `coupling.reactions` and cross effects between waters keep entries without a bound where a water runs
  out (1e16 and more): one root of a content, one shared factor (rule 3 of section H). Cured since, section L.10.
- **Cost**, 128 x 128 cells, compiled kernels, one core: a step of transport alone takes about as long as before (60 to 93 against 63 to 72 ms in two runs), one with
  diffusion and phase changes 112 to 165 against 165 to 210 ms. There are fewer kernels (13 against 20 and 20 against 28), but they are
  larger, and the first compilation takes 1.4 to 1.7 times as long.

### L.5 What step 5 did

- The option `sums` as in E.6, in the graph of the stage, for curl form and Lie–Poisson: factors for the sum's flux from
  DecLib++'s `FluxLimiter`, the shares value-wise on the faces. `of` is a list or a map to weights. With donor-cell substeps the
  local range of a sum is the widest over the substeps, as for a density.
- Statistics are the range of the ratio and the mean factor, under the name of the sum. Refused are sums with
  `S`, with a member without bounds or with one member, a density in two sums, and members of different units.
- **Total water that is uniform stays uniform** to 1e-12 with patches of cloud and rain in it, with phase changes and without, on
  both mappings, periodic and with walls, for 3, 5 and converged sweeps, which settle. Members stay non-negative, energy and water exact.
  Derivatives agree with differences with the limiter of the sum on, and stay below 1000 in a uniform total.
- **Accuracy.** Discs of cloud and rain that overlap, carried once through a periodic box in uniform total water, `weno3`, `local` bounds, three
  sweeps; relative L1 errors on 48 x 36 cells:

| Form | `sums` | Total leaves its range by | Vapour | Cloud | Rain |
|---|---|---|---|---|---|
| curl form | no | 8.7e-2 | 0.0243 | 0.344 | 0.336 |
| curl form | yes | 1e-12 | 0.0229 | 0.382 | 0.371 |
| Lie–Poisson | no | 6.5e-2 | 0.0223 | 0.312 | 0.304 |
| Lie–Poisson | yes | 1e-12 | 0.0217 | 0.331 | 0.329 |

  So the cloud pays 6 to 11% here, where the prototype in one dimension had seen no loss: that is where the
  limiters of cloud and rain clip at different faces, and what they clip has to be taken from the others. The vapour gains.
- The time of a step stays within the scatter of the measurement.

### L.6 What step 6 did

- `ssprk*` and `euler` take a bracket with a `step_limiter`. A model has had a way to ask for the size of the Euler steps since the flux
  limiter of `prescribed-advection` (`set_euler_step()`), so the metriplectic system uses that, and `ButcherRK` steps `rhs()` as
  before; there is no separate call with frozen gradients. Outside a step `rhs()` is the unlimited tendency.
- `BoundedStage` has a second kind, a forward Euler step: the map (x_0, g, sigma, dt) without the end of the step and the
  history. The difference that matters: the reactions take the rate of the start and not the solve of step 2, whose slope of
  half a step would have made every stage first order.
- `close_energy: velocity` for all SSP methods, with the work of the forcings from the weights of the method; also without a limiter.
- **Bounds.** Every method with up to 10 stages, both forms, both mappings, at an outflow number of 0.78 to 0.9 per Euler step, with diffusion
  and reactions 1.5 `tau` long: no negative water, water exact, energy closed. (Reaching that number takes a wind faster than the waves;
  otherwise the waves limit the step.)
- **Order.** `ssprk3` with reactions and diffusion on smooth data and `equilibrium: none`: 2.8 to 3.2, energy closed or not, and equal
  to the unlimited step to 1e-12. With `equilibrium: cap` a single edge whose difference changes its sign within the step can
  lower the order of the vapour there (2.5 in curl form, 0.6 in Lie–Poisson form in the largest norm).
- **Fast condensation.** The runs of K.1 at 32 x 32 cells and 847 s: cloud within 0.05% of three sweeps for `tau` of 1200 s, 60 s and 0,
  entropy rises in every step (table in the user guide).
- **Cost**, 128 x 128 cells, compiled kernels, one core: a step of `ssprk3` with diffusion and phase changes takes 120 to 150 ms, three sweeps
  200 to 220 ms. At this size and `tau` = 60 s (step 211 s) `ssprk3` without the limiter blows up within 20 steps.

### L.7 What step 7 did

- `Forcing` has the two functions that metric brackets have, `limits_to_budget()` and `stage_expression()`, in place of the list
  `reactions()` of section J: every component gives expressions, as in step 4. `rain-formation` uses them, and TODO.md S17 is closed.
- **Forcings come right after the transport**, not last as in section E.1. The phase changes then stop at the saturation of what
  the rain leaves, and the solve of step 2, which reads what the reactions moved in the sweep before, sees no rain in it.
- With `equilibrium: cap` rain formation stops at its threshold, which is its equilibrium, otherwise at no cloud.
- A forcing without these functions is still added to the step without a limit, not refused.
- **Checks.** Three and six sweeps and `ssprk3`, both forms, both mappings, periodic and with walls, rates times step of 0.12 to 1200, with diffusion and
  reactions: no negative water, water and energy exact. Third order on smooth data; derivatives stay bounded in cells without cloud.
- **Left over:** the converged step does not settle for a rate times step above 2 (46 sweeps at 1.2). Three sweeps keep all bounds there.
- **Accuracy.** The moist double vortex of K.1 with `tau` = 1200 s, threshold 1e-4, steps of 847 s; reference `ssprk3` with a tenth of the step:

| Step | Cloud, rate 1e-4 | Rain, rate 1e-4 | Cloud, rate 1e-3 | Rain, rate 1e-3 |
|---|---|---|---|---|
| reference | 4.552e11 | 3.3790e12 | 3.353e11 | 3.5076e12 |
| split (Strang) | 4.550e11 | 3.3795e12 | 3.348e11 | 3.5083e12 |
| three sweeps, unsplit | 4.559e11 | 3.3786e12 | 3.346e11 | 3.5089e12 |
| `ssprk3`, unsplit | 4.542e11 | 3.3799e12 | 3.307e11 | 3.5121e12 |

  The report's `tswe-bounded-moist` gets the unsplit runs with the other studies in step 9.

### L.8 What step 8 did

- **A record, not one big graph.** `StepTape` (`system/step_tape.*`) records what a step does: linear combinations of forms and
  applications of `ComposedOperator`s, with the values these read. `tangent()` runs it forward, `adjoint()` backward. This is
  the recorded step that the adjoint plan (PR 33, section D and question K.2) recommends, in its smallest form, so nothing in PR 33 is decided by it.
  DecLib++ needed no change.
- `MetriplecticSystem` records every graph that it evaluates, the gradients of the energy and the entropy among them, so the
  integrators only record their combinations: `ButcherRK` in both forms, `energy-conserving` with `solver: sweeps`. For the
  closure the Hamiltonian gives `closure_expression()`; the target with the work of the forcings is one number on the tape.
- **A form changed behind the tape's back is an error**, found by its state counter when an operation reads it. A form that was never
  recorded counts as a constant.
- **Refused:** Anderson mixing, the entropy restored per cell (compressible Euler), open boundaries, forcings that depend on time, hand-written nodes.
- **Checks.** Three steps with diffusion, phase changes, rain formation and the closure, `ssprk3`, four sweeps and converged sweeps, both
  forms and both mappings, walls on two sides, 1, 2 and 4 ranks: central differences agree to 1e-6 with converged sweeps and to 4e-8 or better otherwise, tangent and adjoint to 1e-14,
  the largest entry of an adjoint times a random covector is 20, with and without empty cells.
- **Finding: ties.** In a symmetric flow with empty cells the differences do not converge to the tangent (errors up to 1 for the
  momentum): equal neighbours put limiters and upwind switches exactly on their kink. With 5% noise on the same patches, empty cells still
  empty, they agree to 1e-8. Gradients from exactly symmetric states are those of one branch.
- **Cost** for $64^2$ cells: section "Derivatives of steps" of the user guide.
- **Left over:** derivatives in the coefficients and in the step size (the stages have them, the tape holds them fixed; PR 33
  recommends that for the step size and plans the coefficients as its step 6), storage for long runs, second derivatives.

### L.9 What step 9 did

- **Studies** in the verification report, all at level `ci` in a few minutes: `tswe-bounded-stiff`, `tswe-bounded-total-water`,
  `tswe-bounded-sources-temporal` (a study of its own instead of an extended `tswe-bounded-temporal`, since it has other fields and orders),
  `tswe-bounded-problems`, and `tswe-bounded-moist` with `ssprk3`, `ssprk43` and unsplit rain.
- **Phase changes from slow to instantaneous**: every unsplit step is within 0.1% of the cloud of a reference with a tenth of the step, the
  split one within 0.11%. Without caps at `tau` = 60 s: three times the cloud and a falling entropy, as in K.1.
- **Total water**: exact with `sums`, 1.3% out of its range without. Bands of cloud and rain pay at most 2% in their errors, less than the
  discs of L.5.
- **Order with sources**: second (three sweeps) and third (`ssprk3`, flow only) while the step resolves the phase changes, first in the water where
  it does not. That is the price of a cap, which gives the equilibrium and not the way to it.
- **Moist problems M2, M3 and M5** of the report, and geostrophic adjustment: no negative water, everything conserved to round-off, `ssprk3` and three sweeps within 5%.
- **Finding outside the plan:** with `weno3` on the coarse grid of the double jet, explicit SSP steps and the other methods end in different
  flows, with no limiter involved. The study uses `weno5`. (Cured since by the smooth upwind switch, the default in shallow water.)
- **`ssprk43` at cfl 1.2 is unstable** on the moist double vortex, with the limiter and without. 1.0 works.
- **Cost**: table in the user guide. A bounded `ssprk3` step takes 7% less time than three sweeps, and `ssprk43` at its longer step 25% less. Not
  measured: the cost before step 4, which L.4 has for its own runs.
- The report's `self-convergence` takes `values`, the fields to compare.
- **Left over**: the coupling to the flow (S20 of TODO.md, since done in L.10), and the items of L.7 and L.8.

### L.10 Afterwards: cross effects

Asked for by Chris on 2026-12-29 (S20 of TODO.md). Both kinds of cross effects now settle, with derivatives that have a bound.

- **Coupled reactions.** With `c < 0` and a step of many `tau` one water grows out of the other, and the equation of the middle of the step has
  several solutions. A better solver only picks one of them. Three implicit steps inside the cell (half a time of the reactions, four, and the rest; second order and L-stable)
  replace it. Every `c` from -1 to 1 at `tau` from 0.1 to 1e-6 settles in 11 to 14 sweeps, as many as without coupling, and
  a step that the reactions resolve has about a seventh of the error of an uncoupled one.
- **Moist diffusion, before:** derivatives of 1e14 to 1e18 next to empty cells, and most cases at a limit of 200 sweeps from a diffusion number of 0.14.
  One factor for all species let a cell without cloud stop the heat, and the root of a content has no slope at 0.
- **Now:** a factor for each species on its flux and on its force (`T L T`), and roots that end linearly below `trace_ratio`. 15 to 34 sweeps at numbers up
  to 0.5, derivatives below 200. Rule 3 of section H (one factor for coupled fluxes) is not needed: factors on both sides keep the matrix symmetric.
- **A trap:** vapour limited in the flux of heat by the factor of its own flux makes the step alternate at the edge of dry air,
  as that factor jumps to 1 when the flux turns. The part of the coupling that works against the vapour's own diffusion keeps its share instead.
- **Phase changes coupled to the flow.** Three causes kept fast ones from settling: two flow times give two saturation values, and water moves between cloud and rain as
  fast as `tau` allows; the reactions' coupling joined to that of the flow; and long flow times, where the pressure of the reactions turns the flow around within a step.
- **Now** the same three implicit steps in the cell, with exact solutions of each stage instead of linearized ones (those jump), and what the flow drives is linear in the
  divergence and capped. 196 cases of 12 steps (both forms, both entropies, `c` from -1 to 1, `tau` from 0.8 to 1e-3 of the step, flow times up to 8 steps): all but one step settle, within 69 sweeps.
  That one, the first from noise with `c = -1`, goes back and forth between states 1e-6 apart in the mixing ratios.
  Order 1.7 to 2.5, derivatives below 1000, the entropy never falls.
- **A change of the model:** with two different flow times the cross term of the reactions has the factor `min(1, d_rain / |d_cloud|)`, since the rate of rain
  jumped where its distance to saturation passes 0. Nothing changes for equal times or without a coupling to the flow.
- **A limit:** flow times of 25 steps drive a violent flow, with a pressure of the reactions above that of the fluid. The step has to be shorter there.

## M. Tests and studies

**Unit tests** (both forms, both mappings, periodic and walls, 1, 2 and 4 ranks):

- the stage on random states with empty cells, `dt / tau` from 1e-2 to 1e4 and 0, heat numbers up to 100: water, `S` and
  `h` non-negative, water and energy exact, entropy of the source stage not falling;
- a cap that is not active changes nothing, bit for bit;
- every SSP method in the list at an outflow number of 1 per stage; refusal of the others;
- sums: random states with empty cells and uniform totals, members and sum in their ranges; a sum that is not limited
  changes nothing;
  refusal of overlapping sums, unknown members and members without limits;
- `tau: 0` in the step against `saturation-adjustment` for a fluid at rest;
- derivatives: Taylor tests in every input, transposes, and a ceiling on their size with dry cells;
- the present results of `test_step_limiter` with caps off.

**Studies**

| Study | Question |
|---|---|
| `tswe-bounded-stiff` | `tau` from 1 hour to 0 at a fixed step: cloud, entropy, capped cells; explicit, 3 sweeps, converged, Strang split |
| `tswe-bounded-moist` (extended) | unsplit rain, `ssprk3`, `ssprk43` |
| `tswe-bounded-temporal` (extended) | order in time with sources, slow and stiff |
| M2, M3 and M5 of the moist problems | the bounded step on real flows, which has not been run yet |
| `tswe-bounded-total-water` | a cloud in uniform and in varying total water: range of the total, errors of the members, with and without `sums` |
| cost | time per simulated day: limited `ssprk3` against three sweeps, before and after step 4 |

The shallow water study (PR 87) lists "`step_limiter` with SSPRK: refused"; step 6 made that row wrong.

## N. Decisions

Chris decided on 2026-12-24: the proposed defaults, except for number 5.

1. **Caps** are on by default with `step_limiter`. They change results only where the step is too long for the source, and
   those results are wrong today. `equilibrium: none` is there for comparison.
2. **Stiff sources** are capped, not implicit: second order where the source is slow, one evaluation, bracket form.
3. **Energy closure** for SSP Runge–Kutta methods is off unless asked for, so `ssprk3` stays what its name says.
4. **`local` bounds with sources** mean "local range of the transported part, plus sources" (E.5).
5. **Sums of related tracers**, such as the total water `Qv + Qc + Qr`, can be bounded on request (E.6). The proposal had
been
   to report the total only. Off by default.
6. **Order:** step 1 comes before the DecLib++ step, with frozen factors until step 4.

## O. Not in this plan

- Compressible Euler: its bounded step has its own limiter in energy form. The caps and the DecLib++ nodes are written so
  that it could use them for reactions and conduction later.
- Open boundaries with the limiter (S18), mapped grids for the curl form, momentum bounds.
- Higher-order treatment of stiff sources (multi-derivative or Patankar methods).
- Fall-out of rain from the layer.
- An implicit treatment of gravity waves.

## P. Sources

- Zalesak, J. Comput. Phys. 31 (1979): the flux limiter.
- Gottlieb, Shu and Tadmor, SIAM Review 43 (2001): SSP methods.
- J. Huang and C.-W. Shu, *Positivity-preserving time discretizations for production–destruction equations with
  applications to non-equilibrium flows* (2019), <https://par.nsf.gov/servlets/purl/10093260>: second order, positive for
  any stiffness of the source, with the convective step restriction only.
- S. Gottlieb, Z. Grant, J. Hu and R. Shu, *High order strong stability preserving multi-derivative implicit and IMEX
  Runge–Kutta methods with asymptotic preserving properties* (2022), <https://arxiv.org/abs/2102.11939>.
- D. Kuzmin, M. Quezada de Luna, D. Ketcheson and J. Grüll, *Bound-preserving flux limiting for high-order explicit
  Runge–Kutta time discretizations of hyperbolic conservation laws* (2022), <https://arxiv.org/abs/2009.01133>.
- P. Knobloch, D. Kuzmin and A. Jha, *Well-balanced convex limiting for finite element discretizations of steady
  convection-diffusion-reaction equations* (2024), <https://arxiv.org/abs/2401.03964>: sources inside the bar states of a
  convex limiter.
- Here: `TODO-curl-form-thermal-shallow-water.md` (sections Q and R), `bound-preserving-energy-conserving-stepping.md`;
  DecLib++ `plans/TODO-local-bounds-limiting.md`; the adjoint plan in PR 33; the shallow water study plan in PR 87.
