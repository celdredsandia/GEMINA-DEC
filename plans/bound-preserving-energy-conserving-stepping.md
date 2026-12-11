# Bound-preserving energy-conserving time stepping for the unified LP scheme

Dec 10, 2026 · Chris Eldred · exported from the [Claude Doc](https://claude.ai/artifact/EC2MGUPQKg4PL6rqbi3MFz) on 2026-12-11

A bound-preserving energy-conserving (EC) step exists for candidates A and B of PR 28. It keeps (ρ, m, s) as predicted variables and the EC fixed point, and changes how the step is iterated and where the limiter acts. In the 1D prototype it runs all 19 ideal-gas problems tried, including the 11 that the explicit scheme fails in its first step. It is now built in C++ ([PR 35](https://github.com/celdredsandia/GEMINA-DEC/pull/35)): at 200 cells SSPRK3 fails 15 of the 38 one-dimensional problems and the EC step runs all 38. The C++ results are at the end of the Recommendation section.

## Summary

- **The step.** The converged EC step is an implicit flux-form update of (ρ, m, E) with s recovered from E. Iterating in that form and limiting every sweep towards the forward-Euler Lax-Friedrichs update of the old state keeps the invariant domain and the local entropy bounds. This is proven for CFL ≤ 1/2, given a viscosity coefficient that bounds the wave speeds.
- **SSP theory for continuous-stage methods.** I found none published. Worked out here: the AVF method has SSP coefficient 2, EC collocation with two or more stages has 0, and the partitioned EC integrator is a backward-Euler half step plus a forward-Euler half step with a frozen averaged gradient. That last form needs a forward-Euler property uniform in the gradient, which holds for limited transport and is not provable for the Lax-Friedrichs flux.
- **Explicit schemes.** A two-sweep truncation has SSP coefficient 2 b\_0, so an SSP explicit scheme and an accurate gradient average exclude each other. With the limiter this does not matter: three sweeps give an explicit second-order scheme at the cost of SSPRK3, with energy and bounds exact.
- **Limiter in the fixed-point iteration.** The pen-and-paper idea holds. Every sweep is an Euler-type update of the old state with frozen fluxes, so face-flux scalings can keep it in bounds. Three things are needed: a low-order flux built from the old state, the actual Δt, and limiter factors that only decrease after the third sweep.
- **Limits.** Steps above CFL 1/2 need another low-order update. In the prototype a subcycled forward-Euler update and a backward-Euler update both work, and three sweeps then run up to CFL 0.9. On stationary shocks 10 to 17% of the steps do not converge in 50 sweeps. The prototype's EC step for candidate A has a momentum defect of 3e-6 to 3e-4; the C++ step has none.

## The converged EC step is a flux-form update of (ρ, m, E)

The converged energy-conserving step in x = (ρ, m, s) equals an implicit finite-volume step for U = (ρ, m, E), with the entropy recovered from the energy. This holds for candidates A and B of PR 28 and for any frozen face values.

The one-stage EC step (the AVF form of the Cohen-Hairer method) is

```latex
x_1 = x_0 + \Delta t\,\big[J(Y) + M(Y)\big]\,\bar g,\qquad Y=\tfrac12(x_0+x_1),\qquad \bar g=\int_0^1 \nabla H\big(x_0+\xi\,(x_1-x_0)\big)\,d\xi
```

Here ḡ = (B̄, ū, T̄) in every cell, and the face values and the metric coefficient are frozen at Y. Three facts combine:

1. H is a sum of cell energies, so ḡ\_i · (x1 − x0)\_i = E\_i(x1) − E\_i(x0) in every cell, not only in the sum.
2. The Lie-Poisson bracket with frozen face values (ρ\_f, s\_f, m\_f) has a local energy flux for any gradient field (B̄, ū, T̄), shown below for a face between cells i and j.
3. The metric bracket of PR 28 is a flux of (ρ, m, E) by construction.

```latex
F_E = \tfrac12\rho_f\,(\bar B_i\bar u_j+\bar u_i\bar B_j) + \tfrac12 s_f\,(\bar T_i\bar u_j+\bar u_i\bar T_j) + m_f\,\bar u_i\bar u_j
```

Together they give

```latex
U_1 = U_0 - \frac{\Delta t}{h}\,D\,F(Y;\bar g),\qquad s_1 = s(U_1)
```

Two consequences follow.

- The failure of the explicit scheme on strong pressure jumps (ds = dE / T\_old overshoots) is absent from the converged step, because T̄ is a secant temperature. It is still present in the iteration: the first Picard sweep in (ρ, m, s) is the explicit Euler step.
- The bound question becomes whether U1 lies in the convex set {ρ > 0, e > 0, σ ≥ σ\_min}, which is the setting of convex limiting.

### Energy-consistent sweeps

The iteration that avoids the overshoot updates U and recovers s from it:

```latex
U^{k+1} = U_0 - \frac{\Delta t}{h}\,D\,F(Y^k;\bar g^k),\qquad s^{k+1}=s(U^{k+1})
```

It has the same fixed point as the Picard iteration in (ρ, m, s) wherever T̄ ≠ 0. Every sweep conserves mass and energy to round-off, for any solver tolerance and any quadrature of ḡ. The tolerance only controls how well the entropy equation of the bracket holds, so it can be loose.

### The same sweeps with (ρ, m, s) as the only state

The sweeps need no (ρ, m, E) vector and no inverse of the equation of state. Each sweep updates x from the bracket and then takes the entropy of each cell from that cell's own energy balance:

```latex
\tilde x = x_0 + \Delta t\,R(Y^k;\bar g^k), \qquad (\rho,m)^{k+1} = (\tilde\rho,\tilde m), \qquad H_i(\rho^{k+1}_i, m^{k+1}_i, s^{k+1}_i) = H_i(x_0) + \bar g^k_i\cdot(\tilde x - x_0)_i
```

The last relation is a scalar equation for s in each cell. H is increasing and convex in s, so a safeguarded Newton iteration with derivative T solves it using values of H only. Energy enters as one number per cell, the pairing ḡ·Δx on which the EC integrator is built. In metriplectic terms the sweep is followed by a shift along ∇S onto the local energy balance. The limiter checks s ≥ σ\_min ρ by evaluating H at the bound state (ρ, m, σ\_min ρ).

The entropy row cannot be left as the bracket gives it. Two ways of doing so were tested at 200 cells, CFL 0.3.

| Entropy row | Result |
| --- | --- |
| Plain Picard, Δs = Q/T̄ with the secant temperature of the previous iterate | First sweep is the explicit step. For an ideal gas at fixed density the contraction factor is 1 − r ln r/(r − 1) with r = e1/e0, so it diverges once the internal energy of a cell rises by more than about 4.9 times in a step. Fails 9 of 19 problems |
| Secant temperature implicit, T̄(x0, x)(s − s0) = Q per cell | Runs 16 of 19. Fails LeBlanc and contact-10000 in step 1 and loses contact-100: the lagged Q can ask for more cooling than the cell holds, and the equation then has no root. Energy error set by the quadrature of T̄ (3e-4 on Toro 3 with 5 Gauss points) |
| Cell energy balance (above), root finder that only evaluates H | Same results as the sweeps written in (ρ, m, E): runs all 19 problems, density within 0.2% and the same sweep counts, energy to round-off |

## SSP theory for continuous-stage Runge-Kutta methods

I found no published SSP theory for continuous-stage (CSRK) or partitioned continuous-stage (pCSRK) methods. Kraaijevanger's criterion carries over to kernels directly and gives three results: the AVF method has SSP coefficient 2, the higher-order EC collocation methods have 0, and an explicit truncation has 2 b\_0, where b\_0 is the quadrature weight at the old state.

Throughout, F has the forward-Euler property on a closed convex set A: y + τ F(y) is in A for all y in A and τ ≤ τ\_FE.

### AVF has C = 2

The AVF step y1 = y0 + h ∫ F(y0 + ξ (y1 − y0)) dξ can be rewritten, using ∫ (y0 + ξ (y1 − y0)) dξ = (y0 + y1)/2, as

```latex
y_1 = \int_0^1 G\big(y_0+\xi\,(y_1-y_0)\big)\,d\xi,\qquad G(y) = y + \tfrac{h}{2}F(y)
```

So y1 is an average of forward-Euler half steps taken from the points of the segment between y0 and y1. For h ≤ 2 τ\_FE the fixed-point map sends A into A, so every Picard iterate and the limit stay in A. Any quadrature with positive weights keeps this.

In kernel form the method has A(τ, ξ) = τ and B = 1. The Shu-Osher weights at radius r are

```latex
(I+rA)^{-1}1 = 1-\frac{r\,\tau}{1+r/2}\;\ge 0 \iff r\le 2,\qquad A\,(I+rA)^{-1} = \frac{\tau}{1+r/2}\;\ge 0
```

This is the coefficient of the implicit midpoint rule, the best a second-order implicit method reaches per stage \[Ketcheson, Macdonald, Gottlieb\].

### EC collocation with two or more stages has C = 0

The kernel of the two-stage energy-preserving collocation method is negative near (τ, ξ) = (0, 1), and a kernel that changes sign gives C = 0. The same holds for the Gauss methods they are built on. Only the one-stage EC method can be bound preserving by an SSP argument.

### The EC integrator is partitioned, and that is where the proof stops

The integrator evaluates face values and coefficients at the midpoint and averages only the gradient. Writing Φ(z; g) = \[J(z) + M(z)\] g, its Shu-Osher form is a backward-Euler half step followed by a forward-Euler half step with the same frozen gradient:

```latex
Y = x_0+\tfrac{h}{2}\,\Phi(Y;\bar g),\qquad x_1 = Y+\tfrac{h}{2}\,\Phi(Y;\bar g)
```

Bounds hold for h ≤ 2 τ if z + τ Φ(z; g) stays in A for every admissible gradient g, not only for g = ∇H(z). Call this the mixed forward-Euler property.

- Transport with bounded or upwind face values built from z has it, with the CFL number measured by the velocity in g. This covers the upwind faces of candidate B.
- In conservative variables there is a sharper form. E is convex in (ρ, m, s), so the cell energy of Y is at most the mean of E0 and E1. Hence (U0 + U1)/2 = U(Y) + (0, 0, δ) with δ ≥ 0, and adding heat keeps a state in A. So x1 is in A whenever U(Y) + (h/2) L(Y; ḡ) is.
- For the local Lax-Friedrichs flux the proof fails at one point. The skew flux uses ḡ in place of ∇H(Y), an O(Δt²) change, and the bar-state argument of Guermond and Popov needs the physical flux of the state itself.
- Only global bounds pass through an implicit step. Bounds taken from a cell's neighbours at the old time do not.

### Explicit schemes

Truncating the Picard iteration after k sweeps gives an explicit CSRK method. It cannot conserve energy for general H: the energy-preservation condition of Miyatake and Butcher asks for a kernel whose τ-derivative is symmetric, which an explicit kernel cannot have. For two sweeps with a quadrature that has nodes c\_j and weights b\_j, Kraaijevanger's criterion gives

```latex
C = \min\big(2\,b_0,\;1/c_{\max}\big),\qquad b_0 = \text{weight of the node } \xi=0
```

The trapezoidal rule gives C = 1 (the method is then SSPRK2), Simpson gives 1/3, and Gauss quadrature or the exact integral give 0. So an accurate ḡ and an SSP explicit scheme exclude each other, and the explicit variants need the limiter of the next section. With energy-consistent sweeps the quadrature does not affect energy conservation, which removes the reason to want an exact integral.

## Limiter inside the iteration

Scaling face fluxes inside the sweeps makes every iterate and the converged step bound preserving. The condition is that the low-order flux the limiter falls back on is the forward-Euler local Lax-Friedrichs flux of the old state x0, and that the limiter uses the actual Δt. The proof holds for CFL ≤ 1/2.

### One sweep

1. Form Y^k and ḡ^k from x0 and the current iterate. The high-order flux is F^H = F\*(Y^k; ḡ^k) + c\_H (F^L − F\*)(Y^k), with c\_H the sensor or entropy-viscosity coefficient.
2. The low-order update U^L = U0 − (Δt/h) D F^L(U0) is computed once per step. It lies in the invariant domain and within the local entropy bounds of x0 for CFL ≤ 1/2 when W\_f bounds the wave speeds of the face \[Guermond, Popov\], whatever the iterate is.
3. Each face gets the largest θ\_f in \[0, 1\] for which U^L + 2 (Δt/h) θ\_f (F^L(U0) − F^H) keeps ρ > 0 and σ ≥ σ\_min in both adjacent cells.
4. U^{k+1} = U^L + (Δt/h) D \[θ (F^L(U0) − F^H)\], and s^{k+1} = s(U^{k+1}).

### What this gives

- Every sweep is in the invariant domain by convexity, so the bounds do not depend on convergence and the sweeps can be truncated.
- Every sweep conserves mass and energy to round-off.
- Where θ = 1 the fixed point is the EC step of the semi-discrete scheme, unchanged.
- Where θ < 1 the face carries a blend with an explicit flux of x0. That face is first order in time and its dissipation is no longer the bracket's symmetric form in ḡ. It stays conservative.

### Why the step-free limiter of PR 28 cannot do this

The PR 28 limiter measures each cell's budget for a forward-Euler step taken from the state it limits. In the EC step the fluxes are evaluated at Y and applied to x0, so the budget is spent on a different state. The limiter has to see x0, the iterate and Δt.

### Two changes the iteration needs to converge

- **Limiter factors may only decrease after sweep 3.** Recomputed freely, they flip in cells that sit exactly on a bound and the iteration stalls: on Lax, 412 of 435 steps did not reach 1e-10 in 200 sweeps. A smaller θ is always admissible, so the bounds still hold in every sweep. With this rule Lax takes 14 sweeps per step.
- **The sensor coefficient c\_H is taken at x0.** Evaluated at Y it made 22 of 140 Sod steps stall at 100 cells. Lagging it changes neither energy conservation nor the sign of the dissipation.

### Time-centered low-order flux

The alternative target is the time-centered flux with c\_f = 1. The limiter is then a pure scaling of the metric coefficient, c\_f = 1 − θ\_f (1 − c\_H), and every face keeps the bracket form. There is no proof (previous section), and in the prototype this low-order update left the local bounds in 7 to 827 cell-sweeps per run on problems where the forward-Euler one never does. Global minimum entropy and the errors were the same to within 3%.

### Larger steps

Beyond CFL 1/2 the forward-Euler target is not available. The low-order update then has to be implicit as well, for example backward-Euler Lax-Friedrichs, which is bound preserving for any step \[Fanizza, Renac\]. Subcycling the forward-Euler update does the same explicitly. Both are measured in the section Other solvers and steps above CFL 1/2.

## Prototype results

The limited EC step ran all 19 ideal-gas problems tried, at 200 and 400 cells and at CFL 0.3 and 0.5. The explicit scheme in (ρ, m, s) fails 11 of them in its first step.

The runs use the 1D Python prototype of candidates A and B, which matched the C++ driver within 3% for the explicit scheme. Settings: sensor coefficient, tolerance 1e-10 on the sweeps, 5 Gauss points for ḡ. The problems are the 11 classic ones and the 8 newer ones that need neither walls nor a non-ideal gas.

### Density error (L1), 400 cells, CFL 0.3

| Problem | Explicit (ρ, m, s) | Explicit (ρ, m, E) | EC, A | EC 3 sweeps, A | EC, B | Sweeps per step, A |
| --- | --- | --- | --- | --- | --- | --- |
| Sod | 6.81e-3 | 6.17e-3 | 6.15e-3 | 6.15e-3 | 5.64e-3 | 12 |
| Lax | 2.77e-2 | 2.76e-2 | 2.77e-2 | 2.77e-2 | 2.76e-2 | 17 |
| Modified Sod | 8.81e-3 | 8.71e-3 | 8.74e-3 | 8.74e-3 | 8.52e-3 | 14 |
| Toro 1 | 7.42e-3 | 6.73e-3 | 6.70e-3 | 6.70e-3 | 6.20e-3 | 13 |
| Toro 2 | 7.25e-3 | 6.89e-3 | 6.80e-3 | 6.81e-3 | 5.60e-3 | 13 |
| Toro 3 | fails | 1.42e-1 | 1.42e-1 | 1.42e-1 | 1.43e-1 | 14 |
| Toro 4 | fails | 1.37e-1 | 1.37e-1 | 1.37e-1 | 1.39e-1 | 13 |
| Toro 5 | fails | 5.31e-1 | 5.36e-1 | 5.37e-1 | 5.36e-1 | 16 |
| LeBlanc | fails | 3.19e-2 | 3.22e-2 | 3.22e-2 | 2.22e-2 | 14 |
| Slow shock | 5.68e-3 | 5.58e-3 | 5.61e-3 | 5.61e-3 | 5.61e-3 | 15 |
| Stationary contact | fails | 8.97e-2 | 8.89e-2 | 8.94e-2 | 8.85e-2 | 18 |
| Planar Noh, γ = 5/3 | fails | 1.88e-2 | 1.89e-2 | 1.89e-2 | 1.89e-2 | 15 |
| Planar Noh, γ = 7/5 | fails | 2.65e-2 | 2.66e-2 | 2.66e-2 | 2.66e-2 | 15 |
| Peak | fails | 2.93e-1 | 2.94e-1 | 2.94e-1 | 2.93e-1 | 28 |
| Stationary shock, Mach 5 | fails | 1.10e-2 | 1.10e-2 | 1.10e-2 | 1.10e-2 | 28 |
| Stationary shock, Mach 20 | fails | 1.38e-2 | 1.38e-2 | 1.37e-2 | 1.37e-2 | 10 |
| Contact 100:1 | 2.57e0 | 3.02e0 | 2.87e0 | 2.87e0 | 2.84e0 | 18 |
| Contact 10000:1 | fails | 2.77e2 | 2.62e2 | 2.63e2 | 2.61e2 | 16 |
| Vacuum generation | 1.35e-2 | 1.35e-2 | 1.37e-2 | 1.37e-2 | 1.16e-2 | 18 |

The explicit columns are SSPRK3. "Explicit (ρ, m, s)" is the PR 28 scheme with its step-free limiter. "Explicit (ρ, m, E)" advances the same fluxes in conservative variables with convex limiting and is the reference for what a bound-preserving scheme reaches.

### What the runs show

- **Energy.** The cell energy balance holds to 5e-15 relative at the end of every step, converged or cut after three sweeps.
- **Bounds.** The global minimum of σ is kept to 4e-11, and to 1e-9 on the Noh problems, where e is recovered from E at a pressure of 1e-6.
- **Accuracy.** The density error of the EC step is within 1.5% of the explicit conservative scheme on 17 problems and 5% lower on the two contacts.
- **Weak spot.** At the two contacts the velocity error is larger than with the explicit conservative scheme: 5.0e-5 against 1.0e-5 at 100:1, and 2.3e-4 against 6.2e-6 at 10000:1. The cause is the momentum defect of the step (next section).
- **Cost.** Converged, the EC step took 4.8 times the run time of explicit SSPRK3 in (ρ, m, E). Three sweeps took 0.9 times, with density errors within 0.6% of the converged step.
- **Order in time.** On a smooth periodic problem the converged step and the truncations to 2 and 3 sweeps are second order (measured 1.93 to 2.00). Three sweeps reproduce the converged error to within 9%, two sweeps have 2.4 times that error. One sweep is first order.
- **Convergence.** At CFL 0.3 the sweeps reached 1e-10 except in 7% of the steps of the Mach 5 shock and 0.5% of the Mach 20 shock. At CFL 0.5 and 200 cells all 19 problems run with 14 to 60 sweeps per step, and 3% to 15% of the steps of three problems did not reach the tolerance in 200 sweeps. Bounds and energy hold in those steps as well.

### What does not work

| Variant | Outcome at 200 cells, CFL 0.3 |
| --- | --- |
| Picard sweeps in (ρ, m, s), limiter inside | Fails 9 of 19 within the first two steps; Toro 5 runs with a cell energy error of 0.6 |
| Energy-consistent sweeps, no limiter | Fails LeBlanc; minimum σ undershoots by up to 0.6 (Noh) |
| Limiter factors recomputed in every sweep | Runs, but stalls: 95% of the Lax steps do not converge |
| Time-centered Lax-Friedrichs flux alone, no limiter | Runs 6 of 6 at CFL 0.3, loses LeBlanc at 0.5, Sod at 0.9, all at 1.2 |

The last row is the numerical side of the missing proof: the pure AVF method would keep the bounds up to twice the forward-Euler step, which is CFL 1 here.

## Momentum conservation of the step, and candidate B

The EC step conserves momentum only if the Gibbs-Duhem condition is imposed with the averaged gradient. Face values built from the midpoint state alone leave a small defect in candidate A.

### Candidate A

The momentum equation of the step is conservative when, on every face,

```latex
\rho_f\,[\bar B] + s_f\,[\bar T] + m_f\,[\bar u] = [\Pi] \quad\text{for some cell quantity } \Pi
```

Gibbs-Duhem means computed from Y satisfy this with the potentials of Y, not with the averaged ones. The accumulated defect, relative to the initial ∫(|m| + ρc) dx, was 3e-6 to 3e-4 at 400 cells on the problems with shocks or contacts. The explicit scheme has round-off.

Projecting the line-integral means onto the condition of the step, with m\_f = ρ\_f mean(u\_Y) and Π = p(Y), brings the defect to 1e-13 or below (200 cells). The face values change by O(Δt²). On the 100:1 contact it also lowered the velocity error from 1.1e-4 to 3.0e-5 and the pressure error from 6.2e-4 to 7.7e-5.

This projection is not ready: with it the iteration failed to reach 1e-10 in 265 of 728 steps on contact-100 and in 1995 of 8366 steps on the Mach 20 stationary shock.

### Candidate B

B works in the EC step without changes to the theory. The bracket conserves energy for any frozen face values, so the upwind values on expanding faces can be taken from Y. B has no conservative momentum flux on those faces. The prototype carries the per-face momentum defect as a source that the limiter scales with the same θ\_f as the flux.

The gains of B over A carry over from the explicit scheme (columns A and B of the results table): at 400 cells the density error falls by 18% on Toro 2, 31% on LeBlanc and 8% on Sod, and the velocity error on Toro 2 halves. On vacuum generation the density error falls by 15% while the velocity error rises by 57%, as it did with the explicit scheme. The momentum defect of B was up to 1.4e-3.

## Recommendation

Build this as a solver mode of the existing EC integrator on the PR 28 line: energy-consistent sweeps with the convex limiter towards the forward-Euler Lax-Friedrichs update of x0. The predicted variables stay (ρ, m, s) and the fixed point is the EC step of the PR 28 scheme wherever the limiter is inactive.

Two ways to run it come out of the same code:

- **Converged** (8 to 17 sweeps per step at tolerance 1e-10 in the prototype): the entropy equation of the bracket holds exactly, so entropy changes only by transport and by the metric bracket.
- **Three sweeps**: explicit, second order, the cost of SSPRK3. Mass, energy and the bounds are still exact. The entropy equation holds to O(Δt⁴) per step where the limiter is inactive.

Both are limited to CFL 1/2 by the low-order target.

### The C++ version (PR 35)

| Piece | As built |
| --- | --- |
| Solver mode | `energy-conserving` with `solver: sweeps` and `sweeps: converged` or a number. One stage only. |
| Entropy of a cell | Root of the cell's energy balance H\_c(ρ, m, s) = H\_c(x0) + ⟨ḡ, x̃ − x0⟩\_c, a scalar solve with values of H only, for every equation of state. No (ρ, m, E) state and no inverse of the equation of state. |
| Bracket fluxes | `conservative_fluxes()` with the midpoint state and ḡ. The Gibbs-Duhem face values are projected with the chemical potential and temperature of ḡ, so the momentum balance closes in the step. |
| Limiter | Inside the step, in `viscous-regularization` with `target: guermond-popov` and `convex_limiter`: flux Φ0 + θ (Φ − Φ0) with Φ0 the Lax-Friedrichs flux of x0, θ by bisection on ρ > 0 and E − \|m\|²/2ρ ≥ U\_int(ρ, σ\_min ρ). |
| Convergence | c\_H and σ\_min frozen at x0, θ non-increasing from the fourth sweep. The entropy counts with the precision its energy gives it, which Noh's cold gas needs. Unconverged steps are accepted and counted. |

Measured with the C++ code on the 38 one-dimensional problems, 200 cells, CFL 0.3, candidate A with the sensor:

- **Robustness.** SSPRK3 fails 15 problems in the first steps (Toro 3, 4, 5, LeBlanc, stationary contact, contact 10⁴, three Noh problems, peak, stationary shocks of Mach 5 and 20, Woodward-Colella, JWL blast wave, Mie-Grüneisen tube). The EC step runs all 38, converged and with three sweeps.
- **Accuracy.** On the 23 problems SSPRK3 runs, the density errors with three sweeps lie between 15% below and 9% above those of SSPRK3, within 2% on 10. Converged and three sweeps differ by at most 1.7%.
- **Conservation.** Energy at round-off without boundary fluxes (3e-15 on Sod), momentum 2e-15 on a periodic moving Sod problem.
- **Cost.** Three sweeps cost about as much as SSPRK3. Converged: 5 to 18 sweeps per step on average, 32 on LeBlanc.
- **Not converged at 50 sweeps.** 10 to 17% of the steps on the stationary shocks and 6% on LeBlanc.
- **Candidate B.** Three sweeps run all 38, with density errors between 19% below and 1.4% above those of A. The bounds are not proved on expanding faces: the low-order update left them on 25 problems (a few cell updates each), and the converged iteration fails on the contact of density ratio 10⁴.

PR 22 (the energy-coordinate EC integrator of 7 December) is closed. This design does not need it.

## Other solvers and steps above CFL 1/2

Anderson acceleration and Newton-Krylov can both replace the plain sweeps without losing any property of the step, but at CFL 0.3 neither is cheaper than the sweeps. The step size is limited by the low-order update and by the stability of the truncated iteration, not by the solver. With a subcycled forward-Euler low-order update, three sweeps run all 19 problems at CFL 0.9 with density errors within -9% to +12% of the merged scheme at CFL 0.3, in a third of the steps. A backward-Euler low-order update also keeps the bounds, up to CFL 4, but costs more and is more diffusive.

All numbers in this section are from the 1D prototype (candidate A with the sensor, 19 problems, 200 cells, run on 2026-12-11). None of it is in the C++ code.

### What a solver may change

One limited sweep is a map Φ from an input state to an output state. For any input, the output conserves mass, momentum and energy and lies in the limiter's bounds. The input only decides which high-order fluxes are limited. A solver therefore only chooses inputs, and the accepted state is always the output of a sweep. The step is converged when input and output agree.

Three solvers were tried:

- **Anderson acceleration AA(m)**, a quasi-Newton method: the next input is a least-squares mix of the last m + 1 inputs and outputs. If the mix has a non-positive density, the solver falls back to the last output.
- **Newton with frozen limiter factors**: Newton's method for x = Φ\_θ(x) with θ fixed, then one limited sweep in which θ can only decrease, repeated until that sweep changes nothing. The Jacobian is applied matrix-free in GMRES (finite-difference products), or assembled by coloured finite differences.
- **Newton with the limiter inside the residual**: GMRES on x - Φ(x), with θ recomputed in every evaluation.

The rule that θ only decreases after the third evaluation is what makes the iteration converge, for every solver. Without it, plain sweeps and AA(3) both run into the limit of 200 evaluations in most steps of Lax and Toro 5 (100 cells): the set of limited faces keeps switching.

### Solvers at CFL 0.3

At CFL 0.3 no solver is cheaper than plain sweeps on the whole set. The table gives evaluations of Φ per step with the forward-Euler low-order update, and in brackets the steps that did not converge (limit: 200 evaluations, or 12 outer loops for Newton).

| Problem | Steps | Sweeps | AA(1) | AA(3) | AA(5) | Newton-Krylov, frozen θ |
| --- | --- | --- | --- | --- | --- | --- |
| Sod | 286 | 12.3 | 11.0 | 10.0 | 10.0 | 22.3 |
| Lax | 435 | 14.1 | 15.7 | 20.1 | 25.1 | 40.1 (129) |
| Modified Sod | 359 | 13.2 | 12.7 | 14.2 | 15.6 | 25.2 |
| Toro 1 | 359 | 12.4 | 11.0 | 10.0 | 10.0 | 22.6 |
| Toro 2 | 275 | 10.8 | 11.5 | 14.2 | 16.5 | 23.4 |
| Toro 3 | 418 | 13.3 | 11.5 | 11.1 | 10.3 | 29.4 (12) |
| Toro 4 | 385 | 12.9 | 11.1 | 10.7 | 10.1 | 26.9 (2) |
| Toro 5 | 700 | 16.0 | 16.6 | 21.2 | 26.6 | 44.2 (31) |
| LeBlanc | 489 | 14.4 | 14.6 | 13.6 | 12.3 | 20.5 |
| Slow shock | 6165 | 11.0 | 11.9 | 15.2 | 18.9 | 31.8 (114) |
| Stationary contact | 457 | 14.2 | 16.5 | 20.3 | 25.3 | 51.1 (159) |
| Noh | 447 | 15.1 | 12.9 | 11.0 | 10.4 | 38.3 (445) |
| Noh, γ = 7/5 | 424 | 15.1 | 12.3 | 10.2 | 10.5 | 38.5 (423) |
| Peak | 544 | 22.1 | 26.0 | 31.2 | 38.0 | 57.7 (360) |
| Stationary shock, Mach 5 | 2367 | 9.4 | 9.7 | 12.0 | 14.5 | 27.4 (10) |
| Stationary shock, Mach 20 | 8366 | 8.4 | 7.2 | 6.8 | 7.1 | 19.8 (18) |
| Contact, ratio 100 | 728 | 15.2 | 15.2 | 17.8 | 21.6 | 29.7 (5) |
| Contact, ratio 10000 | 727 | 15.1 | 12.9 | 13.0 | 13.8 | 39.2 (291) |
| Vacuum generation | 317 | 13.3 | 11.4 | 10.5 | 10.5 | 16.9 |

- The solvers give the same solution: density errors differ by at most 0.65% (contact, ratio 100) and by at most 0.25% on the other 18 problems.
- **Anderson** needs fewer evaluations than the sweeps on 10 problems (down to 0.68 times, AA(3) on Noh) and more on 9 (up to 1.43 times, AA(3) on Lax). The median for AA(3) is 0.94. Where it is slower, more faces end up limited, because every extra evaluation can only lower θ (Toro 5: 5.7% of faces with sweeps, 14.3% with AA(3)).
- At CFL 0.5 Anderson helps more: AA(3) lowers the median from 20.5 to 16.2 evaluations and the unconverged steps from 292 to 34 of 14551 (almost all on the Mach 20 stationary shock).
- **Newton-Krylov with frozen θ** costs 1.3 to 3.6 times the sweeps (median 2.4). A step takes 2 to 11 Newton iterations in total, about one per outer loop: the cost is in the outer loop that finds the set of limited faces. It runs 1 to 10 times per step, and on Noh, peak and the strong contact most steps reach the limit of 12.
- **Newton with an assembled finite-difference Jacobian** (first nine problems) costs 1.9 to 5.1 times the sweeps.
- **Newton-Krylov with the limiter inside the residual** (first nine problems) costs 1.4 to 1.7 times the sweeps on Sod, Toro 1, 3, 4 and LeBlanc. On Lax, modified Sod, Toro 2 and Toro 5 it needs 150 to 310 evaluations per step and leaves 22 to 158 steps unconverged: the limited map is not smooth and has no stable fixed point there unless θ is forced to decrease.

### Low-order updates above CFL 1/2

The forward-Euler local Lax-Friedrichs (LLF) update of the C++ code is in the invariant domain only for CFL ≤ 1/2. The limiter needs a low-order state that is in the domain, so this is what limits the step. Two replacements were tried.

**Backward Euler (implicit).** The low-order state solves U^L = U^0 - λ d F^L(U^L), which can be written as

```latex
U^L_i = \frac{U^0_i + 2\lambda \sum_f W_f\, \bar U_f(U^L)}{1 + 2\lambda \sum_f W_f}
```

This is a convex combination of the old state and the bar states of the new one, so U^L is in the invariant domain for every step size. Iterating the formula (a Jacobi iteration) keeps every iterate in the domain and needs about 60 × CFL iterations. Only global bounds pass through an implicit step. As local bounds the prototype takes the minimum of σ over the cell and its neighbours, of both U^0 and U^L, which U^L satisfies by the same formula.

The prototype starts with 5 + 10 CFL Jacobi steps and finishes with Newton's method. That costs a median of 36 LLF flux evaluations per step at CFL 1 and 46 at CFL 2 (plain fluxes, no line integrals, no limiter). On LeBlanc, Newton finds no descent step about once per step and the cost is 110 evaluations.

**Subcycled forward Euler (explicit).** K = ⌈2 CFL⌉ forward-Euler LLF substeps, each within its own CFL 1/2, and the time average of their fluxes as the low-order flux. The result is conservative, in flux form and in the invariant domain, at K flux evaluations. Local bounds are the minimum of σ over K neighbours on each side, the domain of dependence of the K substeps.

Both were run with AA(3) to convergence. Errors are density L1 errors relative to the merged scheme (three sweeps, CFL 0.3), over the 19 problems.

| Low-order update | Bounds | CFL 1: error (min / median / max) | CFL 1: sweeps per step (median) | CFL 2: error (min / median / max) | CFL 2: sweeps per step (median) | LLF evaluations per step (CFL 1 / 2) |
| --- | --- | --- | --- | --- | --- | --- |
| Backward Euler | local | -9% / +3% / +79% | 30 | -2% / +14% / +201% | 44 | 36 / 46 |
| Backward Euler | global | -9% / +1% / +22% | 21 | -10% / +7% / +98% | 56 | 36 / 46 |
| Subcycled forward Euler | local | -10% / 0% / +7% | 29 | -20% / +3% / +26% | 48 | 2.2 / 4.1 |
| Subcycled forward Euler | global | -10% / -1% / +7% | 26 | -18% / +2% / +23% | 52 | 2.3 / 4.1 |

- All 76 runs at each CFL complete, and the accepted states are in their bounds to round-off.
- Backward Euler is more diffusive than the subcycled update, so its local bounds are tighter and more faces are limited (Sod at CFL 1: 39% of faces against 13%). Its worst cases at CFL 1 are Toro 2 (+79%), Sod and Toro 1 (+33%).
- At CFL 1 the subcycled update loses nothing against CFL 0.3. At CFL 2 the errors grow by about 20% on the smooth-wave problems and the number of sweeps doubles, so nothing is gained beyond CFL 1.
- Unconverged steps (200 evaluations) remain on the two stationary shocks with every variant (subcycled, local, CFL 1: 457 of 3220 steps), and on vacuum generation (25 of 95).

### Three sweeps at larger steps

With the subcycled low-order update, three sweeps stay accurate up to CFL 0.9 to 1.0 and break down above. The table gives the density L1 error of three sweeps relative to the merged scheme (three sweeps, forward-Euler low-order update, CFL 0.3).

| Problem | Merged, CFL 0.3 | CFL 0.6 | CFL 0.8 | CFL 0.9 | CFL 1.0 | CFL 1.1 | CFL 1.3 |
| --- | --- | --- | --- | --- | --- | --- | --- |
| Sod | 9.62e-3 | 0% | +2% | +3% | +5% | +15% | +63% |
| Lax | 4.10e-2 | 0% | 0% | 0% | 0% | +6% | +93% |
| Modified Sod | 1.34e-2 | +1% | +3% | +5% | +9% | +55% | +198% |
| Toro 1 | 1.04e-2 | 0% | +2% | +3% | +6% | +41% | +103% |
| Toro 2 | 1.19e-2 | +3% | +7% | +12% | +20% | +133% | +135% |
| Toro 3 | 2.06e-1 | 0% | -1% | -1% | -1% | +2% | +46% |
| Toro 4 | 1.96e-1 | -1% | -1% | -1% | -1% | +3% | +35% |
| Toro 5 | 8.10e-1 | +1% | +2% | +1% | +1% | +6% | +48% |
| LeBlanc | 6.65e-2 | +2% | +4% | +6% | +13% | +16% | +18% |
| Slow shock | 1.51e-2 | 0% | +1% | +1% | +1% | +2% | +147% |
| Stationary contact | 1.45e-1 | 0% | 0% | 0% | 0% | -1% | +31% |
| Noh | 3.74e-2 | -1% | -1% | -1% | -2% | +77% | +271% |
| Noh, γ = 7/5 | 5.28e-2 | 0% | -1% | -1% | -1% | -1% | +68% |
| Peak | 3.63e-1 | 0% | 0% | 0% | 0% | 0% | +1% |
| Stationary shock, Mach 5 | 2.24e-2 | 0% | 0% | +1% | +1% | +2% | +111% |
| Stationary shock, Mach 20 | 2.75e-2 | 0% | 0% | 0% | 0% | 0% | +85% |
| Contact, ratio 100 | 4.20 | -3% | -4% | -4% | -4% | -4% | -14% |
| Contact, ratio 10000 | 3.78e+2 | -4% | -8% | -9% | -10% | -10% | -9% |
| Vacuum generation | 1.54e-2 | +3% | +4% | +4% | +6% | +151% | +175% |

- Every run completes up to CFL 2, with the energy residual below 5e-15 and the entropy bound kept to round-off. Above CFL 1 the solutions are in their bounds but wrong: at CFL 1.6 the median error is 2.6 times the merged one.
- The limit at CFL 1 is the linear stability limit of the truncated iteration. k sweeps have the stability function R\_k = 1 + z (1 + R\_{k-1}) / 2 with R\_0 = 1, so R\_3 = 1 + z + z²/2 + z³/4. It is bounded by 1 for |z| ≤ 2 on the imaginary and on the negative real axis. Where the sensor switches the target to full LLF strength, the viscous part has z = -2 CFL, which reaches the limit at CFL 1.
- Three or four sweeps are the right truncations: R\_3, R\_4, R\_7, R\_8 are stable on the imaginary axis up to |z| = 2, while R\_1, R\_2, R\_5, R\_6 are not stable there at all.
- With global bounds the errors at CFL 1 are the same or slightly smaller (-11% to +20%).

### Cost and what to build

Three sweeps with the subcycled low-order update at CFL 0.8 to 0.9 cost about a third of the merged three sweeps per unit of simulated time, at the same accuracy. Unit time is h / max(|u| + c), and the error is the density L1 error against the merged three sweeps over the 19 problems.

| Scheme | CFL | Sweeps per step (median) | Sweeps per unit time | Error (min / median / max) |
| --- | --- | --- | --- | --- |
| Three sweeps, forward-Euler low-order (merged) | 0.3 | 3 | 10 | reference |
| Converged sweeps, forward-Euler low-order (merged) | 0.3 | 13.3 | 44 | -0.5% / 0% / +0.3% |
| Converged AA(3), forward-Euler low-order | 0.3 | 13.0 | 43 | -0.4% / 0% / +0.2% |
| Converged AA(3), forward-Euler low-order | 0.5 | 16.2 | 32 | -4% / 0% / +3% |
| Converged AA(3), subcycled low-order | 1.0 | 29 | 29 | -10% / 0% / +7% |
| Converged AA(3), backward-Euler low-order | 1.0 | 30 | 30 | -9% / +3% / +79% |
| Three sweeps, subcycled low-order | 0.8 | 3 | 3.8 | -8% / 0% / +7% |
| Three sweeps, subcycled low-order | 0.9 | 3 | 3.3 | -9% / 0% / +12% |

The subcycled update adds 2 plain LLF flux evaluations per step at CFL 0.6 to 1, the backward-Euler update about 36.

What this suggests for the C++ code:

1. **Subcycled low-order update.** It lifts the CFL 1/2 limit of the limiter at the cost of K cheap flux evaluations, and three sweeps then run at CFL 0.8 with a safety margin to the stability limit at CFL 1. In parallel it needs K halo exchanges of the low-order state and bounds over K neighbours.
2. **Anderson acceleration as an option of the converged solver.** It matters above CFL 1/2: on Sod at CFL 1 (100 cells, backward-Euler update) plain sweeps need 101 evaluations per step and AA(3) needs 18. A depth of 1 to 3 is enough; depth 5 has the larger worst cases at CFL 0.3 (1.78 times the sweeps on Lax).
3. **No Newton solver and no backward-Euler update for now.** Newton costs more than the sweeps at every CFL tried. The backward-Euler update is only needed for steps far above CFL 1, where it is diffusive (Sod at CFL 4, 100 cells: 2.4 times the error of CFL 0.3).

Limits of the study: 1D, ideal gas, candidate A with the sensor target only (no entropy viscosity, no candidate B). Converged steps still fail to converge on the stationary shocks above CFL 0.5. The low-order wave speed max(|u| + c) is not a guaranteed bound, as in the merged code. Scripts and results: `lpNK.py`, `sweepNK.py`, `nk200_*.txt` in the project files, folder `unified-lp`.

### The C++ version (PR 40)

Built after the study, at Chris's choice of the subcycled update and Anderson acceleration (no Newton, no backward Euler):

- `low_order_substeps: K` in the `viscous-regularization` block. Unlike the prototype's fixed K = ceil(2 CFL), the substeps are equal parts of what is left of the step, as few as the budget of the current substep state allows, so a step within the budget is the merged scheme bit for bit. A substep whose state has no temperature is taken again with half its length. The entropy bound is widened by one ring of face neighbours per substep taken.
- `timestepping.adaptive: true`. `cfl` otherwise fixes the step from the initial state (a `cfl` of 0.3 on Sod is a CFL number of 0.56 once the gas moves), so a CFL number of 0.8 could not be set without it. The rest of the run is divided into equal steps within `cfl` of the current state before every step.
- `anderson: m` in the `energy-conserving` block. Type-II Anderson in a norm that weights each cell's entries by rho, sqrt(2 rho E) and U / T, solved by modified Gram-Schmidt. An extrapolated input with a specific entropy more than c_v ln 2 below the bound of the step is replaced by the last output: without this check one input on LeBlanc's tube made the Gibbs-Duhem face means fail.

Measured with the C++ driver on all 38 one-dimensional problems, 200 cells, candidate A with the sensor:

| Run | Result |
| --- | --- |
| Converged, AA(3) against plain sweeps, `cfl: 0.3` | Sweeps per step 0.50 to 0.98 of plain (median 0.86), fewer on all 38. Unconverged steps 835 in place of 1426 of 30697 (stationary shocks 6 to 12% in place of 10 to 17%, LeBlanc none in place of 6%). Density errors within 0.8%. |
| Three sweeps, adaptive CFL 0.8 with substeps, against adaptive CFL 0.3 | All 38 run in 2.7 times fewer steps, two substeps per step. Density errors -7.5% to +7.5%, median +1.5%. |
| Three sweeps, adaptive CFL 0.8 without substeps | All 38 run as well. Density errors -6.7% to +12.5%. More cells outside the bounds of the low-order update (Woodward-Colella 31 in place of 0, LeBlanc 6 in place of 1). |

The last row corrects the picture of the prototype study: in one dimension the single local Lax-Friedrichs step keeps density and energy positive up to CFL 1, so three sweeps at CFL 0.8 do not fail without the substeps. What the substeps add there is the entropy bound with a proof, fewer cells outside the bounds and the smaller worst case. In two and three dimensions neither variant is measured on problems; a unit test checks the bounds of one step at 1.7 and 2.5 times the limit in 1D and 2D. Result files: `aa_all_cfl03.txt`, `aa3_all_cfl03_v2.txt`, `ec3_adapt_cfl03.txt`, `ec3s_adapt_cfl08.txt`, `ec3_adapt_cfl08.txt`, script `cpp_ec_sub.py`, in the project files, folder `unified-lp`.

## Open points

- **Proof for a time-centered low-order flux.** It would let the limiter be a pure scaling of the metric coefficient with a guarantee. It needs the mixed forward-Euler property for Lax-Friedrichs with the gradient ḡ.
- **Steps above CFL 1/2.** Prototyped with a subcycled forward-Euler and a backward-Euler low-order update (section Other solvers and steps above CFL 1/2). Neither is in the C++ code.
- **Gibbs-Duhem condition of the step.** The projection that restores exact momentum conservation makes the iteration stall on some problems (see the momentum section).
- **Wave-speed bound.** The forward-Euler low-order update left the local entropy bound on stationary contact, the planar Noh problems and contact-10000, as it does for the explicit scheme. max(|u| + c) is not a guaranteed bound. Global minimum entropy held to 1e-9.
- **Quadrature of ḡ at strong jumps.** With 5 Gauss points the entropy equation has a residual up to 7e-3 (LeBlanc) and above 0.1 at the 100:1 and 10000:1 contacts. Energy is unaffected. 12 points bring Toro 3 from 2.9e-3 to 1.8e-10.
- **Entropy inequality of limited faces.** The limiter enforces the minimum entropy principle. A cell entropy inequality for the blend is not proven.
- **Not tested.** General equations of state, two and three dimensions, the entropy-viscosity coefficient, and the problems that need walls or a non-ideal gas (Woodward-Colella, JWL blast, the stiffened and Noble-Abel Noh problems, Mie-Grüneisen tube).

## Sources

- [Cohen, Hairer: Linear energy-preserving integrators for Poisson systems](https://www.unige.ch/~hairer/preprints/ch-poisson.pdf)
- [Miyatake, Butcher: A characterization of energy-preserving methods and the construction of parallel integrators for Hamiltonian systems](https://arxiv.org/abs/1505.02537v1)
- [Tang: Energy-preserving continuous-stage partitioned Runge-Kutta methods](https://arxiv.org/abs/1808.02391)
- [Ketcheson, Macdonald, Gottlieb: Optimal implicit strong stability preserving Runge-Kutta methods](https://www.davidketcheson.info/assets/papers/implicit_ssp_postprint.pdf)
- [Higueras: Strong stability for additive Runge-Kutta methods](https://www.bohrium.com/paper-details/strong-stability-for-additive-runge-kutta-methods/812055058521784320-845)
- [Yu, Zhu, Weng: phase-type representations of SSP Runge-Kutta methods, arXiv 2610.37425](https://arxiv.org/abs/2610.37425) (ordinary implicit methods of orders 2 and 3 only)
- [Fanizza, Renac: Invariant domain preserving limiting of time explicit and time implicit discretizations for systems of conservation laws](https://arxiv.org/abs/2605.08038) (the closest prior work to a limiter inside an implicit iteration)

The invariant-domain property of the forward-Euler Lax-Friedrichs update is the result of Guermond and Popov that the PR 28 scheme already relies on (docs/theory/unified-scheme.md in the repository).
