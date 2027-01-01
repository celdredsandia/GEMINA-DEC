# `fourth-order-regularization`: implementation plan

Dec 25, 2026 · plan for adding the bracket of [fourth-order-dissipative-bracket.md](fourth-order-dissipative-bracket.md)
to GEMINA-DEC

Status: decided; all five steps are implemented. The results of step 5 are in its entry below. The numerics are tested in the 1D/2D prototype and the graph in a DecLib program
(all derivative checks pass); both are in the project files under `fourth-order-bracket/`.

A new metric bracket for the Lie–Poisson compressible Euler model, written entirely as DecLib stencil operators in the
expression graph. Nothing in it is frozen: the viscosity, the switch and the limiter are nodes like any other, so
Newton, tangent, adjoint and second-derivative operators follow from the graph. Five steps, one pull request each.

## What changed from the memo

The memo's limiter and switch were step functions or depended on the other tendencies. Three changes make the bracket
differentiable and simpler. The prototype's shock results stay the same (last section).

| Memo | Plan | Why |
|---|---|---|
| On/off switch where Δx · ΔH_x ≤ 0 | A smooth ramp ψ | Continuous first derivative |
| Speed c + \|δu\| | sqrt(c² + mean squared jump of u to the neighbors) | No absolute value; still the same in every moving frame |
| Limiter room after the other tendencies | Limiter reads the state only and assumes half of the step | No coupling between brackets, no time step in the bracket |
| Full Laplacian | One force per axis, second differences | Explicit limit 2.5h/(n · speed) instead of 2.5h/(n² · speed); all invariants still exact |

## Equations

State x = (ρ, m, s) as densities at cells, gradients dH = (B, u, T) and dS = (0, 0, 1). L is the undivided second
difference along one axis, and every formula below is summed over the axes. For a functional F:

```latex
\Phi(F) = F_s\,L\,dH - T\,L\,dF,\qquad Q = \theta\,w\,Lx\,\big(Lx\cdot\Phi(S)\big),\qquad
\partial_t x = -L^T\!\big(T\,Q\big) + (0,\,0,\,Q\cdot L\,dH)
```

The mobility θ w Lx Lxᵀ has rank one, is symmetric and never negative. Energy is therefore exact and entropy never
falls, for any θ and w ≥ 0 and for any dH, including the averaged gradients of the energy-conserving integrators.

```latex
w = \frac{\varepsilon\,\psi(z)}{T\,b},\quad z=\frac{Lx\cdot L\,dH}{b},\quad b = Lx\cdot H_{xx}\,Lx,\quad
\psi(z)=\begin{cases}10\,t\,(3-2t) & t=\max(10z,0)<1\\ 1/z & z\ge 0.1\end{cases}
```

- Where ψ = 1/z the bracket is plain hyperdiffusion −L(εLx) of (ρ, m, s) plus the heating that returns the energy.
- ε = `strength` · speed / h per axis for undivided differences, `strength` = 1/16 by default. A two-cell wave then
  decays at the rate speed/h per axis.
- b needs no ideal gas. With C = ρc_v, p_T and c² from `FluidHamiltonian::thermodynamics_nodes`:
  b = c²δρ²/ρ + 2(T p_T/C) δρ δσ + (ρ²T/C) δσ² + ρ|δu|², where δu = (Lm − u Lρ)/ρ, δσ = (Ls − σLρ)/ρ, σ = s/ρ.
- A round-off floor (1e-24 ρT) in z and w makes uniform states safe.

**Limiter.** Cell j sends each axis' Q_j to itself and two neighbors. θ_j is the largest factor in [0, 1] for which
every contribution keeps ρ between its local minimum and maximum and s/ρ above its local minimum. Each receiving cell
offers 1/(3n) of its room to each of its 3n contributions, over the step h/speed. That is twice the
step h/(2 speed) the bound is meant for, because x + τ(R₁ + R₂) = ½(x + 2τR₁) + ½(x + 2τR₂): the other tendencies use
the other half. If they keep the bounds at 2τ, the sum keeps them at τ. θ needs no time step, scales the coefficient per
cell, and so leaves the bracket a bracket.

## The graph in the stencil DSL

Every node is a `declib::StencilOperator` or a `detail::formula` (the same thing per entry). There are no host loops and
no hand-written derivatives.

| Node | Stencil | Smoothness |
|---|---|---|
| u, σ, T, c², C, p_T | point values, existing nodes | smooth |
| speed | jumps of u to the neighbors, then a point formula | smooth |
| Lx, L dH, L dS | second difference per axis | linear |
| b, z, w | point formulas | smooth (b, w), one continuous derivative (ψ) |
| Local min/max of ρ and σ | `NeighbourExtremum` | piecewise |
| θ | room in 3 cells against the parts of Q_j, one node per bound | piecewise |
| Tendency | transpose of L, taken by DecLib | linear |

**Keep the nodes small.** With large multi-input stencils the generated derivative kernels grew to megabytes of source. With small nodes, node by
node evaluation needs only small kernels. Fused into one kernel, the second derivative of the limited bracket is still 9 MB of source and takes
about 3 minutes to compile once; the cache then serves it. So CI should test second derivatives node by node and
compile only the tendency and first derivatives. The rule for the implementation: neighbor reads go in
nodes with one or two inputs, and formulas with many inputs are per cell.

The DecLib program (`dsl-probe/probe.cpp`, 2D periodic, 24 × 24 cells, rough random state, ideal gas) gives,
node by node and fused, on 1, 2 or 4 ranks:

| Check | Without limiter | With limiter |
|---|---|---|
| Mass, momentum, energy, relative | 1e-15 | 1e-15 |
| Entropy rate | positive | positive |
| Largest and smallest ρ after a step of 0.4h, near h/(2 speed) | exceeds the old range slightly | inside |
| Tangent against differences, in all 12 inputs (x, dH, dS) | 7e-10 | 6e-10 |
| Adjoint against tangent | 2e-15 | 7e-15 |
| Second derivative against differences of the tangent | 6e-10 | 7e-10 |
| Its transpose | 2e-15 | 5e-14 |
| One evaluation, one core | 0.23 ms | 0.45 ms |

`derivative_quality` is `Piecewise` for the bracket: the exact derivative of the branch in use, which is all that
min, max and a branch allow. θ also jumps at a local extremum that has no room left, so a finite difference across that
point disagrees with the tangent. With `limiter: none` only ψ's bend and the two clamps remain, and the
first derivative is continuous.

## The second-order bracket next to it

The bracket is a filter and shock runs need `viscous-regularization` as well. Its face viscosity is frozen in all
linearizations, by Chris's earlier choice (TODO D6). A run with both brackets is only fully differentiable if that changes,
so step 4 unfreezes the local coefficients: `wavespeed`, and the switches `jameson` and `second-difference`. They are
already formulas on the graph; they lose the `frozen_values` wrapper and become piecewise.

- New key `coefficient.derivatives: exact | frozen`. The default becomes `exact`, with `frozen` kept for cheaper
  preconditioners. Tendencies do not change, so no fingerprint changes.
- `entropy-viscosity` (normalized by a global maximum) and the `guermond-popov` target with its convex limiter
  stay frozen. D6 keeps those.
- `wavespeed` uses |u| + c, which depends on the frame. Runs that must keep Galilean symmetry need the new speed there
  too: `coefficient.speed: relative`, not the default.

## Configuration

```yaml
metric_brackets:
- type: viscous-regularization
  coefficient: {type: wavespeed, limiter: jameson, derivatives: exact}
- type: fourth-order-regularization
  strength: 0.0625        # c4 in epsilon = c4 speed / h (undivided differences)
  limiter: relaxed        # relaxed | local | none
```

| Case | Behavior |
|---|---|
| Lie–Poisson Euler, twisted-on-primal, 1D to 3D, any equation of state | Supported |
| Stretched rectilinear grids (`mesh.geometry: stretched`) | L with weights that remove linear fields; the tendency uses its transpose, so mass, momentum, angular momentum and energy stay exact |
| Walls, inflow, open boundaries | No force across the boundary in the cells next to it. Conservation and the entropy sign are unaffected; those cells are filtered only through their neighbors |
| Other mapped grids | Refused with a `ConfigError`: energy and entropy would hold, momentum and angular momentum would not |
| `scales` block | Supported; `strength` is dimensionless |
| Shallow water and curl-form models | Out of scope; go to TODO.md |

## Time integrators

- **Explicit.** Limit 2.5h/(n · speed) with `ssprk3` and 2.8h/(n · speed) with `rk4` at the default strength. In 2D and 3D this is close to the
  transport's own limit. The bracket reports its rate through the same statistics as the viscous one.
- **Bounds.** Guaranteed for a forward Euler step up to h/(2 speed), and so for SSP methods, if the other tendencies keep
  the bounds at twice the step. The centered transport does not, so in practice only the bracket's own overshoots are
  excluded.
- **Implicit (`sdirk2` and others).** Newton gets the piecewise Jacobian; step 1 measures its iteration count.
- **Energy conserving.** Works with averaged gradients unchanged. The bound of an SSP step does not carry over to these
  implicit steps; the documentation says so.

## Steps

1. **The bracket on periodic grids, without a limiter (done).** The `limiter` key comes with step 2. Class `FourthOrderRegularization` in
   `src/brackets/fourth_order_regularization.cpp`, registered in `src/system/components.cpp`. Statistics: entropy
   production and the largest ε.
2. **The limiter (done).** Statistics: the smallest and the mean θ. Two changes from the plan above:
   - θ bounds the parts taken for the total entropy, not for the given dS. Otherwise the bracket would not be linear in
     dS, nor symmetric.
   - The strict bounds make θ jump at every smooth extreme, and Newton stalled on a smooth wave (residual 2e-7). The
     default is therefore `limiter: relaxed`, which adds the curvature shared by three neighboring cells to the room:
     zero beside a jump, enough at a smooth extreme. Newton then takes 2 to 5 iterations per stage on that wave. In the
     prototype with Jameson the errors are slightly lower than with `local`: Shu–Osher 0.69 against 0.73, Sod 6.0e-3
     against 6.3e-3, Lax 2.18e-2 against 2.22e-2. On Lax the entropy undershoots by 1e-3. `local` stays an option for
     explicit runs.
   - Changed with step 3: this was not enough at jumps. In 6 of 12 periodic trial runs with a jump (32 cells, `sdirk2`,
     40 steps, this bracket alone) Newton still stalled, because θ also jumps where a part of a cell at an extreme
     changes its sign. The relaxed room therefore includes 2 % of the range of the neighborhood. All 12 runs then
     finish, with about 4 iterations per stage, and the errors on the shock problems above stay the same within 1 %.
3. **Boundaries and stretched grids (done).** Walls and open boundaries work as in the table above. The step also
   needed two rules for the limiter: a neighbor that does not exist counts as equal, and the cells beside a boundary
   take the curvature allowance of the next cell, so that θ does not jump there either. Newton takes 3 to 4 iterations
   per stage on a small jump that runs into a wall. On smooth flow the L1 norm of the bracket's effect falls at second
   order with walls (third without), because the two cells beside a wall are of first order.
   Stretched grids: with h₋, h₊ the distances to the neighbors' centers, the difference that removes linear fields is
   2(h₋v₊ − (h₋ + h₊)v + h₊v₋)/(h₋ + h₊); the tendency takes its transpose with the cell volumes. The width in ε
   is the cell's own along the axis, and the limiter's step uses its smallest width. The other mapped grids are refused.
4. **Differentiable viscosity in `viscous-regularization` (done).** `derivatives: exact | frozen` and `speed: relative`.
   With `sdirk2` on Sod's problem (64 cells) and Lax–Liu 1 (16², Jameson), 20 steps each, Newton takes as many iterations
   as with the frozen viscosity (5 to 6 per step of two stages). The linear solver needs 16 to 27 % fewer iterations
   with no limiter or Jameson's switch, and 4 % more with `second-difference`. The
   frame independence of `speed: relative` needs a limiter that has it too: not `second-difference`, whose Mach
   numbers depend on the frame.
5. **Studies and documentation (done).** Shu–Osher, Titarev–Toro, Sod, Lax and the slow shock with Jameson alone and with both
   brackets; a 2D Lax–Liu case; a boosted vortex. New example configurations, a user guide section, a verification page
   on CI, and updates of TODO E12, E14 and D6.
   - Studies `euler-fourth-order` and `euler-fourth-order-vortex`; examples `riemann-shu-osher-fourth-order` and
     `lax-liu-3-fourth-order`.
   - Next to Jameson at 400 cells: density error −16 % (Sod), −14 % (Lax), a quarter (slow shock); velocity error −15 to
     −62 % on these and Shu–Osher.
   - The density error of Shu–Osher falls by 2 % only. The prototype had halved it, but from 1.39 without the bracket;
     GEMINA's own scheme starts at 0.73.
   - Titarev–Toro gets worse at 400 cells (0.13 to 0.23): its wave is a few cells long. A `strength` of 1/64 does not
     help there (0.23) and gives up more than half of the gain on Sod.
   - Next to the second-difference sensor nothing is gained, as in the prototype.
   - The vortex at rest and in motion produces the same entropy within 2 %.
   - The runs found that the Gibbs–Duhem face means bisected down to round-off where the specific entropy is 0 and the
     jump is large (a coarse isentropic vortex did not finish a step in minutes). Fixed.

A possible sixth step is the (ρ, m, E) form as an option `variables: energy`. It leaves the pressure at contacts
undisturbed, which the (ρ, m, s) form does not. I would add it only if step 5 shows pressure noise at contacts.

## Thermal shallow water

Added 2027-01-01 (asked for by Chris: the bracket on thermal shallow water, acting on either the entropy or the buoyancy).
Implemented for the Lie–Poisson form, dry and moist.

**What changes.** With $x = (h, m, S)$, $S = hs$, the energy is $|m|^2/2h + hS/2 + Sb$. Its second derivative is
$h|\delta u|^2 + \delta h\,\delta S$, which has no sign: the energy is not a convex function of $S$. In $(h, m, e)$ with $e = h\ln s$ it
is, because the equations over a flat bottom are those of an ideal gas with $\gamma = 2$. Two things follow.

1. *The entropy matters.* With the total of $S$ as the entropy, no bracket that is symmetric and conserves the energy can damp a wave
   of $S$ at uniform $h$: that wave has no force ($L\,\partial H/\partial S = 0$), and smoothing it
   changes neither $H$ nor the total of $S$. A concave entropy is needed. The dry model had none, so there is a new one, `shallow-water`.
2. *The measure $b$* is no second derivative of the energy any more. The code takes
   $h|\delta u|^2 + s\,\delta h^2 + h^2\delta s^2/2s$, the second derivative in $(h, m, h\ln s)$ without its mixed term. Then $z$ lies between 0.29 and
   1.71 on smooth flow over a flat bottom, above the ramp of the switch.

**The two variables.** `variable: entropy` is the Euler bracket in $(h, m, e, Q)$ with the temperature $\pi/e_S$, and $S_t$ by the
chain rule. `variable: buoyancy` keeps $(h, m, S, Q)$ and $\pi$ as the temperature. Its tendency on $\nabla\mathcal S$ is hyperdiffusion if the
weight is $\nu\psi/(Tb)$ with $z = Lx\cdot\Phi(\nabla\mathcal S)/b$, where $\Phi(\nabla\mathcal S) = e_S L\nabla H - \pi L\nabla\mathcal S$. In both, $S$
receives the heating, so its total grows.

**Topography.** $Lx$ is replaced by $Lx + (Lb)\,(1, u, s, q)$, so that the surface is smoothed and not the depth. A lake at rest has
$Lx + \dots = 0$ and stays at rest, and the invariants do not change, because the direction of a rank-one mobility is free.

**Limiter.** Bounds of the surface (the depth keeps half of the lowest one around it), of $s$ or $e/h$ from both sides, and of the mixing ratios.

**Results** (thermal instability of a vortex with $U/c = 0.1$, $96^2$ cells; study `tswe-fourth-order`). Centered transport alone breaks up at the
grid scale. With a concave entropy and `strength` 1/256 the bracket leaves clean spiral arms with the noise of WENO5; both variables
give nearly the same flow. At 1/64 and 1/16 it damps the instability as well, because its rate scales with the gravity waves: about
$U/(16c)$ is the strength that fits. Together with WENO5 it gains nothing at 1/64. With the total of $S$ as the entropy the buoyancy breaks
up in spite of the bracket, as point 1 says.

**Curl form.** Implemented on 2027-01-01 (`CurlFormRegularization`; asked for by Chris). The velocity is a 1-form on the edges, so the cell-wise direction
$Lx$ with $m$ in it does not exist, and the depth cannot be diffused without one: the kinetic energy $|u|^2/2$ in
$\partial\mathcal H/\partial h$ would make the force depend on the frame. So $h$ stays as it is, and the bracket is a sum of two.

1. *Velocity*, on the edges: $E[A] = \Delta u[A] - \beta[A]\,\Delta u$ with $u[A] = (\partial A/\partial v)/h_e$,
   $\beta[A] = (\partial A/\partial S)/\pi$, and the mobility $hT\nu$. $E[\mathcal H] = 0$. Needs no switch.
2. *Entropy or buoyancy*, in the cells: the bracket above with the direction $h\,(L\sigma, Lq)$, $\sigma = e/h$ or $S/h$, and
   its switch and limiter.

**Second order (H1).** Added on the same day as `second-order-regularization` ("H1 also", read as the version that penalizes gradients). The
same formulas with the difference over a face for $L$ and means over the face for the coefficients, $\Phi(a) = \bar a_s[\nabla\mathcal H] -
\bar T[a]$, which still vanishes on the energy. In the curl form the velocity part is the stress of `shallow-water-viscosity` with $\nu \propto
c\,\Delta x$, not $h\nu|\zeta|^2$, which would heat a rigid rotation.

**Results of both** (studies `tswe-curl-form-regularization`, `tswe-regularization-accuracy`). At 1/256 both orders leave spiral arms in both forms.
The fourth-order bracket keeps the second order of the transport, and the second-order one makes it first order.

## Tests

All on 1, 2 and 4 ranks, in 1D and 2D (3D for the invariants), ideal gas and one other equation of state.

| Property | Test | Bound |
|---|---|---|
| Mass, momentum, energy, angular momentum, center of mass | Rates on a rough random state, with dH the gradient and with an arbitrary dH | round-off |
| Entropy | Rate ≥ 0 on the same states, with and without the limiter | sign |
| Galilean symmetry | Rate of a boosted state against the boosted rate | round-off |
| Rigid rotation at uniform T | Rate in the interior | round-off |
| Bounds | Density ratios 2 to 1000, bracket alone, step h/(2 speed) | no new extrema |
| First derivatives | Taylor test and adjoint dot product in x, dH and dS | second-order remainder, round-off |
| Second derivatives | Against differences of the tangent, and the transpose | as above |
| No frozen node | `derivative_quality(1)` and `(2)` of the whole Euler tendency with both brackets | `Piecewise` |
| Newton | `sdirk2` on a smooth flow | quadratic convergence |
| Compiled against node by node | Same tendency; fingerprint in `tests/data` | round-off |
| Accuracy | Effect on a smooth flow | third order in h |

## Evidence so far

Prototype, 200 cells (Sod, Lax) and 400 cells (Shu–Osher, whose 1600-cell reference has amplitude 1.25). L1 density
errors.

| Dissipation | Sod | Lax | Shu–Osher | Shu–Osher amplitude |
|---|---|---|---|---|
| Second order, second-difference sensor | 6.8e-3 | 2.65e-2 | 0.65 | 0.45 |
| The same with this bracket | 6.7e-3 | 2.73e-2 | 0.67 | 0.44 |
| Second order, Jameson | 6.9e-3 | 2.36e-2 | 1.39 | 1.09 |
| The same with the memo's limited bracket, (ρ, m, s) form | 6.4e-3 | 2.25e-2 | 0.70 | 1.13 |
| **The same with this bracket** | **6.3e-3** | **2.22e-2** | **0.73** | **1.15** |

- Alone on density jumps of 2 to 1000 it creates no overshoot or undershoot.
- On a smooth flow its effect falls at third order without the limiter and at about order 2.4 with it (7e-6 at 400
  cells), because the limiter acts at smooth extrema.
- The entropy undershoot of the transport stays on Sod with Jameson (−0.18, against −0.19 without this bracket).
- In 2D the per-axis form keeps mass, momentum, energy, angular momentum and center of mass to 1e-17, and the rotating
  equilibrium to 3e-13.
- A full positive-definite mobility with this state-only limiter did not help Shu–Osher (error 1.39), so the rank-one
  mobility is also the better one, not only the simpler one.

Not tested yet: shocks in 2D, a boundary, another equation of state in time-dependent runs, and Newton convergence.

## Decisions (Chris, 2026-12-24)

1. Step 4 may unfreeze the local viscosities of `viscous-regularization` (`wavespeed` and the `jameson` and
   `second-difference` switches), with `derivatives: exact` as the default and `frozen` as an option. This replaces the
   earlier choice of a frozen viscosity for these coefficients only.
2. The example configurations pair the new bracket with Jameson's switch.
