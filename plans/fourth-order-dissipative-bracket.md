# Fourth-order dissipative bracket for compressible Euler

Dec 24, 2026 · Chris Eldred · exported from the [Claude Doc](https://claude.ai/artifact/PJsp41wKPAYirYcrk37FRg) on 2026-12-24

Status: design memo with a 1D prototype; nothing is implemented in GEMINA-DEC. The implementation plan is
[fourth-order-regularization.md](fourth-order-regularization.md), which changes the switch, the limiter and the speed. The prototype (`bracket4.py`,
`checks1d.py`, `checks2d.py`, `shocks.py`, `formcheck.py`, `symbolic.py` and their output) is in the project files under `fourth-order-bracket/`.

A metriplectic 4-bracket built on second-order operators exists for all of (ρ, m, E), mass diffusion included. It keeps energy, entropy production and Galilean symmetry exactly in space, and a limiter inside the bracket stops its overshoots. It is a background filter for smooth flow; shocks still need the second-order bracket.

## The bracket

Take the derivative of a functional F(ρ, m, s) with respect to the conservative variables U = (ρ, m, E):

```latex
\tilde F = \Big(F_\rho - H_\rho \tfrac{F_s}{T},\; F_m - v\,\tfrac{F_s}{T},\; \tfrac{F_s}{T}\Big),\qquad \tilde H = (0,0,1),\qquad \tilde S = W = \Big(-\tfrac{g-|v|^2/2}{T},\,-\tfrac{v}{T},\,\tfrac1T\Big)
```

Here g is the chemical potential and W are the entropy variables. With L the Laplacian and M a symmetric positive matrix in each cell, the bracket is

```latex
(F,K;G,N) = \int A(F,K)\cdot M\,A(G,N)\,dx,\qquad A(F,K) = \tilde K_E\,L\tilde F - \tilde F_E\,L\tilde K,\qquad A(F,H) = L\tilde F
```

A is antisymmetric in F and K, so energy is exact. The dynamics (F, H; S, H) are

```latex
\partial_t U = L\,(M\,L\,W),\qquad \partial_t s = W\cdot\partial_t U,\qquad \frac{dS}{dt} = \int LW\cdot M\,LW\,dx \ge 0
```

Mass, momentum and energy are conserved because L removes constants. Each balance is local, since a ΔQ − Q Δa is a divergence.

## Choices of M

| Channel | Definition | What it damps |
| --- | --- | --- |
| Coupled | M = −ε ∂U/∂W | ρ, m and E; linearizes to −εΔ²U |
| Secant | M LW = −ε χ ΔU, with χ in \[0, 1\] set to zero where ΔU·ΔW ≥ 0 | The same, but keeps u and p constant at a contact |
| Contact | M rank one along dU at fixed p and u | Density at fixed pressure |
| Heat | M only in the energy entry | Temperature |
| Viscous | Force T ΔF\_m − F\_s Δv, giving ∂t m = −Δ(νΔv) and heating ν\|Δv\|²/T | Velocity only |

- **Secant is the best of these.** It is hyperdiffusion of (ρ, m, E), switched off cell by cell where it would destroy entropy. It keeps p constant at a contact to round-off; the coupled channel moved p by 39% at a density ratio of 8.
- **Plain −Δ(εΔU) is not enough.** Its entropy production ΔU·(−ΔW) changes sign where gradients are steep. Second-order diffusion does not have this problem.
- **Viscous alone is incomplete.** Odd-even noise in p and ρ survives it, because the centered transport does not couple that mode to velocity.

## Symmetry

All ten Galilean invariants survive, including with mass diffusion. Their derivatives with respect to U are constant or linear in x, and the Laplacian removes both.

| Invariant | Derivative with respect to U | Fourth order | Second order with mass diffusion |
| --- | --- | --- | --- |
| Mass, momentum, energy | Constant | Exact | Exact |
| Angular momentum | ω × x in the m entry | Exact | Lost |
| Center of mass | x in the ρ entry | Exact | Lost |

- **Boosts.** W changes by a constant matrix G(c), so ΔW does too. The channels above transform to match.
- **The coefficient matters.** ε has to be boost invariant as well. A wave speed |u| + c is not, and GEMINA’s `wavespeed` coefficient uses it. The prototype uses c plus the local velocity jump.
- **Rigid rotation.** A rotating gas in equilibrium has W linear in x, so the bracket leaves it alone. Common second-order diffusion of (ρ, m, E) does not.
- **Link to the literature.** [Öttinger, Struchtrup and Liu](https://ar5iv.labs.arxiv.org/html/0910.2046) argue against a dissipative mass flux on these grounds, for laws with at most second-order derivatives. The flux here is ∇(M LW) in the ρ entry, a gradient, as their center-of-mass condition asks.

The current second-order bracket, with either stress, therefore does not conserve angular momentum exactly. The loss comes from the momentum carried by its mass flux.

## The limiter

The bound is a property of the discrete scheme, so it does not need a maximum principle in the PDE. Cell j sends a contribution to itself and its two neighbors. A factor θ in \[0, 1\] on that cell’s coefficient is chosen so that every contribution keeps ρ within the local minimum and maximum and s/ρ above the local minimum.

- **The bracket survives.** θ only rescales ε in a cell, so all the properties above hold. Limiting face fluxes instead can break the sign of the entropy production.
- **Closed form.** The bounds are linear in (ρ, m, s). θ uses a cell time scale, not the time step.
- **Limits.** It stops the bracket from creating overshoots, not the transport. At an isolated jump it switches the bracket off.
- **Viscous channel.** It needs no limiter for these bounds: it leaves ρ alone and only raises s.

## What the prototype shows

Ideal gas with γ = 1.4, Gibbs–Duhem transport, ε = h³(c + |δu|)/16.

| Check | Result |
| --- | --- |
| Mass, momentum, energy rates on rough random data | 1e-16 relative, entropy rate positive |
| Boost covariance of the bracket, c = 7.3 | 2e-14 or better; order-one error with \|u\| + c in ε |
| Whole run, boosted against at rest | Differs at second order in h, from the transport |
| Angular momentum and center of mass, 2D | 1e-17 relative; 1e-4 to 6e-4 for second-order diffusion |
| Effect on a smooth flow | Third order in h; at 400 cells 1e-6 (4e-6 with the limiter), against 6e-4 for second order with the second-difference sensor |
| Energy over a run | Round-off with Runge–Kutta stages in (ρ, m, E); third order in the time step with stages in (ρ, m, s) |

**Density jumps, bracket alone.** Largest overshoot above and undershoot below, relative to the high and low states:

| Density ratio | Coupled | Secant | Secant or coupled, limited | Viscous |
| --- | --- | --- | --- | --- |
| 2 | +4.7% / −1.5% | +2.5% / −5.1% | 0 | 0 |
| 8 | +12% / −0.6% | +4.7% / −27% | 0 | 0 |
| 100 and 1000 | Fails in step 1 | Fails in step 1 | 0 | 0 |

On a jump of 8 with 2% odd-even noise, the limited secant channel removed the noise and created no new extrema.

**Shocks.** L1 density errors at 200 cells (Sod) and 400 cells (Shu–Osher, against a 1600-cell run). The amplitude is that of the density waves behind the shock; the 1600-cell run gives 1.25.

| Dissipation | Sod error | Sod entropy undershoot | Shu–Osher error | Shu–Osher amplitude |
| --- | --- | --- | --- | --- |
| Fourth order (secant) alone | 7.6e-3 | −0.25 | 1.65 | 2.72 |
| Second order, second-difference sensor | 6.8e-3 | 0 | 0.65 | 0.45 |
| The same, with limited fourth order | 6.7e-3 | 0 | 0.65 | 0.45 |
| Second order, Jameson pressure sensor | 6.9e-3 | −0.19 | 1.39 | 1.09 |
| The same, with limited fourth order | 6.4e-3 | −0.17 | 0.70 | 1.12 |

Fourth order adds nothing next to the second-difference sensor, which already switches on at grid noise and at smooth peaks. It pays off next to a sensor that stays off in smooth flow. There it halves the Shu–Osher error and keeps 2.5 times the wave amplitude of the second-difference sensor, but the entropy undershoots of the transport remain.

## The same bracket in (ρ, m, s)

The bracket above already advances (ρ, m, s). Total energy enters only through which combinations are smoothed. The Laplacian can instead act directly on the derivatives of the Lie–Poisson variables x = (ρ, m, s), with H\_x = (B, v, T) and B = g − |v|²/2:

```latex
A(F,K) = K_s\,L F_x - F_s\,L K_x,\qquad \partial_t x = -L Q + \Big(0,\,0,\,\tfrac{1}{T}\,Q\cdot L H_x\Big),\qquad Q = T M\,L H_x
```

The secant choice is Q = ε χ Δx: hyperdiffusion of ρ, m and s, plus the heating that returns the lost energy. The viscous channel is its m entry.

| Property | Smoothing (ρ, m, E) | Smoothing (ρ, m, s) |
| --- | --- | --- |
| Energy, entropy, all Galilean invariants, boosts, rotating equilibrium | Exact | Exact |
| Energy balance | Local flux form | Local flux form |
| Small disturbances of a uniform state | −εΔ²U | The same |
| Uniform s/ρ | Not kept | Changed only by the heating, so it never falls |
| Pressure at a contact | Constant for an ideal gas | Disturbed: at p = 1 and density ratio 3, 3e-3 at 50 cells and 7e-4 at 100 |
| Limiter for the entropy bound | Uses W of each receiving cell | Uses ρ and s directly; the heating only helps |
| Needs | Entropy variables, with 1/T | The derivatives of H that the scheme already has |

In the shock runs with a second-order bracket and the limiter, the two forms give density errors within about 3% of each other. On a sharp jump of density ratio 8 without a limiter, p drops by 31% in the (ρ, m, s) form and stays constant in the other; with the limiter both leave the jump unchanged.

## In GEMINA

- **Lie–Poisson models.** M sits at cell centers and L is the cell Laplacian built from the discrete derivative and its adjoint. No face averages are needed, unlike the second-order bracket. The stencil has radius 2.
- **Mapped grids.** Energy, entropy and boosts carry over if L removes constants and is symmetric. Angular momentum, center of mass and rigid rotation also need L to be exact on linear fields, which a diagonal star does not give on a distorted grid.
- **Curl-form models.** The force T̄ LF\_v − F̄\_s Lv on edges, with L the Hodge Laplacian and T̄ the edge mean of T, keeps energy and entropy exact by the same antisymmetry. This is on paper only.
- **Time step.** The explicit limit is about 2.5h/(n²(c + |δu|)) in n dimensions at the strength used here, so in 3D it binds near CFL 0.28.

## Recommendation

Add the limited secant channel to GEMINA as an optional metric bracket, in the (ρ, m, s) form. It uses the variables and derivatives of the Lie–Poisson scheme directly and never lowers a uniform s/ρ. Keep the (ρ, m, E) form as the option for flows where pressure at contacts must stay undisturbed.

Pair it with a second-order sensor that stays off in smooth flow. Keep the current sensor where strict entropy bounds matter more than wave amplitude.

## Not settled

- Boundary conditions at walls and open boundaries.
- A pairing that has both the strict entropy bound and the better amplitude. Entropy viscosity was not tried.
- Shock runs in 2D, and equations of state other than the ideal gas in the numerics.
- The coefficient 1/16 was not tuned.

## Sources

- [Öttinger, Struchtrup and Liu, Inconsistency of a dissipative contribution to the mass flux in hydrodynamics](https://ar5iv.labs.arxiv.org/html/0910.2046)
- [Metriplectic 4-bracket algorithm for constructing thermodynamically consistent dynamical systems](https://arxiv.org/html/2501.00159v2), whose construction allows general operators and leaves Galilean invariance to future work
