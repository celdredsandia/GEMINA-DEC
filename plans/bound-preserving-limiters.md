# Bound-preserving limiters for LieDerivative reconstructions

Dec 7, 2026 · Chris Eldred · exported from the [Claude Doc](https://claude.ai/artifact/Wm8J3nbDubBjBqhuyK73Ly) on 2026-12-11

## Summary and recommendation

Recommendation: limit the **face values** of each density with a per-face, closed-form clip toward the upwind value, computed in `prepare()`, and transport entropy as a **mixing ratio** (s face value = limited rho face value times a limited face value of sigma = s/rho). It keeps the LP bracket exactly skew, needs no time step inside the bracket, keeps full WENO5 order with global (or slightly relaxed) bounds, and held rho > 0 and s - sigma\_min rho >= 0 to round-off in a 1D prototype where plain WENO5 went to rho = -5e-4.

Three facts make this simple:

- In LP, a density enters the skew bracket only through its face values a\_f times the frozen face velocity. Any face values computed from (u, x) in `prepare()` give a skew J(x), so energy stays exact. The limiter is just another frozen reconstruction weight, like the WENO weights today.
- The Euler invariant set in (rho, m, s) is a cone cut by two homogeneous linear constraints. Its forward Euler conditions split into one lower bound per face from the downwind cell and one upper bound from the upwind cell, both closed-form.
- Written as rho and sigma, the two constraints decouple: positivity of rho, and a bounded ratio sigma. Each is a scalar per-form limiter, which fits LieDerivative's one-form-at-a-time design. The same two limiters cover h in shallow water, moisture mixing ratios and passive tracers.

What it does not fix: the overflow on Toro 3/4, the stationary contact and LeBlanc (the tangent overshoot of explicit steps in s) and the lower bound in energy coordinates. Those are time-discretization issues, so the entropy floor of PR 19 stays. The limiter replaces the condition WENO currently violates (LeBlanc with WENO5 reaching rho < 0).

For least clipping, a later step is Guermond-style convex limiting: one factor per face blending both the face values (skew bracket) and the graph viscosity (metric bracket). It needs the stage time step in `prepare()` and an SSP integrator.

## Why a face-value limiter keeps the bracket skew

DecLib's extrusion interior product writes the flux of a density alpha through a face T as a sum over the axes b normal to T (`src/stag/interior.hpp`):

```latex
(i_X \alpha)(T) = \sum_{b \notin T} \pm\, |T|\, u^b(T)\, a_b(T)
```

where a\_b(T) is the reconstructed face value. GEMINA's `LiePoissonBracket` uses `LieDerivative::vector_field_jacobian` frozen at (u, alpha), that is the linear map w -> d(a\_f w\_f), and its pairing adjoint for the diamond term in the momentum equation. Whatever face values a\_f are frozen, the transport and diamond blocks are adjoints of each other, so J(x) is skew and energy is conserved exactly by any integrator that conserves it now.

The limited face value is a\_f = a\_up + theta\_f (a\_f^HO - a\_up), with theta\_f in \[0, 1\] a function of the frozen state and the frozen velocity sign only. It joins the WENO weights as part of the frozen reconstruction. Like the WENO weights, its derivative is left out of the Picard Jacobian.

Two caveats from the code:

- At velocity order 4 or 6 the multi-D flux carries a tangential product correction (h^2/12 d\<u> d\<a>), which is not of the form a\_f U\_f. At limited faces that correction must be dropped or limited too; velocity order 2 has no issue.
- The safe value must be the sign-switch upwind cell. With the tanh or algebraic switch the blended low-order value is not admissible on the outflow side, so the limiter should blend toward the sign-upwind value even when the switch is smooth.

## Per-face conditions for the (rho, s) cone

A forward Euler step keeps rho > 0 and sigma >= sigma\_min if every face value passes two closed-form clips and the CFL number is reduced by a fixed factor. No time step enters the clips. Write lambda\_f = dt U\_f^+ / |c\_i| for the outflow faces of cell i, and s\_f = rho\_f sigma\_f for the entropy face value. The mass update is

```latex
\rho_i' = \rho_i - \sum_{\text{out}} \lambda_f \hat\rho_f + \sum_{\text{in}} \lambda_f \hat\rho_f
```

and with q = s - sigma\_min,i rho the entropy update is exactly

```latex
q_i' = \Big(\rho_i - \sum_{\text{out}} \lambda_f \hat\rho_f\Big)(\sigma_i - \sigma_{\min,i}) - \sum_{\text{out}} \lambda_f \hat\rho_f (\hat\sigma_f - \sigma_i) + \sum_{\text{in}} \lambda_f \hat\rho_f (\hat\sigma_f - \sigma_{\min,i})
```

Under the conditions below, the first two terms together are at least (sigma\_i - sigma\_min,i)(rho\_i - (1 + c) sum\_out lambda\_f rho\_f) >= 0, and the inflow term is nonnegative. For a face f with upwind cell i and downwind cell j:

| Condition | Inflow side (cell j receives) | Outflow side (cell i exports) |
| --- | --- | --- |
| Density | rho\_f >= 0 | rho\_f <= kappa rho\_i |
| Specific entropy | sigma\_f >= sigma\_min,j | sigma\_f - sigma\_i <= c (sigma\_i - sigma\_min,i) |
| Optional max principle of transport | sigma\_f <= sigma\_max,j | sigma\_i - sigma\_f <= c (sigma\_max,i - sigma\_i) |
| CFL |  | (1 + c) kappa sum\_out lambda\_f <= 1 |

The admissible interval always contains the upwind value (rho\_i, sigma\_i), because cell i is a neighbour of j and so sigma\_i lies in j's local bounds. The limiter is therefore a clamp of the high-order value into a nonempty interval, continuous in the data.

kappa and c trade clipping for time step. kappa = 2, c = 1 gives a quarter of the upwind CFL; kappa = 1.5, c = 0.5 gives 0.44. A TVD (MUSCL) reconstruction satisfies the density condition with kappa = 2 automatically. With the graph viscosity, its weights W\_f add to the CFL sum as in Theorem 1 (C) of the invariant-domains page, and its entropy rate (at least W\_f \[s\]\_f, by concavity) only helps the lower bound.

Which sigma\_min: the local minimum over the cell and its face neighbours is what Theorem 1 keeps, but it forces sigma\_f = sigma\_i at every smooth local minimum and drops the order there. The global minimum of the initial data (Tadmor's principle), or the local one relaxed by O(h^{3/2}) as in Guermond and coauthors, keeps full order as long as the bound sits slightly below the attained cell-average minimum (prototype below). The same holds for Zhang and Shu's limiter, whose bound is on point values.

## Options compared

Five approaches fit the LP structure to different degrees. The per-face clip with mixing-ratio entropy is the best first step; convex limiting is the best second step.

| Option | What it limits | Bounds guaranteed | Time step in bracket | Accuracy | Fit with the frozen skew bracket |
| --- | --- | --- | --- | --- | --- |
| 1. Per-face clip toward upwind (Zhang-Shu-type, dt-free) with sigma as mixing ratio | Face values of rho and sigma | rho > 0, sigma >= sigma\_min under CFL / ((1+c) kappa) for SSP integrators | No | Full WENO order with global or relaxed bounds; drops at extrema with local bounds | Exact: theta is one more frozen weight |
| 2. TVD / MUSCL reconstruction (minmod, van Leer, MC) of rho and sigma | Face values, by construction | Same as 1 with kappa = 2 (sigma clip still needed for the cone) | No | Second order, first order at extrema | Exact; a new Reconstruction kind in DecLib |
| 3. MPP flux limiter (Xu; Xiong, Qiu and Xu) or Zalesak FCT on face values | Face values, using the real outflow budget per cell | Same, at the full upwind CFL | Yes | Least clipping of the face-value options | Skew, but J depends on dt and the stage |
| 4. Convex limiting (Guermond, Nazarov, Popov, Tomas), LO = centered + graph viscosity | One theta per face, applied to both face values and graph viscosity | Same, including the metric bracket in the budget | Yes | High order with IDP; closed-form theta because the constraints are linear (no line search) | Skew and metric both kept: a face-wise convex combination of metric brackets is a metric bracket |
| 5. Shared WENO weights for rho and s | Nothing directly | None: substencil extrapolations can still push s/rho out of bounds | No | Full | Exact; keeps sigma = const exactly |

Notes on each:

- **Option 1** is a face-value form of the Zhang-Shu scaling limiter. DecLib's WENO reconstructs only the upwind face of each cell, so the Zhang-Shu cell-polynomial decomposition becomes the outflow cap rho\_f <= kappa rho\_i. It is the only option that needs neither dt nor coupling of the brackets.
- **Option 3** blends the high-order face value with the upwind one, which is identical to blending fluxes because both share the frozen U\_f. It needs `prepare(x, dH, dt)` and is guaranteed only for SSP stages.
- **Option 4** is the open problem on the invariant-domains page (PR 19). It is the one way to limit viscosity as well as transport, which matters for the Gibbs-Duhem face means (see Conflicts).
- **Option 5** is a useful companion, not a limiter. The mixing-ratio form of option 1 already preserves sigma = const exactly, so shared weights add little.
- Post-step repairs (the entropy floor, redistribution) are outside the bracket and break energy where they act; they stay as a safety net for the time-discretization failures.

## Relation to FCT and algebraic flux correction

Option 1 is an algebraic flux correction (AFC) scheme of the monolithic convex limiting (MCL) kind, combined with sequential limiting; it is not classical Zalesak FCT.

- **AFC form.** The face value is upwind + theta\_f (high order - upwind). Multiplied by the shared frozen U\_f, the flux is the low-order flux plus theta\_f times the antidiffusive flux, with one correction factor per face.
- **Not Zalesak FCT.** FCT is a predictor-corrector: it computes the low-order solution first, then sizes theta from each cell's sums of incoming and outgoing antidiffusive fluxes against that solution's bounds, so theta depends on dt. Options 3 and 4 work that way.
- **Like MCL (Kuzmin 2020).** No dt enters: each face's antidiffusive part is clipped in closed form so that its contribution stays in local bounds, and bounds hold under the low-order method's CFL condition, here reduced by 1/((1+c) kappa).
- **Sequential limiting.** Limiting rho first and then sigma = s/rho follows the sequential limiting of Dobrev, Kolev, Kuzmin, Rieben and Tomov for Euler (J. Comput. Phys. 2018), which limits the density and then the specific quantities.
- **Differences from MCL.** The low-order method is upwind with the frozen LP velocity, not graph-viscosity bar states. The outflow condition is a per-face cap of kappa rho\_upwind rather than a bar-state bound: a cruder sufficient condition, and the source of the kappa factor in the CFL. A bar-state version would likely allow a larger time step, but it pairs each face's transport with the graph viscosity, which is option 4 without the dt.

## Prototype results

In a 1D NumPy prototype of option 1, the limiter held both bounds to round-off and kept fifth order for rho everywhere and for sigma with a slightly relaxed global bound. Setup: periodic flux-form transport of rho and s by the compressive face velocity U = 1 + 0.5 sin(2 pi x), upwind WENO5 face values, SSPRK3, kappa = 2, c = 1 (guaranteed CFL 0.25). This is the transport part of LP only, with no momentum or viscosity. Files: `/mnt/project-files/bound-limiter/bp.py` and `tests.py`.

Near vacuum and entropy jumps (rho = 1 on (0.3, 0.6), 1e-10 elsewhere; sigma = 1, 5, 0.2 in three pieces), 200 cells, T = 1, minima over all stages:

| Limiter | CFL | min rho | min (s - sigma\_0,min rho) | final sigma range |
| --- | --- | --- | --- | --- |
| None (WENO5) | 0.2 | -4.9e-4 | -2.6e-3 | \[-9.3, 34.8\] |
| Local bounds | 0.25 | 2.2e-16 | -8.9e-16 | \[0.200, 3.406\] |
| Global bounds | 0.25 | 2.2e-16 | -4.6e-15 | \[0.200, 3.428\] |
| Local bounds | 0.4 | 2.3e-16 | -1.1e-15 |  |
| Local bounds | 0.6 | -2.0e-11 | -1.6e-11 |  |
| Local bounds | 0.9 | -1.1e-2 | -8.8e-3 |  |

The CFL bound 0.25 is sufficient, not sharp: violations start between 0.4 and 0.6.

Smooth data (rho = 1 + 0.5 sin, sigma = 2 + cos), self-convergence against 2560 cells, L1 orders from 80 to 320 cells:

| Limiter | rho order | sigma order |
| --- | --- | --- |
| None | 4.9, 5.0 | 4.9, 4.8 |
| Local bounds | 4.9, 5.0 | 2.4, 2.4 |
| Global bounds at the attained minimum | 4.9, 5.0 | 2.9, 2.7 |
| Global bounds 0.01 below the attained minimum | 4.9, 5.0 | 4.9, 4.8 |

The density cap never activates on smooth positive data. The sigma clip activates only where the bound touches the solution, which is why a small relaxation restores full order.

## Conflicts and limits

The limiter is compatible with skew-symmetry and exact energy, but it conflicts with the Gibbs-Duhem face means of PR 20 and guarantees nothing for non-SSP integrators.

- **Gibbs-Duhem face means (PR 20).** Momentum conservation there needs rho\_f \[mu\] + s\_f \[T\] = \[p\] at every face, which pins both face values. Clipping moves off that line and leaves a momentum defect at limited faces, quadratic in the jump like upwind's. With GD means the bounds have to come from the viscosity instead, which is option 4 with theta acting on the graph viscosity only. Theorem 1 is also unproven for GD means: they are not one shared two-point rule for rho and s, so the face ratio s\_f / rho\_f must be checked to lie between sigma\_i and sigma\_j.
- **Time integration.** Forward Euler bounds carry over to SSP Runge-Kutta stages only. RK4, Kinnmark-Gray and the energy-conserving collocation method get no guarantee, though the collocation method keeps exact energy with any frozen face values.
- **Energy coordinates.** Stepping (rho, m, E) gives s(U') <= the state-coordinate s', so the lower bound the limiter proves can still fail, and the entropy floor stays. In state coordinates the limiter gives the lower bounds, but the overflow from the tangent overshoot remains.
- **Regularization.** The `viscous-regularization` channels do not satisfy condition (D) of Theorem 1, so bounds need the `graph-viscosity` bracket (or option 4's blend).
- **Multi-D.** The outflow sum runs over all 2n faces, so the CFL bound is on the total outflow. Dimension splitting of the reconstruction is no problem because every condition is per face.
- **Open boundaries.** Inflow faces read exterior values; the inflow conditions then apply to the inflow data, and sigma bounds of boundary cells should include it.
- **Newton.** The derivative of theta is left out of the Jacobian, like the WENO weights, so implicit solves stay Picard-like.

## Proposed DecLib and GEMINA changes

Option 1 splits into two DecLib changes and one small GEMINA change; option 4 is a later GEMINA change.

1. **DecLib: a positivity bound on ExtrusionScheme.** New options `bound = none | positive` and `kappa` (default 2). At each face the WENO (or centered) value is clamped into \[0, kappa a\_up\], with a\_up from the sign-upwind cell. It lives in the same kernel pass that computes WENO weights, and is frozen with them by `linearization()` and `vector_field_jacobian()`. Covers rho, h and any density.
2. **DecLib: mixing-ratio transport in LieDerivative.** A `LieOptions::carrier` pointing at the density rho and its LieDerivative: the face value of alpha is rho\_f times a reconstruction of alpha / rho, clamped into the sigma interval of the table above, with `ratio_bounds = local | global | relaxed` and `c`. Reusing the carrier's own limited rho\_f keeps sigma = const transported exactly. Covers s, moisture mixing ratios and passive tracers.
3. **GEMINA: wiring.** `LiePoissonBracket` builds the s transport with the carrier option and passes the global sigma\_min (from the initial data) at bind time. A test checks skew-symmetry and energy to round-off with the limiter active, plus the LeBlanc WENO5 run with the graph viscosity that now reaches rho < 0.
4. **Later: convex limiting (option 4).** `prepare(x, dH, dt)` computes one theta per face from the low-order bar states and the closed-form linear constraints, and applies it to the transport face values and the graph-viscosity weights alike. This is what keeps GD face means and IDP together.

Open questions for you:

- Local sigma bounds (robust, Theorem 1 as stated) or global/relaxed bounds (full order)? I'd default to relaxed local bounds.
- Should the limiter go into DecLib (generic, any density) as proposed, or first into GEMINA's bracket as a prototype on top of the existing WENO weights?
