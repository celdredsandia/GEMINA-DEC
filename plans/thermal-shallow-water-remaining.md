# Plan: what is left for thermal shallow water after the study

2027-01-01. A plan, not documentation. It covers the shallow water items of `TODO.md` (S8 to S11, S16, S18, S19, S21, S23 to S25) and two gaps of
[the study](thermal-shallow-water-study.md) that had no item (now S29 and S27). Chris asked for it after the study's
last optional steps. "Measured" marks numbers obtained for this plan; the others are those of `TODO.md` and the study.

## A. Summary

Five steps, each one pull request or a few, in this order:

| Step | Items | What it gives | Size | Needs DecLib++ |
|---|---|---|---|---|
| 1 (done) | S29, S27 | the options of open sides as defaults, and open sides checked on stretched and curved grids | small | no |
| 2 (done) | S18, S19 | limiters, Lie transport, viscosity and diffusion at open sides; several types on a side; flow faster than the waves; a sponge | large | [PR 280](https://github.com/celdredsandia/DecLib/pull/280), for exact derivatives of the order-5 limiters |
| 3 | S16, S24, S11, S25 | second order at walls and open sides in the curl form | medium | S16 |
| 4 | S8 (S9 closed) | no-slip walls, viscosity and moist diffusion on mapped grids; Lie transport beside `straight-on-primal` walls | large | S9 |
| 5 | S10 (S21, S23 closed) | a decision on each: a short search with a fixed end, then a fix or a documented limit | small to start | S10, perhaps S21 |

Steps 1 and 2 come first because limited-area runs need them. Step 3 only touches `straight-on-primal` grids and one scheme of the vorticity, for which
`twisted-on-primal` and `edge: weno5` are good replacements today. The items of step 5 may have no good solution.

**Found while writing this plan:**

- **S12 is done.** The lake with uniform buoyancy over topography rests to round-off in both forms with every WENO reconstruction, if $h$ and $S$ have the same one
  (study, section M). The item is removed. The lakes b and c balance to second order, because their cell means are not in discrete balance.
- **S10 is smaller than it says.** Measured on the Galewsky jet with $128\times96$ cells, 1600 steps with compiled kernels: 8.7 s with the interior
  product against 5.3 s with `edge: weno5`, and 2.7 s against 1.1 s for 400 steps. That is about twice as long, not ten times. The growth of waves on the unperturbed jet is not measured again.

## B. Step 1: defaults at open sides, and other grids

**Done on 2027-01-02** (section AA of the study). S29: both options are the defaults in shallow water. Compressible Euler keeps the old ones, because standing and slow shocks get
worse in some studies; what is left there is E27 of `TODO.md`. S27: order 2 on stretched grids and for discs on a sector of a ring, order 1 to 1.5 on wavy ones, which take `transmissive` sides only (S28), after a cure: reconstructions of order 5 and more let waves grow behind every `inflow` side
with fast flow. The plan was:

**S29. Make `open_condition: characteristic` and `open_values: faces` the defaults of `lie-poisson`.**

- Together they are at least as good as the old rules in every run of the study that has both, and much better for waves and for what the flow carries.
- Shallow water first. No configuration or verification study of shallow water uses `lie-poisson` with open sides, so nothing has to be recomputed; `tswe-open` and `tswe-open-waves` get `lie-poisson` cases.
- Compressible Euler separately: 73 configurations have open sides, nearly all shock tubes whose waves end before the sides. First run the suite's Euler studies at `ci`
  level with the new values and compare the error tables. Change the default there only if no table gets worse by more than 1 % and no run fails that finished before.
  Otherwise the two models keep different defaults and the guide says so.
- A Hamiltonian without pressure waves keeps `central`, which is the only one it accepts.

**S27. Open sides on stretched and curved grids.**

- Add the grids `stretched` (amplitude 0.05), `wavy` (0.05) and a sector of a ring to `code/openings.py`, with the flows that have an exact solution there: uniform flow in balance,
  disc, hump. Curl form `ratio-weno5`, Lie–Poisson WENO5 with order 2 and 4; $32^2$ and $64^2$ cells, about 70 runs.
- **Expected:** order 2. Two places are weak: the extrapolation of `open_values` weighs the cells as if they had equal widths (exact for constant densities only), and order 4 in the corners of a
  curved grid.
- If the disc falls below order 2 on `stretched`, use weights from the cell volumes, which are already at hand.

## C. Step 2: what open sides still refuse

**Written on 2027-01-02.** What differs from the plan below:

- **S18c.** No flux through a side was wrong: the error of a viscous jet grew with the resolution (`h` 3.8e-3, 5.4e-3 and 7.3e-3 at 16, 32 and 64 cells), and the curl form behind `transmissive` sides blew up at 64.
  The sides now pass the stress and the heat of the next face inside: 4.4e-3, 3.5e-3 and 4.1e-3 (the exterior state does not decay, so the error levels off).
- **S18a.** As planned, for `velocity_order: 2`. The error of a disc that enters and leaves grows by up to 19 %.
- **S18b.** No exterior values were needed: the bracket stays closed and the boundary term carries what passes. The vorticity in an interior product had an error that did not fall with the resolution
  in the first cell, because edges across the side took half of the velocity along it; counted twice, a jet has order 2. This does not cure S25.
- **S19a, S19b.** `twisted-on-primal` only. The exterior state alone decides whether the flow is faster than the waves, so nothing switches with the state inside.
- **S19c.** The sponge leaves a sixth (curl form) or a quarter (`lie-poisson`) of what a round hump leaves without it.

What is left is in the new texts of S18 and S19. The plan was:

**S18a. `step_limiter` in `lie-poisson` with open sides.** The limiter takes the fluxes through the sides as `OpenFaceFluxes`, which the curl form already provides. The
Lie–Poisson term has to hand over its mass flux $|f|\,\hat h u_f$ and the ratios of the exterior state, and to use the limited $\hat a$ in the force as well, so that the energy budget still closes. *Tests:* ratios stay in
their bounds with a sharp patch through an `inflow` corner; budgets to round-off; the derivatives of a limited stage.

**S18b. `transport.scheme: lie` and `vorticity.scheme: interior-product` of the curl form at open sides.** The interior products of DecLib++ take exterior values, as prescribed
advection uses them. For the densities these are the exterior state; for $dv$ the exterior vorticity at the vertices on the side. The flux through the side itself stays that of `CurlFormOpenBoundary`, so the condition for the waves does not
change. Start with `twisted-on-primal`. *First check:* whether the exterior values work on the dual cells that the side cuts; if not, this needs a change in DecLib++. *Tests:* uniform flow to round-off, patch and jet at order 2, budgets.

**S18c. `shallow-water-viscosity` and `moist-diffusion` with open sides.** First no diffusive flux of momentum, heat and vapour through an open side, the rule `viscous-regularization` has: a few lines, symmetric and with the
entropy production of today. A flux from the exterior state is a second step, and only if a jet through the sides shows a boundary layer.

**S19a. Several types on one side, in the curl form.** `lie-poisson` has masks per segment; the curl form needs the same for its faces, and a rule for the corner between two segments (the
vertex takes the mean of both exterior vorticities).

**S19b. Flow faster than the waves.** With $|u_T| > c$ the curl form stops with an error. It then takes the flux and the head both from outside or both from inside, as `OpenWaves` does, with steps instead of branches so that the tendency keeps its derivatives.

**S19c. Oblique waves.** About 1 % of a round hump's depth stays in the box. Recommended: a sponge, a relaxation towards the exterior state in a strip along the side, as a forcing that works in both
forms. Higher-order conditions need auxiliary variables along the sides and are left out.

## D. Step 3: second order beside walls and open sides in the curl form

**S16. `kinetic_energy: hollingsworth` along `straight-on-primal` walls.** In DecLib++ the cross average scales with the root of the star weights, which are halved at the wall. Normalize the weights of each row such that a uniform flow
keeps its speed. Two conditions stay: the energy is positive, and $\sum_c M_c = \star$. *Accepted* when the channel jet of `tswe-kinetic-energy` has order 1.8 or more in $v$ and $h$, and the Hollingsworth growth rates on periodic grids are unchanged.

**S24. `straight-on-primal` open sides.** The half cell at the side takes the energy of the velocity across the side from an edge half a cell inside. The head is part of the boundary term, so it can take the value in the face, extrapolated from two
edges, without touching the bracket. This is the same error as the one that `open_values` cured. *Accepted* at order 1.8 or more for the uniform flow through a sector of a ring.

**S11. `v_wall`.** Extrapolate $B_S$ to the wall from two cells. The gradient at the wall is then no longer the one of the closed bracket. *First check* that the balance of the circulation and the energy does not depend on it. A small gain: order 1.8 becomes 2 where buoyancy varies along the wall.

**S25. Interior-product vorticity in a ring.** Evaluate the tendency at the exact state, term by term, in the two rows beside the wall, at 16, 32 and 64 cells. The term whose residual falls slower than order 2 is the cause. Then decide.

## E. Step 4: viscosity and Lie transport on more grids

**S8. No-slip walls, mapped grids.**

1. *No-slip walls* on rectilinear grids. The weight of the shear at the vertices on the wall is 0 today. With no slip it is that of a velocity that falls to zero over half a cell. The bracket stays symmetric, and its rate of work at the wall is 0. *Test:* decaying flow between two plates against its series, order 2.
2. *Viscosity on mapped grids,* Lie–Poisson first: DecLib++'s `VelocityGradient` works on mapped grids and has an adjoint. Strain and stress as tensors in the cells. *Test:* solid rotation in a ring has no stress; flow between rotating cylinders at order 2.
3. *Viscosity on mapped grids, curl form.* Divergence and vorticity carry over with the Hodge star, and $\nu\,(d\delta + \delta d)v$ replaces the strain there. On a curved grid with variable depth this is not the same operator; the difference is a term with $\nabla(h\nu)$, which a test has to show small or which has to be added.
4. *`moist-diffusion` on mapped grids:* the metric of the faces from the star of the 1-forms. Orthogonal maps first.
5. *The coupling of `phase-change` to the flow on mapped grids:* only its divergence of the velocity changes.

**S9. Lie transport beside `straight-on-primal` walls.** DecLib++ has to define `vector_field_jacobian()` and the ratios on cut dual cells (its `TODO.md`, section 7). *Recommended only if* a run needs this pair: `twisted-on-primal` has no such gap.

## F. Step 5: three items that may end as documented limits

Each gets one search with a fixed end, then a choice between a fix and a paragraph in the guide.

- **S21, waves along `straight-on-primal` walls (order 1.5).** No antisymmetric operator on the present stencil is consistent and keeps the potential vorticity. Ask the question for a stencil one row wider as a small linear program over the weights in the
  first three rows. If it has no solution, the guide recommends `half_cells: compatible` or `twisted-on-primal` for Kelvin waves, and the item is closed.
- **S23, `lie-poisson` at walls where the flow converges (order 1.3 in the momentum).** Shown already: no weights of the first faces give both a consistent force and a consistent flux. Half cells at the walls would, but they are a new layout for the whole bracket. *Recommended:*
  close it as a limit of `wall_cells`, and advise the curl form for closed basins, unless basins in Lie–Poisson become a goal.
- **S10, interior-product vorticity on jets.** It does not keep a uniform potential vorticity, so its noise is not a defect of the code. It exists for the reconstructions that TRiSK lacks. *Recommended:* add those (WENO7, TENO, limiters) to DecLib++'s `TriskQ` (its `TODO.md`, section 6), which keeps the uniform
  potential vorticity, and then close S10.

## G. Rules for all steps

- Bracket parts stay skew or symmetric to round-off; energy and mass change by the reported boundary rates only.
- New operators are written in the stencil DSL and have derivatives and transposes, each with a test.
- Every step adds a flow with an exact solution to the tests, updates the guide and the report's section it changes, and removes its item from `TODO.md`.
- New options start with the old behaviour as the default. A default changes in a pull request of its own, with the verification studies it touches recomputed.

## H. Chris's decisions, 2027-01-01

1. **Order:** step 2 (open sides) comes before step 4 (viscosity on mapped grids).
2. **S9, S21 and S23** are closed as documented limits, because other settings avoid all three. They are off `TODO.md`; the guide says what to use instead. Step 4 is S8 and step 5 is S10.
3. **Defaults (S29):** shallow water and compressible Euler may have different ones. The comparison spoke against a change for Euler, so they do for now (E27).
