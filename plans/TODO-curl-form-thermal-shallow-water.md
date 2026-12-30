# Plan: the curl-form model, thermal shallow water in 2D on the TRiSK operators

Written 2026-12-12, revised 2026-12-22. **Status: finished. All steps of section M are implemented: 1 (periodic grids),
2 (walls), 3 (edge values and Lie options), 4 (kinetic energies and comparison studies), 5 (open boundaries), 6 (moist entropy and
phase changes, both models), 7 (viscosity, conduction and diffusion, both models), 8 (cross effects, both models) and
9 (bounded energy-conserving stepping, both models). The file is kept as a record; what is left is in `TODO.md`.** Chris approved the order of work
on 2026-12-22, and asked the same day for the irreversible processes of section
Q, in the curl form and the Lie–Poisson form; they are steps 6 to 8. On
2026-12-23 they asked for step 9 (section R): the bound-preserving energy-conserving integrator for this model,
with positive tracers. This file is a plan, not documentation. It describes how
GEMINA-DEC gets its curl-form (vector-invariant) bracket, starting with the
thermal shallow water equations in two dimensions, on both grid mappings
(`straight-on-primal` and `twisted-on-primal`), with the semi-discrete
equations written out.

**What the revision changed.** The semi-discrete equations are the same.
DecLib++ and GEMINA-DEC moved, so the way they are built is new:

- GEMINA-DEC's models are now DecLib++ expression graphs. Section I
  describes the bracket as a graph of TRiSK nodes, with a sketch of the code
  and the files it touches.
- DecLib++'s stencil DSL compiles such a graph into generated kernels by
  default. The curl form needs no kernel of its own. Section K.1 says what
  already compiles and what is left to the DSL's last two steps.
- Several gaps closed: the TRiSK operators have exact first derivatives as
  graph nodes, open boundaries for them are in the library, and GEMINA-DEC
  has implicit integrators and builds DecLib++ `main`. Upwinded buoyancy turned
  out to need nothing new. Two small DecLib++ additions are left, both for
  `twisted-on-primal` walls (section J).
- The order of work (section M) lists the content of each pull request.
  The first one needs nothing from DecLib++ and nothing from section N.

**Which phase this is.** The curl form was phase 3 of the first roadmap
(2026-12-04). The roadmap was reordered on 2026-12-05 (compressible Euler
and MHD on the Lie–Poisson bracket first), so the v1 plan
(`v1-design-and-implementation-plan.md`) now calls it P5 and says it waits
for DecLib++'s "PV and KE wedge products". Those are the TRiSK operators of
`declib/operators/trisk.hpp`. This plan covers the thermal shallow water
part of that phase. Curl-form compressible Euler and MHD stay in the v1
plan's phase and are not planned here (section O).

**The numerical approach** is that of the earlier Python DecLib
(`sandialabs/DecLib`, the `AdvDen` model's `v` form): velocity as a
straight 1-form, densities as twisted volume forms, a TRiSK-type vorticity
term, densities transported by a Lie derivative with edge reconstructions
scaled by the mass density, and the adjoint of that Lie derivative (the
"diamond") in the velocity equation. Section B.3 says what that code
contains and what it leaves as stubs.

**What was checked.** The whole system was written as one DecLib++
expression graph against DecLib++ main (`791dca8`, 2026-12-22), in the shape
of GEMINA-DEC's bracket interface, and run on 16 × 16 grids for both
mappings, periodic and in a box with walls, for six choices of the options
(all but the `interior-product` vorticity, the kinetic energy options and a
bottom topography, which only the first prototype or DecLib++'s tests cover).
The program and its output are in the project files folder,
`curl-form-tswe/` (`graph/tswe_graph.cpp`, `graph/results.txt`), not in the
repository. The first prototype (`tswe_check.cpp`, separate operator calls)
gives the same results on `791dca8` as it did on `e64751e`. Every "measured"
statement below comes from these two programs. Nothing was implemented in
GEMINA-DEC.

Section N holds the open questions, each with a recommendation. None of
them blocks step 1.

**What step 1 did differently from the text below.**

- `Functional::required_variables()` keeps its signature. The Hamiltonian
  asks for `h` and `S` only, and its `bind` picks the kinetic energy from
  whichever of `m` and `v` the brackets declared, with a `ConfigError` for
  both or neither (section I.3 proposed a `VariableSet` argument).
- All other densities (tracers, the water of the moist Hamiltonian) are
  already transported, with the same edge values as `S`.
- A key of section H that has no implementation yet is refused as an unknown
  key; `vorticity.weights` is one of them. The bracket reads `coriolis`
  and `transport.buoyancy`.
- The output fields are named `potential_vorticity` and `relative_vorticity`.
  Brackets offer them through a new virtual,
  `PoissonBracket::diagnostic_fields(x)`, that any bracket can use.
- `max_q_defect` is a check in the tests, not a statistic.
- Measured: second order in every variable on the steady jet and on the linear
  geostrophic adjustment, with the same errors on both mappings; energy of the
  double vortex to 2e-15 over a day with the energy-conserving integrator.
- The explicit time step is limited by the grid-scale gravity waves,
  `2 sqrt(2) c / dx`: `cfl` below about 0.6 with `ssprk3`, 1 with `rk4`.

**What step 2 did differently from the text below.**

- Gaps 1 and 2 of section J are DecLib++ pull request 206:
  `boundary_values(x)` and `BoundaryMean`.
- `sigma_b` follows `transport.buoyancy`: with `ratio-of-means` it is the
  ratio of the means of `S` and `h` along the wall, not always the mean of `s`.
  The lake at rest with uniform pressure then keeps `v_wall` at rest too.
- `B_S,w` is the value of `B_S` in the wall cell, its topography included,
  instead of the cell depth with the topography at the wall midpoint. The
  bracket then uses only the gradients of the energy and stays linear in them.
  The choice drops out for uniform `s`. Where `s` varies along the wall and
  `B_S` across it, `mean(B_S,c - B_S,w) d_b sigma` is a first-order term, not
  the second-order one that G.3 says for the midpoint value.
- `v_wall` is a boundary variable of the state, and a pairing with it is that
  of the boundary space. The energy does not depend on it, so the bracket is
  skew for functionals that do not depend on it either.
- The Hamiltonian owns the no-flux condition (`constrain`), the bracket the
  wall values.
- `max_q_defect` stays a check of the tests. The wall statistics are
  `wall_circulation` and `baroclinic_wall_source`, per wall in a channel.
- Two initial conditions are new: `kelvin-wave` and `geostrophic-gyre`.
- Measured (study `tswe-walls`, 16, 32 and 64 cells): `twisted-on-primal` is second order in the
  jet, the Kelvin wave and the gyre (1.9 to 2.0). `straight-on-primal` has order 1.7, 1.85 and 1.5,
  with errors of `v` 5 to 45 times larger at 64 cells; the O(1) defect of G.2 costs half
  an order in L2 and stays at the wall. (Fixed later, see G.2.)
- With `s` varying by 20% along the walls of a box the
  `twisted-on-primal` scheme converges to itself at order 1.8 in L2, 1.45 in the maximum.
- `hold` makes the error of the jet 31 times larger at 32 cells and leaves
  the Kelvin wave and the gyre, whose velocity along the walls is weak, almost unchanged.

**What step 3 did differently from the text below.**

- `vorticity.edge` takes `weno3` and `weno5`, like the keys of `transport`,
  instead of `weno` with a `weno_order`. The keys of a transport scheme of
  `interior-product` and `lie` stand directly in the `vorticity` and
  `transport` blocks.
- There is no `density_order`. The face density of `F / h_bar` is second
  order; the fourth-order one is not a diagonal map and has no adjoint as a
  graph node.
- Instead of `S / s_ref`, the WENO reconstructions see `h`, `S` and `q`
  divided by their means over the initial state. A uniform buoyancy stays
  uniform as with `s_ref`, and `weno_epsilon` is a relative number for all
  three, so the results do not depend on the units.
- The passive densities are carried with their centred ratio times the
  depth ratio `r`.
- WENO edge values of `q` that take the upwind side by the sign of the
  cross-flow, as DecLib++ had them, break up the Galewsky jet on coarse grids. On the edges
  along the jet the sign is that of round-off, and the energy-conserving `Q`
  multiplies the jump of the edge value by the flux of the jet. At 192 x 144
  cells a perturbation of 1 mm grew to vorticity waves of 8e-8 1/s in a day, and of
  5e-12 1/s with the smooth weights `(1 +- cos)/2` of DecLib++ pull request 208,
  `weno_upwind: smooth`, the default. APVM never had the problem.
- `interior-product` has the same problem and only a partial cure in its smooth switch
  (`TODO.md`). Next to `straight-on-primal` walls the circulation of the
  walls drifts with it, because it has no rule for the flux along them.
- The edge values of `q` are split since 2026-12-25 (Chris: the Coriolis force must not be upwinded or reconstructed with WENO, but may be
  centred of higher order; the relative vorticity takes the upwinding). `vorticity.edge` is that of `zeta / h`, and
  `vorticity.coriolis_edge` that of `f / h`: `centered`, `centered4`, `centered6`, or `combined` for the form of
  section C with one edge value of `q`. The term is linear in the edge values, so energy, mass and wall circulations
  do not change. A uniform `q` stays exactly uniform only with one edge value for both parts. Study `tswe-coriolis`; on the
  Galewsky jet both forms give the same vortices.
- The front study moves a buoyancy patch at uniform pressure, an exact solution
  (`buoyancy-patch`), instead of a steepening front. Measured (`tswe-patch`, 32, 64 and
  128 cells, error of `h`): centred 8.6e-3, 4.0e-3, 1.3e-3; WENO5 1.5e-3, 1.9e-4, 1.9e-5, the same with
  `lie`. With a sharp edge (`tswe-patch-sharp`) the centred values leave
  the range of `s` by 58% of the jump, WENO5 by 0.4%, WENO5 `lie` with mixing ratios not at all.
- Measured on the Galewsky jet (`tswe-galewsky`, 128 x 96 cells, six days): potential
  enstrophy changes by 2.2e-4 (centred), 1.7e-2 (APVM) and 1.2e-2 (WENO5), energy by less than 4e-8.

**What step 4 did differently from the text below.**

- `kinetic_energy` takes a name, or a block with `scheme` and `blend` or `cross_weight`. `metric` is
  there but equals `combinatorial` on the uniform meshes that the curl form takes, next to walls too.
- `hollingsworth` uses the `KineticEnergy` node as planned. Its first derivatives are exact.
- The recommendation of N.7 holds and now has numbers: linearized about a
  uniform flow, the depth-weighted equations are neutral with every kinetic
  energy, for flows of 0.5, 1.5 and 5 times the wave speed. In height coordinates the
  same analysis shows the instability, and that `cross_weight: 0.25` removes it.
- `hollingsworth` makes the errors of the steady jet 8 times larger; `blended` is as accurate as the default.
  Along `straight-on-primal` walls `hollingsworth` is first order (the others 1.5), because its cross average
  is scaled by star weights that are halved at the wall (an ask of DecLib++ in `TODO.md`; gap 9).
- The lakes at rest of L.2 are not exact as runs from an initial condition, because `h` is a cell mean and the
  topography a point value; the unit tests check the balance with matching values.
- The `q = 1` run of L.2 stays a unit test of the tendency. The front study of L.2 came with step 3, the
  wall studies with step 2, the moist studies with step 6.
- Curl form against Lie–Poisson (`tswe-models`, centred, 128 cells): errors of `h` 4.5 times smaller on the
  steady jet and 2.6 times smaller in geostrophic adjustment; along walls second against first
  order. On the double vortex the two converge to each other (22%, 8.4%, 2.3%).
- Implicit runs work but are slow: the TRiSK factors have no assembly with one argument
  fixed (an ask of DecLib++ in `TODO.md`).

**What step 6 did differently from section Q.** Q describes the design; this is
what is there.

- `s_e`, the entropy-conserving buoyancy of Q.4, has a closed form without a
  logarithmic or identric mean and without a series:
  `s_e = (s_1 + s_2)/2 - (g/alpha) (d coth d - 1)`, `d = alpha (s_1 - s_2) / (2g)`.
- `lie-poisson` takes it with the key `mixing_ratios: entropy-conserving`. Its
  mass flux is then centred.
- `coupling` (coupled reactions, reactions and bulk strain) belongs to step 8 and
  is an unknown key until then. `family` has the one value `zerroukat-allen`;
  `ideal-gas-like` also waits for step 8.
- A bracket with a `tau` of 0 says that it has no tendency
  (`MetricBracket::tendency_obstacle()`), and every integrator that would
  need the tendency refuses the model at construction with that reason. The
  terms of a `split` group take the bracket out of `model`.
- The brackets are written as their tendency (`expression`), like the other
  metric brackets, and not as a scalar graph with a reverse sweep (Q.7): a
  cell-wise reaction is three lines. The tests check symmetry, positivity and
  the energy for random functionals.
- The entropy is bound before the metric brackets, and gets the Hamiltonian
  for `pi` and `L`; the Poisson brackets get the entropy for their edge values.
- The shared thermodynamics is `SaturationCurve` in
  `functionals/moist_shallow_water.hpp`; the initial conditions use it too.
- With `tau` finite the adjustment takes the two reactions one after the
  other, each as the exact backward Euler step.
- The old forcing's runs, recorded before it went, are in the project files
  folder (`curl-form-tswe/irreversible/old-physics/`), and the comparison is in
  the pull request. The energy, with its latent part, changed by 1e-8 to 1e-5
  (relative) in the old runs and changes by 3e-14 to 7e-7 now, the time error of
  the explicit bracket steps. The cloud differs by less than 9%
  everywhere except over the mountain of M2, where `H + 2b` lowers `q_sat` and
  makes 3.4 times as much.
- `tswe-geostrophic` is dry and did not change.

**What step 7 did differently from section Q.**

- `shallow-water-viscosity` works with any entropy that depends on `S`, so dry
  flows can use it with `total-entropy` of `S`. `moist-diffusion` needs the moist
  entropy.
- Both brackets are written as their tendency (`expression`), as in step 6. They
  share the cell-wise part (`pi`, `T`, the entropy production) in
  `brackets/shallow_water_metric.hpp`.
- The stress channel that `viscous-regularization` had is now `FaceStrain`
  (`discrete/face_strain.hpp`), and both brackets use it. The Euler results did
  not change.
- Walls of the Lie–Poisson form need more than "no weight on boundary faces"
  (Q.7): without the normal stress at the wall the stress divergence in the wall cells is
  inconsistent (the error grew under refinement). `FaceStrain` has a
  slip-wall mode, with the strain of the half cell beside the wall. `viscous-regularization`
  keeps no weight there; its viscosity vanishes with the grid size.
- `v_wall` takes the viscous tendency that leaves the vorticity on the wall unchanged, the condition
  of a wall without stress.
- The no-slip option (Q.7) is not there; it is in `TODO.md`.
- In the Lie–Poisson form a shear wave two cells long is damped at half the
  exact rate, since the tangential derivatives are centred.
- The coefficient keys `soret` and `odd` of Q.6 are unknown keys until step 8.
- The manufactured solution of Q.9 is a unit test of the tendency instead of a run in time:
  stress, heating, conduction and diffusion against the exact terms, second order (above 1.9) in
  both models, periodic and in a channel.
- `FaceMean`, the cell-to-face mean that both forms share with the Euler viscosity, is now
  applied as a sparse matrix on every mesh; it took nearly all of the time of a
  Lie–Poisson step with viscosity (23 times faster at 64 x 48 cells).
- Measured (studies `tswe-galewsky-viscous` and `tswe-equilibration`): the viscous jet at 128 x 96 cells
  loses 17% of its kinetic energy in six days in the curl form and 16% in the Lie–Poisson form,
  with energy to 1e-8; the final kinetic energies differ by 0.4%. A closed box of moist fluid comes to rest in 60
  days with one temperature and one mixing ratio to 1e-5, energy to 5e-9.
**This file is kept.** When the work is done it stays in `plans/` as the
record of the scheme and of why it was chosen (Chris, 2026-12-13): it is
marked finished at the top, its row in `plans/README.md` says so, and it
is not deleted or folded into another file. `TODO.md` keeps what remains
open.

**What step 9 did differently from section R.**

- The limiter is DecLib++'s `FluxLimiter`, a class that is evaluated between the graph's face values and its
  tendency, and not a node of the graph (pull request 214 there). The limited ratio enters the graph as a parameter, as R.7 says.
- There is no key `low_order_substeps`. The number of donor-cell substeps follows from the outflow number, up to 50.
- `transport.tracers` upwinds the ratios of water and tracers on the TRiSK path (gap 4 of section J). It needed no
  new operator: the ratio of a second density is the ratio of two face values.
- The held sides include those of the momentum in the Lie–Poisson form.
- Bounds other than 0 are widened by 1e-14 of themselves, and a cell that a density leaves keeps 1e-14 of what it held.
  Without that, round-off of the last operation left values of -1e-19, and in cells that were empty to the
  smallest numbers a double can hold, -1e-22.
- The budget of diffusion and phase changes is also reduced by the round-off of what has moved through the cell.
- `bounds: none` turns the limiter off for a variable and still records its smallest and largest ratio.
- Two sweeps are refused, as R.8 found them unstable.
- The studies are `tswe-bounded-patch` (a buoyancy patch and a tracer square with an exact solution, both forms, against
  `ssprk3` and against no limiter), `tswe-bounded-temporal` and `tswe-bounded-moist` (a patch of supersaturated
  air, with and without rain). The Galewsky jet and the moist problems M3 and M5 were not run with it.
- Measured (64 x 64 cells, WENO5): three sweeps with the limiter take 2.5 times as long as `ssprk3` without one in the
  curl form and 2.4 times in the Lie–Poisson form; without the limiter 1.3 and 1.4 times. `anderson: 5` takes the
  converged step from 22 to 15 sweeps (Lie–Poisson: 15 to 12).
- With local bounds the potential vorticity of the double vortex converges in time at order 1.8 instead of 2.1.

**What step 8 did differently from section Q.**

- The keys say what they couple. `moist-diffusion` takes `correlations` and `odd_correlations`, maps from pairs such as
  `heat_vapour` to numbers in [-1, 1], instead of `soret` and `odd`. `coupling` of `phase-change` has one level:
  `{reactions, condensation, rain_evaporation}`.
- One matrix covers heat, vapour, cloud and rain, so cross-diffusion between waters is there too. Cloud and rain have no force
  of their own in either entropy, so they move only by the forces of heat and vapour (`cloud_diffusivity`, `rain_diffusivity`).
- The test of positivity is one condition on constants, `C + iC'` positive semidefinite, checked at construction. It holds for
  every state because the variable coefficients are inside of the scaled forces and the odd part pairs the edges at the corners of a cell.
- The coefficient of cloud and rain has the harmonic mean of the ratio, so that no flux leaves an empty cell.
- `ideal-gas-like` is written with the constants of the other family: `R = 2L / (alpha H0)` and `q* = q0 exp(-alpha)`, so
  that both saturation curves touch at `s = g`, `pi = H0 / 2`. It got its own edge values that conserve the entropy: the logarithmic mean of
  `q_v`, and `s_1 s_2` over that of `s`.
- The mobility of the reactions is then `(q_sat - q_v)` over the affinity, which keeps the linear relaxation to saturation.
- With a coupling to the flow the reactions switch by the sign of the whole force, and condensation is limited to the vapour there is.
- Inside a limited step (section R) one factor per edge scales all coupled fluxes; the odd part has the factor on the
  forces and on the fluxes, and gets half of the budget of a cell for each direction.
- `saturation-adjustment` refuses a `coupling`; the instantaneous limit of coupled reactions was not worked out.
- At walls the odd transport is first order for fields that do not satisfy the no-flux condition.
- Measured (studies `tswe-cross-equilibration` and `tswe-cross-reactions`): a closed box comes to the same
  temperature with and without cross effects, and more slowly with them; energy, water and the growth of the entropy hold as without.

**What step 5 did differently from the text below.**

- The conditions are those of G.5. DecLib++'s `radiation_flux_node` and `radiation_bernoulli_node` have constants for buoyancy and wave
  speed, so the bracket forms the head and the flux itself and uses DecLib++'s nodes for the slots, the wall values, the potential
  vorticity through the faces and the circulation (`src/brackets/curl_form_open.cpp`).
- The condition is on the velocity and not on the flux: a condition on `F` reflects a buoyancy front.
- The outgoing state has the interior buoyancy at the exterior pressure. With the exterior depth instead, a front that
  leaves makes the run blow up.
- `twisted-on-primal`: the gradient of the energy gives `F_b` with the depth of the cell beside the face. That is wrong by a relative
  `O(dx)`, which left the velocity at first order when a front enters or leaves. `F_b` takes the depth in the face: extrapolated where the
  flow leaves, that of the entering buoyancy at the pressure in the face where it enters.
- Extrapolation is not stable where fluid enters through a `transmissive` face, nor is the vorticity of the cells inside: there the cell's
  own values and `f / h` enter. Found from the eigenvalues of the scheme linearized about uniform flows on 8 x 8 cells; the fastest growth left is 0.03 `u / dx`.
- APVM and WENO edge values of `q` read its values in the faces with every flux, so the closed bracket gets them too.
- A test in physical units found an area missing in the tangential kinetic energy that a unit box did not show.
- Initial conditions with an exact solution can be exterior states that move.
- Measured (studies `tswe-open` and `tswe-open-waves`): second order on `twisted-on-primal`; on `straight-on-primal` the half
  cells give first order in `v` where a front leaves and at corners with flow along the wall. (Fixed later, see G.2. At the
  corners the flux of a boundary form also leaked through the wall, which `TriskOpenBoundary::slot_flux_node` cures, and the wall
  rule has to be `plain`.)
- DecLib++ pull request 217: a box on ranks that own no corner of it hung, for closed boxes too.

Contents

- A. Summary
- B. What exists
- C. The continuous model
- D. Discrete setting and notation
- E. The Hamiltonian
- F. The bracket: the semi-discrete equations
- G. Boundaries on the two grid mappings
- H. Configuration and statistics
- I. Implementation in GEMINA-DEC
- J. DecLib++: what is there, and the gaps
- K. Compiled kernels, time integration, and the other plans
- L. Tests and verification
- M. Order of work
- N. Open questions, with recommendations
- O. Not in this plan
- P. Sources
- Q. Irreversible processes, for both models

---

## A. Summary

- A new Poisson bracket `curl-form` with the state `(v, h, S)`: `v` the
  velocity as a straight 1-form (circulations), `h` and `S = h s` the mass
  and buoyancy densities as twisted 2-forms (cell integrals). The existing
  `thermal-shallow-water` Hamiltonian gains a TRiSK kinetic energy, so one
  YAML type serves `lie-poisson` and `curl-form`.
- The scheme is

  ```
  h_t = -d~ (rho_h F)
  S_t = -d~ (rho_S F)
  v_t = -Q F - rho_h dB_h - rho_S dB_S
  ```

  with `F = dH/dv` the mass flux, `B_h = dH/dh`, `B_S = dH/dS`, `Q` a skew
  vorticity operator and `rho_h`, `rho_S` diagonal edge ratios (1 and the
  edge buoyancy in the centred scheme). The same ratio multiplies the flux
  and the gradient, so energy is exact for every choice.
- Defaults are TRiSK: `Q = Q(q)`, the energy-conserving PV flux built on W,
  with `q = (dv + f) / (R h)`; centred depth; buoyancy edge value
  `S_e / h_e`, the scaled centred reconstruction of the Python code.
  Options replace the edge values (APVM or WENO for `q`; upwind or WENO
  for depth and buoyancy) or switch the transport, the vorticity term or
  both to DecLib++'s Lie derivative and interior product with their
  pairing adjoints.
- Measured on the prototype (both mappings, periodic and box): the energy
  tendency is at round-off (relative ≤ 7e-15) for every option tried; mass
  and total buoyancy are exact; with uniform buoyancy the scheme reduces to
  DecLib++'s shallow water scheme, keeps `q = 1` and the total circulation
  to round-off, walls included; the lake at rest with uniform buoyancy is
  exact.
- Two centred buoyancy edge values are offered because they keep different
  things (F.3): the ratio of means `S_e / h_e` turns the two thermal terms
  into the discrete pressure gradient `d(S h / 2) / h_e` and balances the
  lake at rest with uniform pressure exactly; the mean of ratios conserves
  the buoyancy variance `sum S^2 / h` exactly. Neither does both.
- The two grid mappings share every interior stencil and differ at walls
  (section G). `straight-on-primal`: walls through the mass points, no
  flux is natural, the wall tangential velocity is an ordinary unknown, and
  `Q` needs a wall rule. `twisted-on-primal`: walls through the normal
  velocity points, no flux is essential, and the wall tangential
  circulation is an extra prognostic variable `v_wall` closed by wall
  Bernoulli values. The thermal term adds a wall source to its equation.
- The bracket is one expression graph. The gradients come from the energy by
  the reverse sweep (`F` equals DecLib++'s `MassFlux` exactly), the tangent
  and the adjoint of the tendency are exact for the centred scheme and exact
  on each side of the upwind switches for the others, and the generated
  kernels run the right-hand side 2 to 8 times faster than node-by-node
  evaluation with the same values to 6e-16 (one case does not gain yet,
  K.1).
- DecLib++ has what the default scheme needs. Left to add there (section J):
  a graph node that reads a form's natural boundary data and a mean along
  the boundary, both for `v_wall` on `twisted-on-primal` walls. The `lie`
  transport option stays unavailable at `straight-on-primal` walls (cut dual
  cells).
- Order of work (section M): periodic scheme on both mappings; walls on
  both; edge values and Lie options; kinetic energies and the studies; open
  boundaries. Steps 6 to 8 add the irreversible processes and depend on step 1
  only.
- Irreversible processes (section Q), for `curl-form` and `lie-poisson`: a moist
  entropy, and phase changes, viscosity, conduction, water diffusion and their
  cross effects as metric brackets. They replace `three-way-physics`. Energy
  and water are exact and entropy production is never negative (checked in a
  prototype for both models).

## B. What exists

### B.1 GEMINA-DEC (main `a6870ab`, 2026-12-16)

- `MetriplecticSystem` assembles a model from `PoissonBracket`s, a
  `Hamiltonian`, optional metric brackets and `Forcing`s, and builds the
  whole tendency as one DecLib++ graph. The components contribute
  expressions: `Functional::expression(x)` (the energy as a `ScalarExpr`,
  whose reverse sweep gives `dH`), `PoissonBracket::expression(x, frozen,
  a)` (`J(x; frozen) a`), `boundary_expression` (open faces),
  `Hamiltonian::constraint_expression` (the projection `P` of `P J P`) and
  `Forcing::expression`. Statistics are scalar graphs too (`ScalarNodes`).
- The system is a `LinearizableSystem`: `linearization` gives the exact
  Jacobian of the graph, `approximate_linearization` the one with frozen
  weights. The diagonally implicit integrators (`implicit-midpoint`,
  `crank-nicolson`, `sdirk2`, `sdirk3`) use them.
- `lie-poisson` is the only fluid bracket. It transports every density with
  DecLib++'s `LieDerivative`, linearized in the vector field with frozen
  weights (`vector_field_jacobian` inside `frozen_apply`), and puts the
  pairing adjoint in the momentum equation. Its slip walls close the fluxes
  with DecLib++'s `boundary_projection`; `transmissive` and `inflow` add a
  term outside the bracket.
- `thermal-shallow-water` and `moist-thermal-shallow-water` read the
  momentum `m`; the energy is `|m|^2 / (2h) + h S / 2 + S b`, which is not
  polynomial (`polynomial_degree() = -1`), so the energy-conserving
  integrator needs a number of quadrature points.
- `VariableSet` builds the state from form types on the domain, and the
  system pairs every variable with `TopologicalPairing`. A variable on the
  boundary (`v_wall`) needs a small extension (section I.4).
- `mesh.grid_mapping` already selects `twisted-on-primal` (the default) or
  `straight-on-primal`; `mesh.boundaries` holds `slip-wall`,
  `transmissive` and `inflow`.
- Test problems M1 to M5 of `mtswe-maxwell-test-problems.md`, the double
  vortex, the verification suite and the report exist for the
  Lie–Poisson model and can be rerun with the new bracket.
- CI builds DecLib++ `main`, at every push and every night, and has been
  green with compiled evaluation as DecLib++'s default.
- A CTest rule (`no-host-loops`) refuses loops over grid values in new code;
  its allowlist is to be emptied by the stencil DSL's step 7. The curl form
  adds nothing to it.

### B.2 DecLib++ (main `791dca8`, 2026-12-22)

The TRiSK plan there (`plans/TODO-trisk-cup-products.md`) is finished. For
2D structured grids, both mappings, periodic and bounded axes, rectilinear
and mapped geometries:

| Object | What it is | As a graph node |
|---|---|---|
| `TriskR` | twisted 2-forms to straight 2-forms, `Combinatorial` or `Metric` (kite areas) | linear, compiled |
| `TriskW` | twisted 1-forms to straight 1-forms, derived from R by Thuburn's rule: `d W = R d~` and W skew | linear, compiled |
| `TriskQ` | the PV flux `Q(q) F` on W's stencil; `EnergyConserving` or `Accurate`; edge values `Centered`, `Apvm`, `Weno`; `QWallRule` for `straight_on_primal`; open faces | `TriskQ::node(fluxes, options)` of `(q, F, v)`, exact derivatives also through the APVM and WENO weights, compiled |
| `TriskPhi`, `KineticEnergy`, `MassFlux` | `K = Phi(v, *v) / 2`, `F = h_e * v`, with `F` exactly the derivative of the energy in `v`; `PhiScheme` `Combinatorial`, `Metric`, `Blended`, `Hollingsworth`, `Custom` | bilinear or quadratic, compiled for the first three schemes |
| `MassFluxRatio` | the diagonal ratio `r = h^_e / h_e` of an upwind or WENO depth to the centred edge depth, and its pairing adjoint | `MassFluxRatio::node(fluxes, options, part)` of `(h, F, G)`, compiled |
| `TriskWallClosure` | `twisted_on_primal` walls: wall Bernoulli values, the tendency of the wall circulation, open faces with radiation values | `wall_bernoulli_node()`, `circulation_tendency_node()`, `radiation_bernoulli_node()`; evaluated node by node |
| `TriskOpenBoundary` | `straight_on_primal` open faces: boundary flux, open PV, energy and PV flux through the faces | `open_pv_node()`, `radiation_flux_node()`; evaluated node by node |
| `trisk_potential_vorticity`, `trisk_cell_measures` | `q = eta / (R h)`; the cell measures the energy divides by | built from R and point maps |
| `examples/trisk_shallow_water` | rotating shallow water with these operators and RK4 in user code | |

The graph layer also gives: `with_boundary_values(x, g)` (natural boundary
data as an argument of a graph), `boundary_projection`, `frozen_apply`,
`transpose_left` and `transpose_right` of bilinear operators, value-wise
maps (`declib::valuewise`), `DensityWeightedVelocity` as a node of flux and
density, `derivative_quality`, `check_adjoint`, `check_second_derivative`,
and `explain()`, which lists the generated kernels and every step that is
still evaluated node by node.

Also used: `ExteriorDerivative`, the diagonal `HodgeStar`,
`TopologicalPairing`, `LieDerivative` with `vector_field_jacobian` and
`LieOptions::mixing_ratio`, `InteriorProduct` with
`approximate_jacobian_left` and `pairing_adjoint`,
`BoundaryExteriorDerivative`, `MultiFormSpace` (which accepts boundary
spaces as components).

The stencil DSL (`plans/TODO-stencil-dsl.md`) has steps 1 to 6 done.
Generated kernels are the default evaluation (`-declib_kernels pernode`
turns them off). Left are step 7 (the remaining operators, a
`StencilOperator` for users, and GEMINA-DEC's host-loop nodes) and step 8
(an audit that every operator compiles and is differentiable on every
GEMINA-DEC model, "the curl form included").

DecLib++'s decision of 2026-12-09 for TRiSK was "both mappings, with
`straight_on_primal` primary". GEMINA-DEC's v1 decision of 2026-12-04 was
`twisted-on-primal` for fluids. Question N.1.

### B.3 The Python DecLib

`sandialabs/DecLib` (public, three commits) is a library plus the `AdvDen`
model. What it fixes for this plan:

- **Placement.** `dynamics_v.py`: `v` is a 1-form on the primal mesh, the
  densities (`rho`, `S`, tracers) are top forms on the dual mesh, `F` an
  (n−1)-form on the dual mesh, `B` 0-forms on the primal mesh. That is
  `straight-on-primal`.
- **Tendencies.** `v_t` is the interior product of the reconstructed
  vorticity with the flux (`InteriorProductV(q_e, F)` and the same with
  `f_e`) plus the diamond `DiamondVForm_V(dens_e, B)`, which is
  `sum_a a_e dB_a` on each edge; `dens_t` is `LieDerivativeVForm(dens_e,
  F)`, which is `d~(a_e F)`.
- **Scaled reconstructions.** `VolumeFormRecon.apply(..., scale=dens,
  scaledof=0)` divides each reconstructed edge density by the centred edge
  mass density: `a_e = a^_e / h_e`, with `a^_e` centred (orders 2, 4, 6) or
  WENO (orders 1 to 7), upwinded by `F`. For the mass itself the centred
  value gives 1. Separate reconstruction settings exist for the densities,
  for `q` and for `f`.
- **Hamiltonian.** `hamil_v.py` (`TSWE_V`): kinetic energy from "the lowest
  order Hodge star and topological Phi", `K_c = (1 / (2 |c|)) sum_e v_e
  (*v)_e / 2`; `F = h_e * v` with `h_e` the mean of the two cell depths;
  `B_h = S / 2 + K`, `B_S = h / 2` (no topography).
- **Boundaries.** Boundary values of `dens_e` and `B` come from the
  initial condition object; mass and energy fluxes through the boundary
  are recorded.

What it does not contain: the 2D TRiSK operators. `wedge_products/R.py`,
`Phi.py`, `Q_EC.py`, `Q_ENS.py`, `Q_AL81.py` and
`interior_products/volume_form_interior_product.py` are empty classes,
`InteriorProductV.apply` does nothing, and `2d_v_scheme_design.py` is a
copy of the 1D script with `R`, `W`, `Q` as comments. The 1D `v` form is
what runs. This plan therefore takes the structure from the Python code
and the 2D operators from Eldred and Bauer (arXiv:2210.07476) as DecLib++
implements them. If a fuller private version exists whose choices differ,
see question N.10.

## C. The continuous model

Velocity 1-form `v = u^flat`, depth `h`, buoyancy density `S = h s`
(GEMINA-DEC's convention: `s` is the buoyancy, g times the relative
potential temperature), bottom `b`, Coriolis 2-form `f`:

```
H = integral  h |u|^2 / 2 + h S / 2 + S b

F   = dH/dv = h u            (mass flux, twisted 1-form)
B_h = dH/dh = |u|^2 / 2 + S / 2
B_S = dH/dS = h / 2 + b

v_t = -i_u (dv + f) - dB_h - s dB_S        (= -q F^perp - grad B_h - s grad B_S)
h_t = -dF
S_t = -d(s F)
```

with `q = (dv + f) / h` and `s = S / h`. The two thermal terms add up to
the pressure force:
`dB_h + s dB_S = d(|u|^2 / 2) + (1 / h) d(s h^2 / 2) + s db`.

- **Energy**: the vorticity term does no work, and each density's flux
  cancels its gradient term after integration by parts.
- **Casimirs**: `integral h A(s)` and `integral (dv + f) G(s)` for any
  functions `A`, `G`. The discrete scheme targets mass (`A = 1`), total
  buoyancy (`A = s`), buoyancy variance (`A = s^2`) and total circulation
  (`G = 1`).
- **Vorticity**: `(dv + f)_t = -d(q F^perp) - ds ^ dB_S`. The last term is
  the baroclinic source. `q` is not materially conserved unless `s` is
  uniform, and then the model is rotating shallow water with `g = s`.
- **Walls** (`F . n = 0`): energy, mass and buoyancy are conserved. The
  circulation along a wall changes by `-loop integral of s dB_S`, which
  vanishes for uniform `s`.

## D. Discrete setting and notation

Two dimensions, DecLib++ structured grids. `S^k` is the space of straight
k-forms and `T^k` that of twisted k-forms; a straight k-form and a twisted
(2−k)-form share storage and are paired by `<., .>` (DecLib++'s
`TopologicalPairing`, a signed sum of products with no metric).

| Field | Space | `straight-on-primal` | `twisted-on-primal` |
|---|---|---|---|
| `v` (state) | `S^1` | primal edges | dual edges (they cross the primal edges) |
| `h`, `S`, moisture (state) | `T^2` | dual cells (half and quarter cells at walls) | primal cells |
| `v_wall` (state, walls only) | boundary of `S^1` | none | extended dual edges along the walls |
| `F` | `T^1` | dual edges | primal edges |
| `B_h`, `B_S`, `b` | `S^0` | primal vertices | dual vertices (cell centres), with wall values at the wall-edge midpoints |
| `eta = d v + f`, `R h` | `S^2` | primal cells | dual cells (half and quarter cells at walls) |
| `q` | `T^0` | dual vertices (primal cell centres), with boundary data at the wall-edge midpoints | primal vertices |

Operators (DecLib++ class in brackets):

| Symbol | Map | |
|---|---|---|
| `d` | `S^0 -> S^1 -> S^2` | `ExteriorDerivative` on the straight complex |
| `d~` | `T^1 -> T^2` | `ExteriorDerivative` on the twisted complex |
| `*` | `S^1 -> T^1` | diagonal `HodgeStar` |
| `Phi` | `S^1 x T^1 -> T^2` | `TriskPhi`, weights `phi_{c,e}` with `sum_c phi_{c,e} = 1` |
| `R` | `T^2 -> S^2` | `TriskR` |
| `W` | `T^1 -> S^1` | `TriskW`, with `d W = R d~` and `<W F, G> = -<W G, F>` |
| `Q(q)` | `T^1 -> S^1` | `TriskQ`, `Q(1) = W` |
| `|c|` | measures of the `T^2` cells | `trisk_cell_measures` |

Conventions used below:

- `a ⊙ b` is the edge-by-edge (or cell-by-cell) product. A diagonal edge
  ratio acts the same way on `T^1` and on `S^1`.
- Summation by parts: `<dB, G> = -<B, d~ G>` for `B` in `S^0`, `G` in
  `T^1`, on a periodic grid or with zero boundary flux.
- For a linear map `A : T^1 -> S^1`, "skew" means `<A F, G> = -<A G, F>`,
  and the skew part of `A` is the map of the bilinear form
  `(<A F, G> - <A G, F>) / 2`. The pairing of 1-forms in 2D changes sign
  when its arguments are swapped, so with DecLib++'s `pairing_adjoint()`
  (written `A^+`) the skew part is `(A + A^+) / 2`. The implementation
  fixes every such sign by the tests of L.1, as DecLib++'s own TRiSK code
  does.
- Formulas with indices are for a uniform grid with spacings `dx`, `dy`,
  edges oriented along `+x` and `+y`, and pairing signs left out. Mass
  points are `(i, j)`, edges `(i+1/2, j)` and `(i, j+1/2)`, vorticity
  points `(i+1/2, j+1/2)`. With `twisted-on-primal` the mass points are the
  primal cells; with `straight-on-primal` they are the primal vertices.
  Point values: `H = h / |c|`, `s = S / h`, `U = v_x / dx`, `V = v_y / dy`.

## E. The Hamiltonian

```
H(v, h, S) = sum_c (h_c / |c|) K_c(v)  +  1/2 sum_c h_c S_c / |c|  +  sum_c S_c b_c

K   = 1/2 Phi(v, *v)                   K_c = 1/2 sum_e phi_{c,e} (*v)_e v_e
h_e = sum_c phi_{c,e} h_c / |c|        (edge depth)

F   = dH/dv = h_e ⊙ *v                 (MassFlux(h, v))
B_h = dH/dh = (K + S / 2) / |c|
B_S = dH/dS = h / (2 |c|) + b
```

- `H` is a polynomial of degree 3 in the state: `polynomial_degree()`
  returns 3 for the curl form, so the energy-conserving integrator's
  quadrature is exact with `ceil(3 s / 2)` Gauss points (two for the
  average vector field method). The Lie–Poisson energy is rational.
- On a uniform grid, away from walls, with the combinatorial `Phi`:

  ```
  K_ij   = (U^2_{i-1/2,j} + U^2_{i+1/2,j} + V^2_{i,j-1/2} + V^2_{i,j+1/2}) / 4
  B_h,ij = K_ij + s_ij H_ij / 2
  B_S,ij = H_ij / 2 + b_ij
  F^x_{i+1/2,j} = (H_ij + H_{i+1,j}) / 2  U_{i+1/2,j}        (flux per unit length)
  F^y_{i,j+1/2} = (H_ij + H_{i,j+1}) / 2  V_{i,j+1/2}
  ```

- **In the graph** the energy is one `ScalarExpr` and `F`, `B_h`, `B_S` are
  its reverse sweep, so no gradient is written by hand. `K` is written as
  `0.5 * Phi(v, star(v))` with the two bilinear and linear nodes: the single
  `KineticEnergy` node gives the same values, but it declares no third
  derivative, and the second derivative of the tendency is then not
  available. Measured with the product form: first and second derivatives of
  the centred tendency exact on all four grids, at the same cost.
- `kinetic_energy` selects DecLib++'s `PhiOptions` (`combinatorial`,
  `metric`, `blended`, `hollingsworth` with `cross_weight`). Each gives its
  own `K` and the matching `F` (`KineticEnergy` and `MassFlux` take the same
  options), so `F = dH/dv` holds exactly for all of them and the rest of the
  plan does not change. `TriskPhi` refuses `hollingsworth` (its energy is a
  sum of mapped energies), so that option uses the `KineticEnergy` node and
  has first derivatives only (J, gap 5). `h_e` in the edge ratios below is
  always `MassFlux::edge_depth`.
- Wave speed for the time step: `max(|u| + sqrt(S / |c|))`, as now.
- Statistics: `kinetic_energy`, `potential_energy`, `min_h`, `max_h`, as
  now.

## F. The bracket: the semi-discrete equations

### F.1 The equations

For a gradient `(F, B_h, B_S)`:

```
h_t = -d~ (rho_h ⊙ F)
S_t = -d~ (rho_S ⊙ F)
v_t = -Q F  -  rho_h ⊙ d B_h  -  rho_S ⊙ d B_S
```

- `Q : T^1 -> S^1` is skew (F.2).
- `rho_h`, `rho_S` are edge ratios (F.3): `rho_h = r`, `rho_S = sigma r`,
  with `r` the ratio of the reconstructed to the centred edge depth and
  `sigma` the edge buoyancy.
- Every passive density `a` (moisture) is transported the same way,
  `a_t = -d~(rho_a ⊙ F)`, with no term in `v_t`.

As an operator, with `T_a G = d~(rho_a ⊙ G)` and its transpose in the
pairing `T_a^* B = -rho_a ⊙ dB`:

```
          | -Q     T_h^*   T_S^* |   | F   |
J(x) dH = | -T_h   0       0     |   | B_h |
          | -T_S   0       0     |   | B_S |
```

This is the Lie–Poisson bracket's pattern (`a_t = -T_a w`, `m_t` gets
`T_a^+ B_a`) with the flux in place of the velocity vector, so the frozen
weights, the per-variable schemes and the statistics follow the existing
bracket. Everything that depends on the state (`q`, the upwind sides, the
WENO weights) is built from the arguments `x` and `frozen` of
`expression(x, frozen, a)`, never from `a`, so the graph is linear and skew
in `a`.

### F.2 The vorticity term

**`trisk` (default).**

```
eta = d v + f            (f the Coriolis 2-form, integrated over the S^2 cells)
q   = eta / (R h)        (value by value)
Q F = Q(q) F,   (Q(q) F)_e = sum_e' W_{e,e'} (q^_e + q^_e') / 2  F_e'
```

- `q^_e` is the edge value of `q`: `centered` (the mean over the two ends
  of the twisted edge that crosses `e`), `apvm` (anticipated potential
  vorticity, scale-invariant time scale `c |e| / |u|`) or `weno` (order 3
  or 5 along the line of vorticity points, upwinded by the velocity across
  `e`). APVM and WENO read `v`, which the bracket takes from the frozen
  state.
- Skew for every `q^`, because the coefficient is symmetric in `(e, e')`
  and W is skew.
- `weights`: `metric` (default) or `combinatorial`, the R that W and Q are
  built on.
- `QScheme::Accurate` (`q^_e W_{e,e'}`) is not skew, so it is not a Poisson
  bracket and is not offered.

Uniform grid, interior:

```
zeta_{i+1/2,j+1/2} = (V_{i+1,j+1/2} - V_{i,j+1/2}) / dx - (U_{i+1/2,j+1} - U_{i+1/2,j}) / dy
q_{i+1/2,j+1/2}    = (zeta + f)_{i+1/2,j+1/2} / ((H_ij + H_{i+1,j} + H_{i,j+1} + H_{i+1,j+1}) / 4)
q^_{i+1/2,j}       = (q_{i+1/2,j-1/2} + q_{i+1/2,j+1/2}) / 2,   likewise q^_{i,j+1/2}

U_t at (i+1/2, j):  + 1/4 sum over e' in {(i,j-1/2), (i,j+1/2), (i+1,j-1/2), (i+1,j+1/2)}
                          of (q^_{i+1/2,j} + q^_e') / 2  F^y_e'
V_t at (i, j+1/2):  - 1/4 sum over e' in {(i-1/2,j), (i+1/2,j), (i-1/2,j+1), (i+1/2,j+1)}
                          of (q^_{i,j+1/2} + q^_e') / 2  F^x_e'
```

**`interior-product` (the Lie form).** With the transport velocity
`X = F / h_bar` (`DensityWeightedVelocity`, face density of order 2 or 4)
and `K_eta G = i_{G / h_bar} eta` with the reconstruction frozen at
`(X, eta)` (`InteriorProduct::approximate_jacobian_left`, any extrusion
scheme):

```
Q F = skew part of K_eta, applied to F  =  1/2 (K_eta F + (1 / h_bar) ⊙ K_eta^+ F)
```

- The first half is `i_X eta / 2`, the `i_X d` part of the Lie derivative
  of `v`. Taking the skew part is what the v1 plan's CF section describes;
  it is needed because `i_{G / h_bar} eta` paired with `G'` is not skew
  when `h_bar` varies.
- Energy is exact for every scheme (measured). PV compatibility is lost:
  for the centred scheme the defect of `d v_t - R h_t` at `q = 1` is
  3e-3 of its size on the periodic grid and 0.1 of its size next to
  `twisted-on-primal` walls, where `eta` lives on cut dual cells and
  DecLib++'s closure is first order.
- What it adds: the extrusion reconstructions (WENO variants, TENO,
  limiters) for the vorticity, and a path to 1D and 3D, where the TRiSK
  operators do not exist.

### F.3 The edge ratios of the densities

**`trisk` transport (default).** `rho_h = r`, `rho_S = sigma ⊙ r`.

Depth (`depth`): `centered` gives `r = 1`. `upwind`, `weno3`, `weno5` give
`r_e = h^_e / h_e` from `MassFluxRatio`: the depth reconstructed along the
line of mass cells across the edge, upwinded by the sign of the frozen
`F_e`, over the centred edge depth. `r = 1` on edges whose stencil
reaches a wall.

Buoyancy (`buoyancy`), with `s_c = S_c / h_c`:

| Value | `sigma_e` | Exact, besides energy, mass and total buoyancy |
|---|---|---|
| `ratio-of-means` (default) | `S_e / h_e`, with `S_e = sum_c phi_{c,e} S_c / |c|` | the thermal terms are a pressure force (below); lake at rest with uniform `s` and with uniform pressure |
| `mean-of-ratios` | `sum_c phi_{c,e} s_c` | buoyancy variance `sum S^2 / h`; lake at rest with uniform `s` |
| `upwind`, `weno3`, `weno5` | `S^_e / h_e`, with `S^_e` reconstructed along the line of mass cells, upwinded by `F_e` (below) | variance is dissipated |

- `ratio-of-means` is the scaled centred reconstruction of the Python
  code. With `r = 1` the buoyancy flux is `S_e ⊙ *v = MassFlux(S, v)`, and
  on an edge between cells 1 and 2 (flat bottom)

  ```
  (dB_h)_e - (dK)_e + sigma_e (dB_S)_e
      = (S_2 - S_1) / 2 + (S_1 + S_2) / (H_1 + H_2) (H_2 - H_1) / 2
      = (S_2 H_2 - S_1 H_1) / (H_1 + H_2)  =  d(S H / 2) / h_e
  ```

  (`S` here the density `s H`): the discrete form of `(1 / h) grad(s h^2 /
  2)`. A state at rest with uniform `S H` is therefore steady to round-off
  (measured 1.6e-15, against 1.4e-4 for `mean-of-ratios`).
- `mean-of-ratios`: `d/dt sum_c S_c^2 / h_c = sum_e (rho_h F)_e (s_1 -
  s_2) (s_1 + s_2 - 2 sigma_e) = 0`. Measured: relative tendency ≤ 6e-16,
  also with WENO depth, against 2e-4 for `ratio-of-means`. With upwind
  `sigma` the same sum is `-sum_e |rho_h F|_e (s_1 - s_2)^2 ≤ 0`: the
  variance is dissipated at exact energy, the buoyancy analogue of APVM.
- All choices give `sigma_e = s_0` when `S = s_0 h` cell by cell, so a
  uniform buoyancy stays uniform (`S_t = s_0 h_t`, measured ≤ 6e-17).
- **Upwinded buoyancy** replaces the product `rho_S` as a whole:
  `rho_S = S^_e / h_e = (S_e / h_e) ⊙ (S^_e / S_e)`, and the second factor is
  `MassFluxRatio` applied to `S` instead of `h`. No new DecLib++ operator is
  needed. Two conditions:
  - `S_e` must not vanish. It is the buoyancy of an edge, so that holds here;
    a moisture density can vanish, so passive densities keep the centred
    value or use `lie` transport (J, gap 4).
  - The WENO weights contain an absolute epsilon, so `S^_e / S_e` and
    `h^_e / h_e` differ slightly when `S = s_0 h`: a uniform buoyancy drifts
    by 5e-5 of its tendency. Passing `S / s_ref` with `s_ref = sum S / sum h`
    removes it (measured 1e-16). Both sums are conserved, so `s_ref` is one
    constant, set from the initial state.
- **Edge means from existing nodes.** `S_e` and `h_e` as 1-forms are the
  transposes of `Phi` with a constant: `mean(w)_e = sum_c phi_{c,e} w_c` is
  `transpose_right(Phi)(1, w)` times a constant sign on `T^1`, and
  `transpose_left(Phi)(1, w)` on `S^1`.
- Whether the centred choice of Eldred, Dubos and Kritsikis (2019) is one
  of these two was not checked against the paper.

**`lie` transport.** Each density `a` is transported by DecLib++'s
`LieDerivative` of the velocity `X = F / h_bar`, as in the Lie–Poisson
bracket:

```
J_a = L.vector_field_jacobian(a)        (w -> d~ i_w a, weights frozen at (X, a))
a_t = -J_a X                            (= -L_X a)
v_t gets  -(1 / h_bar) ⊙ P J_a^+ B_a    (DecLib++'s pairing adjoint; P zeroes wall edges)
```

As graph nodes, `J_a` and `J_a^+` are `frozen_apply` nodes, as in
`lie-poisson`. The tendency's derivatives are then those with frozen weights
(`derivative_quality` reports `approximate`), which serves Picard but not the
adjoint plan.

- Any extrusion scheme, `per_variable` schemes, face bounds, and
  `mixing_ratios` (the buoyancy as a limited ratio of the carrier `h`,
  with upwind-biased schemes), exactly as `lie-poisson` configures them.
- For twisted 2-forms `i_w a` is diagonal in `w`, so this is F.1 with
  `rho_a = a^_e / h_bar_e`, where `a^_e` is the scheme's face density. With
  the centred scheme of order 2 it is the TRiSK scheme with `r = 1` and
  `ratio-of-means` (measured: `q = 1` kept to 4e-15, as on the TRiSK
  path).
- Measured with upwind and WENO5: energy at round-off (≤ 7e-15), mass and
  buoyancy exact, `S = s_0 h` kept with a mixing ratio. PV compatibility
  is lost, as for every upwinded depth: the defect at `q = 1` is 0.02
  (WENO5) to 0.3 (upwind) of its size on periodic grids and larger next
  to walls, because unlike `MassFluxRatio` the Lie derivative does not
  fall back to centred values there.
- Not available with `straight-on-primal` walls (J, gap 3).

### F.4 Properties

For the semi-discrete system, on periodic grids and with the wall
treatments of section G. "Measured" refers to the prototype.

| Property | Holds when | Why |
|---|---|---|
| `J` skew, energy | always | `<Q F, F> = 0`; `<rho ⊙ dB, F> + <B, d~(rho ⊙ F)> = 0` with the same `rho` in both terms. Measured ≤ 4e-15 (TRiSK), ≤ 7e-15 (Lie); `<a, J b> + <b, J a>` for random arguments ≤ 1e-15 |
| mass, total buoyancy, passive densities | always | `sum_c d~(.) = 0` with no boundary flux |
| buoyancy variance | `mean-of-ratios`, any `r` | F.3 |
| reduction to shallow water | `S = s_0 h` | `sigma = s_0`, `S_t = s_0 h_t`, `v_t = -Q F - r ⊙ d(B_h + s_0 B_S)`: DecLib++'s scheme with `g = s_0` |
| PV compatibility (`q = 1` stays 1) | uniform `s`, `trisk` vorticity, `r = 1` | `d W = R d~` and `d d = 0`. Measured ≤ 2e-16 against 1e-2, walls included |
| total circulation | uniform `s`, or periodic | walls: section G; otherwise it changes by the discrete `-sum s dB_S` along each wall |
| lake at rest, uniform `s`, `h + b` uniform | `r = 1` | `dB_h + s_0 dB_S = s_0 d(h / |c| + b) = 0`. Measured 1.8e-15 |
| lake at rest, flat, uniform `S H` | `ratio-of-means`, `r = 1` | F.3 |
| steady geostrophic modes of the linear f-plane equations | `trisk` vorticity, uniform `s` | W (Thuburn et al. 2009) |

The vorticity equation of the default scheme is
`eta_t = -d(Q(q) F) - d(sigma ⊙ dB_S)`; the last term is the discrete
baroclinic source `ds ^ dB_S`, and it vanishes when `sigma` is uniform.

Not exact: the thermal Casimirs other than the three above; potential
enstrophy (the energy-conserving `Q` does not conserve it; APVM and WENO
dissipate it); the lake at rest with uniform depth over topography (M4c),
which is balanced to second order.

## G. Boundaries on the two grid mappings

Away from walls the two mappings give the same stencils (F.1 to F.3 with
the index convention of D). They differ in where a wall cuts the
staggered grid.

### G.1 Periodic

Nothing to add. Both mappings were run in the prototype and agree in
every property.

### G.2 `straight-on-primal`: walls through the mass points

Layout at a wall `x = 0` (primal vertices `(0, j)`):

- Mass cells at the wall are half dual cells of area `dx dy / 2` (quarter
  cells in corners). `H_0j = h_0j / (dx dy / 2)`.
- Every primal edge carries a prognostic `v`, including the edges along
  the wall (`V_{0,j+1/2}`, the tangential velocity).
- **No flux is natural.** The wall pieces of the boundary of the half
  cells carry zero flux (DecLib++'s default natural data of `F`); nothing
  is imposed on `v`.

Operators at the wall:

```
edge depth:   normal edge (1/2, j):  (H_0j + H_1j) / 2        wall edge (0, j+1/2):  (H_0j + H_{0,j+1}) / 2
star:         wall edge: (dx / 2) / dy   (half dual edge)
K_0j        = U^2_{1/2,j} / 2 + (V^2_{0,j-1/2} + V^2_{0,j+1/2}) / 4
H_0j,t      = -F^x_{1/2,j} / (dx / 2) - (F^y_{0,j+1/2} - F^y_{0,j-1/2}) / dy
(R h) at the primal cell (1/2, j+1/2):  dx dy (H_0j + H_{0,j+1} + H_1j + H_{1,j+1}) / 4
```

- W on the half cells follows Thuburn's rule with the corners outside the
  domain counted with weight zero (DecLib++, verified by a probe): a
  normal edge `(1/2, j)` couples only to the two tangential edges of the
  full cell `(1, j)`, with weights 1/4, and not to the wall edges; a wall
  edge `(0, j+1/2)` couples to the next wall edges on either side with
  weight 1/2, `(W F)_{0,j+1/2} = ±(F_{0,j+3/2} - F_{0,j-1/2}) / 2`, and to
  the normal edges of the two half cells.
- **`Q` wall rule** (`QWallRule`). Pairs of one wall edge and one interior
  edge use the edge value of the interior edge. Pairs of two wall edges
  use `boundary-data` (the boundary values of `q` at the wall-edge
  midpoints, set from the initial state and held; in the graph
  `with_boundary_values(q, q_wall)` with `q_wall` a parameter), `loop-mean` (the mean of
  `q^` over the wall loop) or `plain` (no rule). With the first two and
  uniform `s` the total circulation is exact (measured 7e-18); `plain`
  lets it drift.
- **Thermal terms** need nothing new: `dB_h` and `dB_S` along a wall edge
  are differences of the wall vertices' values, `sigma` on a wall edge
  comes from the two half cells beside it, and `r = 1` next to walls.
  The circulation of a wall loop changes by `-sum over the wall edges of
  sigma_e (dB_S)_e`, the discrete baroclinic source.
- **Not available:** `lie` transport (the densities live on cut dual
  cells; `vector_field_jacobian` and mixing ratios throw). The
  `interior-product` vorticity term works (`eta` is on whole primal
  cells).
- **Known accuracy problem** (DecLib++ pull request 123 and its `TODO.md`):
  next to these walls the scheme is O(1) inconsistent for a depth gradient
  normal to the wall, `|v_t| = f U / 4` in a geostrophic channel flow,
  because the half cell's mean depth sits a quarter cell inside the wall
  while `B_h` is used at the wall vertex. The thermal term
  `B_S = h / (2|c|) + b` inherits it. This plan measures it (L.2) and does not fix it; a fix
  belongs in DecLib++.
  **Fixed on 2026-12-24** (DecLib++ pull request 222). There were two errors: the half cells now hold the values at
  the wall instead of means, and `P^+ Q P` (`TriskHalfCellFlux`) replaces `Q`, which gave the first edges normal to the
  wall half of the Coriolis term. Steady flows along walls are second order, and energy, mass and wall
  circulation stay exact. The price is a uniform `q` in the four cells beside a wall where the flow
  converges, and a Kelvin wave keeps order 1.4 to 1.5 in `v` (`TODO.md`, S21).

### G.3 `twisted-on-primal`: walls through the normal velocity points

Layout at a wall `x = 0` (primal edges at `i = 1/2`, first cells `i = 1`):

- Mass cells are whole primal cells.
- **No flux is essential.** The half dual edges that cross the wall,
  `(1/2, j)` from the wall-edge midpoint to the centre of cell `(1, j)`,
  hold `v = 0`. With the diagonal star the wall flux is then zero. In
  GEMINA-DEC this is a constraint in the sense of `Hamiltonian::constrain`:
  those entries of the state, of `F` and of `v_t` are zero.
- **Wall circulation.** The tangential circulation along the wall lives
  on the extended dual edges `(1/2, j+1/2)` between wall-edge midpoints
  (DecLib++: the natural data of `v`). It is the prognostic variable
  `v_wall` and enters the vorticity of the half and quarter dual cells:

  ```
  eta at the wall vertex (1/2, j+1/2):  v_{1,j+1/2} - v_wall_{j+1/2} + f |half cell|
  (R h) there:                          (h_1j + h_{1,j+1}) / 4
  q = ((V_{1,j+1/2} - V_wall_{j+1/2}) / (dx / 2) + f) / ((H_1j + H_{1,j+1}) / 2)
  ```

- W keeps its interior weights; the columns of the wall fluxes are
  dropped; its rows on the wall-crossing edges read the two tangential
  fluxes of the one cell beside them, `(W F)_{1/2,j} = ±(F^y_{1,j-1/2} +
  F^y_{1,j+1/2}) dx / 4` (verified by a probe).
- **Wall values.** `B_h` and `B_S` are straight 0-forms on the dual
  vertices; their natural data are values `B_h,w`, `B_S,w` at the
  wall-edge midpoints.
  - `B_S,w = h_c / (2 |c|) + b(x_w)`: the depth of the cell beside the
    wall and the topography at the midpoint (N.4). On a flat bottom
    `(dB_S)_e = 0` on the wall-crossing edges.
  - `B_h,w` is the multiplier of the constraint: it is the value for which
    `v_t = 0` on the wall-crossing edge,

    ```
    0 = (Q F)_e + (dB_h)_e + sigma_e (dB_S)_e        on wall-crossing edges e
    ```

    which is `TriskWallClosure::set_wall_bernoulli` called with the
    residual `Q F + sigma ⊙ dB_S` (local, explicit). In the graph this is
    `wall_bernoulli_node()` applied to `(Q F + sigma ⊙ dB_S, B_h)`, and
    `B_S,w` on a flat bottom is the same node applied to `(0, B_S)`.
- **The wall equation.**

  ```
  v_wall,t = -d_b B_h,w  -  sigma_b ⊙ d_b B_S,w
  ```

  with `d_b` the boundary exterior derivative along the wall and
  `sigma_b` the mean of `s_c = S_c / h_c` over the two wall cells at its
  ends. The first term is `TriskWallClosure::wall_circulation_tendency`; the
  second is new. It is the discrete `-s dB_S` along the wall: substituting `B_h,w` gives
  `-d_b(B_h,c + (Q F)_e) - sigma_b ⊙ d_b B_S,c` up to a term
  `mean(B_S,c - B_S,w) d_b sigma`, which is second order for any wall
  value `B_S,w` consistent with the cell value.
- **Orientation.** DecLib++ stores a boundary form with the orientation of
  the wall: the boundary values of the 0-form 1 are -1 on two sides of a
  box. `d_b` accounts for it, an average does not. The mean in `sigma_b`
  therefore multiplies by the boundary values of 1 first (set through a
  function, not with `fill(1)`). Without it `sigma_b` is wrong at the box
  corners and the circulation defect is 0.3 instead of round-off. The tests
  of L.1 catch this.
- **Properties.** The wall variable does not enter the energy, so energy
  conservation is that of `P J P` and holds for every option. With uniform
  `s` the two wall terms combine to `-d_b(B_h,w + s_0 B_S,w)`, the shallow
  water closure for `B_h + s_0 B_S`, whatever `B_S,w` is: total
  circulation and PV compatibility on the half and quarter cells are exact
  (measured 2e-16 and 2e-16 against 1e-2). With variable `s` the
  circulation of each wall loop changes by `-sum sigma_b ⊙ d_b B_S,w`.
- `wall_circulation: hold` keeps `v_wall = 0` instead (the masking that
  MPAS-type codes use): energy still exact, PV compatibility lost next to
  walls, no extra variable.
- **`lie` transport works here**: the densities are on whole cells, the
  wall edges are projected out (`P` in F.3) and `B_h,w` is then computed
  from the vorticity term alone. The `interior-product` vorticity term
  works with the first-order cut-cell closure of `eta` noted in F.2.
- Needs the diagonal Hodge star (`TriskWallClosure` throws otherwise).

### G.4 Side by side

| | `straight-on-primal` | `twisted-on-primal` |
|---|---|---|
| Wall passes through | mass points and tangential velocities | normal velocities and vorticity points |
| No flux | natural (zero boundary flux) | essential (`v = 0` on wall-crossing edges) |
| Wall tangential velocity | ordinary entries of `v` | extra variable `v_wall` |
| State | `(v, h, S)` | `(v, v_wall, h, S)` |
| Extra data | boundary `q` (wall rule) | wall values `B_h,w`, `B_S,w` |
| Circulation with uniform `s` | exact with `boundary-data` or `loop-mean` | exact with `wall_circulation: advance` |
| `lie` transport at walls | not available | available |
| Accuracy at walls | O(1) defect for depth gradients normal to the wall (DecLib++ PR 123) | second order away from walls; first order closure only for the `interior-product` vorticity |
| Same cells as `lie-poisson` (`h`, `S` on primal cells) | no | yes |

### G.5 Open boundaries

DecLib++ now has them for the TRiSK operators on both mappings, with exact
balance laws for mass, energy and circulation and Flather-type radiation
conditions:

- `straight-on-primal`: the boundary flux is the natural data of `F`
  (`radiation_flux_node`), and `open_pv_node` gives the PV of the flux
  through the open edges; `TriskQOptions::open` marks the faces.
- `twisted-on-primal`: `TriskWallClosure` takes open faces;
  `radiation_bernoulli_node` gives the Bernoulli value of the open edges and
  `circulation_tendency_node` includes their PV flux.

The curl form got them in step 5, not in the first version. The thermal
part is not covered by DecLib++'s formulas: a radiation condition needs the
buoyancy of the inflow (`sigma` at the face from `inflow` data, from the cell
inside for outflow) and the local wave speed `sqrt(s h)` instead of
`sqrt(g h)` with constants. The conditions, checked in a 1D prototype on both mappings, are these. The bracket stays
closed. With the outward flux `F_b` through a piece `b` of an open face and the head `B* = K + s (h + b)`,

    h_t -= F_b,   a_t -= sigma_a F_b,   dH/dt = -sum_b F_b (B_h + sum_a sigma_a B_a)_b,
    B* - B*_T = (c + u_T) (u - u_T),    c = sqrt(s h_T),

with `sigma_a` from inside where the flow leaves and from outside where it enters.

- `inflow`: `T` is the exterior state at the face. Where the flow leaves, `T` has the buoyancy and the tangential kinetic energy
  of the cell inside at the pressure of the exterior state, `s h* = h_T sqrt(s_T s)`.
- `transmissive`: `T` is the state half a cell inside, so that `u_t + (c + u) d_n u = 0`.
- `twisted-on-primal`: `v` on the edges that cross the face is computed and `B*` is a wall value, `straight-on-primal`: `F_b` is
  the natural data of `F`, computed from `B*`.

## H. Configuration and statistics

```yaml
mesh:
  dim: 2
  cells: [64, 64]
  lengths: [5.0e6, 5.0e6]
  periodic: [true, false]
  grid_mapping: twisted-on-primal        # or straight-on-primal
  boundaries: {default: slip-wall}

model:
  poisson_brackets:
    - type: curl-form
      coriolis: 6.147e-5                 # a number or a scalar profile, as lie-poisson
      vorticity:
        scheme: trisk                    # trisk | interior-product
        weights: metric                  # metric | combinatorial (R, W, Q)
        edge: centered                   # centered | apvm | weno
        apvm_c: 0.5
        weno_order: 5
        wall_rule: boundary-data         # straight-on-primal walls: boundary-data | loop-mean | plain
        wall_circulation: advance        # twisted-on-primal walls: advance | hold
        reconstruction: weno5            # interior-product only: a transport scheme block
      transport:
        scheme: trisk                    # trisk | lie
        depth: centered                  # trisk: centered | upwind | weno3 | weno5
        buoyancy: ratio-of-means         # trisk: ratio-of-means | mean-of-ratios | upwind | weno3 | weno5
        reconstruction: weno5            # lie only: as lie-poisson's `transport`
        density_order: 2                 # lie and interior-product: face density of F / h_bar
      per_variable: {}                   # lie only, as lie-poisson
      mixing_ratios: {}                  # lie only, as lie-poisson
  hamiltonian:
    type: thermal-shallow-water          # or moist-thermal-shallow-water
    topography: 0
    kinetic_energy: {scheme: combinatorial}   # metric | blended (blend) | hollingsworth (cross_weight)
```

- Every block is checked with `Config::expect_keys`; combinations that
  DecLib++ cannot build fail at construction with the key's path: `lie`
  transport with `straight-on-primal` walls, `hollingsworth` with a non-diagonal
  star, `transmissive` or `inflow` boundaries, a mesh that is not 2D.
- Statistics of the bracket: `mass_h`, `mass_S` (and the passive
  densities), `total_vorticity` (`sum eta`), `potential_enstrophy`
  (`1/2 sum q^2 R h`), `buoyancy_variance` (`sum S^2 / h`),
  `wall_circulation_<loop>` and `baroclinic_wall_source_<loop>` with
  walls, `max_q_defect` (max of `|q - 1|`, for the compatibility tests).
- Output fields: `v`, `h`, `S`, and diagnostics `q` and relative vorticity
  (`TODO.md` already asks for a vorticity field for the Galewsky jet).

## I. Implementation in GEMINA-DEC

Everything is an expression graph. There is no `prepare`, no `apply`, no
hand-written node and no loop over grid values.

### I.1 The bracket

`CurlFormBracket` (`include/gemina/brackets/curl_form.hpp`,
`src/brackets/curl_form.cpp`), registered as `curl-form` in
`src/system/components.cpp`.

- `variables()`: `v`, a straight scalar 1-form, `Role::Momentum`,
  `dH_name: F`; with `twisted-on-primal` walls and
  `wall_circulation: advance` also `v_wall` on the boundary, without a
  gradient name.
- `bind(vars)`: finds the indices, creates the operators and constants (`d`,
  `d~`, `R`, the nodes, the sign and one forms of F.3, the Coriolis 2-form,
  the wall closure, the projection).
- `initialized(x)`: `q_wall` for `straight-on-primal` and `s_ref`, the two
  values taken from the initial state. They are parameters of the graph.
- `expression(x, frozen, a)`: below.
- `statistics`: section H, as `ScalarNodes`.
- `state_independent()` false; no `partition()`; `boundary_expression()`
  only with open faces (step 5).

`expression` for the default scheme, as it runs in the prototype (`g` is
`frozen`, `a` the argument; walls in comments):

```cpp
const Expr &v = x[iv], &h = x[ih], &S = x[iS];
const Expr F = P ? (*P)(a[iv]) : a[iv];            // P: no flux through twisted-on-primal walls
const Expr Fg = P ? (*P)(g[iv]) : g[iv];

// potential vorticity and its flux
const Expr vb  = closure ? with_boundary_values(v, x[iw]) : v;       // v_wall
const Expr eta = (*d1)(vb) + f;                                      // f: a parameter form
Expr q = (*S2_to_T0)(valuewise::divide(eta, (*R)(h)));
if (q_wall) q = with_boundary_values(q, Expr::parameter(q_wall));    // straight-on-primal walls
const Expr QF = (*Q)({q, F, v});                                     // TriskQ::node

// edge buoyancy, on T^1 and on S^1 (mean_T, mean_S: F.3, from the transposes of Phi; ic = 1 / |c|)
const Expr sT = divide(mean_T(multiply(S, ic)), mean_T(multiply(h, ic)));  // ratio-of-means
const Expr sS = divide(mean_S(multiply(S, ic)), mean_S(multiply(h, ic)));

// densities; ratio_flux and ratio_grad are the two parts of MassFluxRatio::node
xdot[ih] = -(*dt)((*ratio_flux)({h, Fg, F}));
xdot[iS] = -(*dt)((*ratio_flux)({h, Fg, multiply(sT, F)}));

// velocity
Expr Bh = a[ih], BS = a[iS];
if (closure) BS = (*wall_bernoulli)({zero, BS});
const Expr thermal = (*ratio_grad)({h, Fg, multiply(sS, (*d0)(BS))});
if (closure) Bh = (*wall_bernoulli)({QF + thermal, Bh});
xdot[iv] = -(QF + (*ratio_grad)({h, Fg, (*d0)(Bh)}) + thermal);
if (closure) xdot[iw] = -((*db)(natural_values(Bh)) + multiply(s_b, (*db)(natural_values(BS))));
```

- Upwinded buoyancy replaces `h` by `S / s_ref` in the two ratio nodes of
  the `S` terms (F.3). `mean-of-ratios` changes `sT` and `sS` only. With
  centred depth the ratio nodes are left out, not evaluated with `r = 1`.
- `lie` transport replaces the density and gradient terms by `frozen_apply`
  nodes, with `w = 1 / h_bar` from `DensityWeightedVelocity(1, h)`.
- `natural_values` is the DecLib++ node of J, gap 1, and `s_b` uses the
  boundary mean of gap 2.
- Common subexpressions are shared by the graph, so `q`, the edge depths and
  the ratios are computed once per evaluation.

### I.2 Shared transport

The per-quantity part of `lie-poisson` (scheme parsing, `per_variable`,
`mixing_ratios`, the frozen copies, the `frozen_apply` nodes of `T_a` and its
adjoint) moves into a helper that both brackets use, parameterized by the
space of the vector field (vector 0-forms for `lie-poisson`, fluxes for
`curl-form`). This is the `AdvectedQuantitiesBracket` of the v1 plan, as a
helper instead of a base class. It is needed by step 3 only.

### I.3 The Hamiltonian

`ThermalShallowWaterHamiltonian` takes its kinetic energy from the momentum
variable that the bracket declared: `kinetic_density(x)` returns
`|m|^2 / (2h)` per cell for `m`, as now, and `h K(v) / |c|` for `v` (N.6). The
rest of `expression(x)`, the potential energy and the statistics are shared.
Also depending on it:

- `required_variables()`: `v` or `m`, with `h` and `S`. The system asks for
  it before `bind`, when the brackets' variables are known but the
  Hamiltonian has not seen them, so it gains the `VariableSet` as an argument
  (a one-line change in the other functionals).
- `discretize`: the initial `v` is the de Rham map of the velocity as a
  1-form, `from_vector_field(u, FieldKind::OneForm)`; the wall-crossing
  entries are zero, and `v_wall` is the de Rham map on the wall edges.
- `polynomial_degree()`: 3 for `v`.
- `max_wavespeed`: `|u|` per cell from `K`.
- `constrain` and `constraint_expression` (`twisted-on-primal` walls): the
  projection of the wall-crossing entries of `v`, `v_t` and `F`.
- The check that `m` and `h` share their cells, which asks for
  `twisted-on-primal`, stays for `m` only.

### I.4 Framework changes

- `StateVariable` gains a flag for a variable on the boundary, and
  `VariableSet::space` returns the boundary space of the given type for it.
  `MultiFormSpace`, its dual, `pair()` and checkpoints already accept such
  spaces (checked). `TopologicalPairing` refuses them, so
  `MetriplecticSystem` pairs a boundary variable with
  `BoundaryTopologicalPairing`.
- The gradient component of `v_wall` is identically zero: the energy does
  not depend on it, and the graph has an empty entry there.
- Error norms and the report skip boundary variables; `fields.h5` stores
  them like any other form.
- Nothing changes in the integrators.

### I.5 Forcings, moisture, documentation

- The moist model is the thermal one plus three passive densities, already
  transported since step 1. Its phase changes are the metric bracket
  `phase-change` of section Q, for both models.
- No DEC kernels in GEMINA-DEC (`AGENTS.md`): what DecLib++ lacks is
  recorded in `TODO.md` and asked of DecLib++ (section J).
- Documentation with each step: a theory page for the curl form
  (`docs/theory/discrete-brackets.md` and `continuous-models.md`), the
  user guide's model page (keys, defaults, measured rates), example
  configs under `configs/shallow-water/`.

## J. DecLib++: what is there, and the gaps

Checked by building and running against main `791dca8`.

**There, nothing to do:** R, W, Q, Phi, the kinetic energies, the mass flux,
the depth ratio, the wall closure, all as graph nodes with exact first
derivatives; the centred thermal terms and upwinded buoyancy as compositions
of them (F.3); `lie` transport and its adjoint on periodic grids and at
`twisted-on-primal` walls; `i_X eta` with its frozen map and adjoint; states
with a boundary component; the tangent, the adjoint and, for the centred
scheme, the second derivative of the whole tendency; open boundaries (G.5).

**Gaps.**

| # | Need | Status | Consequence |
|---|---|---|---|
| 1 | The natural boundary data of a form as a boundary form in a graph, the inverse of `with_boundary_values` (`natural_values` in I.1) | `boundary_values(x)`, DecLib++ pull request 206 | used by step 2. The transpose must write the faces only: `set_boundary_values` also fills the cells beyond two walls, and a transpose that used it was wrong by up to 3e-2 in the prototype |
| 2 | A mean along the boundary, 0-forms to 1-forms, with the orientation taken out (`sigma_b`, G.3) | `BoundaryMean`, DecLib++ pull request 206 | used by step 2 |
| 3 | `lie` transport with `straight-on-primal` walls | throws: forms on cut dual cells have no `vector_field_jacobian`, no mixing ratio, no `advected_density` | the option is refused there |
| 4 | Upwinded transport on the TRiSK path for densities that can vanish (moisture) | `MassFluxRatio` divides by the density's own edge value; a ratio of a second density to `h_e` is missing | passive densities are centred, or use `lie`. Small to add when it is wanted |
| 5 | Third derivative of the `KineticEnergy` node | the node declares none, although a quadratic form's is zero | avoided by writing `K` with `Phi` (section E); matters for `hollingsworth` only |
| 6 | WENO epsilon of `MassFluxRatio` and `TriskQ` is absolute | the bracket scales `h`, `S` and `q` by their initial means | none for this plan |
| 7 | Consistency at `straight-on-primal` walls | O(1) defect for normal depth gradients (in DecLib++'s `TODO.md`) | measured in L.2; not fixed here |
| 8 | WENO edge values of `q` and of the depth | their own Jiang–Shu WENO3/5 in index space, not the extrusion framework (no TENO, limiters, positivity) | the `lie` and `interior-product` options are the way to those |
| 8b | WENO edge values of `q` jump where the cross-flow changes sign | `QWenoUpwind::Smooth`, DecLib++ pull request 208 | used by step 3 |
| 9 | Stability of the Hollingsworth kinetic energy on stretched grids and next to walls | not measured | offered as an option, default stays `combinatorial` |
| 10 | 1D and 3D | the TRiSK operators are 2D only | later curl-form models in 1D or 3D use the `lie` and `interior-product` forms |
| 11 | Steps that are not compiled yet | listed in K.1 | the results are the same; the stencil DSL's step 8 covers them |

Not needed: the potential-enstrophy and doubly conserving `Q` (listed in
DecLib++'s `TODO.md`).

## K. Compiled kernels, time integration, and the other plans

### K.1 The stencil DSL

The bracket is written with library nodes, so it needs no `StencilOperator`
and does not wait for the DSL's step 7. Right-hand side at 128 × 128 on one
thread, in milliseconds:

| Scheme | periodic (both mappings) | `straight-on-primal` walls | `twisted-on-primal` walls |
|---|---|---|---|
| centred, `ratio-of-means` | 8.1 → 1.5 | 8.4 → 2.5 | 9.9 → 3.8 |
| centred, `mean-of-ratios` | 6.7 → 1.1 | 7.0 → 2.1 | 8.7 → 3.4 |
| WENO5 depth, buoyancy and `q` | 38 → 4.6 | 37 → 7.4 | 39 → 12 |
| upwind depth and buoyancy, APVM | 14 → 2.8 | 15 → 5.2 | 17 → 7.4 |
| `lie` WENO5 | 85 → 12 | not available | 90 → 85 |

(node by node → compiled; the results agree to 6e-16.) `explain()` lists
these steps as still evaluated node by node. They are cases for the DSL's
audit (its step 8), which names the curl form:

- on every grid: the pairing signs of the dual-hosted or primal-hosted
  densities, and the transposes of `Phi` with a constant factor (the edge
  means of F.3);
- at `twisted-on-primal` walls: `with_boundary_values` with an argument as
  data, `wall_bernoulli_node`, the boundary derivative and the value-wise
  maps on the boundary space (and the two nodes of gaps 1 and 2 once they
  exist), `TriskQ` with WENO edge values, and the frozen extrusions of the
  `lie` option, which is why that case gains nothing.

The first group costs little. If the audit lands first, the curl form is
compiled from the start; if not, nothing in GEMINA-DEC changes when it does.
Test L.1 records the list, so that it can only get shorter.

### K.2 Integrators (existing)

- Explicit Runge–Kutta (SSPRK and Kinnmark–Gray) work as they
  are; the state is one vector, `v_wall` included.
- `energy-conserving`: `H` is cubic, so `quadrature_points: auto` is exact
  (two points for one stage) and energy is conserved to the solver
  tolerance, not to a quadrature error as for the Lie–Poisson form. The
  bracket is frozen at the averaged state and gradient as for every
  bracket. `v_wall` has a zero gradient component and is advanced by the
  same stage equations.
- The diagonally implicit methods work through `LinearizableSystem`: exact
  Jacobian for the TRiSK options, `jacobian: picard` for `lie`. The state's
  components differ by many orders of magnitude in SI units, as for
  `lie-poisson`, whose implicit runs need `picard`; whether the exact
  Jacobian products (no differencing) remove that need is measured in step 4.
- `split` with forcings (moist physics) as now.
- `energy-conserving` with `solver: sweeps` (bounds inside the step) is refused for this model
  today; section R extends it.
- The staggered integrators do not apply: `v_t` reads `F`, its own
  gradient, through `Q`, so there is no partition.

### K.3 Adjoints (GEMINA-DEC PR 33)

DecLib++'s differentiability plan is finished, and the prototype's tendency
already has what PR 33 asks of a component:

- `derivative_quality(1)` is `exact` for the centred scheme, `piecewise` for
  upwind, WENO and APVM (exact away from the switches), `approximate` for
  `lie`. Taylor tests of the tangent pass, and `check_adjoint` is at
  round-off (≤ 4e-17) on all four grids, `v_wall` included.
- `derivative_quality(2)` is `exact` for the centred scheme, so
  Hessian-vector products are available for it.
- `q_wall` and `s_ref` are parameters taken from the initial state. A
  gradient with respect to the initial condition has to include them, or
  use `wall_rule: loop-mean` and centred buoyancy.

### K.4 Data-driven components (GEMINA-DEC PR 39, DecLib++ PR 109)

- A learned energy density `e(h, S)` added through the `sum` Hamiltonian
  changes `B_h` and `B_S` cell by cell and nothing in the bracket: energy
  conservation holds for every parameter value.
- The curl form adds closures that keep the structure for any learned
  value: the edge PV `q^_e` (energy exact for every `q^`; PV compatibility
  if constants are reproduced), the edge ratios `r` and `sigma` (energy,
  mass and buoyancy exact for every value), and the kinetic energy terms
  of `PhiScheme::Custom`. These are candidates for PR 39's learned
  coefficients; they are not planned here.
- A learned forcing of the velocity must return a straight 1-form; PR 39's
  forcings act on cell-centred fields, so the curl form needs the de Rham
  map of a covector field (note for that plan).

### K.5 Optimization (GEMINA-DEC PR 41)

Nothing new is needed. Controls that the curl form offers: the initial
`v` (directly or through a stream function), `h`, `S`; the scalars `f`,
`apvm_c`, `blend`, `cross_weight`; the topography field. `v_wall` is part
of the initial state and must be consistent with `v` (set by the de Rham
map of the same velocity).

### K.6 Model consolidation (GEMINA-DEC PR 42, finished)

Merged and complete. What it gives the curl form: DecLib++ `main` in CI,
graph-only components, `LinearizableSystem` with the diagonally implicit
integrators, and HDF5 statistics.

## L. Tests and verification

### L.1 Unit tests (C++, 1, 2 and 4 ranks; both mappings; periodic, channel and box)

Exact identities, to round-off, at a random smooth state and at a state
evolved from a geostrophic adjustment:

- `<a, J b> = -<b, J a>` for random gradients, for every option, through
  the frozen graph (`tests/bracket_graph.hpp`); the energy tendency
  `<dH, J dH> = 0`.
- `sum h_t = sum S_t = 0`, and for passive densities.
- `mean-of-ratios`: `d/dt sum S^2 / h = 0`, for every depth
  reconstruction; upwind `sigma`: it is ≤ 0.
- Uniform `s`: `S_t = s_0 h_t` (also for WENO buoyancy, through `s_ref`);
  the tendencies equal those of DecLib++'s
  shallow water example with `g = s_0`; `d v_t = R h_t` at `q = 1`
  (centred depth); the total circulation tendency is zero for each wall
  treatment (and not for `plain`).
- Variable `s` with walls: the circulation tendency of each wall loop
  equals the recorded baroclinic wall source.
- Lakes at rest: M4a exact for both centred `sigma`; uniform `S H` exact
  for `ratio-of-means`.
- `lie` transport with the centred scheme equals `trisk` transport with
  `ratio-of-means`; the graph's `F` equals `MassFlux(h, v)` for every kinetic
  energy; `polynomial_degree() = 3` checked by the exactness of the
  two-point average of the gradient.
- `twisted-on-primal`: `v_t = 0` on the wall-crossing edges; `hold`
  breaks PV compatibility and keeps energy.
- Derivatives: `derivative_quality(1)` and `(2)` have the values of K.3;
  `check_adjoint` of the whole tendency at round-off, `v_wall` included;
  Taylor tests of the tangent.
- Kernels: compiled and node-by-node tendencies agree to round-off, and the
  steps that `explain()` lists as node by node are at most those of K.1.
- An implicit step (`sdirk2`) of the periodic scheme converges with the
  exact Jacobian and with `picard`.
- Configuration errors of section H name their keys.

### L.2 Studies (verification suite, on CI)

Each existing shallow water study gets a curl-form variant, as sweeps over
`grid_mapping`, `vorticity.edge`, `transport` and `kinetic_energy`:

| Study | Purpose | Expectation |
|---|---|---|
| M1a, M1c steady jets, periodic | order | second order, both mappings |
| M1b channel jet with walls | wall accuracy | measured for both mappings; this is where gap 7 and the `lie-poisson` first-order wall result (`TODO.md`) are compared |
| M4a to c lakes at rest | balance | a exact; b exact with `ratio-of-means`; c second order |
| M5 geostrophic adjustment | linear waves against the exact solution | second order; steady geostrophic state kept |
| double vortex, thermal and moist | conservation over a day, `lie-poisson` against `curl-form` | energy to time error with RK, to solver tolerance with `energy-conserving`; fields agree to the scheme's order |
| Galewsky jet | PV dynamics: `centered`, `apvm`, `weno` | potential enstrophy decreasing with APVM and WENO at exact energy |
| uniform-buoyancy `q = 1` run, centred | compatibility in a run | `max_q_defect` at round-off, with walls on both mappings |
| coastal Kelvin wave in a channel; steady geostrophic basin | the two wall closures against references (left open by DecLib++'s example) | measured |
| buoyancy front (steepening) | `sigma` and `r` options | variance and total variation of `s` for each option at exact energy |

Each study gets a row in `docs/verification/generated/summary.yaml`.

### L.3 Exit gates

- All L.1 identities at round-off on 1, 2 and 4 ranks.
- Second-order convergence on the periodic problems for the default
  scheme on both mappings.
- The energy-conserving integrator keeps the energy of the double vortex
  to the solver tolerance with `quadrature_points: auto`.
- The wall studies run on both mappings with their measured rates stated
  in the user guide, whatever they are, and known defects in `TODO.md`.

## M. Order of work

Each step is a pull request with tests, documentation and a `TODO.md`
update; long runs go to CI.

1. **Periodic scheme.** Done (2026-12-22); needed nothing from DecLib++.
   - `curl_form.{hpp,cpp}` with `expression()` for TRiSK vorticity, centred
     edge `q`, centred depth, both centred buoyancy edge values; registration;
     every other value of the keys of section H is refused with a
     `ConfigError` until its step lands.
   - `ThermalShallowWaterHamiltonian` with the kinetic energy of `v` (I.3):
     `expression`, `discretize`, `polynomial_degree`, `max_wavespeed`,
     `required_variables`.
   - Statistics and the `q` and vorticity output fields (section H, without
     the wall entries).
   - `tests/test_curl_form.cpp`: L.1 on periodic grids, both mappings, 1, 2
     and 4 ranks. The prototype's checks carry over almost line by line.
   - `configs/shallow-water/`: the double vortex, M1a and M5 with
     `curl-form`; the theory page and the user guide section.
2. **Walls.** Done (2026-12-22), after DecLib++ pull request 206 with gaps 1
   and 2:
   - `straight-on-primal`: wall rules, `q_wall` from the initial state;
   - `twisted-on-primal`: the constraint, `v_wall` (the boundary variable of
     I.4), wall Bernoulli values, the thermal wall term, `hold`;
   - L.1 with walls; M1b, the Kelvin wave and the basin; the wall
     statistics.
3. **Edge values and the Lie options.** Done (2026-12-22), after DecLib++ pull
   request 208 with the smooth upwinding of the WENO edge values. APVM and WENO edge PV; upwind and
   WENO depth and buoyancy (`s_ref`); the shared transport helper (I.2);
   `lie` transport with `per_variable` and `mixing_ratios`; the
   `interior-product` vorticity term. The Galewsky and front studies.
4. **Kinetic energies, moisture, report.** Done (2026-12-23). `kinetic_energy` options; the
   moist studies (after step 6); energy-conserving and implicit
   runs; the verification studies and the comparison pages (`lie-poisson`
   against `curl-form`, the two mappings, the options).
5. **Open boundaries** (G.5): the thermal radiation and inflow conditions
   written out and checked in a prototype, then `transmissive` and `inflow`
   on both mappings. Done (2026-12-23).

6. **Entropy and phase change, both models** (Q.2 to Q.6). Done (2026-12-22). The
   `moist-shallow-water` entropy and the latent energy; `phase-change` with both
   reactions; `saturation-adjustment` as a split method; `rain-formation`;
   `transport.buoyancy: entropy-conserving` for `curl-form` and the matching
   ratio for `lie-poisson`; the three framework changes of Q.7.
   `three-way-physics` is removed here, with its configs, sweeps and report
   pages moved over. Needs step 1 and nothing from DecLib++.
7. **Viscosity, conduction and diffusion, both models** (Q.3). Done (2026-12-23).
   `shallow-water-viscosity`, with the stress channel shared with
   `viscous-regularization`, and `moist-diffusion`; the manufactured solution
   and the equilibrium study. After step 6.
8. **Cross effects, both models** (Q.3). Coupled reactions, the reaction and bulk coupling,
   Soret, Dufour, cross-diffusion and the rotation-odd transport, and the entropy `ideal-gas-like`. Done (2026-12-23).

9. **Bounded energy-conserving stepping, both models** (section R). Done (2026-12-23). `solver: sweeps` for the
   shallow water models with the energy closed by the velocity; the limiter of the edge values inside the step for the
   buoyancy, the water and passive tracers; the same for diffusion and phase
   changes. Two pull requests: the limiter node in DecLib++, then
   GEMINA-DEC. Needs steps 3, 6 and 7, all done, and nothing of 5 or 8.

Steps 1 and 2 give a complete model. All steps are done. With other plans later: learned closures (PR 39), the adjoint drivers
(PR 33).

## N. Open questions, with recommendations

Work starts on the recommendations. Each of them is a default or a name that
can still be changed after its step, and none blocks step 1.

1. **Default grid mapping for the curl form.** DecLib++ made
   `straight_on_primal` its primary TRiSK mapping; GEMINA-DEC's fluids
   default to `twisted-on-primal`. *Recommended: keep
   `mesh.grid_mapping`'s default `twisted-on-primal` (same cells as
   `lie-poisson`, the `lie` options work at walls, no O(1) wall defect),
   and run every study on both.*
2. **Default buoyancy edge value.** `ratio-of-means` (the Python code's
   scaled reconstruction; pressure-gradient form; balances the
   uniform-pressure lake) or `mean-of-ratios` (conserves buoyancy
   variance)? *Recommended: `ratio-of-means`.*
3. **`Q` wall rule, `straight-on-primal`.** DecLib++'s default
   `boundary-data` holds the initial wall `q`, which is exact Kelvin for
   shallow water but goes stale when buoyancy changes the wall
   circulation. *Recommended: `boundary-data` for comparison with
   DecLib++'s example, and a study of `loop-mean` against it on the
   thermal problems before fixing the default.*
   **Measured in step 2:** in a box with 20% variation of buoyancy (32 to 128
   cells, `t = 2`) the two differ by 1.2e-4 in `h`, a hundredth of the
   discretization error; on the jet, the Kelvin wave and the gyre they agree
   to all digits shown. `plain` differs by 2.5e-3. The default stays `boundary-data`.
4. **`twisted-on-primal` walls.** Advance `v_wall` (all properties) or hold
   it at zero; and take the wall value of `B_S` from the cell depth with the
   topography at the wall midpoint, or extrapolate the depth?
   *Recommended: advance, with `hold` as an option; the cell depth (the
   choice drops out for uniform `s` and is second order otherwise).*
   **Built in step 2** as recommended, with the topography of the wall cell
   (see the top of this file).
5. **The Lie vorticity term.** The skew part of `G -> i_{G / h_bar} eta`
   (available now), or the interior product of the flux with `q` as a
   mixing ratio of `eta` with carrier `R h` (the Python code's
   `InteriorProductV(q_e, F)`; needs mixing ratios for straight 2-forms in
   DecLib++)? *Recommended: the first now; the second as a DecLib++
   request if the first proves too inaccurate.*
6. **One Hamiltonian type.** `thermal-shallow-water` for both brackets,
   with the kinetic energy chosen by the momentum variable, or a separate
   `thermal-shallow-water-cf`? *Recommended: one type, as the v1 plan
   says.*
7. **Default kinetic energy.** `combinatorial` (DecLib++'s default) or
   `hollingsworth` with `cross_weight: 0.25`, which DecLib++ found
   neutrally stable with the energy-conserving `Q`? *Recommended:
   `combinatorial`; the depth-weighted equations are stable with every
   energy, and the modified energy changes the norm.*
8. **Open boundaries.** As step 5 of this plan, now that DecLib++ has the
   operators, or a plan of their own? *Recommended: step 5, after a
   prototype of the thermal conditions.*
9. **Names.** `v` and `v_wall`; `curl-form`; the keys of section H.
   *Recommended: as written.*
10. **The Python reference.** The public `sandialabs/DecLib` has the 2D
    TRiSK operators as empty stubs. Is there a fuller version whose
    choices (R, Phi, the Q variants, the 2D scaled reconstructions of `q`
    and `f`) should override the ones taken here from DecLib++?
    *Recommended: proceed with DecLib++'s operators unless pointed to
    one.*

For the irreversible processes (section Q):

11. **Which step next.** Settled: Chris chose step 6 on 2026-12-22, and 12 to 15
    were built as recommended. *Recommended: step 6. It covers both models at once,
    needs no walls and nothing from DecLib++, and the moist studies of step 4
    should run on the new physics.*
12. **The saturation function over topography.** The entropy gives `H + 2b`
    where `three-way-physics` has `H + b`, and no entropy gives `H + b` (the
    paper's open issue 2). It changes M2 and the lakes at rest
    over a mountain. *Recommended: take `H + 2b` and offer no switch,
    since the old form would lose the second law.*
13. **Buoyancy or entropy density as the variable.** *Recommended: keep the
    buoyancy density. The energy stays a cubic polynomial, no existing
    problem changes its state, and the edge values of Q.4 make the entropy exact
    too. The paper's entropy form is the same bracket in other coordinates.*
14. **The name `S`.** With a real entropy in the model, calling the buoyancy
    density `S` "entropy density" misleads. *Recommended: keep the key `S`, so
    that configs and statistics do not break, and call it the buoyancy density
    in the documentation.*
15. **Relaxation time of the ported problems.** The old physics uses the time
    step. *Recommended: `tau: 0` with the adjustment, its limit; one example with a
    physical `tau`.*

For the bounded energy-conserving stepping (section R):

16. **Closing the energy after a fixed number of sweeps.** One factor on the
    velocity, relaxation along the step, or converged steps only? *Recommended: the factor on
    the velocity (R.4), with `converged` as the choice where circulation must be exact too.*
17. **Default bounds.** `positive` or `local` ratios? *Recommended: `positive` for every
    density. `local` flattens smooth extrema, and phase changes move the ratios of water
    out of their old range anyway; it is an option per variable.*
18. **When.** *Recommended: before the cross effects (step 8) and open boundaries (step 5): the
    water on the TRiSK path has centred edge values today, and those undershoot
    a sharp tracer patch by half its height in the prototype (`results.txt`).*

Settled in the revision of 2026-12-22, from the first version's list:

- Upwinded buoyancy on the TRiSK path is a composition of existing nodes, so
  there is nothing to ask of DecLib++ (F.3).
- `QScheme::Accurate` is not skew and is not offered.
- The `lie` option next to walls keeps the ratios as the Lie derivative
  gives them (larger PV defect there), documented.
- The moist model is part of steps 4 and 6; mapped grids are not in this plan.

## O. Not in this plan

- Curl-form compressible Euler and MHD (the v1 plan's CF phase), and 1D
  or 3D curl forms.
- Characteristic or higher-order absorbing conditions beyond the radiation
  conditions of G.5.
- Potential-enstrophy conserving or doubly conserving `Q`.
- Mapped and stretched grids beyond what the operators give for free;
  the fix of the `straight-on-primal` wall defect.
- The shock-capturing brackets (`viscous-regularization`,
  `entropy-dissipation`) for the curl form: they are written for `m`. The
  physical viscosity of section Q covers both models.
- Rain fall-out from the layer, and the paper's variational integrators.
- Implementing derivatives, learned closures or optimization for the curl
  form (K.3 to K.5 only say what they will need).

## P. Sources

- GEMINA-DEC: `plans/v1-design-and-implementation-plan.md` (the CF bracket,
  placement table, roadmap), `plans/mtswe-maxwell-test-problems.md`,
  `include/gemina/brackets/lie_poisson.hpp`,
  `include/gemina/functionals/shallow_water.hpp`, pull requests 33, 39, 41,
  42.
- DecLib++ (main `791dca8`): `plans/TODO-trisk-cup-products.md`,
  `plans/TODO-stencil-dsl.md`, `include/declib/operators/trisk.hpp`,
  `boundary_nodes.hpp`, `composed.hpp`, `composed_functional.hpp`,
  `interior_product.hpp`, `examples/trisk_shallow_water.cpp`, `TODO.md`.
- `sandialabs/DecLib` (Python): `AdvDen/src/dynamics_v.py`, `hamil_v.py`,
  `DecLib/operators/lie_derivatives/`, `recons/`, `wedge_products/`.
- C. Eldred and W. Bauer, "An interpretation of TRiSK-type schemes from a
  discrete exterior calculus perspective", arXiv:2210.07476.
- C. Eldred, T. Dubos and E. Kritsikis, "A quasi-Hamiltonian
  discretization of the thermal shallow water equations", J. Comput.
  Phys. 379 (2019); HAL hal-01847698. Cited as the TRiSK-type thermal
  scheme to compare against; not read for this plan.
- J. Thuburn, T. Ringler, W. Skamarock and J. Klemp (2009) and T. Ringler,
  J. Thuburn, J. Klemp and W. Skamarock (2010), the TRiSK scheme, as cited
  by DecLib++.
- C. Eldred, "A metriplectic moist thermal shallow-water model: bracket and
  constrained variational formulations, derivation from moist Boussinesq, and
  saturation adjustment as a fast-relaxation limit" (draft, 2026-12-22):
  section Q. Its sources for the published physics: Zerroukat and Allen
  (2015); Hartney, Bendall and Shipton (2024); Cotter, Holm and Street (2026).
- S. T. Zalesak, "Fully multidimensional flux-corrected transport algorithms
  for fluids", J. Comput. Phys. 31 (1979), and D. I. Ketcheson, "Relaxation
  Runge-Kutta methods: conservation and stability for inner-product norms",
  SIAM J. Numer. Anal. 57 (2019): section R, cited from memory, not re-read.
- `plans/bound-preserving-energy-conserving-stepping.md`: section R.
- Prototypes: project files `curl-form-tswe/`: `step9/` (section R,
  2026-12-23); `irreversible/` (section Q, 2026-12-22); `graph/` (`tswe_graph.cpp`,
  `results.txt`; the expression graph, 2026-12-22) and `tswe_check.cpp`,
  `results.txt` (separate operator calls, 2026-12-12).

## Q. Irreversible processes, for both models

Asked for by Chris on 2026-12-22: replace `three-way-physics` by the
irreversible processes of C. Eldred, "A metriplectic moist thermal
shallow-water model" (draft of 2026-12-22, "the paper" below), in the
`curl-form` and the `lie-poisson` model.

### Q.1 What changes

- Today the moist model is reversible brackets plus a forcing that conserves
  water and `sum (S - beta2 Qv)`, but not energy, and has no entropy.
- Afterwards it is a metriplectic system, `x_t = J dH + M dS`, with a moist
  entropy whose affinity gives the saturation curve. Phase changes, viscosity
  (shear and bulk), conduction, water diffusion and their cross effects are
  metric brackets. Energy, mass and total water are exact and the irreversible
  part never lowers the entropy.
- The processes act on `h`, `S`, `Qv`, `Qc`, `Qr`, which the two models hold on
  the same cells with the same gradients. Only the strain rate, and so
  viscosity, is written twice.

**Names.** The paper's buoyancy `theta` and buoyancy density `Theta = h theta`
are GEMINA-DEC's `s` and `S`. The paper's entropy density `h eta` has no
variable here. Section Q writes `S` for the buoyancy density and `eta` for the
specific entropy, and `pi = dH/dS = h / (2 |c|) + b` for the paper's
`varpi` (point values from here on; `H_c = h_c / |c|`).

| | `three-way-physics` | This plan |
|---|---|---|
| latent heating | `S_t = beta2 Qv_t`, `beta2 = g L_old` constant | `S_t = (L / pi) Qv_t` |
| saturation | `q0 H0 / (H + b) exp(20 (1 - s/g))` | `q0 H0 / (H + 2b) exp(alpha (1 - s/g))` |
| energy | changes by `beta2 sum h (pi - H0/2) (E - C)` | `H - L sum Qv` exact |
| entropy | none | produced at a rate `>= 0` |
| relaxation time | the time step | a physical `tau`, or 0 for saturation adjustment |
| conserved besides water | `S - beta2 Qv` per cell | energy |

The two rows that change results are the paper's (D1) and (D2). Without
topography (D2) does nothing and (D1) is a relative change `H/H0 - 1` of the
heating. Over the 2000 m mountain of M2 the new `q_sat` is a quarter lower at
the top (7960 m in place of 5960 m in the denominator).

### Q.2 Thermodynamics

**Energy.** `moist-thermal-shallow-water` gains the latent energy
`sum_a L_a Q_a` with `L_v = -L`, `L_c = L_r = 0`. It is a Casimir of both
Poisson brackets (every `Q_a` is conserved), so the reversible flow does not
change, and the energy of the curl form stays a cubic polynomial.

**Entropy.** A new `model.entropy.type: moist-shallow-water`,

```
S_tot = sum_c h_c eta(s_c, q_c),    s = S/h,  q_a = Q_a/h
dS_tot/dS = eta_s,   dS_tot/dQ_a = eta_{q_a},   dS_tot/dh = eta - s eta_s - sum_a q_a eta_{q_a}
T = pi / eta_s,      affinity of c -> v:  A = eta_{q_v} - eta_{q_c} + L / T
```

`family: zerroukat-allen` (default), the unique separable entropy whose
saturation curve is an exponential of this form:

```
eta   = (g/alpha) (1 - y) - L/(q0 H0) q_v^2,    y = eta_s = exp(-alpha (s - g)/g)
q_sat = q0 H0 / (2 pi) exp(alpha (1 - s/g)),    A = 2L/(q0 H0) (q_sat - q_v)
```

`family: ideal-gas-like`, `eta = c ln s - R_v q_v (ln(q_v/q_*) - 1)`, comes
second. The brackets below read only `eta_s`, `eta_q` and `T`.

- `L = beta2 H0 / 2` keeps the old heating at the reference depth. For the
  existing configs (`beta2 = 98.06`): 3.677e4 (`H0` 750), 1.500e5 (3059.2),
  2.922e5 (5960), 4.903e5 (10000).
- `pi > 0` and `h > 0` are required and checked at the start: `T` must be
  positive. The level from which `b` is measured is part of the
  thermodynamics (the paper's remark on the datum), so the topography of a
  config now matters up to its constant.

### Q.3 The metric brackets

Each bracket is a sum of forces, linear in the gradient `dA`, times a weight:
`(A, G) = sum_k sum Phi_k(dA) W_k Phi_k(dG)`, and the tendency is `M dS`. Every
force vanishes on `dH`. By the isotropy argument of the paper, scalars, vectors
and the shear do not couple, so three brackets, each complete on its own,
cover everything. Below `beta = A_S / pi` (1 on `dH`, `1/T` on `dS`).

**`phase-change`: the scalar channel, cell by cell.** For the reactions
`cv` (cloud to vapour) and `rv` (rain to vapour),

```
N_cv = A_Qv - A_Qc + L beta,     N_rv = A_Qv - A_Qr + L beta          (0 on dH;  the affinity on dS)
(A, G) = sum_c |c| sum_{r,r'} LL_{rr'} N_r[A] N_r'[G]
=>  j_r = |c| sum_r' LL_{rr'} A_r',   Qv_t = j_cv + j_rv,  Qc_t = -j_cv,  Qr_t = -j_rv,  S_t = (L/pi) (j_cv + j_rv)
```

With the default entropy and `LL_cv = q0 H0 H m / (2 L tau)` the rate is the
linear relaxation

```
j_cv = h (q_sat - q_v) / tau            where q_v >= q_sat      (condensation)
j_cv = h min(q_c, q_sat - q_v) / tau    where q_v <  q_sat      (evaporation, m = min(1, q_c / (q_sat - q_v)))
```

which keeps the old cap on evaporation and is still of the form
`LL >= 0` times the affinity. `rv` is the same with `q_r` and its own `tau`,
without the first line.

**`shallow-water-viscosity`: shear and bulk.** With the velocity `u[A]` that a
gradient stands for, and `D` its symmetric gradient,

```
(A, G) = sum h T (2 nu E[A] : E[G] + lambda tr E[A] tr E[G]),     E[A] = D(u[A]) - beta D(u)
=>  stress  tau = h (2 nu D + lambda (div u) I),     heating  S_t = tau : grad u / pi
```

- `curl-form`: `u[A] = A_v / h_e`, which is exactly `*v` on `dH`. On a
  C-grid the strain is

  ```
  div   = d~ (u[A])             at the mass points
  D_st  = d~ (eps u[A])         at the mass points        (u_x - v_y)
  D_sh  = -d (eps *^-1 u[A])    at the vorticity points   (v_x + u_y)
  2 D : D = D_st^2 + D_sh^2 + div^2
  ```

  with `eps` = +1 on x-edges and -1 on y-edges: both deformations are
  exterior derivatives of the velocity with one sign flipped, so no new
  operator is needed. `div` and `D_st` take `beta` at the cell, `D_sh` its mean
  over the four cells (`R(|c| beta) / R|c|`), with weight
  `nu h_v / mean(1/T)`; the momentum flux is then `nu h_v D_sh` exactly,
  whatever `T` does. `v_t` is the stress divergence over `h_e`. The `eps` form
  uses the grid's axes, so this bracket needs a rectilinear grid.
- `lie-poisson`: `u[A] = A_m`. The stress is the symmetric stress channel
  that `viscous-regularization` has (face normal derivatives from compact
  jumps, tangential ones from face means of the centred gradient), with
  `(h, S, pi)` for `(rho, s, T)` where the force is built and `nu h T` as the
  weight. That channel is taken out into a helper that both brackets use.
  The bulk part uses the centred divergence at the cells.
- `lambda = 2 nu` by default, the value of an isotropic parent layer;
  `lambda: 0` gives pure shear viscosity.

**`moist-diffusion`: the vector channel, edge by edge**, the same for both
models because `S`, `Q_a` and their gradients sit on the same cells:

```
X_S[A] = pi_e d(beta),   X_a[A] = d(A_Qa)                 (straight 1-forms, 0 on dH)
J_a = sum_b K_ab,e *X_b[dS],     S_t = -(1/pi) d~ (pi_e J_S),     Q_a,t = -d~ J_a
K_SS,e = h_e kappa T_1 T_2 / pi_e^2    =>  J_S = -(h_e kappa / pi_e) * dT       (conduction down the temperature)
K_vv,e = h_e D_v q0 H0 / (2 L)         =>  J_v = -h_e D_v * dq_v                (Fick's law)
```

Both fluxes are exact on every edge, because `T_1 T_2 d(1/T) = -dT` and
`eta_{q_v}` is linear in `q_v`. The default entropy does not depend on `q_c`
and `q_r`, so cloud and rain have no diffusive force. Diffusing them is
neutral in energy and entropy, like rain formation, and is left out.

**Cross effects.** All of the paper's are covered, written so that the
coefficients cannot break the second law:

| Effect | Discrete form |
|---|---|
| coupled reactions | `LL_cv,rv = c sqrt(LL_cv LL_rv)`, `-1 <= c <= 1` (since 2026-12-29 with `min(m_c, m_r)` in place of `sqrt(m_c m_r)`, so that it ends linearly where a water runs out) |
| reactions and bulk strain | the force of a reaction becomes `N_r + c_r tr E`: the flow's divergence drives the reaction, and the affinity adds the viscous pressure `c_r j_r` per area. This is every admissible coupling: what is left of the bulk entry is a bulk viscosity, which `shallow-water-viscosity` holds |
| Soret and Dufour, cross-diffusion | `K_ab = sqrt(K_aa) C_ab sqrt(K_bb)` with a correlation matrix `C`, checked for positivity once, at construction |
| rotation-odd transport `K'` | paired at the cell corners: each corner joins one x-edge and one y-edge of the cell and takes the cell's coefficients. Never negative for any admissible coefficients. The TRiSK perpendicular (`W`) is not used: it loses positivity when the coefficients vary (measured) |

**Rain formation.** Cloud to rain is neutral in energy and entropy for this
entropy, so it lies outside the brackets: a small forcing
`rain-formation`, `j = h k_r (q_c - q_p)_+`, with a rate `k_r` per second in place
of `gamma_r / tau`. Fall-out from the layer is not included.

### Q.4 The reversible part and the second law

The metric part is exact, but the total entropy is a nonlinear Casimir of the
state `(h, S, Q)`, and the centred transports conserve `sum h`, `sum S` and
`sum Q` only. The reversible part then changes `S_tot` at truncation-error
size, with either sign. One more choice of the edge values fixes this. With
any mass flux `F`,

```
d S_tot / dt = sum_e F_e ( [eta - s y - q_v eta_q] + s_e [y] + q_e [eta_q] )        ([.] the jump across the edge)
```

which vanishes edge by edge for

```
q_e = (q_1 + q_2) / 2
s_e = g - (g/alpha) ln I(y_1, y_2),     I(a, b) = (1/e) (b^b / a^a)^(1/(b - a))     (the identric mean)
```

- `transport.buoyancy: entropy-conserving` for `curl-form`, and the same
  two-point ratio as a `mixing_ratios` choice for `lie-poisson`. The bracket
  stays skew, so energy is exact too, and `dS_tot/dt = (S, S) >= 0` holds for
  the whole semi-discrete model.
- A uniform buoyancy stays uniform. The lake at rest with uniform pressure is
  balanced to second order only (`ratio-of-means` is exact there).
- Upwinded ratios raise the entropy at exact energy (first-order upwind
  measured; it is not guaranteed for WENO).
- `I` is evaluated with its series where `y_1` and `y_2` are close, as the
  Gibbs–Duhem means of the Euler bracket are.

### Q.5 Time stepping

- **In the tendency.** The brackets are graphs, so explicit, implicit and
  energy-conserving integrators take them as they are. The energy projection
  reads the `dH` argument, so the energy-conserving method keeps energy exact
  with its averaged gradient. Explicit steps need `dt` below `tau` and the
  viscous limit.
- **Phase change on its own, cell by cell.** `h`, the velocity and `pi` do not
  change, so one scalar unknown is left, the condensed amount `e`:

  ```
  q_v - e - q_sat(s - (L/pi) e, pi) = (tau/dt) e,       e >= -q_c (dt/tau) / (1 + dt/tau)
  q_v -> q_v - e,   q_c -> q_c + e,   s -> s - (L/pi) e
  ```

  This is backward Euler for the relaxation, stable for any `dt/tau`. It
  conserves energy and water for any `e`, so also for an unconverged Newton
  solve, and the solved step raises the entropy because it maximizes a
  concave function. `tau = 0` is saturation adjustment, the entropy maximum at
  fixed energy and water. One Newton iteration at `tau = 0` is the
  Zerroukat–Allen step with (D1) and (D2). A fixed number of iterations is a
  chain of value-wise nodes, so it is one generated kernel and
  differentiable.
- As a `split` group: `{terms: [phase-change], method: saturation-adjustment,
  iterations: 4}`. `tau: 0` is accepted only there. Splitting is first order
  with `lie`; `strang` helps for finite `tau`, not in the limit.

### Q.6 Configuration and statistics

```yaml
model:
  poisson_brackets:
    - {type: curl-form, coriolis: 1.0313e-4, transport: {buoyancy: entropy-conserving}}   # or lie-poisson
  hamiltonian: {type: moist-thermal-shallow-water, latent_energy: 1.5e5}
  entropy: &moist {type: moist-shallow-water, family: zerroukat-allen, q0: 0.007, H0: 3059.2, g: 9.80616, alpha: 20}
  metric_brackets:
    - type: phase-change
      condensation: {tau: 600.0}                # cloud and vapour; 0 = saturation adjustment
      rain_evaporation: {tau: 3600.0}           # off without the block
      coupling: {reactions: 0.0, bulk: {condensation: 0.0, rain_evaporation: 0.0}}
      initial_relative_humidity: 1.0            # vapour from the discrete cell means, as today
    - {type: shallow-water-viscosity, nu: 1.0e4, lambda: 2.0e4}
    - {type: moist-diffusion, conductivity: 1.0e4, vapour_diffusivity: 1.0e4, soret: 0.0, odd: 0.0}
  forcings:
    - {type: rain-formation, rate: 1.0e-6, threshold: 1.0e-4}
initial-conditions:
  params: {moisture: {xi: 0.0, physics: *moist}}   # q0, H0, g, alpha: the entropy's
```

Statistics: `energy` (now with the latent part), `entropy`, `total_water`,
`total_cloud`, `total_rain`, and the entropy production of each bracket,
`entropy_production_<type>`. `equivalent_buoyancy` goes with the forcing it
belonged to.

### Q.7 Implementation

- **One graph per bracket.** `(A, G)` is written once as a DecLib++ scalar
  expression, symmetric in its two gradients, and the tendency is its reverse
  sweep in the first (`ComposedFunctional::gradient_expression`). Symmetry
  and energy then hold by construction and no transpose is written by hand.
  One sign to watch: the pairing of 1-forms changes sign when its arguments
  swap in 2D, so the `v` slot of the tendency is minus that gradient.
- **Shared thermodynamics.** `functionals/moist_thermodynamics.hpp`: `eta`
  and its derivatives, `T`, `q_sat` and the affinities as value-wise nodes and
  as point functions, used by the entropy, the brackets, the adjustment and the
  initial conditions.
- **Framework.** (1) Metric brackets get the model's entropy when they are
  bound: their coefficients need `T` from the state, while `dS` is the
  argument they must be linear in. (2) A `split` group may name a metric
  bracket by its type, which takes it out of `model`. (3)
  `adjust_initial_state` moves from forcings to metric brackets as well.
- **DecLib++.** Nothing new for Q.3 except the corner pairing of the odd
  transport, which can be a composition or a small operator. The two-point
  mean of Q.4 is a value-wise node on the two cell values of an edge.
- **Walls.** No stress, no conduction and no diffusion through a wall is the
  natural condition of these brackets (boundary edges and wall vorticity
  points carry no weight), as in `viscous-regularization`. For the curl form
  this waits for step 2; a no-slip option belongs there too.
- **Removed**: `forcings/three_way_physics.{hpp,cpp}`, its registration,
  tests, fingerprint and documentation. The twelve configs that name it, the
  sweeps `tswe-moist`, `tswe-steady-jets`, `tswe-lake-at-rest`,
  `tswe-geostrophic` and `tswe-moist-problems`, and their report pages move to
  the new brackets. A run of each config with the old forcing is recorded in
  the pull request before it goes, so the change in results is documented.

### Q.8 What the prototype shows

`curl-form-tswe/irreversible/` in the project files: `check.py`, `check2.py`,
`check3.py` (both models, periodic, NumPy) and `graph/` (the curl form's
brackets as one DecLib++ scalar graph, both grid mappings, 1 and 2 ranks).

| Check | Curl form | Lie–Poisson |
|---|---|---|
| energy, `(H, G)` for random `G`, all processes and cross effects on | 0 | 0 |
| symmetry | 6e-18 | 4e-18 |
| total water | 0 | 0 |
| `(S, S)` against the entropy rate, graph | 2e-16 | not run |
| fluxes against Fick's law and conduction | 4e-16 | 4e-16 |
| order of the stress divergence, heating and conduction, 64² to 128² | 2.0 | 2.0 |
| velocity noise at two grid lengths, damped by shear viscosity | yes | yes |
| the same, damped by the bulk term alone | where it diverges | no (the centred divergence does not see it) |

- Reversible entropy rate, relative to its edge terms: 1e-17 with
  `entropy-conserving`, 5e-4 to 1e-3 with the two other centred choices.
- Phase change on 200,000 random cells: energy to 3e-16, no negative cloud, no
  loss of entropy at any iteration count. At `tau = 0` and 50% off saturation the
  residual is 7e-6 of `q_sat` after 3 iterations and 3e-11 after 4. One iteration
  equals the corrected Zerroukat–Allen step to 6e-19.
- Not checked: walls, the Lie–Poisson stress as a graph (it follows
  `viscous-regularization`), and a full run in time.

### Q.9 Tests and studies

Unit tests, both models, both mappings where they apply, 1, 2 and 4 ranks:
`(H, G) = 0`, symmetry and `(G, G) >= 0` for random gradients, per bracket and
with every coupling; water and mass; the affinity and flux identities; the
entropy-conserving edge values; derivative tests of the graphs; the
adjustment (energy, water, complementarity, one iteration against the
published step); configuration errors (negative or indefinite coefficients,
`tau: 0` outside the adjustment, a missing entropy).

| Study | Expectation |
|---|---|
| manufactured solution with all processes | second order, both models |
| M1a, M1c moist steady jets | as today: nothing condenses, second order |
| M2, M3, moist M5, moist double vortex | energy to time error (to the solver tolerance with the energy-conserving method), entropy never decreasing; difference to the old physics reported |
| M4 lakes at rest, saturated | stay at rest as today with `initial_relative_humidity`; `q_sat` now varies over the mountain |
| `tau` to 0 | the relaxation converges to the adjustment, first order in `tau` |
| relaxation to equilibrium: rest, conduction and diffusion on | energy constant, entropy grows to a state with uniform `T` and vapour chemical potential |
| Galewsky jet with viscosity | the usual viscous comparison at exact energy, `curl-form` against `lie-poisson` |

## R. Bounded energy-conserving stepping, for both models

Asked by Chris on 2026-12-23: extend the strong-stability-preserving (SSP)
energy-conserving integrator as needed so that it can be used with the curl
form, above all for active tracers that must stay positive. The integrator is
`energy-conserving` with `solver: sweeps`, built for compressible Euler
(`bound-preserving-energy-conserving-stepping.md`). This section says what
carries over, what does not, and what replaces it. It is step 9 of section M.

### R.1 What the integrator needs, and what the curl form lacks

The one-stage method is, with `gbar = (Fbar, Bbar_h, Bbar_a)` the average of
`dH` over the segment from `x0` to `x1`,

```
x1 = x0 + dt J(Y) gbar,      Y = (x0 + x1) / 2        sweep k:  x^{k+1} = x0 + dt J(Y^k) gbar^k
```

| Piece | Compressible Euler | Curl form and Lie–Poisson shallow water |
|---|---|---|
| energy after a finite number of sweeps | the entropy of each cell is taken from the cell's energy balance | not possible: there is no entropy variable to absorb the difference, the buoyancy `S` is conserved itself, and the kinetic energy of `v` is not a sum over cells. `solver: sweeps` therefore refuses these models today |
| who limits | `viscous-regularization`, a metric bracket, told the sweep and `dt` by `step_sweep()` | must be the Poisson bracket: the tracers move by its edge values. Poisson brackets are not told |
| low-order update | local Lax–Friedrichs flux of `x0`, `dt` up to a CFL number of 1/2 | donor cell with the mass flux of the sweep (R.2) |
| what a limited face does to the energy | leaves the bracket form, is still conservative | nothing: the edge value is a coefficient of a skew operator (R.2) |
| moisture | none | the metric brackets of section Q move water too (R.5) |

What works today: `energy-conserving` with `picard` or `newton` keeps the
energy of the curl form exactly and has no bounds; `transport.scheme: lie`
with `mixing_ratios` and an SSP Runge–Kutta method keeps the bounds and
changes the energy by the time error. Neither has both.

### R.2 The limiter: a coefficient of the bracket

One sweep moves every density with the same mass flux `M = r Fbar` (`r` the
depth ratio of F.3):

```
h1 = h0 - dt d~ M,        a1 = a0 - dt d~ (sigma_a M),        v1 = v0 - dt (Q Fbar + r d Bbar_h + sum_a r sigma_a d Bbar_a)
```

Let `c0 = a0 / h0`, `c_up,e` the value of `c0` in the donor cell of `M_e`, and
`s_ce` the sign with which edge `e` leaves cell `c`. The limited edge value is

```
sigma_a,e = c_up,e + theta_e (sigma^H_a,e - c_up,e),      0 <= theta_e <= 1
```

with `sigma^H` any edge value of F.3, evaluated at `Y^k`.

**Donor cell is bounded.** With `theta = 0`,

```
a1_c = c0_c (h0_c - dt sum_out |M_e|) + dt sum_in c_up,e |M_e|,      h1_c = (h0_c - dt sum_out |M_e|) + dt sum_in |M_e|
```

so `a1 / h1` is an average of the old ratios of the cell and its inflow
neighbours, and `h1 >= 0`, whenever

```
nu_c = dt sum_{e out of c} |M_e| / h0_c  <=  1                  (the outflow number)
```

This holds for any mass flux, so for every iterate `Fbar^k`, converged or not.
It is the only condition on the step.

**The rest is limited against `h1`** (Zalesak 1979). With `a^L` the donor-cell
result, the extra fluxes `A_e = dt (sigma^H - c_up)_e M_e` and bounds `c_min,
c_max`,

```
P+_c = sum_e max(0, -s_ce A_e),     R+_c = min(1, (c_max h1 - a^L)_c / P+_c)
P-_c = sum_e max(0,  s_ce A_e),     R-_c = min(1, (a^L - c_min h1)_c / P-_c)
theta_e = min(R-(cell that loses A_e), R+(cell that gains it))
```

Bounds: `positive` (`c_min = 0`, no upper bound), `local` (the smallest and
largest `c0` among the cell and its face neighbours) or `global` (given
numbers, or those of the initial state). `a1` is then within `[c_min h1, c_max
h1]` after every sweep, and a uniform ratio stays uniform.

**The energy does not see the limiter.** `sigma_a` stands in the flux and in
the gradient term, so `<gbar, J gbar> = 0` for every `theta`. The converged
step is exactly energy conserving with the limiter active, for active and
passive tracers alike. This is simpler than for Euler, where a limited face is
a blend with an explicit flux.

**Relation to the SSP theory.** The memo shows that the average vector field
method has SSP coefficient 2 if one Euler step keeps the bounds for every
frozen gradient. The transport of a density has that property, because `M`
above is arbitrary. So with a limiter that sees only its own state
(`FaceBound`, `RatioBounds`) the converged step is bounded up to twice the
Euler step, but its iterates and a fixed number of sweeps are not. The limiter
above knows `x0` and `dt` and is bounded in every sweep, so it is the one to
build.

### R.3 The iteration

- `theta` may only decrease from the fourth sweep on, as for Euler. Smaller
  factors remain admissible.
- **New here: the upwind sides of an active density are held from the fourth
  sweep on.** Where `M_e` is near zero its sign flips from sweep to sweep. The
  flux `sigma M` is continuous there, but the force `sigma_a d Bbar_a` jumps,
  and the iteration then stalls (measured, with and without the limiter).
  The same holds for the sides of an upwinded depth, whose ratio `r` multiplies
  `d Bbar_h`.
  Tracers with `d B_a = 0` (vapour, cloud, rain: their energy is linear) exert
  no force and keep their true sides, so their bounds stay exact. For `S` the
  bound then holds up to the flux on the edges that flip.
- The plain iteration contracts by `dt omega / 2`, `omega` the fastest
  frequency (`2 sqrt(2) c / dx` for gravity waves), so convergence needs a
  gravity-wave Courant number below 0.7 and takes 20 to 45 sweeps for
  round-off at 0.2 to 0.4. `anderson` exists and should shorten this; not
  measured for this model.
- `solver: newton` cannot take this limiter (its factors depend on the history
  of the sweeps) and is refused with it.
- If the outflow number exceeds 1, the donor-cell update can be split into `K`
  equal substeps with the same `M` (`low_order_substeps`), since `h` then
  moves in a straight line. In subcritical flow the gravity-wave limit is
  reached first.

### R.4 A fixed number of sweeps

Every sweep is bounded and conserves mass and every density, so the iteration
can be cut. What is left over is the energy, by O(dt^4) per step after three
sweeps. Three sweeps are stable for `dt omega <= 2` on the imaginary axis
(`ssprk3`: 1.73) at three evaluations.

**Closing the energy.** `H` is quadratic in the velocity, with `h`, `S` and
the water fixed, so one number does it:

```
v <- alpha v,      alpha^2 = (H(x0) - H(0, h1, a1)) / (H(v1, h1, a1) - H(0, h1, a1))
```

It leaves the densities, their totals and their bounds as they are. It is a
global correction, so it also changes the circulation and the potential
vorticity by the factor `alpha - 1`, and a uniform `q` stays uniform only to
that size. It does nothing where the kinetic energy is below round-off of the
energy. The Lie–Poisson form scales `m` in the same way.

The alternative, relaxation along the step (`x0 + gamma (x1 - x0)`, Ketcheson
2019), was tried and is not recommended: near balance the step has almost no
energy signal, `gamma` was up to 9% off 1 with three sweeps, and `gamma > 1`
breaks the bounds.

So `sweeps: converged` keeps the whole structure (energy, circulation, uniform
`q`, bounds), and `sweeps: 3` keeps energy, densities and bounds at the cost
of an explicit method.

### R.5 Water: phase changes and diffusion

Transport alone does not make the water positive. In the order in which a
sweep applies them:

1. **Transport**, limited as above. Its result `a^T >= 0` is the budget of the
   rest.
2. **`moist-diffusion`.** One factor per edge scales the whole matrix `K_ab`
   of that edge, from `a^T` by the same formula with `c_min = 0`. The matrix
   stays symmetric and positive, so energy and the sign of the entropy
   production are kept.
3. **`phase-change`.** One factor per cell scales the reaction matrix `LL` so
   that a reaction takes at most the water that is left. Same argument.

`prepare()` of the metric brackets already receives the Poisson tendency, so
the budget is at hand. The stiff limit `tau: 0` stays with
`saturation-adjustment` in a split group, which is positive and energy
conserving on its own. `rain-formation` is a forcing: in a split group, or
with `forcings: midpoint` and a check that `dt k_r <= 1`.

With a finite number of sweeps the velocity factor of R.4 closes the energy
including these processes.

### R.6 Configuration and statistics

```yaml
model:
  poisson_brackets:
    - type: curl-form                                  # the same block for lie-poisson
      transport: {buoyancy: weno5}
      step_limiter:
        default: {bounds: positive}                    # positive | local | global (lower, upper) | none
        per_variable: {S: {bounds: local}}
timestepping:
  method: energy-conserving
  cfl: 0.6
  energy-conserving:
    solver: sweeps
    sweeps: 3                                          # or converged, with anderson
    close_energy: velocity                             # velocity (default for shallow water) | none
    low_order_substeps: 1
```

`step_limiter` needs an integrator that announces its sweeps; any other is a
`ConfigError`. Statistics: `max_outflow_number`, `mean_limiter_theta_<a>`,
`min_ratio_<a>` and `max_ratio_<a>`, `energy_closure` (`alpha - 1`), and the
solver's own.

### R.7 Implementation

- **Integrator.** `solver: sweeps` accepts a Hamiltonian that provides either
  the cells' energy balance (Euler, as today) or `close_energy(x0, x)` (both
  shallow water forms). The Euler path does not change; its fingerprints and
  tests stay as they are.
- **Brackets.** `PoissonBracket::step_sweep(sweep, dt, x0)`, the counterpart
  of the metric brackets' hook. `theta`, the donor values and the held sides
  are parameters of the graph (as `q_wall` is), so the tendency stays one
  compiled graph, linear and skew in the gradient.
- **One limiter for both forms.** For `lie-poisson` `M = h_f u_f` and the edge
  values of the other densities relative to `h` are the same kind of
  coefficient, so the limiter is shared. `transport.scheme: lie` in the curl
  form scales the frozen weights of a density by `sigma / sigma^H`.
- **DecLib++.** The limiter is generic, so it belongs next to `FaceBound` and
  `RatioBounds`: a node that takes `(a0, h0, M, sigma^H, dt)` and returns the
  limited edge ratio, with the bounds of R.2. Useful with it, and already
  asked for: the upwinded ratio of a second density on the TRiSK path (J, gap
  4), without which `sigma^H` of the water is centred there.
- **Walls.** No flux crosses them, so the bounds hold unchanged. With
  `straight-on-primal` the wall cells are halves and quarters, and the outflow
  number sees their smaller mass.
- **Adjoints** see the limiter and the sides as frozen.

### R.8 What the prototype shows

`curl-form-tswe/step9/` in the project files (`ecssp.py`, `results.txt`;
NumPy, periodic, TRiSK, no moisture). Two vortices, 64² cells, gravity-wave
Courant number 0.4, a square patch of 20% more buoyancy and a square tracer
patch on zero background, WENO5 edge ratios.

| Step | Energy change | Tracer minimum, overshoot | Buoyancy outside its range | Sweeps |
|---|---|---|---|---|
| converged, no limiter, sides free | 8e-8 | -9e-3, 2e-2 | 1e-4 | 46 of 160 steps do not converge in 80 |
| converged, no limiter, sides held | 2e-16 | -1e-4, 8e-3 | 1e-4 | 43 |
| **converged, local bounds, sides held** | **2e-16** | **0, 0** | **7e-16** | 43 |
| 3 sweeps, limiter that sees only its own state | 5e-5 | -5e-6, 2e-2 | 1e-4 | 3 |
| 3 sweeps, local bounds | 5e-5 | -2e-24, 0 | 1e-15 | 3 |
| **3 sweeps, local bounds, velocity factor** | **2e-15** | **-1e-22, 2e-16** | **2e-15** | 3 |
| 3 sweeps, local bounds, relaxation | 0 | -1e-6, 7e-8 | 3e-7 | 3 |

The first and the last four rows run to `t = 1`, the second and third to `t =
0.5`.

- The velocity factor was at most 2e-4 off 1 with three sweeps and 3e-5 with
  four. Two sweeps fail in this run with and without it, so three is the
  smallest number offered.
- Order in time 2.0 for smooth fields, converged and with three sweeps, with
  the same errors at small steps; 1.8 to 2.0 with the patches.
- The bound of R.2 on 40 random states per value, random fluxes and edge
  values: violation 2e-16 up to an outflow number of 1, 3e-2 at 1.2.
- With centred edge values in place of WENO5 and held sides `S` left its range
  by up to 7e-5; the tracer did not leave it.
- **Not checked:** walls, the Lie–Poisson form, moisture and diffusion (R.5 is
  argument only), substeps, `anderson`, and flows faster than gravity waves.

### R.9 Tests and studies

Unit tests, both forms, both mappings, periodic and with walls, 1, 2 and 4
ranks:

- bounds after every number of sweeps for random states with an outflow number
  up to 1, uniform ratios kept, totals exact;
- energy to the solver tolerance when converged with the limiter active, and
  to round-off with the velocity factor for 3 and 4 sweeps;
- `theta = 1` everywhere on smooth positive data: the step equals `solver:
  picard`'s;
- water non-negative with diffusion and phase changes on cells that dry out in
  the step;
- the Euler results unchanged bit for bit; configuration errors.

| Study | Expectation |
|---|---|
| double vortex and Galewsky jet with buoyancy and tracer patches | energy at round-off, ratios within their initial range; against `ssprk3` with `lie` transport and against `picard` without limiter |
| moist M3, moist M5, double vortex with rain | no negative water, energy with its latent part at round-off, entropy not decreasing |
| convergence on the steady jets and geostrophic adjustment | second order in time; the order in space of the unlimited scheme with `positive` |
| cost | three sweeps against `ssprk3`; converged with and without `anderson` |
