# Plan: the curl-form model, thermal shallow water in 2D on the TRiSK operators

2026-12-12. This file is a plan, not documentation. It describes how
GEMINA-DEC gets its curl-form (vector-invariant) bracket, starting with the
thermal shallow water equations in two dimensions, on both grid mappings
(`straight-on-primal` and `twisted-on-primal`), with the semi-discrete
equations written out.

**Which phase this is.** The curl form was phase 3 of the first roadmap
(2026-12-04). The roadmap was reordered on 2026-12-05 (compressible Euler
and MHD on the Lie–Poisson bracket first), so the v1 plan
(`v1-design-and-implementation-plan.md`) now calls it P5 and says it waits
for DecLib++'s "PV and KE wedge products". Those have landed since, as the
TRiSK operators of `declib/operators/trisk.hpp`, so the curl form no longer
waits on DecLib++. This plan covers the thermal shallow water part of that
phase. Curl-form compressible Euler and MHD stay in the v1 plan's phase and
are not planned here (section O).

**The numerical approach** is that of the earlier Python DecLib
(`sandialabs/DecLib`, the `AdvDen` model's `v` form): velocity as a
straight 1-form, densities as twisted volume forms, a TRiSK-type vorticity
term, densities transported by a Lie derivative with edge reconstructions
scaled by the mass density, and the adjoint of that Lie derivative (the
"diamond") in the velocity equation. Section B.3 says what that code
contains and what it leaves as stubs.

**What was checked.** Every operator the scheme needs was built against
DecLib++ main (`e64751e`, 2026-12-12) in a stand-alone prototype, and the
semi-discrete equations of sections E to G were evaluated on a 16 × 16
grid for both mappings, periodic and in a box with walls. The program and
its output are in the project files folder, `curl-form-tswe/`
(`tswe_check.cpp`, `results.txt`), not in the repository. Every "measured"
statement below comes from it. Nothing was implemented in GEMINA-DEC.

Section N holds the open questions, each with a recommendation.

**This file is kept.** When the work is done it stays in `plans/` as the
record of the scheme and of why it was chosen (Chris, 2026-12-13): it is
marked finished at the top, its row in `plans/README.md` says so, and it
is not deleted or folded into another file. `TODO.md` keeps what remains
open.

**Changed since it was written (2026-12-13).** Two things on `main` moved
after this plan was written, and the text below still describes the state
of 2026-12-12 where it mentions them:

- CI now builds DecLib++ `main` (`DECLIB_REF: main`), so the TRiSK
  operators are available and there is no pin to bump. Read "bump the pin"
  in sections A, B.1, J (row 1), K.5 and M (step 1) as done.
- The model consolidation plan (`advection-and-hodge-laplacian-models.md`,
  pull request 42) merged, and its section M moves all of GEMINA-DEC to
  DecLib++ expression graphs with no imperative tendency code. The
  semi-discrete equations here do not change, but section I describes
  the bracket as hand-written tendency code; under that decision the
  tendency of sections E to G is built as a graph of TRiSK nodes instead,
  and the DecLib++ asks of section J gain "usable as graph nodes" where
  an operator is not one yet. Section I is to be revised to that before
  step 1 starts.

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
- K. Time integration, and the other plans
- L. Tests and verification
- M. Order of work
- N. Open questions, with recommendations
- O. Not in this plan
- P. Sources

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
  tendency is at round-off (relative ≤ 4e-15) for every option tried; mass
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
- DecLib++ has what the default scheme needs. The gaps (section J) are:
  GEMINA-DEC's CI pins a DecLib++ commit older than the TRiSK operators;
  upwind or WENO buoyancy on the TRiSK path needs a small generalization of
  `MassFluxRatio`; the Lie transport option is not available with
  `straight-on-primal` walls (cut dual cells); open boundaries exist only
  as a study (DecLib++ pull request 123).
- Order of work (section M): pin and periodic scheme; walls on both
  mappings; reconstruction and Lie options; kinetic energy variants, moist
  version, verification studies.

## B. What exists

### B.1 GEMINA-DEC

- `MetriplecticSystem` assembles a model from `PoissonBracket`s, a
  `Hamiltonian`, optional metric brackets and `Forcing`s. A bracket declares
  its variables, freezes its state-dependent parts in `prepare(x, frozen)`
  and applies `J(x)` to a gradient. The Hamiltonian declares the active
  densities (`h`, `S`, and `Qv`, `Qc`, `Qr` when moist) and can project a
  boundary constraint (`Hamiltonian::constrain`, used for conducting walls
  so that the system acts as `P J P`).
- `lie-poisson` is the only fluid bracket. It transports every density with
  DecLib++'s `LieDerivative`, linearized in the vector field with frozen
  weights (`vector_field_jacobian`), and puts the pairing adjoint in the
  momentum equation. Its slip walls close the fluxes with DecLib++'s
  `boundary_projection`; `transmissive` and `inflow` add a term outside the
  bracket.
- `thermal-shallow-water` and `moist-thermal-shallow-water` read the
  momentum `m`; the energy is `|m|^2 / (2h) + h S / 2 + S b`, which is not
  polynomial (`polynomial_degree() = -1`), so the energy-conserving
  integrator needs a number of quadrature points.
- `mesh.grid_mapping` already selects `twisted-on-primal` (the default) or
  `straight-on-primal`; `mesh.boundaries` holds `slip-wall`,
  `transmissive` and `inflow`.
- Test problems M1 to M5 of `mtswe-maxwell-test-problems.md`, the double
  vortex, the verification suite and the report exist for the
  Lie–Poisson model and can be rerun with the new bracket.
- CI builds DecLib++ at `e1358a1`, which does not contain
  `declib/operators/trisk.hpp`.

### B.2 DecLib++ (main `e64751e`)

`plans/TODO-trisk-cup-products.md` there (steps 1 to 4 done, step 5 a
study) added, for 2D structured grids, both mappings, periodic and bounded
axes, rectilinear and mapped geometries:

| Object | What it is |
|---|---|
| `TriskR` | twisted 2-forms to straight 2-forms, `Combinatorial` or `Metric` (kite areas) |
| `TriskW` | twisted 1-forms to straight 1-forms, derived from R by Thuburn's rule: `d W = R d~` and W skew |
| `TriskQ` | the PV flux `Q(q) F` on W's stencil; `EnergyConserving` or `Accurate`; edge values `Centered`, `Apvm`, `Weno`; `QWallRule` for `straight_on_primal` |
| `TriskPhi`, `KineticEnergy`, `MassFlux` | `K = Phi(v, *v) / 2`, `F = h_e * v`, with `F` exactly the derivative of the energy in `v`; `PhiScheme` `Combinatorial`, `Metric`, `Blended`, `Hollingsworth`, `Custom` |
| `MassFluxRatio` | the diagonal ratio `r = h^_e / h_e` of an upwind or WENO depth to the centred edge depth, and its pairing adjoint |
| `TriskWallClosure` | `twisted_on_primal` walls: wall Bernoulli values and the tendency of the wall circulation |
| `trisk_potential_vorticity`, `trisk_cell_measures` | `q = eta / (R h)`; the cell measures the energy divides by |
| `examples/trisk_shallow_water` | rotating shallow water with these operators and RK4 in user code |

Also used: `ExteriorDerivative`, the diagonal `HodgeStar`,
`TopologicalPairing`, `LieDerivative` with `vector_field_jacobian` and
`LieOptions::mixing_ratio`, `DensityWeightedVelocity`, `InteriorProduct`
with `approximate_jacobian_left` and `pairing_adjoint`,
`BoundaryExteriorDerivative`, `boundary_projection`, `MultiFormSpace`
(which accepts boundary spaces as components).

DecLib++'s decision of 2026-12-09 for TRiSK was "both mappings, with
`straight_on_primal` primary". GEMINA-DEC's v1 decision of 2026-12-04 was
`twisted-on-primal` for fluids. Question N.2.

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
see question N.17.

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
the pressure force: `dB_h + s dB_S = d(|u|^2 / 2) + (1 / h) d(s h^2 / 2)
+ s db`.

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

- `kinetic_energy` selects DecLib++'s `PhiOptions` (`combinatorial`,
  `metric`, `blended`, `hollingsworth` with `cross_weight`). Each gives
  its own `K` and the matching `F` (`KineticEnergy` and `MassFlux` take the
  same options), so `F = dH/dv` holds exactly for all of them and the rest
  of the plan does not change. `h_e` in the edge ratios below is always
  `MassFlux::edge_depth`.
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
WENO weights) is frozen in `prepare(x, frozen)`, from the state and the
frozen gradient, never from the argument of `apply`.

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
  bracket and is not offered (N.7).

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
| `upwind`, `weno3`, `weno5` | `s` reconstructed along the line of mass cells, upwinded by `F_e` | variance is dissipated; needs DecLib++ (J, gap 3) |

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
- Not available with `straight-on-primal` walls (J, gap 5).

### F.4 Properties

For the semi-discrete system, on periodic grids and with the wall
treatments of section G. "Measured" refers to the prototype.

| Property | Holds when | Why |
|---|---|---|
| `J` skew, energy | always | `<Q F, F> = 0`; `<rho ⊙ dB, F> + <B, d~(rho ⊙ F)> = 0` with the same `rho` in both terms. Measured ≤ 4e-15 (TRiSK), ≤ 7e-15 (Lie) |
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
  midpoints, set from the initial state and held), `loop-mean` (the mean of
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
- **Known accuracy problem** (DecLib++ pull request 123, found in its
  open-boundary study): next to these walls the scheme is O(1)
  inconsistent for a depth gradient normal to the wall, `|v_t| = f U / 4`
  in a geostrophic channel flow, because the half cell's mean depth sits a
  quarter cell inside the wall while `B_h` is used at the wall vertex. The
  thermal term `B_S = h / (2|c|) + b` inherits it. This plan measures it
  (L.2) and does not fix it; a fix belongs in DecLib++.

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
    residual `Q F + sigma ⊙ dB_S` (local, explicit).
- **The wall equation.**

  ```
  v_wall,t = -d_b B_h,w  -  sigma_b ⊙ d_b B_S,w
  ```

  with `d_b` the boundary exterior derivative along the wall and
  `sigma_b` the mean of the edge buoyancies `sigma_e` of the two
  wall-crossing edges at its ends. The first term is
  `TriskWallClosure::wall_circulation_tendency`; the second is new. It is
  the discrete `-s dB_S` along the wall: substituting `B_h,w` gives
  `-d_b(B_h,c + (Q F)_e) - sigma_b ⊙ d_b B_S,c` up to a term
  `mean(B_S,c - B_S,w) d_b sigma`, which is second order for any wall
  value `B_S,w` consistent with the cell value.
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

Not in the first version. DecLib++'s study (pull request 123) found exact
balance laws for mass, energy and circulation on both mappings with one
boundary flux slot per open edge and Flather-type radiation conditions,
but the library support is its plan's step 5 and has not landed.
`curl-form` rejects `transmissive` and `inflow` with a `ConfigError` until
then, and `TODO.md` records it.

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
  transport with `straight-on-primal` walls, upwinded `buoyancy` on the
  TRiSK path until DecLib++ has it, `hollingsworth` with a non-diagonal
  star, `transmissive` or `inflow` boundaries, a mesh that is not 2D.
- Statistics of the bracket: `mass_h`, `mass_S` (and the passive
  densities), `total_vorticity` (`sum eta`), `potential_enstrophy`
  (`1/2 sum q^2 R h`), `buoyancy_variance` (`sum S^2 / h`),
  `wall_circulation_<loop>` and `baroclinic_wall_source_<loop>` with
  walls, `max_q_defect` (max of `|q - 1|`, for the compatibility tests).
- Output fields: `v`, `h`, `S`, and diagnostics `q` and relative vorticity
  (`TODO.md` already asks for a vorticity field for the Galewsky jet).

## I. Implementation in GEMINA-DEC

- **`CurlFormBracket`** (`include/gemina/brackets/curl_form.hpp`,
  `src/brackets/curl_form.cpp`), registered as `curl-form`.
  - `variables()`: `v`, a straight scalar 1-form, `Role::Momentum`,
    `dH_name: F`; with `twisted-on-primal` walls and
    `wall_circulation: advance` also `v_wall` in the boundary space of
    `v`.
  - `bind`: builds R, W/Q, the exterior derivatives, the wall closure, and
    for the Lie options the `LieDerivative`s and the interior product.
  - `prepare(x, frozen)`: `eta`, `q` (with `v_wall` set as the natural
    data of `v`), the assembled `Q(q)`; the ratios `r`, `sigma` from the
    state and the sign of the frozen `F`; for `lie`, the frozen maps `J_a`
    and their adjoints, as `lie-poisson` does.
  - `apply(x, a, xdot)`: section F.1, then the wall closure of G.3.
  - `open_boundary`: returns false.
  - `statistics`: section H.
- **Shared transport.** The per-quantity part of `lie-poisson` (scheme
  parsing, `per_variable`, `mixing_ratios`, frozen copies, `T_a` and its
  adjoint) moves into a helper that both brackets use, parameterized by
  the space of the vector field (vector 0-forms for `lie-poisson`, fluxes
  for `curl-form`). This is the `AdvectedQuantitiesBracket` of the v1
  plan, as a helper instead of a base class.
- **Hamiltonian.** `ThermalShallowWaterHamiltonian` takes its kinetic
  energy from a strategy chosen by the momentum variable the brackets
  declared: the pointwise `|m|^2 / (2h)` for `m`, DecLib++'s
  `KineticEnergy` and `MassFlux` for `v` (N.10). `required_variables()`,
  `gradient`, `discretize` (the initial `v` is the de Rham map of the
  velocity as a 1-form, `from_vector_field(u, FieldKind::OneForm)`; with
  walls the wall-crossing entries are zeroed and `v_wall` is the de Rham
  map on the extended wall edges), `polynomial_degree()` (3 for `v`) and
  `constrain` (the wall-crossing edges, `twisted-on-primal`) depend on it.
- **Framework changes.**
  - `VariableSet` accepts a variable in a boundary space whose gradient
    component is identically zero (`v_wall`); field output and error
    norms skip it or write it as a boundary field.
  - `Role::Momentum` already names `v` for CF. Initial conditions already
    give the velocity as a vector field.
  - Nothing changes in `MetriplecticSystem::rhs`.
- **Forcings and moisture.** `three-way-physics` reads and writes `h`,
  `S`, `Qv`, `Qc`, `Qr` only, so it works unchanged; the moist model is the
  thermal one plus three passive densities.
- **No DEC kernels in GEMINA-DEC** (`AGENTS.md`): what DecLib++ lacks is
  recorded in `TODO.md` and asked of DecLib++ (section J).
- **Documentation** with each step: a theory page for the curl form
  (`docs/theory/discrete-brackets.md` and `continuous-models.md`), the
  user guide's model page (keys, defaults, measured rates), example
  configs under `configs/shallow-water/`.

## J. DecLib++: what is there, and the gaps

Checked by building against main `e64751e`.

| # | Need | Status | Consequence |
|---|---|---|---|
| 1 | R, W, Q, Phi, kinetic energy, mass flux, PV, depth ratio, wall closure; both mappings; walls | there | GEMINA-DEC's pin `e1358a1` predates them: bump the pin first (M, step 1) |
| 2 | Centred thermal terms | built from `MassFlux::edge_depth` and pointwise operations; all properties measured | none |
| 3 | Upwind or WENO edge buoyancy on the TRiSK path | missing: `MassFluxRatio::create(h, F)` forms the ratio of one density to its own edge value. Applied to `S` it divides by `S_e`, which can vanish | ask DecLib++ for the ratio of a reconstructed cell scalar (or of a second density) to `h_e`; until then upwinded buoyancy goes through `lie` |
| 4 | `lie` transport and adjoint with a flux as vector field, periodic and `twisted-on-primal` walls | there (`vector_field_jacobian`, `pairing_adjoint`, mixing ratio with upwind-biased schemes); energy measured at round-off | none |
| 5 | `lie` transport with `straight-on-primal` walls | throws: forms on cut dual cells have no `vector_field_jacobian`, no mixing ratio, no `advected_density` | the option is refused there; in DecLib++'s `TODO.md` terms, an extended cut-cell face density |
| 6 | `i_X eta` with the frozen map in `X` and its adjoint | there on all four cases; first-order closure where `eta` is on cut dual cells (`twisted-on-primal` walls) | documented limit of the `interior-product` vorticity |
| 7 | Thermal wall term of G.3 | `set_wall_bernoulli` takes any residual; `wall_circulation_tendency` gives `-d_b B_h,w` only. `sigma_b ⊙ d_b B_S,w` needs the mean of a boundary 0-form over the ends of each boundary edge | ask DecLib++ to let `TriskWallClosure` take advected pairs `(sigma, B_a)`; small |
| 8 | Open boundaries | study only (PR 123) | G.5 |
| 9 | Consistency at `straight-on-primal` walls | O(1) defect for normal depth gradients (PR 123) | measured in L.2; not fixed here |
| 10 | Jacobians of the whole tendency | not composed: shallow water tendencies are user code, `TriskQ::velocity_derivative` is not in composed Jacobians, `MassFluxRatio` is frozen | the energy-conserving integrator stays Jacobian-free; matters for the adjoint plan (K.2) |
| 11 | WENO edge values of `q` and of the depth | their own Jiang–Shu WENO3/5 in index space, not the extrusion framework (no TENO, limiters, positivity) | the `lie` and `interior-product` options are the way to those |
| 12 | Hollingsworth kinetic energy | there; stability on stretched grids and next to walls not measured; needs the diagonal star | offered as an option, default stays `combinatorial` |
| 13 | A state with a boundary component | `MultiFormSpace` accepts the wall circulation space (checked) | none |
| 14 | 1D and 3D | the TRiSK operators are 2D only | later curl-form models in 1D or 3D use the `lie` and `interior-product` forms |

Not needed: the potential-enstrophy and doubly conserving `Q` (listed in
DecLib++'s `TODO.md`).

## K. Time integration, and the other plans

### K.1 Integrators (existing)

- Explicit Runge–Kutta (`ButcherRK`: SSPRK and Kinnmark–Gray) work as they
  are; the state is one vector, `v_wall` included.
- `energy-conserving`: `H` is cubic, so `quadrature_points: auto` is exact
  (two points for one stage) and energy is conserved to the solver
  tolerance, not to a quadrature error as for the Lie–Poisson form. The
  bracket is frozen at the averaged state and gradient as for every
  bracket. `v_wall` has a zero gradient component and is advanced by the
  same stage equations.
- `split` with forcings (moist physics) as now.
- The staggered integrators do not apply: `v_t` reads `F`, its own
  gradient, through `Q`, so there is no partition.

### K.2 Adjoints and differentiable operators (GEMINA-DEC PR 33, DecLib++ PR 98)

- The centred TRiSK tendency is a composition of pieces that already have
  exact derivatives and transposes in DecLib++: `KineticEnergy` (Jacobian
  and its transpose), `MassFlux` and `TriskQ` (bilinear, `fix_left`,
  `fix_right`), R, d, pointwise quotients. A hand-written
  `DifferentiableSystem` for it is possible today; the recommended route
  of PR 33 (the component as a DecLib++ expression) needs the TRiSK
  operators as expression nodes.
- Asks of DecLib++ PR 98, to add to its list: `TriskQ` with the velocity as
  an argument (APVM), `MassFluxRatio` and the buoyancy ratio of gap 3 as
  nodes with their piecewise derivatives, the wall closure as a linear map
  of `(Q F, B)`.
- Second variation: `H` is cubic, so `d^2 H` is linear in the state and
  exact.

### K.3 Data-driven components (GEMINA-DEC PR 39, DecLib++ PR 109)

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

### K.4 Optimization (GEMINA-DEC PR 41)

Nothing new is needed. Controls that the curl form offers: the initial
`v` (directly or through a stream function), `h`, `S`; the scalars `f`,
`apvm_c`, `blend`, `cross_weight`; the topography field. `v_wall` is part
of the initial state and must be consistent with `v` (set by the de Rham
map of the same velocity).

### K.5 Model consolidation (GEMINA-DEC PR 42)

- Its `LinearizableSystem` (the forward tangent) is what implicit
  Runge–Kutta methods would use for the curl form; the pieces are those of
  K.2.
- It proposes `System::constrain`; the wall-crossing constraint of G.3
  uses `Hamiltonian::constrain` now and moves with it.
- Its section J bumps the DecLib++ pin too. Whichever lands first does the
  bump (28 or more merged pull requests since `e1358a1`).

## L. Tests and verification

### L.1 Unit tests (C++, 1, 2 and 4 ranks; both mappings; periodic, channel and box)

Exact identities, to round-off, at a random smooth state and at a state
evolved from a geostrophic adjustment:

- `<a, J b> = -<b, J a>` for random gradients, for every option; the
  energy tendency `<dH, J dH> = 0`.
- `sum h_t = sum S_t = 0`, and for passive densities.
- `mean-of-ratios`: `d/dt sum S^2 / h = 0`, for every depth
  reconstruction; upwind `sigma`: it is ≤ 0.
- Uniform `s`: `S_t = s_0 h_t`; the tendencies equal those of DecLib++'s
  shallow water example with `g = s_0`; `d v_t = R h_t` at `q = 1`
  (centred depth); the total circulation tendency is zero for each wall
  treatment (and not for `plain`).
- Variable `s` with walls: the circulation tendency of each wall loop
  equals the recorded baroclinic wall source.
- Lakes at rest: M4a exact for both centred `sigma`; uniform `S H` exact
  for `ratio-of-means`.
- `lie` transport with the centred scheme equals `trisk` transport with
  `ratio-of-means`; `F = dH/dv` by a difference quotient for every kinetic
  energy; `polynomial_degree() = 3` checked by the exactness of the
  two-point average of the gradient.
- `twisted-on-primal`: `v_t = 0` on the wall-crossing edges; `hold`
  breaks PV compatibility and keeps energy.
- Configuration errors of section H name their keys.

### L.2 Studies (verification suite, on CI)

Each existing shallow water study gets a curl-form variant, as sweeps over
`grid_mapping`, `vorticity.edge`, `transport` and `kinetic_energy`:

| Study | Purpose | Expectation |
|---|---|---|
| M1a, M1c steady jets, periodic | order | second order, both mappings |
| M1b channel jet with walls | wall accuracy | measured for both mappings; this is where gap 9 and the `lie-poisson` first-order wall result (`TODO.md`) are compared |
| M4a to c lakes at rest | balance | a exact; b exact with `ratio-of-means`; c second order |
| M5 geostrophic adjustment | linear waves against the exact solution | second order; steady geostrophic state kept |
| double vortex, thermal and moist | conservation over a day, `lie-poisson` against `curl-form` | energy to time error with RK, to solver tolerance with `energy-conserving`; fields agree to the scheme's order |
| Galewsky jet | PV dynamics: `centered`, `apvm`, `weno` | potential enstrophy decreasing with APVM and WENO at exact energy |
| uniform-buoyancy `q = 1` run | compatibility in a run | `max_q_defect` at round-off, with walls on both mappings |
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

1. **Pin and periodic scheme.** Bump `DECLIB_REF` to a DecLib++ main that
   has the TRiSK operators and fix what the bump breaks. `curl-form` on
   periodic grids, both mappings: TRiSK vorticity with centred edge
   values, centred depth, both centred buoyancy edge values; the
   Hamiltonian's kinetic strategy; initial `v`; statistics; L.1 on
   periodic grids; the double vortex and M1a, M5 configs; theory page.
2. **Walls.** `straight-on-primal` (wall rules, boundary `q` from the
   initial state) and `twisted-on-primal` (constraint, `v_wall`, wall
   Bernoulli values, the thermal wall term; `VariableSet` with a boundary
   variable). L.1 with walls; M1b, the Kelvin wave and the basin.
   Needs gap 7 from DecLib++ or a temporary assembly from
   `BoundaryExteriorDerivative`'s matrix.
3. **Edge values and the Lie options.** APVM and WENO edge PV; upwind and
   WENO depth; the shared transport helper; `lie` transport with
   `per_variable` and `mixing_ratios`; the `interior-product` vorticity
   term; upwinded buoyancy on the TRiSK path when gap 3 lands. The
   Galewsky and front studies.
4. **Kinetic energies, moisture, report.** `kinetic_energy` options; the
   moist model with `three-way-physics`; the energy-conserving runs; the
   verification studies and the comparison pages (`lie-poisson` against
   `curl-form`, the two mappings, the options).
5. **Later, on other work:** open boundaries after DecLib++'s step 5;
   `DifferentiableSystem` for the curl form with PR 33; learned closures
   with PR 39.

Steps 1 and 2 give a complete model. Step 3 depends on step 1 only.

## N. Open questions, with recommendations

1. **Scope.** Thermal (and moist) shallow water in 2D only, curl-form
   compressible Euler and MHD later? *Recommended: yes, as asked.*
2. **Default grid mapping for the curl form.** DecLib++ made
   `straight_on_primal` its primary TRiSK mapping; GEMINA-DEC's fluids
   default to `twisted-on-primal`. *Recommended: keep
   `mesh.grid_mapping`'s default `twisted-on-primal` (same cells as
   `lie-poisson`, the `lie` options work at walls, no O(1) wall defect),
   and run every study on both.*
3. **Default buoyancy edge value.** `ratio-of-means` (the Python code's
   scaled reconstruction; pressure-gradient form; balances the
   uniform-pressure lake) or `mean-of-ratios` (conserves buoyancy
   variance)? *Recommended: `ratio-of-means`.*
4. **Wall value of `B_S`, `twisted-on-primal`.** Cell depth with the
   topography at the wall midpoint, or a linear extrapolation of the
   depth? *Recommended: the cell depth; the choice drops out for uniform
   `s` and is second order in the wall equation otherwise.*
5. **Wall circulation.** Advance `v_wall` (all properties) or hold it at
   zero? *Recommended: advance, with `hold` as an option.*
6. **`Q` wall rule, `straight-on-primal`.** DecLib++'s default
   `boundary-data` holds the initial wall `q`, which is exact Kelvin for
   shallow water but goes stale when buoyancy changes the wall
   circulation. *Recommended: `boundary-data` for comparison with
   DecLib++'s example, and a study of `loop-mean` against it on the
   thermal problems before fixing the default.*
7. **`QScheme::Accurate`.** Not skew. *Recommended: do not offer it in a
   Poisson bracket.*
8. **The Lie vorticity term.** The skew part of `G -> i_{G / h_bar} eta`
   (available now), or the interior product of the flux with `q` as a
   mixing ratio of `eta` with carrier `R h` (the Python code's
   `InteriorProductV(q_e, F)`; needs mixing ratios for straight 2-forms in
   DecLib++)? *Recommended: the first now; the second as a DecLib++
   request if the first proves too inaccurate.*
9. **Upwinded buoyancy on the TRiSK path.** Ask DecLib++ for the
   two-density ratio (gap 3), or leave upwinding of `S` to `lie`?
   *Recommended: ask; it is small and it is the Python code's scheme.*
10. **One Hamiltonian type.** `thermal-shallow-water` for both brackets,
    with the kinetic energy chosen by the momentum variable, or a separate
    `thermal-shallow-water-cf`? *Recommended: one type, as the v1 plan
    says.*
11. **Names.** `v` and `v_wall`; `curl-form`; the keys of section H.
    *Recommended: as written.*
12. **Default kinetic energy.** `combinatorial` (DecLib++'s default) or
    `hollingsworth` with `cross_weight: 0.25`, which DecLib++ found
    neutrally stable with the energy-conserving `Q`? *Recommended:
    `combinatorial`; the depth-weighted equations are stable with every
    energy, and the modified energy changes the norm.*
13. **Moist model in this plan.** *Recommended: yes, in step 4; it costs
    three passive densities.*
14. **`lie` mode next to walls.** Leave the upwinded ratios as the Lie
    derivative gives them (larger PV defect at walls), or ask DecLib++ for
    a centred fallback on edges next to walls as `MassFluxRatio` has?
    *Recommended: leave and document.*
15. **Open boundaries.** Wait for DecLib++'s step 5? *Recommended: yes.*
16. **Mapped grids.** The TRiSK operators support mapped geometries;
    GEMINA-DEC's mapped-grid work is paused. *Recommended: not in this
    plan.*
17. **The Python reference.** The public `sandialabs/DecLib` has the 2D
    TRiSK operators as empty stubs. Is there a fuller version whose
    choices (R, Phi, the Q variants, the 2D scaled reconstructions of `q`
    and `f`) should override the ones taken here from DecLib++?
    *Recommended: proceed with DecLib++'s operators unless pointed to
    one.*

## O. Not in this plan

- Curl-form compressible Euler and MHD (the v1 plan's CF phase), and 1D
  or 3D curl forms.
- Open boundaries (G.5), characteristic or radiation conditions.
- Potential-enstrophy conserving or doubly conserving `Q`.
- Mapped and stretched grids beyond what the operators give for free;
  the fix of the `straight-on-primal` wall defect.
- Metric brackets for the curl form (viscosity, the entropy-dissipation
  brackets): they are written for `m` today.
- Implementing derivatives, learned closures or optimization for the curl
  form (K.2 to K.4 only say what they will need).

## P. Sources

- GEMINA-DEC: `plans/v1-design-and-implementation-plan.md` (the CF bracket,
  placement table, roadmap), `plans/mtswe-maxwell-test-problems.md`,
  `include/gemina/brackets/lie_poisson.hpp`,
  `include/gemina/functionals/shallow_water.hpp`, pull requests 33, 39, 41,
  42.
- DecLib++ (main `e64751e`): `plans/TODO-trisk-cup-products.md`,
  `include/declib/operators/trisk.hpp`, `derived.hpp`,
  `interior_product.hpp`, `examples/trisk_shallow_water.cpp`, `TODO.md`,
  pull request 123 (open-boundary study).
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
- Prototype: project files `curl-form-tswe/` (`tswe_check.cpp`,
  `results.txt`).
