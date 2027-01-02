# Models

## `prescribed-advection`

Forms advected by a prescribed velocity $u$: $\partial_t \alpha + \mathcal{L}_X \alpha = 0$
for k-forms $\alpha$ of any degree $0 \le k \le n$, scalar or valued in a
trivial, tangent or cotangent bundle. $\mathcal{L}_X$ is DecLib++'s
`LieDerivative` with the extrusion interior product and, for tangent and
cotangent bundles, the fiber term of the velocity gradient. The tendency of
all the variables is one DecLib++ expression graph (a `ComposedOperator`):
the run applies it, and its Jacobian, formed by the chain rule over the
graph, is the model's linearization. The discretization is described in
[Advection of differential forms](../theory/advection.md).

```yaml
model:
  type: prescribed-advection
  velocity:
    type: vortex               # uniform | solid-body | vortex | deformation | compressible
    representation: flux       # flux (twisted (n-1)-form, default) | vector (straight vector-valued 0-form)
    inner_radius: 0.1          # the field's own keys, see below
    # density: {shape: sine, background: 2}   # advect by F / rho_bar, F the flux of rho u; or: advected
  transport:
    reconstruction: weno5-z    # the default; the names are in the table below
    stencil: pencil            # pencil | block (multi-dimensional stencils)
    velocity_order: 4          # 2 | 4 | 6, see below
    upwind_switch: sign        # sign | tanh | algebraic (smooth switches need switch_width > 0); lie-poisson shallow
                               #   water has a smooth one by default, see "Jets along the grid"
    switch_width: 0.0          # a velocity; about 5% of the flow's speed
    geometric_carrier: false   # mapped meshes: reconstruct the physical density (scalar n-forms)
    bound: none                # none | positive (densities) | monotone, smooth-extrema (0-forms)
    bound_kappa: 2.0
    # density_bounds: {lower: 0, upper: 1, rule: local, neighbourhood: axis}   # bounds of a density, see below
    # flux_limiter: {lower: 0, upper: 1, rule: local, neighbourhood: star}     # or inside each Euler step
    ratio_bounds: local        # local | global | relaxed | smooth-extrema (mixing ratios, see lie-poisson)
    ratio_neighbourhood: axis  # axis | star | block
    ratio_band: 1.0
    ratio_relaxation: 0.5
    lie_form: cartan           # cartan | skew (energy-conserving split form, centered only)
    fiber_term: gradient       # gradient | adjoint (covector-valued twisted n-forms)
    density_order: 2           # 2 | 4: face density of velocity.density
    inflow: sat                # sat | strong: inflow data of the skew form on open grids
    stage_data: consistent     # consistent | exact: `moving` data in the stages of a step (exact with a bound or lie_form: skew)
  variables:
    tracers:
      - {name: q}                                  # degree n (a twisted density) by default
      - {name: a, degree: 1, bundle: cotangent}    # a covector-valued 1-form
```

Tracer keys: `name`, `degree` (default $n$), `orientation` (default
`twisted` for degree $n$, `straight` otherwise), `bundle` (`scalar`,
`trivial`, `tangent` or `cotangent`; default `scalar`), `rank` (components of
a `trivial` bundle, default 1) and `fiber_orientation` (`cotangent` only,
default `straight`).

Velocities ($c$ is the domain centre, $L$ the shortest side; defaults in
brackets):

| `type` | Keys | Field |
|---|---|---|
| `uniform` | `value` (one per axis) | $u$ constant |
| `solid-body` | `angular_velocity` [$2\pi$], `center` [$c$], `axis` (3D) [$(0, 0, 1)$] | rotation about the centre; not periodic, so keep the solution inside the inscribed ball |
| `vortex` | as `solid-body`, `inner_radius` [$0.2L$], `outer_radius` [$0.45L$, at most $L/2$] | rotation at $\omega S(r)$, $S$ a smooth step from 1 inside the inner radius to 0 outside the outer one: rigid inside, compactly supported, periodic and smooth |
| `deformation` | `period` [1] | LeVeque's swirling flow (2D, 3D) times $\cos(\pi t/T)$; time-dependent, returns every point at multiples of $T$ |
| `compressible` | `epsilon` [0.5], `speed` [1], `axis` [0] | $U(1 + \epsilon \sin(2\pi \xi_a))\, e_a$; every point returns after $L_a/(|U|\sqrt{1-\epsilon^2})$ |

A time-dependent velocity is discretized again at every stage time, so the
model is not autonomous for the implicit methods.

**Reconstructions.** Every model with a transport block takes these names:

| `reconstruction` | Scheme |
|---|---|
| `centered`, `centered4`, `centered6` | centred, of order 2, 4 and 6 (set `velocity_order` to the same order) |
| `upwind` | first order |
| `weno3`, `weno5` | WENO with the weights of Jiang and Shu, $\epsilon$ scaled with the data (`weno_epsilon`) |
| `weno5-z`, `weno7-z` | WENO of order 5 and 7 with the Z weights |
| `teno6` | targeted ENO of order 6 |
| `mc`, `koren`, `superbee` | linear reconstruction with a slope limiter, second order |
| `mp5` | fifth order, monotonicity preserving (Suresh and Huynh) |
| `ppm` | piecewise parabolic edge values, fourth order |
| `weno5-z-bvd` | `weno5-z`, sharpened at jumps by the THINC-BVD choice |
| `barth-jespersen` | limited linear reconstruction on blocks; needs `stencil: block` |

`stencil: block` reads $3^n$ or $5^n$ cells and takes `centered`, `upwind`,
`weno3`, `weno5`, `weno5-z` and `barth-jespersen`. `weno7-z` and
`weno5-z-bvd` need `mesh.stencil_width: 4`; the model says so. Limiters act on the slopes
or densities of the reconstruction, so they bound no form of degree $0 < k < n$.

Which one to take, from the study in `reports/advection/` (`weno5-z` is this model's default; the brackets of the other
models take `upwind` if none is named):

| Case | Take |
|---|---|
| any degree, smooth forms, open boundaries | `weno7-z` |
| the same with little time or a narrow stencil | `mp5`, the fastest, or `weno5-z`, the default; both are faster and more accurate than `weno5` on smooth grids |
| filaments, thin sheets, strong deformation | `mp5` for the least time; `teno6` for the least error on a given grid, with a bound for densities, not for long runs of smooth 1-forms on mapped grids |
| smooth 0-forms with flat points of $\mathrm{d}f$ | `mp5` |
| rough grids | `mp5`, with `geometric_carrier: true` for densities |

Compared with `weno5` on the same grid, a run takes 0.4 to 0.7 times as long with `mp5`, 0.5 to 0.7 times with `weno5-z`, 0.7 to 1 times with
`weno7-z` and 1.2 to 1.3 times with `teno6`. For 1-forms and 2-forms in 3D `weno7-z` takes twice as long, and `teno6` three times, as it does for
0-forms in 3D. For the same error all four take less time than `weno5`.

`velocity_order` is the order at which the velocity is interpolated to the
faces. In this model the default is 4: in a flow with shear, order 2 makes
every scheme about second order, however accurate its reconstruction. The default is lower

- with `lie_form: skew`: 2;
- with `velocity.density`: the value of `density_order`, since $F/\bar\rho$
  is no more accurate than $\bar\rho$;
- on open boxes: 2 if `mesh.stencil_width` is below 4, which order 4 needs for the
  exterior values, or with `fiber_term: adjoint`, which exists there with order 2 only.

For degrees $k \ge 1$ a step takes 1.3 to 2 times as long with order 4 as with 2;
for 0-forms it takes the same time. In the brackets of the other models the
default is 2.

**Bounds.** Each key takes one kind of form, and every tracer of the run must be of
that kind; other combinations are refused.

| Key | Forms | What a step keeps |
|---|---|---|
| `bound: positive` | degree $n$ | nonnegative densities stay nonnegative |
| `bound: monotone` | 0-forms | each value stays in the range of its neighbours; smooth extrema are clipped |
| `bound: smooth-extrema` | 0-forms | the same at fronts, open at extrema that the grid resolves |
| `density_bounds` | twisted scalar $n$-forms | the density stays in the range of its neighbours (`rule`), and in `lower`, `upper` |
| `flux_limiter` | twisted scalar $n$-forms, `representation: flux` | the same, for a whole Euler step |

- The first four limit each face alone and need a step below the CFL limit of the
  scheme: $\kappa$ (`bound_kappa`) times the upwind Courant number at most 1, and
  $1 + c$ ($c$ = `ratio_band`) times it for `density_bounds`.
- `flux_limiter` (DecLib++'s `LimitedFlux`, after Zalesak) knows the step and keeps
  the bounds up to Courant number 1. It works for methods whose stages are made of
  Euler steps (`euler` and the `ssprk` methods, whose own step may be larger by their
  SSP coefficient); other methods are refused.
- `rule` is `local` (the neighbours' range), `relaxed` (widened by second
  differences, times `ratio_relaxation`), `smooth-extrema` (widened only at extrema
  that the grid resolves) or `global` (only `lower` and `upper`). `neighbourhood` is
  the cells that count as neighbours: `axis` (not for `flux_limiter`), `star` or `block`.
- In a compressing flow the bounds are those of the density over the volume that the
  flow carries, so a density may still grow by compression.
- On open boxes both keys need the densities on the primal cells
  (`grid_mapping: twisted-on-primal`).

**Transport options.**

- `lie_form: skew` is the split form $\tfrac12 (A - M^{-1} A^\dagger M)$ of
  the centered Lie derivative $A$ (DecLib++'s `SkewLieDerivative`): with
  `implicit-midpoint` the energy `energy_<q>` is conserved to the solver
  tolerance. It needs `reconstruction: centered` and a steady, divergence-free
  velocity, and takes no density or fiber term; on open grids it takes
  0-forms on the primal complex (scalar or trivial bundle).
- `fiber_term: adjoint` builds the fiber term of covector-valued twisted
  $n$-forms as the adjoint of the transport term, so that the Lie derivative
  of a momentum density does no work on the velocity.
- `velocity.density` (a profile block) makes the velocity form the mass flux
  $F$ of $\rho u$ and advects by $F/\bar\rho$, with the face density
  $\bar\rho$ of order `density_order` (2 or 4; with 4 and
  `velocity_order: 4` WENO5 is fourth order). `density: advected` makes the
  one tracer, a twisted scalar $n$-form, its own density, with $F$ from its
  exact solution (a velocity whose flow map is known at all times): the
  tendency is then nonlinear.

**Open boundaries.** On a non-periodic axis the faces take their type from
`mesh.boundaries` (see [Configuration](configuration.md)):

| Type | In `prescribed-advection` |
|---|---|
| `inflow` | the form enters with the state of the segment (`state`, default the run's initial condition): its profile, or with `moving: true` its exact solution (see `stage_data` below) |
| `transmissive` | an outflow face: nothing enters |
| `slip-wall` (default) | only where the velocity has no normal component (checked when the run is built) |

```yaml
mesh:
  dim: 2
  cells: [48, 48]
  periodic: false
  stencil_width: 4                            # WENO5 below degree n reads one cell more with inflow data
  boundaries: {default: {type: inflow, moving: true}}   # the exact solution flows in everywhere
```

Exact data at the times of the stages lower every Runge–Kutta method to
second order in time. With `stage_data: consistent`, the default, a stage takes the
value that the method itself would give a cell that follows the data $g(t)$,
$g_i = \sum_m (A^m \mathbf 1)_i\, \Delta t^m g^{(m)}(t)$ with $A$ the
method's matrix, from the exact solution at $p + 1$ times of the step ($p$ the
order). On 0-forms WENO5 then converges with order 3 for SSPRK3, 4.2 for RK4
and 4.7 for SSPRK(10,4), instead of 2.0 to 2.1 (64 to 128 cells, steps in proportion). These
values can leave the range of $g$ by $O(\Delta t^2)$, so with a bound the
default is `exact`, the data at the times of the stages. So it is for the skew
form, whose energy balance holds with the data at the midpoint.

Nothing crosses a slip wall. Where the scheme interpolates the normal velocity
at a wall from values on both sides of it (a `vector` velocity with forms on the
primal complex, a `flux` with forms on the other one), the outermost value beyond
the wall is set so that the interpolated one is zero. Densities between slip walls
keep their total and closed forms stay closed, to round-off, on boxes and on mapped
meshes. One case is left: densities on the dual complex (`straight-on-primal`) of a
box with both slip walls and open faces, where some mass can pass a slip wall
(about 0.1 % per period in `deformation` at $32^2$ cells).

The data are written into DecLib++'s exterior values and read only where
the velocity enters. A zero state (`state: {name: form-fields, params: {q:
{shape: constant, value: 0}}}`) lets nothing in. With inflow data the
tendency is affine, not linear, so the implicit methods run Newton's method
(one iteration with an exact linearization). `moving` data need a velocity
whose flow map is known at all times. With WENO5 on forms below degree $n$, set `mesh.stencil_width: 4`;
the model says so when the halo is too thin.

Open boundaries work on [mapped meshes](#lp-mapped-meshes) too: the data beyond a face are the
state at the images of the points there. Smooth forms keep the orders of the box
on `wavy` grids and on a quarter annulus (WENO5, 32 to 64 cells: 0-forms 4 to 4.9, 1-forms and
densities on the primal complex 3.2 to 4.8, in the $L^1$ norm). On `rough` grids the runs are
stable, but only 0-forms converge, as without walls.

The flux of `uniform`, `solid-body`, `vortex` and `deformation` is the exterior derivative of the
velocity's stream function (in 3D, vector potential), so on every mesh its divergence is
round-off, and a constant density stays constant (on mapped meshes with
`geometric_carrier: true`): to $10^{-10}$ or better in `vortex` at $32^2$ cells. The bounds of densities rely on that.

For a density ($n$-form) $\mathcal{L}_X q = d\, i_X q$ is a flux divergence,
so on periodic grids the total $\sum q$ is conserved to round-off for every
reconstruction, velocity and rank count.

**Exact solutions.** On periodic grids, and on open grids whose every face is
a slip wall or a `moving` inflow of the run's own state, the exact solution is the
initial form pulled back by the inverse flow map $\psi_t$ of the velocity,
with the fiber map of the bundle: $\alpha(t)_I(x) = \sum_J
\alpha_{0,J}(\psi_t(x)) \det(\partial \psi_t^J / \partial x^I)$ per fiber
component, then $D\psi_t^{-1}$ for tangent fibers and $D\psi_t^T$ for
cotangent ones. `uniform`, `solid-body` and `vortex` know their flow map at
every time; `deformation` and `compressible` only at multiples of their
period, where the error columns are reported, and they are NaN at the other
rows. The initial condition is `tracer-fields` (scalar profiles, for 0-forms
and $n$-forms) or `form-fields` (any degree and bundle, see
[Configuration](configuration.md)).

The model provides its linearization, so the diagonally implicit methods
(`sdirk2` and others, see [Time integration](time-integration.md)) step it:
the tendency is linear with `centered` and `upwind` transport and the skew
form on periodic grids (one Krylov solve per stage), and with the other reconstructions or a bound the
linearization is the derivative of the reconstruction where it is
differentiable and freezes it at the state otherwise.

Measured convergence for the translated `sine` profile (RK4, CFL 0.2, $t = 1$):

| Reconstruction | Observed order |
|---|---|
| `upwind` | 1 |
| `centered` | 2 |
| `weno3` | ≈ 2.7 |
| `weno5` | 5 |

The tests in `tests/test_advection.cpp` measure, with SSPRK(3,3) at CFL 0.4
to $t = 0.25$: order 2.0 for `centered` on every degree and orientation in
2D (both grid mappings and velocity representations) and 1.9 in 3D; 4.8 for
`weno5` in 2D at CFL 0.2; 3.7 in a compressible 1D flow over one period;
above 5 for tangent and cotangent forms in the smooth part of a vortex with `weno7-z` and
SSPRK(10,4). The gradient of the velocity that turns their values (the fiber term) is fourth
order when `velocity_order` is 4 or 6, else second order; so it is with a `flux` on a mapped
mesh and in the adjoint fiber term (`fiber_term: adjoint`).

Statistics, per variable: `mass_<q>` (degree $n$) and, on open grids,
`mass_rate_<q>`, the rate at which it changes, which is the flow through the
boundary; `min_<q>`, `max_<q>` and `norm2_<q>` of the coefficients; with the
cell measures, on every mesh and for every degree, `energy_<q>`
($\tfrac12\|\alpha\|_2^2$), `l1_<q>` and `linf_<q>` (the norms of the errors in
[Output](output.md)); `linf_d_<q>`, the largest component of $d\alpha$, zero to
round-off for a closed form (degree below $n$, scalar and trivial bundles; not
for forms hosted on the dual complex of an open grid, whose $d$ needs boundary
data); and, for scalar and trivial bundles of degree 0 (and of degree $n$ in
divergence-free flows), `undershoot_<q>` and `overshoot_<q>`: how far the
densities of any fiber component leave that component's initial range (on
open grids inflow data may bring other values). With the skew form on an open
grid, `boundary_flux_<q>` is the boundary terms of the energy rate: with
`inflow: sat` and `implicit-midpoint` each step changes `energy_<q>` by
exactly $\Delta t$ times it at the midpoint. The run adds the errors (see
[Output](output.md)).

On open boxes, the tests (`tests/test_advection_open.cpp`) measure the
periodic orders for translation (upwind 0.94, centered 2.00, WENO3 2.8 to
3.0; WENO5 4.7 in 1D at CFL 0.1, where the error of SSPRK3 in time is small), second order for the
density-weighted velocity, the adjoint fiber term and the skew form with
either inflow, and 4.8 with `density_order: 4`. See
[Advection of differential forms](../theory/advection.md) for the table.

## `hodge-laplacian`

A $k$-form $u$ of any degree $0 \le k \le n$ and either orientation, with the
heat flow

$$u_t = -(L u - f), \qquad L = d\delta + \delta d \;(= -\nabla^2 \text{ componentwise}),$$

the gradient flow of $F[u] = \tfrac12 (du, du) + \tfrac12 (\delta u, \delta u) - (f, u)$.
The operator is DecLib++'s `hodge_laplacian` expression of the solved space,
with the boundary data as its constant part. The model is meant for all three
[run kinds](run-kinds.md): `steady` solves the source problem $L u = f$,
`eigen` finds the spectrum of $L$ (the generalized Hermitian problem
$K v = \lambda W v$, $K = W L$, with the diagonal weights $W$ of the inner
product: pairing signs times the diagonal Hodge star), and `timestepping`
runs the heat equation (the linearization is exact, so the implicit methods
apply; the model has no wave speed, so give `dt`).

```yaml
mesh:
  dim: 2
  cells: [32, 32]
  periodic: false
  boundaries: {x-low: essential, x-high: natural, y-low: natural, y-high: essential}
model:
  type: hodge-laplacian
  source: manufactured               # none (default) | manufactured | a number (0-forms)
  variables: {u: {degree: 1, orientation: straight}}   # default: a straight 0-form
  formulation: mixed                 # primal (default) | mixed
initial-conditions:
  name: hodge-manufactured
  params: {family: trig}              # trig: any degree; product (default): 0-forms
steady: {}
```

**Source.** `none` (the default), a constant (0-forms only), or
`manufactured`: $\Delta u$ of the initial condition's manufactured form.

**Formulations.** `primal` (the default) solves for $u$ with
$K = W_k L$; `primal_operator: declib` (the default) builds it as $W_k$ times
DecLib++'s `hodge_laplacian`, `composed` as the product
$W_k D_{k-1} P W_{k-1}^{-1} D_{k-1}^T W_k + D_k^T W_{k+1} D_k$ of the
exterior derivatives $D_j$ and weights $W_j$ ($P$ zeroes the essential values
of $\delta u$); the two agree to round-off. `mixed` adds the unknown
$\sigma = \delta u$ (a state variable `sigma`, before `u`) and solves the
symmetric indefinite system

$$
\begin{pmatrix} -W_{k-1} & D_{k-1}^T W_k \\ W_k D_{k-1} & D_k^T W_{k+1} D_k \end{pmatrix}
\begin{pmatrix} \sigma \\ u \end{pmatrix} = \begin{pmatrix} 0 \\ W_k f \end{pmatrix}
+ \text{boundary data},
$$

whose Schur complement is $K$ exactly (the same discrete solution), with
FGMRES and the exact Schur complement as preconditioner, factored by MUMPS in
1D and 2D and approximated by multigrid (GAMG) in 3D, or without MUMPS (options
`-steady_fieldsplit_1_pc_type` and so on). Its eigen runs solve
the pencil with mass $\mathrm{diag}(0, W_k)$. The mixed formulation needs a
solved form of degree $k \ge 1$ and runs `steady` and `eigen` only.

**Coefficients.** `coefficients` weights the inner products by material
coefficients: the model then solves $L_w u = w_k^{-1}\delta(w_{k+1} du) +
d(w_{k-1}^{-1}\delta(w_k u))$, for example $-\nabla\cdot(\kappa\nabla T)$
divided by $\rho c$, or $\varepsilon^{-1}\nabla\times(\mu^{-1}\nabla\times E)$
plus a gauge term ([theory](../theory/hodge-laplacian.md#material-coefficients)).

```yaml
model:
  type: hodge-laplacian
  variables: {u: {degree: 1, orientation: straight}}
  coefficients:
    physics: electromagnetics          # diffusion | electromagnetics | none (default)
    sampling: cells                    # cells (default) | points, for layers, step and checkerboard
    average: layered                   # point | arithmetic | harmonic | layered (default)
    permittivity: {shape: layers, axis: x, interfaces: [0.5], values: [1, 4]}
    permeability: 2                    # a number, a profile, a list (tensor) or a checkpoint
```

The names are physical: `diffusion` takes `density`, `conductivity` and
`gauge`, `electromagnetics` takes `permittivity`, `permeability` and `gauge`.
The physics and the degree of the problem's straight form decide which weight
each name sets and whether it enters inverted (the
[slot table](../theory/hodge-laplacian.md#physical-names)); a twisted form takes
the names of its star conjugate. A name the problem has no weight for is a
configuration error, and a weight without a name is 1. A value is a positive
number, a [profile](configuration.md#initial-conditions) block (`sine`,
`layers`, `checkerboard`, ...; it must stay positive), a tensor, or
`{checkpoint: FILE, dataset: NAME}`, a 0-form saved in a DecLib++ checkpoint
such as the `coefficient_<name>` fields of an earlier run. The interfaces of
`layers`, `step` and `checkerboard` profiles must lie on primal grid planes, where the
`layered` average is exact, unless `allow_misaligned: true`. With `sampling: cells` such a profile is one
value per cell, that of its centre, so an interface between grid planes moves to a
grid plane. `sampling: points` gives the stars the profile itself at their quadrature or grid
points. A manufactured
source needs smooth coefficients (numbers, `constant` and `sine` profiles);
the others are for eigen runs and `source: none`. Every run writes the
coefficients to `fields.h5` as `coefficient_<name>`.

`conductivity`, `permittivity` and `permeability` may be tensors where their
weight acts on 1-forms or $(n-1)$-forms: a list of $n$ numbers or profiles is
diagonal, and a list of $n(n+1)/2$ is symmetric, the upper triangle by rows, for
materials at an angle to the grid:

```yaml
    permittivity: [2, 0.7, 1]          # 2D: K11, K12, K22 (3D: K11, K12, K13, K22, K23, K33)
```

It has to be positive definite, and off-diagonal entries may have any sign.
They couple the axes, which the diagonal star and `high-order` cannot do: choose
`hodge_star` `galerkin`, `discrete-geometric`, `metric-averaged` or
`collocation` for them. Entries are Cartesian components, on mapped meshes too.

(hodge-stars)=
**Hodge star.** Without `hodge_star` the inner products are the diagonal
weights $W_j$ above. With it they are the mass matrices $M_j$ of another
DecLib++ star, in the operator, the source, the mass of the eigenproblem and
the norms of the statistics:

```yaml
model:
  type: hodge-laplacian
  formulation: mixed                 # needed for k >= 1
  hodge_star: {scheme: collocation, order: 4, metric_stencil: averaged}
  variables: {u: {degree: 1}}
```

{doc}`hodge-stars` says which one to take for which problem.

| `scheme` | Other keys | Star |
|---|---|---|
| `diagonal` | | the default: ratios of measures, for orthogonal meshes |
| `metric-averaged` | | second order, the diagonal star plus metric cross terms between neighbours, for non-orthogonal maps |
| `discrete-geometric` | | second order, piecewise uniform basis from the cells' geometric vectors |
| `galerkin` | `order`: 2 (default), 4, 6 | mass matrix of Whitney forms (2) or mimetic Galerkin differences (4, 6) |
| `high-order` | `order`: 4 (default), 6; `variant`: `pam` (default), `full`, `sbp` | the diagonal star times 1D deconvolutions, on rectilinear meshes (`sbp`: summation-by-parts weights, also on orthogonal maps) |
| `collocation` | `order`: 4 (default), 6; `metric_stencil`: `averaged` (default), `collocated`, `split` | high-order point values at the staggered points, on any map; `metric_stencil` sets how the metric cross terms are read |

The higher orders need a wider `mesh.stencil_width` and enough cells per axis;
DecLib++'s message says how many. $M_{k-1}^{-1}$ is not sparse for these stars,
so $k \ge 1$ needs `formulation: mixed`, whose matrix does not contain it.
They run `steady` and `eigen`, not `timestepping`. When the solved form is
hosted on the dual complex, the star takes its metric there, so that the mass
matrices of the dual cells are the sparse ones; every scheme can do this except
`high-order`, which needs a solved form on the primal complex (choose
`mesh.grid_mapping`). The `high-order` variants `pam` and `full` take only zero
data on `natural` faces. The error columns use the norm of the chosen star. Steady runs of the mixed form
precondition the Schur complement with
$M_k D\,\mathrm{diag}(M_{k-1})^{-1} D^T M_k + D^T M_{k+1} D$, factored by MUMPS
in 1D and 2D, or approximated by multigrid (GAMG) without MUMPS; the
options `-steady_fieldsplit_u_pc_type` and so on override it. In 3D the
default is another one, described below (`preconditioner`).

That matrix has many entries for the high orders, and multigrid works badly on
it. `preconditioner_star` (a block like `hodge_star`, off by default) builds
the preconditioner from the mass matrices of another star. The solution does
not change:

```yaml
model:
  hodge_star: {scheme: galerkin, order: 6}
  preconditioner_star: {scheme: metric-averaged}   # `diagonal` is as good on orthogonal meshes
```

With smooth coefficients of moderate size and moderately skewed meshes the
iterations do not grow with the grid while this matrix is factored (1D and
2D), and a run on $128^2$ cells is about ten times faster for the high orders. On uniform 2D grids, BoomerAMG
(`petsc: {options: "-steady_fieldsplit_u_pc_type hypre"}`, where PETSc has it)
is as good as the factorization. On skewed grids its iterations grow. **Leave it out** with large contrasts (above about 10), tensors at an
angle to the grid, and maps close to folding: the two stars then differ too
much and the solve needs thousands of iterations. The matrix of the star
itself, factored, needs about 40 in all these cases.

**In 3D, and for hard coefficients**, `preconditioner` chooses the method:

| `preconditioner` | Method |
|---|---|
| `schur-complement` | the one above; the default in 1D and 2D, and in 3D without hypre |
| `auxiliary-space` | the inner products of the spaces of $\sigma$ and $u$; the default in 3D. Needs PETSc with hypre |

`auxiliary-space` solves with the two matrices

$$ M_{k-1} + \alpha^{-1} D^T M_k D, \qquad \alpha M_k + D^T M_{k+1} D, $$

where $\alpha$ is about the lowest eigenvalue, by a few steps of CG. Those
are preconditioned with the same matrices of a low-order star
(`preconditioner_star`, Whitney forms by default) and hypre's multigrid for
each kind of form: BoomerAMG for 0-forms, AMS for 1-forms, ADS for 2-forms.
Here the low-order star is good enough for any contrast, because both
matrices have the same kernel and grow with the coefficients in the same
way. The solver needs 10 to 60 iterations whatever the grid and the
contrast. The options of the two solves begin with `-steady_space_sigma_` and
`-steady_space_u_`. With smooth coefficients `schur-complement` with
`preconditioner_star` and BoomerAMG is faster in 3D ({doc}`hodge-stars`).

**Comparing stars.** The errors `error_weighted_u`, `error_du` and
`error_delta_u` are measured with the star that solved the problem. The block
`measures` (off by default) adds output that is measured alike for every star:

```yaml
model:
  type: hodge-laplacian
  measures:
    common_norm: {scheme: galerkin, order: 6}   # a hodge_star block (the default)
    wall_layer: 0.1                             # a fraction of the cells, from 0 (default: off) to 0.5
```

- `error_common_u`, `error_common_du`, `error_common_delta_u`: the relative
  errors in the norm $\sqrt{e^T M e}$ of the mass matrix $M$ of `common_norm`,
  without the material coefficients (`star_u` in place of `u` for a form that is
  solved for its star).
- With `wall_layer`, `error_wall_*` and `error_interior_*`: the same norm of
  the error restricted to the cells within that fraction of the axis' cells from
  a wall, and to the others, both relative to the whole exact solution. Their
  squares do not add up exactly to that of `error_common_*`, because $M$
  couples neighbouring cells across the line between them.
- In an [eigen run](run-kinds.md#eigen-runs), the columns `kind` (0 harmonic,
  1 exact, 2 coexact) and `coexact_share` of `/spectrum`. A mode with
  $\lambda > 0$ has $\|\delta u\|^2 + \|du\|^2 = \lambda \|u\|^2$, and the share is that
  of $\|du\|^2$: 0 for an exact mode, 1 for a coexact one. Many eigenvalues of a
  square or cube belong to both kinds, and a solver returns any basis of such an
  eigenspace; the run turns it into modes of one kind each.
- Where the exact modes are known (a box, and the maps that keep it), the
  column `angle`: the largest angle, in radians, between the computed eigenspace
  and the exact one projected on the grid. The two are paired in the order of
  the eigenvalues, counted from `eigen.target`, so the angle means something only while the computed
  eigenvalues are closer to their exact ones than those are to each other. It is
  NaN for an eigenspace that `count` cuts, and for modes the grid does not
  resolve.

The block needs a grid on which the common star exists; otherwise the run is
refused. For a solved form on the dual complex the norm is that of the common
star with its metric there, and the size of the exact solution, which divides
the error, is that of its values without those at the walls.

**Boundaries.** Every face of a non-periodic axis is `essential`
($\mathrm{tr}\,u$ and $\mathrm{tr}\,\delta u$ prescribed) or `natural`
($\mathrm{tr}\star u$ and $\mathrm{tr}\star du$ prescribed), one type per
face, with the traces of the initial condition's manufactured form, or zero
when it has none. How DecLib++ imposes them depends on the complex that hosts
the form:

| Host | `essential` | `natural` |
|---|---|---|
| primal | constrained boundary values (`with_essential`) | implicit: the data of $\star u$ and $\star du$ in the wall terms below |
| dual | values on the extended dual boundary cells | none directly: solve for $\star u$ |

The natural data of a primal-hosted form enter the weak equations as the
integrals $\int_F W_i \wedge \star_w u$ and $\int_F W_i \wedge \star_w du$ over
each natural face $F$, with the basis $W_i$ that belongs to the Hodge star in
use (DecLib++'s `natural_load`). So `natural` faces keep the order that a star
has with `essential` ones; integrals over the dual boundary cells in their
place would leave a 20 to 56 % error in the wall cells with the wider stars.
The essential data of a dual-hosted form are its integrals over the dual cells
of the walls. With a star that is not diagonal, the values of $u$, $du$,
$\delta u$, $d\delta u$ and $f$ at the walls all enter through the mass
matrices, which reach across several cells.

For the last cell of the table the model solves for $v = \star u$, a form of degree
$n-k$ and the opposite orientation on the primal complex, with every face's
type swapped ($\star$ commutes with $L$ and swaps the conditions); the state
variable is then `star_u`. Under the default `twisted-on-primal` mapping a
straight 0-form with a `natural` face is solved as a twisted $n$-form, for
instance. Other boundary types are a configuration error, and the other
models refuse `essential` and `natural`.

**Harmonic forms.** The kernel of $L$ is the constant forms $dx^A$ that the
faces allow: per axis a factor $1 + t$ (periodic), $1$ (natural on both
faces), $t$ (essential on both) or $0$ (one of each) of the Poincaré
polynomial, whose $t^k$ coefficient counts them. On a mapped mesh the count is the
same and the forms start from $d\xi^A$ of the logical coordinates, corrected
to discrete harmonic forms: between two circles they come out as
$d\theta$ (natural walls) and $dr/r$ (essential walls). Steady runs solve on their
complement and then set the solution's harmonic part to the manufactured
solution's (or zero); eigen runs find them as zero eigenvalues.

**Statistics.** `<u>_min`, `<u>_max` and `<u>_norm` ($\sqrt{u^T W u}$) of the
solved form `<u>` (`u` or `star_u`), plus the errors when the source is
`manufactured`: `error_weighted_<u>` and `error_max_<u>` (relative, in the
$W$ norm and the largest value), `error_du` ($k < n$) and `error_delta_u`
($k > 0$, from `sigma` in the mixed formulation), relative in the $W$ norms
of their degrees, besides the run's `error_<var>` columns. The heat flow of
a `family: mode` initial condition without a source reports
`error_weighted_<u>` and `error_max_<u>` against its exact decay instead
(see below). Eigen runs of
boxes also give the exact eigenvalues of $L$ on $k$-forms with
the faces' conditions: each component $u_A$ is a product of 1D modes, with
$\sin$-type factors where the face condition makes it vanish ($a \notin A$ on
essential faces, $a \in A$ on natural ones) and $\cos$-type factors
otherwise. With coefficients that are all scalar constants each eigenvalue
splits into an exact one scaled by $w_k/w_{k-1}$ and a coexact one scaled by
$w_{k+1}/w_k$. Two more kinds of coefficients have exact spectra on the box
([theory](../theory/hodge-laplacian.md#exact-spectra-of-layers-and-tensors)):
diagonal ones that are constant or jump along one axis only (`layers`), in 3D
for 1- and 2-forms with equal entries along the two other axes, and constant
full tensors with all axes periodic. Other coefficients have none. Without coefficients
an `annulus` or a sector of one, and a `sheared` box, have exact spectra as
well (radial problems for each angular number, and the plane waves of the
sheared lattice), in 3D times the third axis.

**Mapped meshes.** Every [map](#lp-mapped-meshes) works, with nonzero data on bent walls
too. The diagonal star needs an orthogonal one (`stretched`, `annulus`); the
others need another `hodge_star`, and the run is refused without it. On smooth maps every star keeps its
order. The largest error with natural data falls more slowly where walls are
bent (`wavy` with `shape: transverse`: order 1.3 to 1.7 for the second-order stars). `rough` cells do not tend to
parallelograms under refinement, and there the stars differ in kind:

| Star on `rough`, amplitude 0.2 | 0-forms | 1- and 2-forms |
|---|---|---|
| `discrete-geometric` | second order | first order |
| `galerkin` (order 2) | second order | stops converging, at an error of about 1 % |
| `metric-averaged` | stops, at about 1 % | stops, at 1 % (2-forms) to 7 % (1-forms) |
| `galerkin`, order 4 | stops, at 0.2 % | stops, at 2 to 4 % |
| `collocation` | `averaged` refused; `split` falls slowly (0.8 % at 128 cells) | `averaged` refused; `split` is 20 to 30 % wrong |

The loss of the `galerkin` star is the known one of lowest-order mixed elements on
general quadrilaterals (Arnold, Boffi and Falk, SIAM J. Numer. Anal. 42, 2005).

**Coefficients that jump.** Smooth coefficients do not change which star to choose, but jumps do. With
interfaces on grid planes the second-order stars keep second order, and `collocation` is of second order on
rectilinear grids and of first order on `wavy` ones. `galerkin` of order 4 and 6 reaches across the interface and falls
to first order: with a jump by a factor 10 on $64^2$ cells its eigenvalues are often less accurate than those of the
diagonal star. With interfaces between grid planes and `sampling: cells`, the shift of the interface
dominates with every star; the diagonal star with `sampling: points` and `average: layered` does best
([report](https://github.com/celdredsandia/GEMINA-DEC/blob/main/reports/hodge-laplacian/report.pdf), section 5.11).

**`hodge-manufactured`.** An exact steady solution, the
same at every time (the solution of the steady problem and of the heat flow
it starts), as functions of the physical point. On a mesh whose walls are not those of the box (an annulus, bent walls)
only nonzero boundary data and `product` or `trig` are possible, and on a mesh sheared by a
fraction of the box `trig` gives plane waves with its period. `params.family`:

- `product` (the default): the 0-form
  $u = A \prod_a \cos(\pi m_a (x_a - o_a)/L_a + \phi_a)$, with `modes` (one
  $m_a$ per axis; even on a periodic axis; default 1, and 2 on periodic axes),
  `phases` ($\phi_a$, default 0) and `amplitude` (1). With phase 0 its natural
  data are zero, and with phase $-\pi/2$ and whole modes its essential data
  are.
- `trig`: a $k$-form of the model's degree whose components are sums of
  separable trigonometric terms fitted to the faces' types, with
  `boundary_data`: `inhomogeneous` (the default; each of the four traces is
  nonzero on its faces) or `homogeneous`.
- `mode`: `amplitude` (default 1) times eigenform number `mode` (default 0,
  the lowest, counting harmonic forms and repeated eigenvalues) of the box
  for the model's degree and the faces' types, with homogeneous traces. With
  `source: none` the heat flow decays it exactly: $u(t) = e^{-\lambda t} u_0$,
  and with constant scalar coefficients its exact part
  $d\delta u_0/\lambda$ decays at $\lambda w_k/w_{k-1}$ and its coexact part
  $\delta d u_0/\lambda$ at $\lambda w_{k+1}/w_k$. Runs compare with that
  decay (`error_<var>` and the statistics above).

**Accuracy.** The $W$-norm errors of $u$, $du$ and $\delta u$ converge at
second order for every degree, orientation, mapping and boundary set, with
one exception with nonzero data: a dual-hosted form with essential faces
converges at 3/2 in the $W$ norm and first order in the largest value (its
data sit on half cells). A high-order `hodge_star` cures that: in the study in `reports/hodge-laplacian`,
1-forms with `galerkin` converge at about 3.7 (order 4) and 5 to 6 (order 6),
with `collocation` at 2.5 and 3.5. With `scheme: discrete-geometric` the largest error of
a 1-form with natural data is first order on the wall edges that end in a
corner (the $W$ norm stays second order).
Eigenvalues converge at second order. The heat flow of a mode converges at
the same spatial orders, and in time at the order of the method: 2 for
`implicit-midpoint`, `crank-nicolson` and `sdirk2`, 3 for `sdirk3`, with steps
far above the explicit stability limit.

The examples are in `configs/hodge-laplacian/`: `poisson-2d.yaml` (steady
0-form, second order in the mesh size), `poisson-1form-mixed-2d.yaml` (a
mixed 1-form through the Hodge-dual route), `poisson-coefficients-2d.yaml`
(variable conductivity), `eigen-2d.yaml` (the six lowest
eigenvalues, errors below 0.4 % at $32^2$), `eigen-1form-3d.yaml` (1-forms in
a cube with one harmonic form), `eigen-1form-annulus-2d.yaml` (1-forms in a coaxial line, relative
errors below $10^{-4}$), `cavity-layers-2d.yaml` (the modes of a cavity
half filled with a dielectric), `heat-2d.yaml` (implicit midpoint) and
`heat-mode-1form-2d.yaml` (the exact decay of a 1-form mode with SDIRK3).

## Metriplectic models

A model without `type` (or with `type: metriplectic`) is assembled from
brackets and functionals:

$$
x_t = \sum_i J_i(x)\,\nabla H + \sum_j M_j(x; \nabla H)\,\nabla S .
$$

```yaml
model:
  poisson_brackets: [{type: born-infeld}]   # one or more Poisson brackets
  metric_brackets: []                       # optional
  hamiltonian: {type: maxwell}
  entropy: {}                               # required with metric brackets
```

The brackets declare the state variables, the Hamiltonian checks that the
variables it reads exist, and every component binds to the assembled state.
A Hamiltonian may own a boundary constraint (Maxwell's conducting walls); the
system then applies it to the initial state, to every tendency and to every
gradient, so the bracket acts as $P J P$ and stays skew. Statistics:
`energy`, `energy_change` (relative to the initial energy), `entropy` with an
entropy, and those of each component.

(scaled-variables)=
### Scaled variables

With a top-level block `scales` the solver works in non-dimensional
variables. Everything else in the configuration keeps its units, and so do the
output files:

```yaml
scales: {length: 5.0e6, depth: 750.0, buoyancy: 9.80616}   # thermal shallow water
scales: {length: 1.0, density: 1000.0, pressure: 1.0e+9}   # compressible Euler
scales: {length: 0.1, electric_field: 3.0e+6}              # Maxwell
```

Time is measured in $T = L/U$, with $U$ the velocity scale. In these variables the brackets
are unchanged, except that the Coriolis parameter becomes $fT$ (the inverse Rossby number); the
one other dimensionless number is in the Hamiltonian. The keys for thermal shallow water:

| Key | Meaning |
|---|---|
| `length` | $L$, for the mesh, positions and widths |
| `depth` | $H_0$, for $h$ and the topography |
| `buoyancy` | $g_0$, for $s = S/h$ |
| `velocity` | $U$; default: the wave speed $\sqrt{g_0 H_0}$ |
| `froude` | instead of `velocity`: $U = \mathrm{Fr}\sqrt{g_0 H_0}$ |
| `mixing_ratio` | $q_*$, for the waters of the [moist model](#moist-shallow-water); default: `q0` of the entropy |

The variables are $h/H_0$, $S/(H_0 g_0)$, $v/U$, $m/(H_0 U)$ and, in the moist
model, $Q_v$, $Q_c$ and $Q_r$ over $H_0 q_*$; other tracers keep their values. The Hamiltonian is

$$
\hat H = \int \frac{\hat h\,|\hat u|^2}{2} + \frac{1}{\mathrm{Fr}^2}\Big(\frac{\hat h \hat S}{2} + \hat S\,\hat b\Big),
\qquad \mathrm{Fr} = \frac{U}{\sqrt{g_0 H_0}},
$$

with the energy unit $H_0 U^2 L^n$ in $n$ dimensions. The moist model subtracts
$\int (L_v q_*/U^2)\,\hat Q_v$, with $L_v$ the `latent_energy`. The temperature
$\pi/(\mathrm dS_{tot}/\mathrm dS)$ is measured in $U^2/g_0$ and the moist entropy in $H_0 g_0 L^n$.

The keys for {ref}`compressible Euler <compressible-euler-model>`:

| Key | Meaning |
|---|---|
| `length` | $L$, for the mesh, positions and widths |
| `density`, `pressure` | $\rho_0$ and $p_0$ |
| `velocity` | $U$; default: $\sqrt{p_0/\rho_0}$ |
| `mach` | instead of `velocity`: $U = \mathrm{Ma}\,c(\rho_0, p_0)$, with $c$ the sound speed of the equation of state |
| `temperature` | $T_0$; default: $U^2/c_v$, which makes the specific heat 1 |

The variables are $\rho/\rho_0$, $m/(\rho_0 U)$ and $s/(\rho_0\sigma_0)$ with
$\sigma_0 = U^2/T_0$, which is $c_v$ by default. The Hamiltonian keeps its form with the energy
per mass $\hat e(\hat\rho, \hat\eta) = e(\rho_0\hat\rho, \sigma_0\hat\eta)/U^2$ and the energy unit
$\rho_0 U^2 L^n$. This $\hat e$ is an equation of state of the same type with other constants (pressures
over $\rho_0 U^2$, energies per mass over $U^2$, covolumes times $\rho_0$), and they hold the Euler number
$\mathrm{Eu} = p_0/(\rho_0 U^2)$. Brackets and limiters read the pressure, the temperature
and the sound speed from it, so they need no factors of their own. The specific entropy keeps its zero, the state
$p = \rho = 1$ in the units of the configuration for the ideal gas.

The keys for [Maxwell's equations](#maxwells-equations) and
[dissipative electrodynamics](#dissipative-electrodynamics):

| Key | Meaning |
|---|---|
| `length` | $L$, for the mesh, positions and widths |
| `permittivity`, `permeability` | $\varepsilon_0$ and $\mu_0$; default: the Hamiltonian's `epsilon` and `mu`, required where these are profiles |
| `electric_field` | $E_0$; default 1 |
| `velocity` | $U$; default: the light speed $c_0 = 1/\sqrt{\varepsilon_0\mu_0}$ |
| `temperature` | $T_0$, with `internal_energy` only; default: its `reference_temperature` |

The variables are $D/(\varepsilon_0 E_0)$, $BU/E_0$ and $sT_0/(\varepsilon_0 E_0^2)$, and $\mathsf H$ is over
$\varepsilon_0 E_0 U$. The Hamiltonian is

$$
\hat H = \int \frac{|\hat D|^2}{2\,\varepsilon/\varepsilon_0} + \beta^2\,\frac{|\hat B|^2}{2\,\mu/\mu_0} + \hat u(\hat s),
\qquad \beta = \frac{c_0}{U},
$$

with the energy unit $\varepsilon_0 E_0^2 L^3$; $\hat u$ has the heat capacity $cT_0/(\varepsilon_0 E_0^2)$.
A velocity below $c_0$ suits conductors, where diffusion sets the time.
Set `electric_field` near the size of the field: without currents and dissipation it
only changes the absolute tolerance of the solvers.

For every model the initial condition, the Coriolis parameter, topography, `switch_width`, the bounds of
`mixing_ratios` and `step_limiter`, boundary states and segments, the constants of the entropy,
the times, rates,
viscosities and conductivities of brackets and forcings, `dt` and
`final_time` are converted when the run starts. The factors enter the
tendency only as constants of its expression graph, so derivatives of every order
(tangent, adjoint, second-order adjoint) are as exact as without
`scales`.

The solution is the same up to round-off (for shallow water and Maxwell without dissipation bit for bit when every scale is
a power of two and the method is explicit). Newton's method in the
`energy-conserving` step gains most, as the [next section](#solver-iterations-with-scales) shows. The solver tolerances and
the statistic `solver_residual` refer to the scaled variables. Their round-off is about $10^{-15}$, so
give `atol` a value such as `1e-14`; with a tiny `atol` a strict `rtol`
may ask for a residual below round-off, and the step then fails.

(solver-iterations-with-scales)=
#### Solver iterations with scales

Iterations per step over the first ten steps of six examples in SI units, without and with `scales`, for a relative
tolerance `rtol: 1e-9` and `atol: 0`. In parentheses: the Krylov iterations per step, each of which evaluates the
tendency once.

| Example | Scales | Newton, PETSc's increment | Newton | Picard | `sdirk2` |
|---|---|---|---|---|---|
| `double-vortex-ec` (Lie–Poisson) | no | 11.4 (138) | 3.1 (34) | 56.8 | 4.4 (40) |
|  | yes | 3.1 (34) | 3.1 (34) | 56.8 | 4.1 (26) |
| `double-vortex-curl-form-scaled` | no | 10.3 (145) | 2.0 (14) | 15.2 | – |
|  | yes | 2.0 (15) | 2.0 (16) | 15.2 | – |
| `double-vortex-moist-curl-form-scaled` | no | 10.3 (145) | 2.0 (16) | 22.1 | – |
|  | yes | 2.0 (16) | 2.0 (17) | 22.1 | – |
| `galewsky-curl-form-scaled` | no | fails | 2.0 (15) | 20.4 | – |
|  | yes | 2.0 (16) | 2.0 (16) | 20.2 | – |
| `riemann-water-shock-tube-scaled` | no | 20.4 (185) | 2.7 (16) | 16.3 | 5.1 (29) |
|  | yes | 2.8 (17) | 2.7 (16) | 16.2 | 4.5 (18) |
| `damped-cavity-scaled` | no | 2.3 (21) | 2.0 (13) | 6.7 | 4.0 (6) |
|  | yes | 2.0 (14) | 2.0 (14) | 7.0 | 4.0 (6) |

- **Newton's method** of the `energy-conserving` step, with PETSc's default increment, takes 4 to 7 times fewer iterations with scales on the double vortices and
  the water shock tube, at an equal or smaller error, and the Galewsky jet runs with scales only. The cause is its
  matrix-free Jacobian, a difference quotient $(F(K + h a) - F(K))/h$. PETSc's default increment is proportional to
  $\sqrt{1 + \lVert K\rVert}/\lVert a\rVert$: for the large numbers of SI units it is too small a part of $K$, and the
  quotient is mostly round-off. A tighter or looser linear solver does not change the number of Newton iterations.
- **The increment of GEMINA-DEC** (the column "Newton") is $10^{-8}\,\lVert K\rVert/\lVert a\rVert$, so that it does not depend on the units, and
  removes the difference. Near a state at rest, where $K$ is small, a hundredth of the state per step takes the place of $K$.
  `petsc: {options: "-ec_mat_mffd_err 1.49e-8"}` gives PETSc's. It does not replace the scales everywhere: the full water shock tube
  `riemann-water-shock-tube-scaled.yaml` stops after 11 steps in SI units with PETSc's increment, after 85 with this one, and runs to
  the end with scales. PETSc's type `ds`, relative to $K\cdot a$, is not used: it breaks down where that product is
  small and negative, as for linear waves.
- **`solver: picard`** takes the same iterations with and without scales, as it only evaluates the tendency.
- **`sdirk2`** has an exact or assembled Jacobian. Scales save about a third of its Krylov iterations on the
  vortex and the shock tube, and few Newton iterations. It was not run in curl form, whose exact linearization is dense: a step takes about half a minute.
- **Tolerances.** `atol` means the same for every scaled run. In SI units it can be too large: the default `atol: 1e-12` of
  `sdirk2` leaves an error of $3\cdot 10^{-6}$ in the damped cavity, whose $D$ is about $10^{-4}$, and round-off with
  scales. With `atol: 0` a tolerance of `1e-12` is below round-off for some scaled runs, which then fail. The cavity
  in SI units reaches `rtol: 1e-12` in 3 iterations per step but stops at the `1e-13` of its example.

The errors behind this comparison are those of the final state against a run with a tight tolerance, relative to
the change during the run; they are below $10^{-9}$ in every run of the table. The Lie–Poisson vortex runs with
`centered` transport here: with `upwind` the equations of the implicit step have several solutions, because the
upwind side is decided by the sign of a velocity that is part of the solution. Newton's method and the Picard iteration then
converge to different ones, 0.8% of the change apart after ten steps.

`python -m gemina_workflows.scales_study --out runs/scales-study` (in `workflows/`) repeats the
study, with more tolerances and the errors.

`scales` works for runs in time of the metriplectic models: `lie-poisson`, `curl-form` and `born-infeld` with every
Hamiltonian, metric bracket and forcing of this page. `prescribed-advection` and `hodge-laplacian` refuse it.

## Maxwell's equations

The `born-infeld` bracket with the `maxwell` Hamiltonian:

$$
D_t = d\,\mathsf H,\qquad B_t = -d\,\mathsf E,\qquad
\mathsf E = \frac{\partial H}{\partial D} = P \star_{1/\varepsilon} D,\qquad
\mathsf H = \frac{\partial H}{\partial B} = \star_{1/\mu} B,
$$

with $H = \tfrac12\langle D, P\star_{1/\varepsilon} D\rangle + \tfrac12\langle B, \star_{1/\mu} B\rangle$.
$D$ is a twisted 2-form and $B$ a straight 2-form (3D only); $\mathsf E$ is a
straight 1-form and $\mathsf H$ a twisted 1-form. The stars are DecLib++'s
diagonal material Hodge stars unless `hodge_star` picks others (below).

```yaml
mesh: {dim: 3, cells: [16, 16, 16], lengths: [1, 1, 1], periodic: false, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  hamiltonian:
    type: maxwell
    epsilon: 1.0                    # a number or a scalar profile (see Configuration)
    mu: {shape: sine, wavenumbers: [1, 0, 1], amplitude: 0.3, background: 1.5}
```

- `grid_mapping: straight-on-primal` is the Yee layout: $\mathsf E$ on primal
  edges, $B$ on primal faces, $D$ on the dual faces of the primal edges.
- A non-periodic axis has perfectly conducting walls unless `mesh.boundaries`
  [opens them](#maxwell-open-boundaries): $P$ zeroes
  $\mathsf E$ on the wall edges (tangential $\mathsf E = 0$) and the
  constraint keeps $D$ zero there. Walls need the Yee layout.
- Since $dd = 0$, $dB$ and the free charge $dD$ do not change. At walls the
  surface charge does change (as it physically should), so `charge_drift` is
  measured away from the walls.
- The bracket is skew and the system is linear and partitioned ($B$ is
  kicked, $D$ drifts), so all the staggered and energy-conserving methods
  apply.

**Hodge star.** `hodge_star` replaces the diagonal star, which needs an
orthogonal mesh, in the energy, the initial fields and the `current` forcing:

```yaml
mesh: {dim: 3, cells: [20, 20, 20], periodic: false, grid_mapping: straight-on-primal, stencil_width: 4,
       geometry: {type: wavy, amplitude: 0.04}}
model:
  hamiltonian:
    type: maxwell
    hodge_star: {scheme: collocation, order: 4}
    # or one block for each field (a missing one is the diagonal star):
    # hodge_star: {electric: {scheme: metric-averaged}, magnetic: {scheme: galerkin}}
```

The schemes and their keys are those of [`hodge-laplacian`](#hodge-laplacian). Two more keys belong to the electric star:

- `sparse_side`: with `primal`, the mass matrix $M$ of $\varepsilon\star$ is sparse and every
  evaluation of $\mathsf E$ is a solve; with `dual`, its inverse is sparse and $\mathsf E$ is explicit
  but for a solve on the wall edges, where the star couples them to others. The default is `dual`
  for `metric-averaged` and for `high-order` with `pam` or `full`, `primal` for the rest, whose dual
  versions are no better than second order. $\mathsf H$ never needs a solve.
- `tolerance`: the relative tolerance of those solves (1e-12). Energy is conserved to it.

What changes with another star than the diagonal one:

- **Walls** are an essential condition: $\mathsf E$ solves $(PMP)\mathsf E = P D$. With
  $\mathsf E = P M^{-1} D$ the energy would be conserved too, but the order would fall to
  one or less on meshes that are not orthogonal. With a `galerkin` star the solve uses DecLib++'s approximate
  inverse of the mass matrix as its preconditioner, with the others the diagonal.
- **$D$ holds what $M$ gives for the edge integrals of $\mathsf E$**: for the stars that are mass matrices these are
  weighted integrals, not fluxes through dual faces. So `error_D` means something else for each star;
  compare stars with `error_fields` (below). The initial $D$ and a `current` are discretized in the same way.
- **`cfl`** is scaled by the largest frequency of the discrete equations (a power iteration at the start),
  so Störmer–Verlet is stable up to $1/\sqrt 3$ with every such star, as on cubes with the diagonal one.
- `high-order` stars need constant `epsilon` and `mu`; `collocation` takes profiles.
- **Jumps of the material** can lie anywhere with the `diagonal`, `metric-averaged` and `collocation` stars on boxes, `stretched`
  meshes and the `annulus`. An edge and its dual face span a box one cell wide; where a coefficient jumps in it, the star takes the average of
  layers there, harmonic along the edge of the arithmetic means across it, with the exact fraction of each side (for `mu` a face and its
  dual edge). An interface normal to a grid axis then keeps second order, also with the high-order stars; one at an angle
  to the axes is first order. (Where a field has a kink inside a cell, its mean over the cell is $O(h)$ from its value in the middle, which
  shows as order 1.5 in `error_B`; the fields on either side are of second order.) Where the coefficient is smooth it is read at the point. The `galerkin` stars integrate it over each cell: put
  the interfaces on grid planes for them, and on `wavy` and other skewed meshes for all stars.
- `mesh.grid_mapping` must be `straight-on-primal`.
- The implicit Runge–Kutta methods solve each stage for $\mathsf E$ and take every star, without metric brackets
  ([Time integration](time-integration.md)). With `dissipative-em` they need a sparse matrix, so they
  refuse stars whose $\mathsf E$ is a solve. The staggered and energy-conserving methods take every star.
- `dissipative-em` weighs its terms with the same stars unless its own `hodge_star` block names others
  (see [Dissipative electrodynamics](#dissipative-electrodynamics)).

(maxwell-open-boundaries)=
**Open boundaries.** `mesh.boundaries` lets waves leave through a face, and enter through it:

```yaml
mesh:
  dim: 3
  periodic: [false, true, true]
  grid_mapping: straight-on-primal
  boundaries:
    default: slip-wall                      # a perfectly conducting wall (default)
    x-low: {type: inflow, moving: true, state: {name: plane-wave, params: {wavenumbers: [1, 0, 0]}}}
    x-high: transmissive
```

- `transmissive` is the first-order absorbing (Silver–Müller) condition
  $\mathsf H_t = Y\,n\times\mathsf E$, $Y = \sqrt{\varepsilon/\mu}$, which every wave obeys that leaves along the normal $n$.
- `inflow` asks the same of the difference to a given wave: the fields $E$ and $H$ of `state` enter, and what comes from
  inside leaves. Without `state` the wave is that of the run's initial condition. With `moving: true` it is taken at the time of the
  stage, and otherwise at $t = 0$.
- A wave that meets the face at the angle $\theta$ to the normal is **reflected** with the amplitude
  $(1 - \cos\theta)/(1 + \cos\theta)$: 0.8 % at 10°, 3 % at 20°, 7 % at 30°, 17 % at 45° and 33 % at 60°, whatever the grid. Put the
  faces where the waves arrive steeply. In `open-dipole.yaml`, a dipole at the centre of a cube, 1 % of the radiated
  energy is still in the box when the pulse has left.
- **Energy.** The field loses $\mathsf E^T K\,\mathsf E \ge 0$ per unit time through the open faces, exactly, with a symmetric matrix $K$
  ([Theory](../theory/discrete-brackets.md#open-faces-of-maxwells-equations)). `boundary_energy_rate` is the power through the faces, with that
  of the incoming waves.
- **Order.** Second order with the second-order stars. With stars of order 4 and a wave at 45°, `error_fields` falls from 1.1e-3 to
  1.4e-4 (`collocation`, order 3.0) and from 5.1e-4 to 4.6e-5 (`galerkin`, order 3.5) from 20 to 40 cells per wavelength.
- **Methods.** Use `leapfrog-ohmic`, which takes the waves that leave implicitly at the cost and with the step of `yee`, with or without a
  conductor ([Time integration](time-integration.md)). The Runge–Kutta and energy-conserving methods work too. The other
  staggered methods refuse open faces.
- **Limits.** A face is of one type as a whole. The star needs a boundary mass matrix, which `high-order` has with `variant: sbp` only.
  `inflow` works on boxes, `stretched` meshes and the annulus, `transmissive` on every mesh. A medium may vary along the face, but
  waves are absorbed at the rate of the local $Y$ only. In a conductor at the face the condition is that of the medium without losses.

Errors at $t = 0.2$ (`blanes-moan-prk4`, CFL 0.5): the $(1,1,1)$ mode of a box with walls on the `wavy` mesh above,
and a plane wave in a periodic box with equal cells:

| Mesh | Star | `error_fields_E`, coarse and fine | `error_fields_B` | Order of $E$, $B$ |
|---|---|---|---|---|
| `wavy`, walls, $10^3$ and $20^3$ | `galerkin` | 7.86e-3, 2.07e-3 | 6.47e-3, 1.71e-3 | 1.9, 1.9 |
| | `metric-averaged` | 5.82e-3, 1.65e-3 | 6.33e-3, 1.97e-3 | 1.8, 1.7 (1.9 from $30^3$ to $40^3$) |
| | `collocation`, order 4 | 5.38e-3, 7.42e-4 | 9.97e-3, 1.34e-3 | 2.9, 2.9 |
| periodic box, $8^3$ and $16^3$ | `high-order`, `full` | 2.60e-3, 1.70e-4 | 3.18e-3, 2.04e-4 | 3.9, 4.0 |
| | `collocation`, order 4 | 2.22e-3, 1.44e-4 | 2.71e-3, 1.72e-4 | 3.9, 4.0 |
| | `galerkin`, order 4 | 3.64e-4, 6.41e-6 | 4.44e-4, 7.67e-6 | 5.8, 5.9 |

Initial conditions. Most are exact solutions in a uniform medium, so the
statistics include `error_D` and `error_B`; in an inhomogeneous medium they
only start the run. `matched-pulse`, `layered-pulse` and `layered-cavity`
are exact in their varying medium. All but `annulus-mode` are solutions on the box, so on a
mesh that is not a map of the box to itself (an annulus, for example) they only start the run too,
without error columns.

- `plane-wave` (each axis periodic, open at both faces, or between conducting walls normal to the
  polarization): `wavenumbers` (default `[1, 0, 0]`; integers but on open axes),
  `polarization` (projected perpendicular to $k$), `amplitude` (1), `phase`
  (0), `epsilon` (1), `mu` (1), the damping keys (see the next section),
  `discrete_wavenumber` (below) and `reflected_at`: the open face (`x-high`, for example) that the
  wave leaves through, which adds the wave that the absorbing condition reflects there. The fields are then exact
  with that face `transmissive` and the other open faces `inflow` with `moving: true`.
- `cavity-mode` (walls on every axis): `modes` (default `[1, 1, 0]`, at least
  two nonzero), `polarization` (projected perpendicular to $k$), `amplitude`,
  `epsilon`, `mu`, the damping keys, `temperature`, `discrete_wavenumber`
  and `current`: the block of a `current` forcing whose profile times
  direction has the mode's shape (checked at $24^3$ points; for the
  $(1, 1, 0)$ mode `profile: {shape: sine, wavenumbers: [0.5, 0.5, 0]}`,
  `direction: [0, 0, 1]`). The mode amplitude $(e, \eta)$ then follows the
  modal equations $\varepsilon e' = k^2\eta - a e - c\,g(t)$,
  $\mu\eta' = -e - b\eta$ ($a = \hat C_{jj} + \hat C_{HH}k^2$,
  $b = \hat C_{EE}k^2$), solved exactly: a closed-form matrix exponential and
  Duhamel's integral by 8-point Gauss–Legendre quadrature.
- `electrostatic`: the field of the charge
  $\rho_0\prod_a \sin(k_a x_a)$ ($k_a = 2\pi n_a/L_a$ periodic,
  $\pi n_a/L_a$ between walls), $E = -\nabla\varphi$, $\mathsf H = 0$, decaying
  as $e^{-\sigma t/\varepsilon}$ in a conductor: `wavenumbers` (`[1, 1, 1]`),
  `amplitude` $\rho_0$ (1; 0 starts a field-free run without an exact
  solution), `epsilon`, `conductivity`, `temperature` and `discretization`:
  `potential` (default) sets $\mathsf E = -d\varphi$ on the primal edges and
  $D = \star_\varepsilon \mathsf E$, so $d\mathsf E = 0$ exactly and the state is
  static to round-off (every edge decays exactly with Ohmic conduction);
  `flux` takes the face flux of $\varepsilon E$, which is not curl-free on the
  grid (an $O(\Delta x^2)$ $B$ appears and oscillates).
- `current-driven` (periodic box): the fields a current
  $J = g(t)P(x_a)\,d$ drives from rest, $d$ normal to the axis `axis`. $P$ is
  expanded in `modes` (512) Fourier terms, each solved with the modal
  equations; the constant term is the uniform current of a conductor. Keys:
  `current` (the forcing's block, through a YAML alias), `axis`, `epsilon`,
  `mu`, the damping keys, `modes`, `temperature`, `discrete_wavenumber`.
- `matched-pulse`: a Gaussian pulse in an impedance-matched medium
  $\varepsilon = \mu = n(x_a)$, which does not reflect: in the travel time
  $\tau = \int n\,dx$ it is the vacuum pulse. Keys: `index` (a number or a
  profile, the Hamiltonian's again), `axis`, `polarization`, `center`, `width`
  (in travel time), `amplitude`, `direction` (±1). The axis is periodic, or open at both faces.
- `layered-pulse`: a Gaussian pulse in a periodic two-layer dielectric (a
  `step` profile given again as `epsilon`), with every reflection and
  transmission summed exactly by the method of images (Fresnel coefficients
  $(Z_2 - Z_1)/(Z_2 + Z_1)$ and $2Z_2/(Z_2 + Z_1)$ for $E$). Keys: `epsilon`,
  `mu`, `axis`, `polarization`, `center`, `width`, `amplitude`, `direction`;
  the pulse must start 7 widths from the interfaces.
- `layered-cavity`: a conducting box half filled with a dielectric (a `step`
  profile touching one $x$ wall), $E_z = X(x)\sin(k_y y)\cos\omega t$ with
  $X'' + (\varepsilon\omega^2 - k_y^2)X = 0$ in each layer, $X$ and $X'$
  continuous. `root` (1) picks the frequency in increasing order (root 1 is
  the fundamental, evanescent in the low-$\varepsilon$ layer when the contrast
  is large), `mode_y` (1), `amplitude`. With `polarization: te` and a periodic $z$ axis the magnetic field is along $z$,
  $\mathsf H_z = Y(x)\cos(k_y y)\cos\omega t$, and $E$ crosses the interface, where $Y'/\varepsilon$ is continuous. If the
  interface is off the grid planes, look at `error_B`: the exact $E$ of the edges across it is not integrated exactly.
- `annulus-mode` (`geometry: annulus`): a standing wave between two conducting cylinders,
  built from $u = R(r)\,g(\nu(\theta - \theta_0))$ with $R$ a combination of the Bessel functions
  $J_\nu(kr)$ and $Y_\nu(kr)$ and $\omega = k/\sqrt{\varepsilon\mu}$. `polarization: tm` (default) is
  $E = u\cos(\omega t)\,\hat z$ with $u = 0$ on the walls; `te` is $H = u\cos(\omega t)\,\hat z$ with
  $\partial_n u = 0$ there, whose $E$ lies in the plane, and needs a periodic $z$ axis. The angle
  may be periodic (a full ring) or end at conducting radial walls. `tem` is the wave of a coaxial cable,
  $E = \cos(kz)\cos(\omega t)\,\hat r/r$ with $k = 2\pi m/L_z$, in a full ring with a periodic $z$ axis; with `mode: 0` it is the static
  harmonic field between the walls. Where both $z$ faces are open, the wave travels up the cable. Keys: `mode` (1; half waves
  between radial walls, whole waves around a ring; 0 is allowed for `te` and `tem`), `root` (1: which $k$, in increasing
  order), `amplitude` (1), `epsilon` (1), `mu` (1).

With `discrete_wavenumber: true` (polarization along a coordinate axis) a
single mode's $k^2$ becomes the Yee grid's
$K_h^2 = \sum_a (2/\Delta x_a)^2 \sin^2(k_a\Delta x_a/2)$ and $\mathsf H$ is
scaled by $\prod_{a\ne c}\mathrm{sinc}(k_a\Delta x_a/2)$: the fields are then
the exact solution of the semi-discrete equations and only the time error
remains, down to round-off: these fields and the `current` forcing are integrated over
the faces by 7-point Gauss quadrature.

The initial fields are the face fluxes of $\varepsilon E$ and $\mu H$ in a
uniform medium. Where `epsilon` (or `mu`) is a profile, $D$ is
$\star_\varepsilon$ applied to the edge integrals of $E$ (and
$B = \star_\mu \mathsf H_h$), so that $\star_\varepsilon^{-1} D$ returns those
integrals: the flux of $\varepsilon E$ over a dual face that straddles a jump
samples $\varepsilon$ at the jump and converged at order 1/2 on the layered
cavity; this converges at order 2 (`error_D` 1.9e-3, 4.8e-4, 1.2e-4 on
$n^2\times4$ cells, $n$ = 16, 32, 64).
Statistics: `electric_energy`, `magnetic_energy`, `max_divB` (largest
$|dB|$), `charge_drift` (largest change of $dD$).

With an exact solution on the Yee layout, four more columns measure the errors
$\delta\mathsf E$ from the edge integrals of the exact $E$ and $\delta B$ from the face fluxes of the exact $B$. They use the
norm $\|(\mathsf E, B)\|^2 = \int \varepsilon |E|^2 + |B|^2/\mu$ of the Whitney interpolants (second-order Galerkin
mass matrices) whatever `hodge_star` is, so they compare stars:

- `error_fields`: $\|(\delta\mathsf E, \delta B)\|/\|(\mathsf E, B)\|$;
- `error_fields_E` and `error_fields_B`: the parts $\|(\delta\mathsf E, 0)\|$ and $\|(0, \delta B)\|$ over the same
  $\|(\mathsf E, B)\|$. `error_D` and `error_B` divide by the size of one field, which passes through zero twice per
  period in a standing wave;
- `error_linf_E`: the largest $|\delta\mathsf E|$ over the length of its edge.

Errors at $t = 0.4$ of `annulus-mode` (`mode: 1` unless given) for radii 1 and 2 (`blanes-moan-prk4`, CFL 0.5),
with $n$ cells across the gap, $n$ in a quarter circle and 4 along $z$:

| Domain and mode | Star | `error_fields`, $n = 8$ and 16 |
|---|---|---|
| quarter, `tm` | diagonal | 1.01e-2, 2.55e-3 |
| quarter, `te`, $z$ periodic | diagonal | 6.58e-3, 1.66e-3 |
| quarter, `te`, $z$ periodic | `metric-averaged` | 6.58e-3, 1.66e-3 |
| quarter, `tm` | `galerkin` | 9.85e-3, 2.46e-3 |
| ring, `te` | diagonal | 1.06e-3, 2.65e-4 |
| ring, `te`, `mode: 0` | diagonal | 1.20e-2, 3.00e-3 |

All converge at second order. Example: `configs/maxwell/quarter-annulus.yaml`.

Measured spatial convergence (`kahan-li8`, CFL 0.2, $t = 0.2$; the temporal
error is negligible):

| Cells | plane wave `error_D` | cavity `error_D` |
|---|---|---|
| $8^3$ | 5.61e-2 | 1.33e-2 |
| $16^3$ | 1.41e-2 | 3.33e-3 |
| $32^3$ | 3.53e-3 | 8.34e-4 |

Both converge at second order. Examples: `configs/maxwell/plane-wave.yaml`
(Störmer–Verlet), `cavity.yaml` (`leapfrog-me4`) and
`dielectric-cavity.yaml` (fourth-order energy-conserving in an inhomogeneous
medium).

The test problems X1 to X19 (see the
[plan](https://github.com/celdredsandia/GEMINA-DEC/blob/main/plans/mtswe-maxwell-test-problems.md) for setups and references) have
one config each in `configs/maxwell/`. Measured errors of the inviscid ones
at the configs' resolutions:

| Config | Problem | Measured |
|---|---|---|
| `electrostatic-equilibrium.yaml` | static charge, potential IC | `error_D` 4e-16 at $t = 2$ (`flux`: 7e-2) |
| `yee-dispersion.yaml` | plane wave, discrete wavenumber | 5.6e-3 and 1.4e-3 at CFL 0.1 and 0.05 (the time error); 0.62 against the continuum wave (8 cells per wavelength) |
| `fresnel-slab.yaml` | pulse through an $\varepsilon = 4$ slab | 0.285, 0.080, 0.020 at 256, 512, 1024 cells |
| `high-contrast-slab.yaml` | the same with $\varepsilon = 100$ | 1.2e-2 at 2048 cells, $t = 3$ |
| `matched-graded.yaml` | $\varepsilon = \mu$ from 1 to 100 | 2.2e-3 at $t = 10$ |
| `matched-slab.yaml` | matched slab, $n = 4$ | 2.0e-2 at $t = 1.4$ (512 cells) |
| `layered-cavity.yaml` | half-filled cavity, $\varepsilon = 4$ | second order (above) |
| `high-contrast-inclusion.yaml` | dielectric cube, $\varepsilon = 100$ | energy to the solver tolerance, $dB$ 2e-17 |
| `current-sheet.yaml` | radiating current sheet | 2.6e-2 and 6.4e-3 at 256 and 512 cells |
| `driven-cavity-resonance.yaml` | cavity driven at resonance (Yee) | 3.7e-2 at $t = 5$, $16^3$: the phase error $(\omega - \omega_h)t$ |
| `hertzian-dipole.yaml` | Gaussian dipole pulse in a PEC box | `charge_balance` 1e-19; exact fields in [Reference solutions](reference-solutions.md#maxwell-problems) |
| `open-oblique-wave.yaml` | wave through open faces at 45°, with its reflection | 6.6e-3 at $t = 1$ ($32^2$ cells) |
| `lossy-cavity.yaml` | standing wave with conduction, magnetization relaxation and heat conduction | shadow energy to 1e-12 |
| `magnetized-conductor.yaml` | a plane wave in a medium that conducts current and heat along one oblique direction | shadow energy to 1e-12 |
| `hall-conductor.yaml` | a wave along a strong magnetic field: the Hall current turns its polarization | shadow energy to 1e-12 |
| `cooled-conductor.yaml` | a conductor heated by a decaying wave and cooled through two of its walls | shadow energy less `wall_heat` to 1e-12 |
| `heat-conduction-high-order.yaml` | heat conduction alone, `heat_form: potential` with a fourth-order star | internal energy to 1e-12 |
| `cavity-implicit.yaml` | standing wave on a stretched grid at 5 times the explicit step | energy to 1e-12 |
| `open-dipole.yaml` | dipole pulse in a box with absorbing faces | 1e-3 of the radiated energy left at $t = 3$ |

## Dissipative electrodynamics

The `dissipative-em` metric bracket adds Ohmic conduction, heat conduction,
the thermoelectric cross effect, and magnetization and polarization
relaxation to Maxwell's equations. The state gains the entropy density $s$, which the `maxwell`
Hamiltonian declares when it has an `internal_energy`:

```yaml
mesh: {dim: 3, cells: [16, 16, 16], lengths: [1, 1, 1], periodic: true, grid_mapping: straight-on-primal}
model:
  poisson_brackets: [{type: born-infeld}]
  metric_brackets:
    - type: dissipative-em
      coefficients: hat               # or ottinger
      conductivity: 2.0               # C_jj
      heat_conduction: 0.1            # C_qq
      thermoelectric: 0.0             # C_qj, needs C_qj^2 <= C_qq C_jj
      magnetization_relaxation: 0.005 # C_HH
      polarization_relaxation: 0.005  # C_EE
      heat_law: coefficients          # or fourier: heat_conduction is the conductivity of Fourier's law
      heat_form: weighted             # or potential: heat conduction at the order of the star
      temperature: edges              # or vertices: the fields don't feel a T that varies, with any star
      # hodge_star: {scheme: galerkin} # default: the stars of the energy
  hamiltonian:
    type: maxwell
    internal_energy: {heat_capacity: 1.0, reference_temperature: 1.0}
  entropy: {type: total-entropy}
```

The equations, with $\mathsf E = \partial H/\partial D$, $\mathsf H = \partial H/\partial B$
and $T = \partial H/\partial s$, are

$$
\begin{aligned}
B_t &= -d\mathsf E - d\mathsf E^*, &
\mathsf E^* &= \hat C_{EE}\star d\mathsf H,\\
D_t &= d\mathsf H + d\mathsf H^* - J^*, &
\mathsf H^* &= -\hat C_{HH}\star d\mathsf E, &
J^* &= \hat C_{jj}\star\mathsf E + \hat C_{qj}\star dT,\\
s_t &= -d\,\mathcal S + \Pi, &
\mathcal S &= -\hat C_{qq}\star dT - \hat C_{qj}\star\mathsf E,
\end{aligned}
$$

with the entropy production
$T\Pi = (dT, \mathsf E)\cdot\hat C\,(dT, \mathsf E) + d\mathsf E\cdot\hat C_{HH}\,d\mathsf E
+ d\mathsf H\cdot\hat C_{EE}\,d\mathsf H \ge 0$.
The total energy is conserved exactly and the entropy never decreases, for
any coefficients and any state (see
[Discrete brackets](../theory/discrete-brackets.md#dissipative-electrodynamics)).

- **Internal energy.** $U = \sum_i V_i\,u(s_i/V_i)$ over the dual cells
  (one per primal vertex on the Yee grid), with
  $u(s) = c\,T_0 e^{s/c}$: a medium of constant volumetric heat capacity $c$
  (`heat_capacity`, default 1), so $T = T_0 e^{s/c} > 0$ for any $s$, and
  $s = 0$ at $T = T_0$ (`reference_temperature`, default 1). The initial
  temperature is the initial condition's scalar `T`, or $T_0$.
- **Coefficients** (default 0, which switches a process off). `hat` uses
  them as the $\hat C$ above. `ottinger` takes Öttinger's $C$ and uses
  $\hat C_{qq} = C_{qq}/T^3$, $\hat C_{qj} = -C_{qj}/T^2$,
  $\hat C_{jj} = C_{jj}/T$, $\hat C_{HH} = C_{HH}/T$,
  $\hat C_{EE} = C_{EE}/T$ with the local
  temperature. The thermoelectric coefficient must satisfy
  $C_{qj}^2 \le C_{qq}C_{jj}$.
- **Conductivity that varies in space.** `conductivity` takes a number or a profile block (the shapes of `epsilon`), which may be zero in
  places, such as `{shape: layers, axis: 0, interfaces: [0.25, 0.75], values: [0, 600, 0]}` for a slab in vacuum. The profile is a weight inside the star, so
  the current keeps the order of the star where it is smooth. The conductor can end inside a cell, as for
  `epsilon`: an edge takes the mean of the profile over its dual face. With `ottinger` the profile is $C_{jj}$. It
  does not combine with `thermoelectric`. On non-orthogonal meshes a jump needs `galerkin` or collocation with
  `metric_stencil: split`; the averaged stencils refuse it, because they are no sums of squares there.
- **Coefficients that vary in space or with the direction.** `heat_conduction`, `magnetization_relaxation` and `polarization_relaxation`
  take a profile block too, and every one of the four a tensor. `{tensor: [1, 2, 3]}` has the values along $x$, $y$ and $z$ (along the
  grid lines on orthogonal mapped meshes), `{tensor: [xx, xy, xz, yy, yz, zz]}` is a symmetric matrix, and
  `{parallel: 10, perpendicular: 0.1, direction: [1, 1, 0]}` is a medium that conducts better along one direction, such as a strongly magnetized
  plasma. An optional `profile` block inside multiplies the tensor. All are weights inside the star, like the profile of `conductivity`.
  - The `galerkin` and `metric-averaged` stars take every tensor. The diagonal and collocation stars take three entries, not a matrix with entries off the diagonal.
  - Entries along the axes may be zero, a matrix must be positive definite. `polarization_relaxation` must be positive everywhere where it is no
    number, because the inverse star has its inverse.
  - A jump of `heat_conduction` inside a cell is averaged as for `epsilon`. The two relaxations expect smooth profiles.
  - They do not combine with `thermoelectric`. `leapfrog-ohmic` takes all of them. Example: `configs/maxwell/magnetized-conductor.yaml`.
- **Hall current.** `hall_conductivity: {value: 3.0, direction: [0, 0, 1]}` adds the current $\sigma_H\,b\times E$ of a medium in a strong
  magnetic field along $b$ (`direction`, of any length); an optional `profile` block multiplies it, and `value` has either sign. The matrix of
  this current is skew to round-off for every star and mesh, so it takes no energy from the fields and makes no entropy. The field $b$ is given; it is not the $B$ of the state.
  - With the `metric-averaged`, `galerkin` and `collocation` stars the current has the order of the star, also on curved meshes. With the other stars, and on
    `rough` and `perturbed-line` meshes, it is second order.
  - `leapfrog-ohmic` solves it together with the other losses of $D$ (not with `conduction: exact`). It needs `coefficients: hat`. Example: `configs/maxwell/hall-conductor.yaml`.
- **Heat law.** With `heat_law: coefficients` (the default) and constant $\hat C_{qq}$ the heat flux is
  $-\hat C_{qq}T\,\nabla T$. `heat_law: fourier` takes `heat_conduction` as the conductivity $\kappa$ of
  Fourier's law, heat flux $-\kappa\nabla T$, instead: $c\,T_t = \kappa\Delta T$ in a medium without fields. It
  does not combine with `thermoelectric`.
- **Form of the heat conduction.** `heat_form: weighted` (the default) has a mean temperature inside the star and is second order with
  every star. `heat_form: potential` takes the gradient of $\varphi(T)$ with $\varphi'$ the conductivity, for each heat law and both
  kinds of coefficients, and keeps order 4 with `{scheme: collocation, order: 4}` on uniform periodic grids (24 cells per wave:
  error $4\cdot10^{-5}$ instead of $10^{-2}$). Energy is conserved as before. The entropy grows for certain with the diagonal star, where the two forms
  are close, and with `ottinger` coefficients. With the others it can fall where the grid does not resolve the temperature, such as at a jump, so keep `weighted` there.
  It does not combine with `thermoelectric`. `leapfrog-ohmic` solves the same equations. Example: `configs/maxwell/heat-conduction-high-order.yaml`.
- **Hodge star.** The terms use the stars of the energy: the electric one for Ohmic and heat conduction and
  polarization relaxation, the magnetic one for magnetization relaxation. A `hodge_star` block in the
  bracket (the same keys as in the energy) picks others. Energy conservation, symmetry and the growth of
  the entropy hold for every star. On non-orthogonal meshes the bracket needs a star other than the diagonal one, like the
  energy.
  - With the diagonal star the fields do not depend on $T$ when the `hat` coefficients are constant. With
    any other star they feel a temperature that varies in space, by $O(h^2)$, so orders above two hold
    only where $T$ is nearly uniform, unless `temperature: vertices` is set.
  - Polarization relaxation needs the inverse of the star's mass matrix, one more solve per evaluation
    where E is a solve.
- **Where the temperature sits.** `temperature: edges` (the default) takes one mean temperature per edge and face.
  `temperature: vertices` splits the star's mass matrix by vertices and gives each part the temperature of its vertex, which cancels
  exactly: with `hat` coefficients and without the thermoelectric effect the fields don't depend on $T$, with any star. Use it with
  a star of order 4 or 6.
  - A step costs about the same with collocation stars on orthogonal meshes and about twice as much on others. With the Galerkin
    stars it costs 10 to 20 times as much, because they integrate over the cells anew in every application. Second-order stars gain
    little from it.
  - Heat conduction stays of second order (see `heat_form`). By Fourier's law and where $T$ varies tenfold, it is up to 1.8 times less accurate
    than with `edges`.
  - It takes every star but `high-order` (use `collocation`), and `discrete-geometric` only where DecLib++ can split it, which
    fails in 3D. On meshes that are not orthogonal the energy's collocation star enters with `metric_stencil: split`,
    whatever stencil the energy has: another star of the same order, which DecLib++ can split on every mesh. The Galerkin stars need `mesh.stencil_width` of the order plus one.
  - Polarization relaxation takes up to three solves with the star's mass matrix per evaluation instead of one.
- **Heat through the walls.** `heat_walls` in the bracket's block names the faces that exchange heat; the others are adiabatic. It needs `heat_conduction`.

  ```yaml
  heat_walls:
    x-low: {temperature: 2.0}                  # the wall keeps this temperature
    x-high: {heat_flux: 0.3}                   # heat per area and time, positive into the domain
    y-low: {temperature: 1.0, transfer: 5.0}   # the flux transfer (temperature - T)
  ```

  - Each value is a number or a profile block. The vertices of a wall with a given temperature have it from the start, whatever the initial condition.
  - The heat is a term beside the bracket, which stays closed. The statistic `wall_heat` is what has entered so far (the variable `Q_w` holds it vertex by vertex), and
    the energy less `wall_heat` is constant to round-off with `leapfrog-ohmic` (its `shadow_energy`), to the solver tolerance with `energy-conserving`, and to the order of the step with
    the explicit methods.
  - `leapfrog-ohmic` takes the walls in its implicit step of the temperatures, so a large `transfer` does not limit the step. `exact-ohmic` has no heat conduction. Example:
    `configs/maxwell/cooled-conductor.yaml`.
- **Walls.** Non-periodic axes have perfectly conducting, adiabatic walls (without `heat_walls`), or [open faces](#maxwell-open-boundaries), adiabatic too, whose
  waves heat nothing. At conducting walls
  no heat leaves the domain, and the Ohmic, thermoelectric and polarization
  fluxes are off on the wall edges (tangential $\mathsf E + \mathsf E^*$
  stays zero).
- **Time stepping.** The energy-conserving methods keep $H$ to the solver
  tolerance and treat a stiff conductivity implicitly; $H$ is not a
  polynomial, so give `quadrature_points` (4 is ample). Explicit Runge–Kutta
  methods work while $\hat C_{jj}\,dt/\varepsilon$ and the diffusion numbers
  are small. `leapfrog-ohmic` takes the waves explicitly and the losses implicitly, for coefficients of any size
  ([Time integration](time-integration.md)). The other staggered methods do not take metric brackets themselves, but can advance
  the waves in a `split` step, with `exact-ohmic` for the conduction. Examples: `configs/maxwell/conducting-slab.yaml` and
  `configs/maxwell/split-damped-wave.yaml`.
- **Polarization relaxation** multiplies $T$ (at the primal vertices) by
  the twisted 2-form $d\mathsf H$ (on the dual faces). DecLib++ has no
  straight-by-twisted wedge, so each dual face is identified with its
  primal edge, as the Yee grid allows, and $T$ is averaged over the edge's
  two end vertices.

Statistics: `entropy_production` $(S, S)$, and from the Hamiltonian
`internal_energy`, `min_T`, `max_T`.

**Momentum.** `momentum: true` in the `maxwell` block adds `momentum_x`, `momentum_y` and `momentum_z`, the components of
$\int \mathbf D\times\mathbf B\,dx$. On a periodic box of equal cells with a uniform medium they are constant without losses and sources, with
every star. With a conductor, what the fields lose is the momentum that the medium gains,
$\int\!\!\int(\rho\mathbf E + \mathbf J\times\mathbf B)\,dx\,dt$. Walls, and media that vary in space, take up their share too.

**External current.** The `current` forcing adds the current density of
Ampère's law, $D_t \mathrel{+}= -J$, with or without the metric bracket:

```yaml
model:
  forcings:
    - type: current
      amplitude: 20.0
      direction: [0, 0, 1]
      profile: {shape: gaussian, amplitude: 1.0, background: 0.0, width: 0.15}
      time: {shape: sine, frequency: 3.0, phase: 0.4}   # constant | sine | gaussian-pulse | ricker
```

The time shapes: `constant` ($g = 1$); `sine`,
$g = \sin(2\pi f t + \phi)$ (`frequency`, `phase`), times the smooth turn-on
$1 - e^{-(t/\tau)^2}$ with `ramp` $\tau > 0$; `gaussian-pulse`,
$g = e^{-z^2}$; and `ricker`, $g = -2z e^{-z^2}$, the time derivative of a
Gaussian, whose integral vanishes, so a non-solenoidal current leaves no
charge behind ($z = (t - \text{center})/\text{width}$). Each provides
$g'$ and $g''$ for the fourth-order staggered methods.

$J(x, t) = \text{amplitude}\; g(t)\, \text{profile}(x)\, \text{direction}$ is
discretized like $D$ (with the diagonal star, as fluxes through the dual faces), and is zero on the
edges of conducting walls. It changes the energy at the rate
$-\langle J, \mathsf E\rangle$ and the free charge at the rate $-dJ$. To
keep the budgets, the forcing adds two accumulators to the state (twisted
2-forms, zero at the start, written to the field files but read by
nothing): $Q_J' = J$, the charge the current has carried, and
$W_J' = \sigma J\mathsf E$ dof by dof, so $\sum W_J$ is its work. The
integrator advances them with the same stages as $D$, so $d(D + Q_J)$ does
not change to round-off and $H + \sum W_J$ keeps its initial value to the
integrator's accuracy (to the solver tolerance with the average vector
field method and `forcings: midpoint`). Statistics: `current_power`,
`current_work` ($\sum W_J$), `energy_balance`
($(H + \sum W_J - H_0)/|H_0|$), `current_charge` ($\max|dQ_J|$) and
`charge_balance` ($\max|d(D + Q_J) - dD_0|$ away from walls). Ohmic and
thermoelectric conduction move charge too, so `charge_balance` is zero only
without them. Integrators: any Runge–Kutta method, `split`, the
energy-conserving methods with `forcings: midpoint`, and every staggered
method: Yee and Störmer–Verlet, their compositions, and the fourth-order
`yee`, `stormer-verlet` and `leapfrog-me4`, which also use $J'$ and $J''$ (see
[Time integration](time-integration.md)). Example:
`configs/maxwell/driven-cavity.yaml`.

**Damped plane wave.** With constant `hat` coefficients the fields do not
depend on $T$ (unless $\hat C_{qj} \ne 0$ and $T$ varies), and
`plane-wave` gives the exact decaying mode when its `conductivity`,
`magnetization_relaxation` and `polarization_relaxation` match the
bracket's: $E, \mathsf H \propto e^{i k\cdot x + \lambda t}$ with
$(\varepsilon\lambda + \hat C_{jj} + \hat C_{HH}|k|^2)(\mu\lambda + \hat C_{EE}|k|^2) + |k|^2 = 0$.
Its `temperature` (a number or a profile) sets `T`. Measured spatial
convergence for `configs/maxwell/dissipative-plane-wave.yaml` on
$n \times n \times 4$ cells (RK4, $dt = 5\cdot 10^{-4}$, $t = 0.2$):

| Cells | `error_D` | `error_B` |
|---|---|---|
| $8^2\times 4$ | 5.85e-2 | 5.19e-2 |
| $16^2\times 4$ | 1.47e-2 | 1.29e-2 |
| $32^2\times 4$ | 3.67e-3 | 3.22e-3 |

The damped plane wave with $k = 2\pi(1, 1, 0)$ in a periodic unit box, for the stars of the energy and the bracket
($\hat C_{jj} = 2$, $\hat C_{HH} = \hat C_{EE} = 0.01$, uniform $T$, RK4, $t = 0.1$):

| Mesh | Star | Cells | `error_fields_E` | `error_fields_B` | Order of $E$, $B$ |
|---|---|---|---|---|---|
| box | `diagonal` | $8^3$, $16^3$ | 2.39e-2, 6.05e-3 | 2.05e-2, 5.15e-3 | 2.0, 2.0 |
| | `collocation`, order 4 | $10^3$, $20^3$ | 6.79e-4, 4.35e-5 | 4.38e-4, 2.77e-5 | 4.0, 4.0 |
| | the same, `diagonal` in the bracket | $10^3$, $20^3$ | 5.16e-3, 1.33e-3 | 2.78e-3, 7.43e-4 | 2.0, 1.9 |
| `wavy`, amplitude 0.04 | `metric-averaged` | $8^3$, $16^3$ | 2.39e-2, 6.33e-3 | 1.72e-2, 5.11e-3 | 1.9, 1.8 |
| | `galerkin` | $8^3$, $16^3$ | 3.04e-2, 7.86e-3 | 2.30e-2, 5.83e-3 | 2.0, 2.0 |
| | `collocation`, order 4 | $10^3$, $20^3$ | 2.29e-3, 2.01e-4 | 3.26e-3, 3.09e-4 | 3.5, 3.4 |

With Ohmic conduction alone and a Gaussian of $T$ on the box, `collocation` 4 goes from $10^3$ to $20^3$ cells at order
3.6 for temperatures between 1 and 1.5, and at order 2.2 between 1 and 6.

Second order, as for Maxwell without dissipation. The example itself runs
the energy-conserving method, whose `energy_change` stays at round-off.

The damping keys (`conductivity`, `magnetization_relaxation`,
`polarization_relaxation`) of `plane-wave`, `cavity-mode`, `electrostatic`
and `current-driven` must match the bracket's. Measured errors of the
dissipative test problems (energy-conserving method, configs in
`configs/maxwell/`):

| Config | Problem | Measured |
|---|---|---|
| `charge-relaxation.yaml` | charge decaying in a conductor (potential IC) | `error_D` 6.9e-7 at $t = 0.5$: time error only |
| `overdamped-plane-wave.yaml` | magnetic diffusion (slow real root) | 3.7e-3 (D), 1.0e-2 (B) at $t = 1$ |
| `thermoelectric-relaxation.yaml` | Seebeck relaxation from a temperature wave | budgets; linear solution in [Reference solutions](reference-solutions.md#maxwell-problems) |
| `damped-cavity.yaml` | damped cavity mode, discrete wavenumber | 7.5e-9 (D), 1.4e-6 (B) at $t = 2$ |
| `damped-cavity-scaled.yaml` | cavity with Ohmic loss in SI units, with [`scales`](#scaled-variables) | 1.3e-6 (D), 5.7e-5 (B) after one oscillation |
| `heat-conduction-box.yaml` | heat conduction between adiabatic walls | $T$ reaches the mean of its initial profile (1.044) |
| `uniform-current-conductor.yaml` | uniform current charging a conductor | 1.0e-8; `energy_balance` 5e-15 |
| `skin-effect.yaml` | oscillating current sheet in a conductor | 3.7e-2 and 9.0e-3 at 256 and 512 cells |
| `driven-damped-cavity.yaml` | cavity driven with Ohmic loss, discrete wavenumber | 6e-6 at $t = 10$ |

(lie-poisson-shallow-water)=
## Thermal shallow water (Lie–Poisson)

The `lie-poisson` bracket with the `thermal-shallow-water` Hamiltonian
(1D or 2D):

$$
H = \int \frac{|m|^2}{2h} + \frac{hS}{2} + S\,b,\qquad
u = \frac{m}{h},\quad
B_h = -\frac{|u|^2}{2} + \frac{S}{2},\quad
B_S = \frac h2 + b,
$$

with the momentum density $m$, the depth $h$, the entropy density
$S = h s$ ($s$ the buoyancy) and the topography $b$. Under
`grid_mapping: twisted-on-primal`, $h$, $S$ and $m$ are twisted $n$-forms on
the primal cells ($m$ with straight cotangent fibers), and $u$, $B_h$, $B_S$
are point values at the cell centres. For a gradient $(w, B_a)$ the bracket
gives

$$
m_t = -A w + \sum_a T_a^\dagger B_a - \rho f\times w,\qquad
a_t = -T_a w,
$$

where $T_a w = L_w a$ and $A w = L_w m$ are DecLib++'s Lie derivatives
(`declib::LieDerivative`) linearized in the direction $w$
(`LieDerivative::vector_field_jacobian`), and $^\dagger$ is DecLib++'s
pairing adjoint. Every linearization freezes its upwind sides and WENO
weights at the current state and $u$, so every block appears with its exact
negative adjoint: the bracket is skew for every reconstruction, energy is
conserved by the spatial discretization exactly, and the diamond terms
$T_a^\dagger B_a$ cancel the transport in the energy budget to round-off. At
$w = u$ the blocks are exactly the Lie derivatives $L_u a$ and $L_u m$ that
DecLib++ applies. Every scalar form of the model other than $m$ is
advected: $h$, $S$, the water densities of the moist model, and passive
tracers from `model.variables.tracers`. Densities conserve mass to round-off.

```yaml
mesh: {dim: 2, cells: [64, 64], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets:
    - type: lie-poisson
      transport: {reconstruction: weno3}      # default upwind; otherwise as in prescribed-advection
      per_variable: {S: {reconstruction: weno5}}  # optional: a scheme per variable (m included)
      momentum_advection: adjoint-fiber        # adjoint-fiber (default) | velocity-gradient
      coriolis: 6.147e-5                        # 2D: f, a number or a scalar profile; 3D: the vector 2 Omega
      coriolis_force: balanced                  # 2D: balanced (default without open boundaries) | pointwise, see below
      face_means: reconstruction                # or gibbs-duhem: exact total momentum, see below
      density: h                                # the density in the Coriolis force (default h, else rho)
      wall_cells: corrected                     # force beside slip walls: corrected (default) | compatible, see below
      open_condition: central                   # waves at open sides: central (default) | characteristic, see "Boundaries"
      mixing_ratios: {S: {carrier: h, lower: 0.0}}  # optional: S transported as S/h by h's mass flux
                                               # or entropy-conserving, see "Moist physics"
      # step_limiter: {default: {bounds: positive}}   # bounds in energy-conserving steps, see "Time integration"
  hamiltonian:
    type: thermal-shallow-water                 # or moist-thermal-shallow-water
    topography: 0.0                             # a number or a scalar profile, taken as means over the cells
  variables:
    tracers: [{name: q}]                        # optional passive densities
```

The `bound`, `bound_kappa` and `ratio_*` keys of a transport block are
DecLib++'s bound-preserving limiters of the upwind-biased reconstructions
(`FaceBound`, `RatioBounds`; see DecLib++'s user guide, "Bound-preserving
limiters"). With `bound: positive` every face value lies in
$[0, \kappa a_u]$, $a_u$ the sign-upwind density, so forward Euler (and SSP
Runge–Kutta) keeps densities nonnegative under $\kappa$ times the upwind
CFL condition. `mixing_ratios` maps a density $a$ to its carrier density
$\rho$ and optional global bounds `lower`, `upper` of $\sigma = a/\rho$:
$a$ is then transported as $\sigma$ by $\rho$'s mass flux (DecLib++'s
`MixingRatio`), each face ratio clipped into the local (`ratio_bounds:
local`), global or relaxed bounds, so that forward Euler also keeps
`lower` $\le \sigma \le$ `upper` and, with local bounds, the minimum and
maximum principle of $\sigma$, under $(1 + c)\kappa$ times the CFL condition
($c$ = `ratio_band`). For compressible Euler, `mixing_ratios: {s: {carrier:
rho}}` makes the transport keep the invariant domain $\rho > 0$,
$s \ge \sigma_{\min}\rho$. Where nothing is clipped the face value is the
density's own reconstruction, and a uniform ratio is carried exactly. The
carrier and the carried density need the same scheme apart from the
`ratio_*` keys. The limiter sits in the frozen face values, so $J$ stays
exactly skew and energy-exact. Measured: on the inviscid LeBlanc shock tube
(400 cells, WENO5, CFL 0.2, $t = 6$) plain WENO5 takes $s/\rho$ from its
initial range $[-17.88, -4.06]$ to $[-17.90, -3.79]$, while with
`bound: positive` and `mixing_ratios: {s: {carrier: rho}}` it stays in
$[-17.88, -4.06]$ to round-off. The bounds cover the transport only: the
viscous regularization's own updates are not limited (with it, both plain
and limited WENO5 fail on LeBlanc within 20 steps on this branch).

**Jets along the grid: a smooth upwind switch.** The pressure force takes a density at a face from the same
upwind side as its transport, as energy conservation asks. The transport multiplies that value by the velocity
through the face, the force does not. With `upwind_switch: sign` the force therefore jumps where that velocity
changes sign, and on a zonal jet, where it is zero, round-off decides the side. A smooth switch blends the values of the two sides,

$$
\bar a = \tfrac12(1 + s)\,a^- + \tfrac12(1 - s)\,a^+,\qquad s = \tanh(u_n/\delta)\ \text{ or }\ u_n/\sqrt{u_n^2 + \delta^2},
$$

with $\delta$ = `switch_width`, a velocity in the units of the model. The bracket holds $s$ at the current velocity
like the WENO weights, so skew-symmetry, energy, mass and the bounds of `mixing_ratios` are kept.

In shallow water the smooth switch `algebraic` is the default, for every reconstruction but the `centered` ones, which have no
upwind side, and first-order `upwind`, which is chosen for being monotone. Its width is 5% of the largest speed of the initial
state, and at least 0.2% of its largest wave speed $\sqrt{sh}$, for flows that start at rest. The run logs the width. The keys
change it:

| Keys of `transport` or `per_variable` | Switch |
|---|---|
| neither | `algebraic`, measured width |
| `upwind_switch: tanh` or `algebraic` | that one, measured width |
| the same with `switch_width: 5.0` | that one, 5 m/s wide |
| `upwind_switch: sign` | the sharp switch |

A run measures the width of the state it starts from. To continue a run from its output with the same scheme, or to compare
runs with different initial states, set `switch_width`. The compressible Euler equations keep the sharp switch by default.

Measured on the steady double Galewsky jet (80 m/s, dry, without its perturbation) on $64 \times 48$ cells after 12800 s:
the relative L2 difference of the momentum between `ssprk3` and `rk4`, and the error of `rk4`. The widths in m/s are of `tanh`;
the default is `algebraic` with 4 m/s:

| Switch | WENO3: difference | WENO3: error | WENO5: difference | WENO5: error |
|---|---|---|---|---|
| sign | 5.5e-2 | 6.4e-2 | 3.4e-4 | 2.0e-2 |
| 1 m/s | 2.2e-4 | 4.1e-2 | 7.3e-5 | 1.4e-2 |
| default | 9.4e-5 | 1.6e-2 | 6.2e-5 | 1.2e-2 |
| 5 m/s | 8.3e-5 | 1.5e-2 | 6.1e-5 | 1.2e-2 |
| 20 m/s | 6.8e-5 | 1.3e-2 | 5.8e-5 | 1.1e-2 |

`centered` has 5.7e-5 and 1.1e-2. On the double vortex ($64^2$ cells, one day) widths from 1 to 16 m/s change the error of the
momentum by less than 5%. With the sharp switch use `weno5` for jets along the grid. A step of `rk4` with the default takes about
twice as long as with the sharp switch, since both sides of a face are reconstructed; `tanh` costs up to a third more still.

Momentum advection:

- `adjoint-fiber` (default): DecLib++'s `LieFiber::Adjoint`,
  $A = K_m - K_m^\dagger$ with $K_m w = d\,i_w m$ (fiber by fiber). In the
  continuum $K_m^\dagger = -(\nabla w)^T m$, so this replaces the fiber term
  of the covector Lie derivative by the adjoint of the transport. $A$ is
  skew already.
- `velocity-gradient`: DecLib++'s `LieFiber::Gradient`,
  $A = K_m + (\nabla w)^T m$ with the velocity gradient at the cell centres,
  applied as its skew part $\tfrac12(A - A^\dagger)$.

On smooth fields the two differ by a second-order amount (the measured
ratio of their difference from $16^2$ to $32^2$ cells is 4.25).

Bounded meshes work too, with the forms on the primal cells
(`twisted-on-primal`); see {ref}`lp-boundaries` for the boundary types. Next to
walls `velocity_order` is 2 or 4, the same for the momentum and every
advected quantity. Order 4 needs `wall_cells: corrected`, in shallow water, and does not
combine with `mixing_ratios: entropy-conserving` at open faces.

Both options and both orders work with open faces: a uniform flow stays uniform to round-off, and steady flows through `inflow` faces converge at
second order also on stretched and curved grids. With `inflow` faces take WENO5
with `velocity_order: 4`: a steady jet then has a third of the error it has with order 2. Take
[`open_condition: characteristic`](#lp-open-condition) where waves leave, and always behind `transmissive` faces with order 4: with the
default condition what those reflect can grow.

(moist-shallow-water)=
### Moist physics

`moist-thermal-shallow-water` adds the densities `Qv`, `Qc` and `Qr`
(vapour, cloud and rain water, $Q = h q$) and, with `latent_energy` $L$
(default 0), their latent energy: $H$ gains $-L\sum Q_v$ (measured from
vapour, so evaporation costs the thermal energy $L$ per mass of water).
Phase changes are a metric bracket that conserves this energy and raises an
entropy, and everything below works with `lie-poisson` and with `curl-form`:

| Component | Block | What it does |
|---|---|---|
| `moist-shallow-water` | `entropy` | the entropy of moist air and its saturation curve |
| `phase-change` | `metric_brackets` | condensation, evaporation of cloud and of rain, with latent heat |
| `shallow-water-viscosity` | `metric_brackets` | [viscosity and its heat](#shallow-water-viscosity), for dry flows too |
| `moist-diffusion` | `metric_brackets` | [heat conduction and diffusion of vapour](#moist-diffusion) |
| `rain-formation` | `forcings` | cloud above a threshold turns into rain |
| `saturation-adjustment` | a `split` group's method | takes `phase-change` as a step (`tau: 0` needs this or a `step_limiter`) |

```yaml
model:
  poisson_brackets: [{type: lie-poisson, coriolis: 6.147e-5}]    # or curl-form
  hamiltonian: {type: moist-thermal-shallow-water, latent_energy: 3.677e4}
  entropy: {type: moist-shallow-water, q0: 0.002, H0: 750.0}
  metric_brackets:
    - type: phase-change
      condensation: {tau: 0.0}               # cloud <-> vapour; 0: instantaneous
      rain_evaporation: {tau: 7200.0}        # optional: rain -> vapour
      initial_relative_humidity: 1.0         # optional: vapour from the discrete cell means
  forcings:
    - {type: rain-formation, rate: 2.5e-6, threshold: 1.0e-4}
```

**Entropy and saturation.** With the buoyancy $s = S/h$ and
$\pi = \delta H/\delta S = h/2 + b$, the entropy (Zerroukat and Allen's
moist physics) and its saturation curve are

$$
\mathcal S = \sum_c h\Big[\frac g\alpha(1 - y) - \frac{L}{q_0H_0}\,q_v^2\Big],\quad
y = e^{\alpha(1 - s/g)},\qquad
q_{sat} = \frac{q_0H_0}{2\pi}\,y = \frac{q_0H_0}{h + 2b}\,y ,
$$

with the temperature $\pi/y$. Vapour and cloud are in equilibrium, that is
the entropy of a cell at fixed energy and water is largest, exactly at
$q_v = q_{sat}$. The topography enters with $h + 2b$ because $\pi$ is the
derivative of the energy; where $b$ is a large part of the depth, $q_{sat}$ is
well below its value with the free surface $h + b$. Keys of the entropy: `q0`
(0.002), `H0` (750), `g` (9.80616), `alpha` (20) and `family`
(`zerroukat-allen`, the entropy above, or [`ideal-gas-like`](#ideal-gas-like)). `latent_energy` $= \beta_2 H_0/2$
reproduces a heating of $\beta_2$ per mass of vapour at the depth $H_0$
($\beta_2 = 10g$ in the examples).

(ideal-gas-like)=
**An entropy like that of an ideal gas.** `family: ideal-gas-like` replaces the entropy by

$$
\eta(s, q_v) = g\,\ln\frac sg - R\,q_v\Big(\ln\frac{q_v}{q_*} - 1\Big),\qquad
R = \frac{2L}{\alpha H_0},\quad q_* = q_0e^{-\alpha},
$$

which makes the temperature linear in the buoyancy and the saturation curve one of the Clausius–Clapeyron kind:

$$
T = \frac{\pi s}g,\qquad
q_{sat} = q_0\,\exp\Big(\frac{L}{R\,T} - \alpha\Big) = q_0\,\exp\Big(\alpha\Big(\frac{g\,H_0}{2\pi s} - 1\Big)\Big).
$$

$R$ and $q_*$ are chosen so that both families have the same $q_{sat} = q_0$ and the same slope in $s$ at $s = g$,
$\pi = H_0/2$. ($s$ grows with the density, so $q_{sat}$ falls as $T$ grows, as with `zerroukat-allen`.) Away from that point
the curves differ: this one depends much more strongly on the depth. The keys are the same, $s$ has to be positive, and
the initial conditions' `moisture` block takes the `family` too.

**Phase changes.** `phase-change` relaxes each cell to saturation,

$$
\begin{aligned}
J_c &= \frac{h\,m_c\,(q_{sat} - q_v)}{\tau_c},\qquad J_r = \frac{h\,m_r\,(q_{sat} - q_v)}{\tau_r},\\
(Q_v)_t &= J_c + J_r,\quad (Q_c)_t = -J_c,\quad (Q_r)_t = -J_r,\quad
S_t = \frac L\pi\,(J_c + J_r).
\end{aligned}
$$

$m_c$ is 1 where the air is supersaturated and
$\min(1, q_c/(q_{sat} - q_v))$ elsewhere, so no more cloud evaporates than there
is; $m_r$ is the same for rain, and 0 in supersaturated air. $S$ falls where
vapour condenses: the buoyancy $s$ of this model grows with density. Energy
and the water of every cell are conserved and the entropy never falls, each to
round-off and for any `tau`. Give `condensation`, `rain_evaporation` or both.
A model with positive times can use any integrator; `tau: 0` has no tendency
and needs `saturation-adjustment` or the unsplit step of `energy-conserving` with a `step_limiter`
whose `equilibrium` is `cap` (see [Time integration](time-integration.md)).

`initial_relative_humidity` $r$ sets the initial vapour from the discrete cell
means, $Q_v = r\,h\,q_{sat}$, in place of the cell integral of the initial
condition's $h q_v$. With $r = 1$ no cell starts supersaturated by truncation
error, so nothing condenses in the first step (the cell integral leaves about
half the cells supersaturated by $O(\Delta x^2)$).

(coupled-reactions)=
**Coupled phase changes.** Two reactions in one cell may drive each other, and a reaction and the divergence of the flow may
too:

```yaml
    - type: phase-change
      condensation: {tau: 1800.0}
      rain_evaporation: {tau: 7200.0}
      coupling:
        reactions: 0.6            # between the two reactions, in [-1, 1]
        condensation: 900.0       # between condensation and the divergence, a time
        rain_evaporation: 900.0
```

With $c$ = `reactions` the rate of each reaction gains a multiple of the drive of the other. Without a coupling to the flow both have the drive
$d = q_{sat} - q_v$, and in air below saturation

$$
J_c = \frac h{\tau_c}\min(d, q_c) + \frac{c\,h}{\sqrt{\tau_c\tau_r}}\min(d, q_c, q_r),\qquad
J_r = \frac h{\tau_r}\min(d, q_r) + \frac{c\,h}{\sqrt{\tau_c\tau_r}}\min(d, q_c, q_r).
$$

The cross term needs cloud and rain, and is zero above saturation. With $c < -\sqrt{\tau_c/\tau_r}$ or $c < -\sqrt{\tau_r/\tau_c}$ one of the two waters grows
by what evaporates from the other. A time $t_r$
shifts the saturation value of reaction $r$ (for `zerroukat-allen` and $c = 0$) to

$$
J_r = \frac{h\,m_r}{\tau_r}\big(q_{sat}\,(1 + t_r\nabla\cdot u) - q_v\big),
$$

so with $t_r > 0$ converging flow condenses vapour before it is saturated. The same matrix then demands the reverse effect, a
viscous pressure $p = -L\sum_r t_rJ_r$ in the momentum equation, whose work appears as heat. Energy, water and the sign of the entropy
production hold to round-off for any $c$ in $[-1, 1]$ and any $t_r$. With a coupling to the flow no more vapour condenses
than there is.

With two different flow times each reaction has a distance to saturation of its own, $d_r = q_{sat}(1 + t_r\nabla\cdot u) - q_v$. The cross term of $c$ then has one more factor
$\min(1, d_{rain}/|d_{cloud}|)$, zero where $d_{rain} \le 0$: rain takes no vapour, so its reaction ends there, and without the factor its rate would jump. It is 1 with equal times.

The keys need positive `tau`; the coupling to the flow needs a rectilinear mesh, and with the curl form
one of dimension 2. `saturation-adjustment` refuses a `coupling`.

**Rain.** (Inside a step with a [`step_limiter`](time-integration.md#shallow-water-bounded-steps) it takes no more cloud than there is.) `rain-formation` is
$(Q_r)_t = -(Q_c)_t = \texttt{rate}\,\max(Q_c - \texttt{threshold}\,h, 0)$
(`rate` required, in 1/s; `threshold` 1e-4). Cloud and rain have the same
energy and entropy, so it changes neither. Rain stays in the layer.

**Entropy of the transport.** The brackets conserve $\mathcal S$ only with edge
values made for it: `transport.buoyancy: entropy-conserving` in `curl-form`
and `mixing_ratios: entropy-conserving` in `lie-poisson`. For `zerroukat-allen` both carry vapour
with the mean mixing ratio of the two cells and $S$ with

$$
s_e = \frac{s_1 + s_2}2 - \frac g\alpha\,(d\coth d - 1),\qquad d = \frac{\alpha(s_1 - s_2)}{2g}
$$

(see [Discrete brackets](../theory/discrete-brackets.md)). For `ideal-gas-like` vapour takes the logarithmic mean
$(q_1 - q_2)/\ln(q_1/q_2)$, and $S$ the value $s_1s_2$ over the logarithmic mean of $s$. They are second
order and centred. Then the entropy changes only by the phase changes and the
time error, and without them (`weno3`, for example) also by the truncation
error of the transport.

**Statistics.** With the moist Hamiltonian: `latent_energy`, `total_water`,
`total_cloud`, `total_rain`; with an entropy: `entropy`; with positive times:
`entropy_production_phase-change`; in [bounded steps](time-integration.md#shallow-water-bounded-steps) `max_reaction_number` and
`capped_cells`. [Viscosity and diffusion](#shallow-water-viscosity) add their own.

**No negative water.** The transport of a front, diffusion over a long step and fast phase changes can each
make vapour or cloud slightly negative. `step_limiter` in the Poisson bracket with
[`energy-conserving` and `solver: sweeps`](time-integration.md#shallow-water-bounded-steps) or with an
[explicit SSP method](time-integration.md#shallow-water-ssp-steps) prevents all
three; example `double-vortex-bounded-curl-form.yaml`.

Measured on the double vortex ($64^2$ cells, one day, 450 s steps for the
curl form):

| Config | Scheme | Relative change of energy | Entropy | Water |
|---|---|---|---|---|
| `double-vortex-moist-curl-form.yaml` | entropy-conserving, energy-conserving integrator, saturation adjustment | at most $4\times10^{-15}$ | rises in every step | $10^{-14}$ |
| `double-vortex-moist-curl-form-scaled.yaml` | the same in {ref}`scaled variables <scaled-variables>` | at most $6\times10^{-15}$ | the same to $10^{-14}$ | $10^{-14}$ |
| `double-vortex-moist-relaxation.yaml` | `lie-poisson`, entropy-conserving, relaxation in 30 min, RK4 | $-1\times10^{-10}$ | rises in every step | $10^{-14}$ |
| `double-vortex-moist.yaml` ($32^2$) | `lie-poisson` with WENO3, RK4, saturation adjustment | $2\times10^{-11}$ | rises in every step | $10^{-14}$ |

(shallow-water-viscosity)=
### Viscosity

`shallow-water-viscosity` is the viscous stress of `thermal-shallow-water` and
`moist-thermal-shallow-water`, with the heat it makes, for `lie-poisson` and for
`curl-form`:

```yaml
  entropy: {type: total-entropy, variable: S}        # dry; or shallow-water, moist-shallow-water
  metric_brackets:
    - {type: shallow-water-viscosity, nu: 1.0e5}     # lambda: bulk viscosity, default 2 nu
```

$$
h\,u_t = \nabla\cdot\tau,\qquad S_t = \frac{\tau : \nabla u}{\pi},\qquad
\tau = h\,\big(2\nu D(u) + \lambda (\nabla\cdot u) I\big),\quad D(u) = \tfrac12(\nabla u + \nabla u^T).
$$

`nu` (shear) and `lambda` (bulk) are constants in length²/time, at least 0 and
not both 0. The default $\lambda = 2\nu$ is that of a thin layer of a fluid with
isotropic viscosity. Energy is conserved exactly in space, momentum is on
periodic grids of `lie-poisson`, and the entropy never falls. The kinetic energy that the
stress takes appears in $S$.

The tendency does not depend on the entropy; the entropy only sets the
statistic. Any entropy that grows with $S$ will do: `moist-shallow-water`, or
`total-entropy` with `variable: S` in a dry run, where the total of $S$ grows.

Walls are free slip: they let no fluid through and exert no stress along them.
No-slip walls are not implemented. The mesh has to be rectilinear, in 1D or 2D
(the curl form in 2D), periodic or with `slip-wall` boundaries.

The two models have different grid modes. The curl form's strain is compact
and damps every wave of the grid. In the Lie–Poisson form the derivatives along
a face are centred over two cells: a shear wave two cells long is damped at half the
exact rate, and `lambda` alone (`nu: 0`) does not act on odd-even modes.

An explicit integrator needs a step below about $\Delta x^2/(4(2\nu + \lambda))$ in 2D,
which `cfl` does not know about: at the $\nu$ that a resolved flow needs, the
gravity waves are the tighter limit, but for strong viscosity give `dt`.

Statistic: `entropy_production_shallow-water-viscosity`, the rate of entropy at
the state.

(shallow-water-entropy)=
### An entropy for the dry model

The total of $S$ (`total-entropy` with `variable: S`) is an entropy of the dry equations, but a linear one: mixing water of
different buoyancy does not raise it. `shallow-water` is a concave one,

$$
\mathcal S = \int h\,\eta(s),\qquad \eta = g\ln(s/g)\quad\text{or}\quad \eta = \frac g\alpha\big(1 - e^{\alpha(1 - s/g)}\big),
$$

the two families of the [moist entropy](#moist-shallow-water) without vapour:

```yaml
  entropy: {type: shallow-water, family: ideal-gas-like, g: 9.80616}   # or zerroukat-allen, with alpha (20)
```

With `ideal-gas-like` (the default, for $s > 0$) the equations over a flat bottom are those of an ideal gas with $\gamma = 2$, the density
$h$, the pressure $hS/2$ and the temperature $hs/(2g)$, and the energy is a convex function of $h$, $m$ and $h\eta$. `g` is the
buoyancy where $\eta$ is 0. The Poisson brackets conserve this entropy to truncation error.

(shallow-water-fourth-order)=
### Fourth- and second-order regularization of shallow water

[`fourth-order-regularization`](#fourth-order-regularization) also works for `thermal-shallow-water` and
`moist-thermal-shallow-water`, in the `lie-poisson` form and [in the curl form](#curl-form-regularization). It removes the grid-scale
noise that centered transport makes, and conserves energy, mass and water exactly, in the Lie–Poisson form also momentum.
`second-order-regularization` is [the same on first differences](#second-order-regularization). `variable` names the density
that the bracket diffuses along with $h$ and $m$, and that receives the heating:

```yaml
  entropy: {type: shallow-water}
  metric_brackets:
    - type: fourth-order-regularization
      variable: entropy     # entropy (default) | buoyancy
      strength: 0.00390625  # 1/16 by default, see below
```

- `entropy`: the entropy density $e = h\eta$ of the model's `entropy`, with the temperature $T = \pi/e_S$,
  $\pi = \partial\mathcal H/\partial S$.
- `buoyancy`: $S = hs$, with $\pi$ in place of $T$, whatever the entropy is.

**Choose a concave entropy**, `shallow-water` or `moist-shallow-water`. With `total-entropy` of $S$ both variables are the
same, and the bracket cannot damp a wave of the buoyancy at uniform depth: diffusing it changes neither the
energy nor the total of $S$, so it has no force. With a concave entropy such waves decay at the same rate as those of the depth.

The moist model diffuses the water densities too, and uniform mixing ratios stay uniform. Over a topography $b$ the
surface $h + b$ is smoothed in place of the depth, and a lake at rest stays at rest. The limiter bounds the surface, the mixing ratios and
$S/h$ (or $e/h$); from above $S/h$ can pass its bound by the heating. $\pi$ and $s$ have to be positive at the start.
The mesh, the other keys and the statistics are those of the
[compressible Euler version](#fourth-order-regularization).

**Choose the strength for the flow.** The rate scales with the speed $c$ of the gravity waves, but the noise in the buoyancy grows
with the flow $U$. Where the flow is slower than the waves the default `strength` of 1/16 damps more than it has to, and
about $U/(16c)$ is enough. The example `thermal-instability-fourth-order.yaml`, with $U/c = 0.1$, takes 1/256. On $96^2$ cells the
instability then grows into clean spiral arms, with the noise and the kinetic energy of WENO5 transport. At 1/16
the perturbation, a few cells wide, is damped before it grows; at 1/4096 noise comes back. Centered transport alone breaks up
at the grid scale ([the fourth-order bracket on the thermal instability of a
vortex](../verification/generated/tswe-fourth-order.md)).

(curl-form-regularization)=
**In the curl form** the velocity $v$ is a 1-form on the edges, so the bracket is a sum of two, and each keeps the energy by itself:

- on the edges the Laplacian $\Delta u = \nabla(\nabla\cdot u) + \nabla^\perp\zeta$ of the velocity,
  $h\,u_t = -\Delta(h\nu\,\Delta u)$, with the heating $h\nu|\Delta u|^2/\pi$ in $S$;
- in the cells the second differences of $e/h$ or $S/h$ (`variable`) and of the mixing ratios, with the limiter.

The depth is left alone: waves of the surface are damped through the divergence of their velocity. Lakes at rest over a topography and uniform
flows do not change. `velocity_strength` sets the strength of the first part, by default that of `strength`:

```yaml
    - type: fourth-order-regularization
      variable: entropy
      strength: 0.00390625
      velocity_strength: 0.00390625   # curl form only
```

It runs on both grid mappings, on rectilinear and `stretched` meshes, periodic or with slip walls. Open boundaries are not supported. Beside a wall the
stencils end, so the bracket has no force of its own there. An explicit integrator needs a step below about $0.6\,\Delta x/c$ at the
default strengths. The example is `thermal-instability-curl-form-fourth-order.yaml`.

(second-order-regularization)=
**Second order (H1).** `second-order-regularization` takes the differences over the faces in place of second differences: it
penalizes gradients, as viscosity and heat conduction do. All keys are the same, and it works for both forms (the curl form on
rectilinear meshes) and for compressible Euler. Its diffusivity is $\nu = $ `strength` $\cdot\,c\,\Delta x$ with a default of 1/4, at which a
wave of two cells decays as fast as with the fourth-order bracket at 1/16. In the curl form the velocity has the symmetric
stress and the heating of [`shallow-water-viscosity`](#shallow-water-viscosity) with this $\nu$ and `lambda` 0, which damps the
divergence twice as fast as shear.

Prefer the fourth-order bracket for smooth flow. The second-order one is first-order accurate: on a steady vortex it multiplies
the error of $S$ at 128 cells by 8 in the curl form and 4 in the Lie–Poisson form, where the fourth-order one adds 18 % and 4 % ([accuracy on a steady
vortex](../verification/generated/tswe-regularization-accuracy.md)). On the thermal instability it also smooths the core of the vortex ([both orders in the
curl form](../verification/generated/tswe-curl-form-regularization.md)). In return it creates no
new extremes of its own.

(moist-diffusion)=
### Heat conduction and diffusion

`moist-diffusion` conducts heat down the temperature $T$ ($\pi/y$ for `zerroukat-allen`) and diffuses vapour down its mixing ratio,
for both brackets with the same code:

```yaml
    - {type: moist-diffusion, conductivity: 1.0e4, vapour_diffusivity: 1.0e4}
```

$$
S_t = \frac1\pi\,\nabla\cdot(h\,\kappa\,\nabla T),\qquad
(Q_v)_t = \nabla\cdot(h\,D\,\nabla q_v).
$$

`conductivity` $\kappa$ and `vapour_diffusivity` $D$ are at least 0, default 0, and
not both 0. Energy, vapour and mass are conserved exactly in space, the last two
cell by cell through fluxes, and the entropy never falls. For `zerroukat-allen` at uniform depth $\nabla T = T\,\frac\alpha g\nabla s$, so
$\kappa$ diffuses the buoyancy $s$ with the diffusivity $\kappa\,\alpha T/(g\pi)$. Heat is
$\pi\,dS$ here, and vapour carries no heat with it. (For `ideal-gas-like` the diffusivity of $s$ is $\kappa/g$.) The entropy does not
depend on cloud and rain, so they are not diffused. Nothing passes through a wall.

(moist-cross-effects)=
**Cross effects.** A gradient of the temperature can also drive vapour (Soret effect), and a gradient of the
vapour heat (Dufour effect):

```yaml
    - type: moist-diffusion
      conductivity: 4.0e7
      vapour_diffusivity: 4.0e6
      cloud_diffusivity: 4.0e6             # cloud and rain move by cross effects only
      correlations: {heat_vapour: 0.6, vapour_cloud: 0.3}
      odd_correlations: {heat_vapour: 0.5}
```

`correlations` holds the numbers $C_{ab}$ in $[-1, 1]$ for the pairs `heat_vapour`, `heat_cloud`,
`heat_rain`, `vapour_cloud`, `vapour_rain` and `cloud_rain`. With the forces $X_{heat} = \nabla(1/T)$ and $X_a = \nabla(\delta\mathcal S/\delta Q_a)$,
and $K_a$ the coefficient that conduction or diffusion alone would have,

$$
J_a = \sum_b \sqrt{K_aK_b}\,\big(C_{ab}\,X_b + C'_{ab}\,\hat z\times X_b\big),\qquad
K_{heat} = h\kappa T^2,\quad K_v = hDk,\quad K_{c,r} = h D_{c,r}\,k'q_{c,r} .
$$

$k$ is the mobility of vapour, $q_0H_0/(2L)$ for `zerroukat-allen` and $q_v/R$ for `ideal-gas-like`; $k'$ is
$H_0/(2L)$ and $1/R$. The Soret flux of vapour, for example, is
$-C\,h\sqrt{\kappa Dk}\;\nabla T/T$. By Onsager's relations $C$ is symmetric, so one number gives both effects.
A `vapour_cloud` correlation moves cloud along or against the diffusion of vapour. The cloud's flux over an edge vanishes when one of its cells
has none. A root of a content has a slope without a bound at 0, so cross effects fade out where little is left: the root of $K_a$ for
cloud and rain, and for the vapour of `ideal-gas-like`, has the factor $\sqrt{q_a/(q_a + q_{trace})}$. `trace_ratio` sets $q_{trace}$, by
default $10^{-3}q_0$ of the entropy; at $q_a = 10\,q_{trace}$ the cross effect is 5% smaller, and `trace_ratio: 0` keeps the root.

`odd_correlations` holds the antisymmetric $C'_{ab}$: fluxes perpendicular to the forces, which a mirror image of the
flow would have with the opposite sign. They make no entropy, and need a 2D mesh. The entropy production is
non-negative in every state if the Hermitian matrix $C + iC'$ is positive semidefinite, for two quantities
$C_{ab}^2 + C_{ab}'^2 \le 1$. That is checked at the start. Cross effects change neither the conservation of energy and water nor the state of
rest, one temperature and one mixing ratio, but how the fluid gets there.

The bracket needs the `moist-thermal-shallow-water` Hamiltonian and the
`moist-shallow-water` entropy. The explicit step has to stay below about
$\Delta x^2/(4\max(D, \kappa\,\alpha T/(g\pi)))$ in 2D.

Statistics: `entropy_production_moist-diffusion`, and the ranges over the cells
of what the bracket evens out, `min_temperature`, `max_temperature`,
`min_vapour` and `max_vapour` (of $T$ and $q_v$); in
[bounded steps](time-integration.md#shallow-water-bounded-steps) `max_diffusion_number` and `capped_edges`.

Three examples: `galewsky-viscous-curl-form.yaml`, the double Galewsky jet with
$\nu = 10^5$ m²/s, and `moist-equilibration-curl-form.yaml`, a closed box in which two
vortices come to rest with one temperature and one mixing ratio, and `moist-soret-dufour-curl-form.yaml`, the same with
Soret and Dufour effects and the entropy `ideal-gas-like`.

| Run | Energy, relative change | Kinetic energy | Result |
|---|---|---|---|
| `galewsky-viscous-curl-form.yaml`, six days | $-9\times10^{-9}$ | $-17$% | the entropy rises in every record |
| the same with `lie-poisson`, centred | $-5\times10^{-9}$ | $-16$% | the final kinetic energy is within 0.4% of the curl form's |
| `moist-equilibration-curl-form.yaml`, 60 days | $5\times10^{-9}$ | to $5\times10^{-9}$ of the initial | $T$ from 378–968 to 445.093–445.096, $q_v$ from 0.62–1.59 to 1.48947–1.48948 g/kg |

The changes of energy are the time error of RK4.

### Initial conditions

Initial conditions supply the scalars `h`, `S` (and `Qv`, `Qc`, `Qr`) and the
velocity `u`; the Hamiltonian forms $m = h u$ as cell integrals:

- `double-vortex` (2D): two balanced vortices (DIMSWE's double vortex, on any
  box): `f` (6.147e-5, must match `coriolis`), `g`, `H0` (750), `dh` (75),
  `ox`, `oy` (0.1), `sigma` (3/40 of $L_x$), `c` (0.05), `a` (1/3), and for
  the moist model `zeta` (0: saturated; negative supersaturates) and `q0`.
- `density-wave` (2D): $h = 1 + \frac{f}{4\pi g}\sin(4\pi y/L_y)$,
  $u = (0, \sin(2\pi x/L_x))$, $S = g h$: `f` (5), `g` (5).
- `shallow-water-gaussian` (1D or 2D): a fluid at rest with a Gaussian bump
  in depth and buoyancy: `g`, `H0`, `dh`, `sigma`, `c`, `a`.
- `buoyancy-patch` (1D or 2D, periodic, no Coriolis force): a disc of
  buoyancy $s = s_0(1 + \text{jump}\cdot P(r))$ at uniform pressure $sh^2/2$ in
  a uniform flow, which carries it unchanged: an exact solution for every size of the jump.
  $P = \tfrac12(1 - \tanh((r - \text{radius})/\text{width}))$, or a step with `width: 0`.
  `velocity` ([10, 10]), `s0` (9.80616), `H0` (750, the depth outside), `jump`
  (0.2), `center`, `radius` (a quarter of the shortest side), `width` (a tenth of it).
- `zonal-flow` (2D): a jet $u(\zeta)$ in exact thermal geostrophic balance,
  the planar analogue of Williamson's cases 2 and 5 and of the Galewsky jet.
  $\zeta = y - y_0$ (or, with `diagonal: true` on a square doubly periodic
  box, $\zeta = (x - x_0 + y - y_0)/\sqrt2$ and the flow along
  $(1, -1)/\sqrt2$). With $f = f_0 + \beta(y - y_{ref})$ and
  $\Phi = \int_0^\zeta f u$, the free surface
  $\eta = H_0 - (\Phi - \bar\Phi)/g$ and the buoyancy
  $s = g(1 + \delta H_0^2/\eta^2)$ give $(\eta^2 s)' = -2\eta\Phi'$, a steady
  state for any $\delta$; $h = \eta - b$. `profile`: `uniform` ($U_0$),
  `sine` ($U_0\sin(2\pi(\zeta - \text{shift})/P)$, $P$ the cross-stream period), `galewsky`
  ($U_0\exp[(4 + 1/(e(e - 1)))/D^2]$ for $0 < e < 1$,
  $e = (\zeta - \text{lower})/(\text{upper} - \text{lower})$,
  $D = (\text{upper} - \text{lower})/\text{radius}$) or `double-galewsky`
  (the jet minus its mirror image, so that $\Phi$ is periodic on an
  f-plane). Keys: `profile`, `U0` (20, or 80 for the jets), `shift` (0, of `sine`),
  `f0` (1.0313e-4), `beta` (0; needs walls in $y$), `y_ref` (the middle in $y$),
  `g` (9.80616), `H0` (the mean free surface, $3\times10^4/g$), `delta` (0),
  `diagonal`, `radius` (6.37122e6), `lower` ($\pi a/7$), `upper`
  ($5\pi a/14$), `topography` (the Hamiltonian's, through a YAML alias),
  `perturbation` (`amplitude` 120, `center`, `widths` along and across the
  flow, default $[a\cos45°/3, a/15]$: Galewsky's bump, added to $h$ with $s$
  and the relative humidity kept) and `moisture`. Without topography and
  perturbation it is an exact steady state, and also over topography that does not change along the flow if `delta` is 0. With
  $b = -(\Phi - \bar\Phi)/g$ the topography follows the free surface and the depth is $H_0$ everywhere, for any ratio of
  $c = \sqrt{gH_0}$ to $U_0$ (`thin-jet-curl-form.yaml`, a test of the Hollingsworth instability). The bracket's `coriolis` must be
  $f$ (the beta plane through a `linear` profile).
- `lake-at-rest` (1D or 2D): three thermal states at rest, exact for all
  time: `variant: a` ($s = s_0$, $h + b = h_0$), `b` (no topography,
  $h = h_0(1 + A\sin(k\cdot x))$, $h^2 s = h_0^2 s_0$) and `c` ($h = h_0$,
  $s = s_0 e^{-2b/h_0}$). Each satisfies $s\nabla(h + b) + \tfrac h2\nabla s = 0$.
  Keys: `variant`, `h0` (750), `s0` (9.80616), `topography`, `amplitude`
  (0.1) and `wavenumbers` (`[1, 0]`) for variant b, `moisture`.
- `geostrophic-adjustment` (2D, doubly periodic): a Gaussian height anomaly
  $\epsilon H_0 e^{-r^2/R^2}$ (summed over periodic images) released from
  rest. With uniform buoyancy and no moisture the initial condition carries
  the exact solution of the equations linearized about rest (to
  $O(\epsilon^2)$): per Fourier mode, with $\omega^2 = f^2 + s_0 H_0 K^2$,
  $\hat h(t) = \hat h(0)[1 - s_0 H_0 K^2(1 - \cos\omega t)/\omega^2]$, the
  divergence $s_0K^2\hat h(0)\sin(\omega t)/\omega$ and the vorticity
  $-f s_0 K^2 \hat h(0)(1 - \cos\omega t)/\omega^2$. Keys: `f` (1e-4), `s0`,
  `H0` (750), `epsilon` (0.01), `radius` (the deformation radius
  $\sqrt{s_0H_0}/f$, at most an eighth of the box), `center`,
  `buoyancy_amplitude` (0; a thermal anomaly, no exact solution) and
  `moisture`.

- `thermal-vortex` (2D): a round vortex at uniform depth $H_0$, held by its buoyancy:
  $s'(r) = \frac{2}{H_0}\left(\frac{u^2}{r} + fu\right)$ balances the swirl $u(r)$ exactly. With `profile: compact` (default),
  $u \propto \rho(1 - \rho^2)^p$ for $\rho = r/R < 1$ and 0 outside: a steady solution of the nonlinear equations on every
  mesh, with or without walls, and with $f = 0$ also one that a uniform `velocity` carries along. On an
  annulus the vortex surrounds the hole. `profile: gaussian`, $u = U_0\,\rho\,e^{(1 - \rho^2)/2}$, is the vortex of
  [arXiv:2411.08064](https://arxiv.org/abs/2411.08064) (section 5.2), whose `perturbation` (`amplitude` 0.01, `waves` 4) grows into
  fine filaments of buoyancy. Keys: `profile`, `U0` (10, the largest speed), `f` (0; the bracket's `coriolis`), `s0` (9.80616, far
  from the vortex), `H0` (750), `radius` $R$ (a quarter of the shortest side), `center`, `power` $p$ (6), `velocity`.

- `kelvin-wave` (2D, periodic in x with walls in y): a Kelvin wave trapped at
  one wall. With $c = \sqrt{s_0H_0}$ and $d$ the distance from the wall,
  $h = H_0(1 + \epsilon e^{-|f|d/c}\sin k(x \mp ct))$, $u = \pm c(h/H_0 - 1)$
  and $v = 0$: it travels with the wall on its right for $f > 0$. Exact
  for the equations linearized about rest, to $O(\epsilon)$. Keys: `f` (1e-4),
  `s0`, `H0` (750), `epsilon` (1e-4), `wavenumber` (1) and `wall` (`y-low` or
  `y-high`).
- `geostrophic-gyre` (2D): a steady flow in geostrophic balance along the
  walls of a basin, $h = H_0(1 + \epsilon\sin\frac{m\pi x}{L_x}\sin\frac{n\pi y}{L_y})$
  and $u = \frac{s_0}{f}(-h_y, h_x)$ (whole sines along periodic axes). Exact
  for the linearized equations, to $O(\epsilon)$. Keys: `f` (1e-4), `s0`, `H0`
  (750), `epsilon` (1e-4) and `wavenumbers` (`[1, 1]`).

`zonal-flow`, `lake-at-rest` and `geostrophic-adjustment` take a `moisture`
block: $Q_v = h(1 - \xi)\,q_{sat}(h/2 + b, s)$, $Q_c = Q_r = 0$, with `xi` (0)
and `q0`, `H0`, `g`, `alpha` either as keys or from `physics`, the entropy's
block through a YAML alias (`moisture: {xi: 0.0, physics: *moist}`), so the
initial condition and the physics use the same saturation. Without the block
the water densities are zero. Each initial condition also takes `tracers`,
a map from field names to scalar profiles, for passive tracers and for the water
densities `Qv`, `Qc` and `Qr` (in place of those above).

When an initial condition has an exact solution (the steady states and the
linear adjustment), the Hamiltonian discretizes every scalar from it at
later times too, and the statistics include `error_m`, `error_h`, `error_S`
and the water densities' errors.

(balanced-coriolis)=
**The Coriolis force of `lie-poisson`.** In a cell the pressure force is the mean of the forces on its two faces across each axis. A
Coriolis force with the values of the cell alone, `coriolis_force: pointwise`, has other means. In a flow in geostrophic balance the two cancel for smooth fields only.
A disturbance of the depth on the scale of the cells leaves a force $f U h'$, and small disturbances of a jet grow, although the shallow water equations
have no growing ones. `balanced`, the default in shallow water, gives both the same means: with $P_k$ the mean over the two faces across axis $k$ of the mean over their two cells, on a uniform grid

$$m^1_t = f P_1(h\,P_2 u^2),\qquad m^2_t = -f P_2(h\,P_1 u^1).$$

Its work adds up to zero over the domain, so the energy stays exact. It works on stretched and mapped grids, on both grid mappings and between walls, in 2D and without open boundaries, where the default is `pointwise`. The growth
on a jet with waves five times faster than the flow falls from 0.30 to 0.012 $U/L$ ($16^2$ cells, `centered`), and the errors in the momentum of a steady jet halve in a periodic
box and fall by a factor of 10 or more along the walls of a channel, for a jet along the grid. For a jet at 45 degrees to the grid they double, and in geostrophic adjustment they rise by 30%. It helps most with centred $h$ and $S$, whose face values are the means above.

With `velocity_order: 4` the face values of the velocity in this force have the weights of the transport, and by adjointness so has the force, at walls too. The means of the
mass stay those of two cells: longer ones let disturbances grow faster. Disturbances of the jet grow about ten times slower than with `pointwise` for centred fields, and half as fast for WENO5 if the waves are not faster than the flow. The errors of
steady flows are 1.3 to 5 times larger, those of a jet along a wall and of a developed flow about the same, and that of a jet in a thin layer ($c/U = 0.1$) is a third smaller, with a depth free of noise at the scale of the grid. Set `pointwise` for the smallest error of
flows that stay smooth.

Growth that remains with upwinded densities, or where waves are not faster than the flow, stops with [viscosity](#shallow-water-viscosity). In units of $U L$, for a jet of width $L/2$, a `nu` of $3\cdot10^{-4}$ is enough
for waves five times faster than the flow, and $3\cdot10^{-4}$ ($32^2$ cells) to $10^{-3}$ ($16^2$) for waves as fast as the flow, at which the jet itself decays by 1 to 4 % in the time $L/U$. For waves three times slower that holds with centred $h$, $S$ and $m$ only; with WENO5
disturbances still grow at more than $U/L$ with ten times as much.

(shallow-water-momentum)=
**Total momentum of `lie-poisson`.** The equations conserve the total momentum without rotation and topography. With the face values of `transport`
the scheme does so up to a defect cubic in the jumps between cells, or larger with upwinded ones: on $24^2$ cells the momentum of a vortex that a uniform flow carries changes by $10^{-7}$
of $\sum\lvert m\rvert$ with `centered` and by $2\cdot10^{-4}$ with `weno5` in 20 steps. `face_means: gibbs-duhem` replaces the face value of the momentum by $\bar h\,\bar u$, the product of the
means of the two cells. The momentum update is then a difference of face fluxes, and the total is exact to round-off with explicit steps on a uniform periodic grid; between walls, its
component along them. Mass, buoyancy and energy stay exact. It works with both `velocity_order`s and with walls and needs

- `reconstruction: centered` for $h$, $S$ and $m$, as the pressure force adds up only for the means of $h$ and $S$, and
- `momentum_advection: adjoint-fiber`.

On stretched and mapped grids the momentum changes as much as with `centered`. The scheme has no dissipation of its own: for developed flows add
[viscosity](#shallow-water-viscosity). In the energy-conserving integrator the momentum changes at the order of the time step.

(shallow-water-statistics)=
Statistics: `kinetic_energy`, `potential_energy`, `min_h`, `max_h`,
`min_buoyancy`, `max_buoyancy` (of $S/h$),
`mass_<a>` for every advected density, and those of the moist physics above. `lie-poisson` and `curl-form` also report,
under the same names,

| Column | Meaning |
|---|---|
| `momentum_x`, `momentum_y` | the total momentum $\int h u$ in Cartesian components; `curl-form` takes the derivative of its kinetic energy along a uniform velocity, which is exact for a uniform flow on a uniform grid |
| `total_vorticity` (2D) | $\int (\zeta + f)$. `curl-form` conserves it; in `lie-poisson` it is a sum of differences |
| `potential_enstrophy`, `min_potential_vorticity`, `max_potential_vorticity` (2D) | of $q = (\zeta + f)/h$ at the vorticity points |
| `buoyancy_variance` | $\sum S^2/h$ |
| `min_specific_kinetic_energy` (`curl-form`) | the smallest $K_c/\lvert c\rvert$ of a cell. A Hodge star that is not diagonal can make it negative |
| `noise_h`, `noise_buoyancy`, `noise_vorticity` (2D) | the share of the field's variance that sits at the scale of the grid |

The noise is the share of the variance that Shapiro's filter $\prod_a (1 - \delta_a^4/16)$ removes, with $\delta_a^2$ the
second difference along axis $a$. Waves of two cells count in full, waves of three cells with 0.32, of four with 0.06, of eight with 5e-4 and of
sixteen with 2e-6. It works on every mesh and next to walls, where the differences that would need a value beyond the wall
are left out. A well resolved flow has a small value that falls quickly with the cell size; a value that rises during a run shows a
cascade to the grid scale or an instability there.

In 2D the run also writes the fields `relative_vorticity`, $\zeta = \nabla\times u$ with $u = m/h$, and
`potential_vorticity`, $q = (\zeta + f)/h$, to `fields.h5` at every output time, at the vertices of the grid as
`curl-form` does. With `twisted-on-primal`, $\zeta$ is the circulation of $u$ around the dual cell of a vertex over
its area; next to walls the differences are one-sided. Both are second order, except $q$ on a wall,
where the depth is the one of the cells beside it (first order, as in `curl-form`). They are for output only: the scheme does not use them, and it does not
conserve the total vorticity. On the double vortex at $64^2$ cells the two forms differ after one day by 0.3% (mean) and 12% (largest, in the
vortex cores) of the largest $\zeta$.

The test problems M1 to M5 (see the
[plan](https://github.com/celdredsandia/GEMINA-DEC/blob/main/plans/mtswe-maxwell-test-problems.md)) have configs in
`configs/shallow-water/`. Measured (WENO3, two RK4 substeps and a saturation
adjustment per step):

| Config | Problem | Measured |
|---|---|---|
| `moist-w2-periodic.yaml` | M1a, saturated sine jet, f-plane | `error_m` at 12 h: 1.51e-3 ($64^2$), 3.77e-4 ($128^2$), order 2.0 |
| `moist-w2-channel.yaml` | M1b, uniform jet, beta channel with walls | `error_m` at 1 day: 8.4e-4 ($64\times32$), 2.6e-4 ($128\times64$), order 1.7 |
| `moist-w2-diagonal.yaml` | M1c, M1a turned 45° | 1.53e-3 at $64^2$ |
| `moist-w5-mountain.yaml` | M2, flow over a cone | budgets: `total_water` to 1e-14, energy to the time error |
| `moist-galewsky-channel.yaml`, `-double.yaml`, `-diagonal.yaml` | M3, Galewsky jet | budgets; without the bump an exact steady state |
| `thermal-lake-at-rest-{a,b,c}.yaml` | M4, rest over a mountain | `error_h` at 6 h, $32^2$: 2e-17, 1.7e-5, 1.3e-4 |
| `geostrophic-adjustment.yaml` | M5, dry linear adjustment | `error_m` at 12 h: 1.22e-1 ($64^2$), 3.02e-2 ($128^2$), order 2.0 |
| `geostrophic-adjustment-moist.yaml` | M5, nonlinear moist bump | budgets |

The lake with uniform buoyancy (`a`) stays at rest to round-off, in both forms, with every reconstruction, over any topography
and between walls: the depth and the topography are both means over the cells, so $h + b$ is uniform on the grid where it is uniform.
The lakes `b` and `c`, whose buoyancy varies, balance to second order.

The bracket is skew but not partitioned, so the staggered methods do not
apply. With the energy-conserving integrator, energy is conserved to the
quadrature error of the rational kinetic energy: the double vortex
(`configs/shallow-water/double-vortex-ec.yaml`, 6 quadrature points)
changes its energy by $8\times10^{-16}$ in one day; in the test suite
($16^2$ cells, four steps of 1800 s) SSPRK3 changes it by $1.7\times10^{-6}$
and the energy-conserving method by $8\times10^{-16}$. Examples:
`configs/shallow-water/double-vortex.yaml`, `double-vortex-ec.yaml`,
`double-vortex-moist.yaml` (split), `density-wave.yaml`
(`velocity-gradient`, WENO5) and `gaussian-1d.yaml`.

(curl-form)=
## Thermal shallow water (curl form)

The `curl-form` bracket takes the same `thermal-shallow-water` Hamiltonian
with the velocity as a straight 1-form $v$ (its circulation along the edges)
in place of the momentum density, on DecLib++'s TRiSK operators. The state is
$(v, h, S)$, and with the mass flux $F = \delta H/\delta v$ the equations are

$$
\begin{aligned}
h_t &= -\tilde d F, \qquad S_t = -\tilde d(\sigma F),\\
v_t &= -Q(q)\,F - d B_h - \sigma\, d B_S, \qquad q = \frac{dv + f}{R h},
\end{aligned}
$$

with $\sigma$ the buoyancy on the edges, $Q(q)$ the energy-conserving TRiSK
flux of potential vorticity and $R$ the map from the depth to the vorticity
cells; [Discrete brackets](../theory/discrete-brackets.md) derives them. All
other densities of the model (the water densities of the moist Hamiltonian
and `model.variables.tracers`) are transported like $S$, except that
`entropy-conserving` carries them with the mean of their mixing ratios.

```yaml
mesh: {dim: 2, cells: [64, 64], lengths: [5.0e6, 5.0e6], periodic: true, grid_mapping: twisted-on-primal}
model:
  poisson_brackets:
    - type: curl-form
      coriolis: 6.147e-5                        # f: a number (default 0) or a scalar profile
      transport:
        depth: centered                         # centered (default) | upwind | weno3 | weno5
        buoyancy: ratio-of-means                # ratio-of-means (default) | mean-of-ratios | entropy-conserving
                                                # | upwind | weno3 | weno5 | ratio-upwind | ratio-weno3 | ratio-weno5
      vorticity:
        edge: centered                          # of ζ/h: centered (default) | centered4 | centered6 | apvm | weno3 | weno5
        coriolis_edge: centered                 # of f/h: centered (default) | centered4 | centered6 | combined
        wall_rule: boundary-data                # straight-on-primal walls: boundary-data (default) | loop-mean | plain
        half_cells: corrected                   # straight-on-primal walls and open faces: corrected (default) | compatible
        wall_circulation: advance               # twisted-on-primal walls: advance (default) | hold
  hamiltonian:
    type: thermal-shallow-water                 # or moist-thermal-shallow-water
    topography: 0.0
    kinetic_energy: combinatorial               # combinatorial (default) | metric | blended | hollingsworth
    # hodge_star: {velocity: {scheme: galerkin, order: 4}}   # default diagonal; needed on meshes that are not orthogonal, see below
```

The mesh is 2D, periodic, with [walls](#curl-form-walls) or with [open faces](#curl-form-open-faces). `rectilinear` meshes and the orthogonal [maps](#lp-mapped-meshes) `stretched` and `annulus` take the default, diagonal Hodge star
in the energy; the others need [another one](#shallow-water-stars). Both grid mappings work:
`twisted-on-primal` puts $h$ and $S$ on the primal cells and the vorticity on
the vertices, `straight-on-primal` puts them on the dual cells and the
vorticity on the primal cells. On a periodic grid the two give the same
errors.

[Edge values](#curl-form-edge-values) lists the upwinded edge values and the
transport by Lie derivatives. The centred values of $\sigma$ on an edge
between two cells (`transport.buoyancy`) are:

| Value | $\sigma$ | Also exact |
|---|---|---|
| `ratio-of-means` | mean of $S$ over mean of $h$ | a state at rest with uniform pressure $hS/2$ on a flat bottom stays at rest |
| `mean-of-ratios` | mean of $s = S/h$ | the buoyancy variance $\sum S^2/h$ is conserved |
| `entropy-conserving` | mean of $s$ minus $\frac g\alpha(d\coth d - 1)$ | the moist entropy is conserved ([moist physics](#moist-shallow-water)); needs `entropy: {type: moist-shallow-water}` |

With every choice the bracket is skew, so the spatial discretization
conserves energy, mass and every other density exactly; a uniform buoyancy
stays uniform; a lake at rest with uniform buoyancy over topography stays at
rest; and with uniform buoyancy a uniform potential vorticity stays uniform, if $\zeta/h$ and $f/h$ have the
same [edge values](#curl-form-edge-values).
Potential enstrophy is not conserved, and nothing in the centred scheme dissipates
it: a flow with a cascade to the grid scale needs `vorticity.edge: weno5` or
`apvm`, which dissipate it and leave the energy alone.

Statistics: `mass_<density>`, `total_vorticity` ($\sum (dv + f)$),
`potential_enstrophy` ($\tfrac12\sum q^2\, R h$), `min_potential_vorticity`, `max_potential_vorticity`, `buoyancy_variance`
($\sum S^2/h$) and `noise_vorticity`, besides the Hamiltonian's. `lie-poisson` reports the
[same columns](#shallow-water-statistics). The run also writes the fields
`potential_vorticity` ($q$) and `relative_vorticity` ($\nabla\times u$) at the
vorticity points to `fields.h5` at every output time.

The energy is a cubic polynomial in $(v, h, S)$, so the energy-conserving
integrator takes `quadrature_points: auto` and conserves energy to its
solver tolerance. The gravity waves of the staggered grid are faster than
those of `lie-poisson` at the grid scale (up to $2\sqrt2\,c/\Delta x$ in 2D),
which bounds the explicit time step: `cfl` below about 0.6 with `ssprk3` and
below about 1 with `rk4`.

Measured on periodic grids, the same on both mappings:

| Config | Problem | Measured |
|---|---|---|
| `thermal-jet-curl-form.yaml` | M1a without moisture, steady sine jet on an f-plane | `error_v` at 12 h: 1.10e-3 ($32^2$), 2.70e-4 ($64^2$), 6.72e-5 ($128^2$), order 2.0; `error_h` 3.05e-5, 7.43e-6, 1.84e-6 |
| `thermal-vortex-curl-form.yaml` | steady thermal vortex | `error_h` after a day: 1.2e-3 ($32^2$), 2.7e-4 ($64^2$), 6.7e-5 ($128^2$), order 2.0; `error_v` 1.1e-2, 2.5e-3, 6.1e-4 |
| `thermal-vortex-wavy-curl-form.yaml` | the same vortex between walls on a `wavy` grid, `galerkin` star of order 4 | `error_h` after a day: 1.5e-3 ($32^2$), 3.5e-4 ($64^2$), order 2.1; `error_v` 1.7e-2, 4.2e-3 |
| `thin-jet-curl-form.yaml` | uniform depth over topography, $c/U = 0.1$ | `error_h` at 12 h: 4.1e-3 ($32^2$), 1.0e-3 ($64^2$), 2.6e-4 ($128^2$), order 2.0; `error_v` 5.3e-3, 1.3e-3, 3.2e-4 |
| `thermal-instability-curl-form.yaml` | unstable thermal vortex, WENO5 | no exact solution; at $48^2$ the share of buoyancy variance at the grid scale grows from 1e-6 to 1.4e-4 by $t = 100$ |
| `geostrophic-adjustment-curl-form.yaml` | M5, dry linear adjustment | `error_v` at 12 h: 1.92e-1 ($32^2$), 5.03e-2 ($64^2$), 1.23e-2 ($128^2$), order 1.9 to 2.0 |
| `double-vortex-curl-form.yaml` | double vortex, energy-conserving integrator, one day at $64^2$ | energy changes by $2\times10^{-15}$ (SSPRK3 at the same step: $7\times10^{-7}$), potential enstrophy by $2\times10^{-4}$, buoyancy variance by $6\times10^{-8}$ |
| `double-vortex-curl-form-scaled.yaml` | the same in {ref}`scaled variables <scaled-variables>` | the same fields and statistics to round-off, 4 Newton iterations per step instead of 14 |

(curl-form-kinetic-energy)=
### Kinetic energy

The energy is $\sum_c h_c K_c(v)/|c|$ plus the potential energy, and
`hamiltonian.kinetic_energy` chooses $K$. Give a name, or a block with the
parameter of the scheme:

```yaml
  hamiltonian:
    type: thermal-shallow-water
    kinetic_energy: {scheme: blended, blend: 0.75}
```

| `scheme` | $K$ on a cell | Parameter |
|---|---|---|
| `combinatorial` | half of $\tfrac12 v_e (\star v)_e$ of each of its edges | |
| `metric` | the share of each edge that lies in the cell by area; the same as `combinatorial` on the uniform meshes of this bracket | |
| `blended` | the mean of the cells' energy and of the energy at the vertices, averaged back to the cells (Gassmann) | `blend`, the weight of the cells' energy, 0.75 |
| `hollingsworth` | $(1 - \beta) K(v) + \beta K(\bar v)$, $\bar v$ the mean of the two parallel edges on either side across the flow (Hollingsworth et al.) | `cross_weight`, $\beta$, 0.25 |

The mass flux $F$ and $B_h$ are the exact derivatives of the energy for each
of them, so everything that the bracket conserves stays conserved, and the energy stays a cubic polynomial.
All converge at second order on periodic grids and along walls, but for `hollingsworth` along
`straight-on-primal` walls: it is less than first order there, because its average is
not exact for a uniform flow next to such a wall. On the steady thermal jet at $128^2$ cells the
error of $v$ is $6.7\times10^{-5}$ with `combinatorial`, $6.6\times10^{-5}$
with `blended` and $5.3\times10^{-4}$ with `hollingsworth`, whose average across the flow
is a second-order error of its own.

`blended` and `hollingsworth` were made for models in height
coordinates, where the simple energy makes a uniform flow unstable at the grid
scale. The equations of this bracket, with the depth inside the flux, do not
have that instability: linearized about a uniform flow, all four are
neutral up to at least five times the speed of the gravity waves
([Discrete brackets](../theory/discrete-brackets.md)). Keep the default unless you
compare schemes. The Lie–Poisson form has no such choice and refuses the key.

(shallow-water-stars)=
### Hodge stars of the energy

The velocity enters $K_c(v)$ and the mass flux through $\star v$, and the potential energy is $\tfrac12 S^\top M h + b^\top S$ with the matrix $M$ of a star on the densities.
`hamiltonian.hodge_star` chooses the two, each with a block as in [Hodge stars](#hodge-stars):

```yaml
  hamiltonian:
    type: thermal-shallow-water
    hodge_star:
      velocity: {scheme: galerkin, order: 4}      # curl-form only; default diagonal
      density: {scheme: collocation, order: 4}    # both forms; default diagonal
```

The energy stays exact in space for every choice, and mass, buoyancy and circulation stay as they are. The order stays two, because other operators of the brackets are second order. The size of the error changes:

- **Velocity.** Take `galerkin` with `order: 4`, and leave the density diagonal. It halves the error of the default in developed flows, and has the smallest error in steady ones too. With `ssprk3` its steps can be 30 % larger.
  `collocation` takes a solve instead of a matrix, so an [eigen run](run-kinds.md) that assembles the matrix cannot use it.
  `wavy`, `sheared`, `rough` and `perturbed-line` meshes need a star here, because the diagonal one does not exist there. Walls and open faces then need `grid_mapping: straight-on-primal`,
  and open faces a star of order 2.
- **Density.** For `lie-poisson` with `velocity_order: 4` take `collocation` with `order: 4`. It cuts the error of developed flows to a third, on uniform, stretched and `wavy` meshes and between walls, and doubles that of a
  steady vortex. The largest step is 15 % shorter. With `velocity_order: 2` it gains little, and in the curl form nothing. With `ssprk3` take a `cfl` of at most 0.9 in a periodic box and 0.65 between walls. On meshes that are not orthogonal it sets a lake over a mountain in slow motion, while with the diagonal star the lake rests. Not for the moist model.

Errors on $64^2$ cells, periodic; `wavy` has the amplitude 0.05. Vortex: $u$ of a steady vortex after a day, in $10^{-4}$. Double vortex: $S$ after 2 days, in per cent of its variation.

| Form, star | vortex, uniform | vortex, `wavy` | double vortex, uniform | double vortex, `wavy` |
|---|---|---|---|---|
| curl form, velocity `diagonal` | 20.6 | | 7.9 | |
| `metric-averaged` | 20.6 | 31.4 | 7.9 | 7.8 |
| `discrete-geometric` | 31.8 | 37.9 | 10.2 | 10.6 |
| `galerkin`, order 2 | 38.0 | 44.4 | 11.0 | 11.6 |
| `galerkin`, order 4 | 15.4 | 19.6 | 4.4 | 4.6 |
| `collocation`, order 4 | 20.3 | 23.9 | 6.2 | 6.6 |
| Lie–Poisson, density `diagonal` | 4.3 | 8.0 | 9.2 | 10.1 |
| `collocation`, order 4 | 12.2 | 13.9 | 3.2 | 3.4 |

The curl form has a centred depth and a WENO5 ratio and vorticity, the Lie–Poisson form WENO7-Z, `velocity_order: 4` and `coriolis_force: pointwise`.

With these two stars the forms take about the same time to an error of 5 % of the double vortex in a periodic box. With the diagonal star the curl form is 1.6 times faster there. Between walls it stays the faster form.

`shallow-water-viscosity` and `moist-diffusion` of the curl form need an orthogonal mesh. The Lie–Poisson form runs on every mesh without a choice.

(curl-form-against-lie-poisson)=
### Against the Lie–Poisson form

Both forms solve the same equations with the same energy. With centred edge
values, relative L2 errors of $h$ (studies `tswe-models` and
`tswe-models-vortex`):

| Problem | Cells | `curl-form` | `lie-poisson` |
|---|---|---|---|
| steady thermal jet, 12 h | $128^2$ | $1.8\times10^{-6}$, order 2.0 | $4.2\times10^{-6}$, order 2.0 |
| geostrophic adjustment, 12 h | $128^2$ | $7.0\times10^{-6}$, order 2.1 | $2.4\times10^{-5}$, order 2.0 |
| jet along slip walls, one day | $128^2$ | $4.1\times10^{-7}$, order 2.2 (`straight-on-primal`: $3.1\times10^{-7}$, 2.0) | $1.3\times10^{-8}$, order 2.0 |
| double vortex, one day, change of $h$ from $64^2$ to $128^2$ cells | | 3.1% | 9.4% |

On the double vortex the two forms converge to each other: their difference in
$h$ is 20%, 8.8% and 2.4% at 32, 64 and 128 cells. Both conserve energy, mass and
buoyancy in the same way with every integrator. The curl form exists in 2D; `lie-poisson` also runs in 1D. An implicit step of the curl form
is slow, because the matrix of its preconditioner is assembled column by column: about 2 s per step at $32^2$ cells,
seven times the Lie–Poisson form's.

(curl-form-edge-values)=
### Edge values

The default is centred everywhere: second order, no dissipation, and grid noise at fronts
and where vorticity reaches the grid scale. The other edge values change the
bracket without touching its skewness, so the energy, the mass and every density
are still conserved exactly in space. For a flow with fronts and eddies use

```yaml
      vorticity: {edge: weno5}
      transport: {depth: weno5, buoyancy: weno5}
```

| Key | Values | |
|---|---|---|
| `vorticity.edge` | `centered`, `centered4`, `centered6`, `apvm`, `weno3`, `weno5` | the edge value of $\zeta/h$, the part of $q$ from the relative vorticity $\zeta = dv$ |
| `vorticity.coriolis_edge` | `centered`, `centered4`, `centered6`, `combined` | the edge value of $f/h$, the part of $q$ from the Coriolis force; `combined`: that of `edge`, for $q$ as a whole |
| `vorticity.apvm_c` | 0.5 | the constant of the anticipated potential vorticity method |
| `vorticity.weno_upwind` | `smooth`, `sign` | the weights of the two one-sided WENO values: $\tfrac12(1 \pm c)$ with $c$ the cosine of the angle between the flow and the normal of the edge, or 1 and 0 by its sign |
| `vorticity.weights` | `metric`, `combinatorial` | the TRiSK weights of $R$ and $Q$ |
| `transport.depth` | `centered`, `upwind`, `weno3`, `weno5` | the depth in the mass flux; carries every other density with it |
| `transport.buoyancy` | the centred values above, `upwind`, `weno3`, `weno5` | $S$ on the edges |
| | `ratio-upwind`, `ratio-weno3`, `ratio-weno5` | $\sigma = S/h$ on the edges, times the mass flux with its own `depth`; also with `scheme: lie` |
| `transport.tracers` | `centered`, `upwind`, `weno3`, `weno5` | the ratios $a/h$ of the water and the tracers |
| `weno_epsilon` | 1e-6 | in either block, relative to the mean of the initial $\zeta/h$ (root mean square; $q$ with `combined` or without initial vorticity), $h$ and $S$ |

- The Coriolis force is never upwinded. The vorticity term is $Q(\zeta/h)F + Q(f/h)F$, each part does no work,
  and `edge` acts on the first. Its dissipation is meant for the vorticity that the flow carries to the grid scale; $f/h$ is part of the
  geostrophic balance. `centered4` and `centered6` are centred with orders 4 and 6 and need `mesh.stencil_width` 2 and 3 (the
  default is 3). The scheme as a whole stays second order.
- With edge values of $\zeta/h$ and $f/h$ from two reconstructions a uniform $q$ is kept only up to their errors. Use equal centred
  orders where it has to stay exactly uniform. `combined` keeps it with every `edge`, and upwinds the
  Coriolis force; it is there for comparisons.
- **Thin layers** ($c/U \ll 1$): keep the depth centred and upwind the buoyancy as a ratio, `transport: {buoyancy: ratio-weno5}`. With an
  upwinded depth and waves ten times slower than the flow a steady jet (`thin-jet-curl-form.yaml`) breaks up within two days; with a centred one
  it does not, and the ratio keeps the buoyancy free of the noise and the overshoots of centred transport. A uniform buoyancy stays uniform and a lake at rest
  stays at rest, for every `depth`.
- Or upwind $h$ and $S$ alike (`depth` and `buoyancy` with one value). With `buoyancy: upwind`, `weno3` or `weno5` and a centred or different `depth`
  a uniform buoyancy does not stay uniform and a lake at rest starts to move. An upwinded `depth` with a centred `buoyancy` keeps both,
  but a jump of the buoyancy overshoots as in a centred scheme.
- Tracers and water have centred ratios to $h$ on the edges by default. Where they
  have fronts, set `tracers`, or use `lie`.
- None of these edge values bounds $a/h$ exactly. The key
  [`step_limiter`](time-integration.md#shallow-water-bounded-steps) does, inside the energy-conserving step
  with the energy exact, and inside the steps of the `ssprk` methods.
- `weno_upwind: sign` jumps on edges along the flow, where the sign of the cross-flow is
  that of round-off. In a jet along the grid these jumps, times the large
  flux of the jet, set off its instability everywhere (below).

**Lie transport.** `transport.scheme: lie` moves $h$, $S$ and every other density with
DecLib++'s interior products and their adjoints, as `lie-poisson` does. It
takes the keys of the [transport block](#lie-poisson-shallow-water), and
`per_variable` and `mixing_ratios` next to it:

```yaml
      transport: {scheme: lie, reconstruction: weno5}
      mixing_ratios: {S: {carrier: h}}          # S as S/h: the buoyancy keeps its minimum and maximum
```

`buoyancy: ratio-weno5` (or `ratio-weno3`, `ratio-upwind`) in this block takes $S/h$ on the edges as [above](#curl-form-edge-values), on the mass flux
of the scheme of $h$. `S` then has no entry in `per_variable` or `mixing_ratios`.
With `reconstruction: centered` it is the default scheme. Next to walls it needs
`twisted-on-primal`.

**Vorticity by an interior product.** `vorticity: {scheme: interior-product,
reconstruction: weno5, upwind_switch: algebraic, switch_width: 1.0}` takes
the vorticity flux from the interior product of $dv$ and its adjoint; the part of $f$ is TRiSK's, with `coriolis_edge`
(`combined`: the interior product of $dv + f$). A uniform potential
vorticity does not stay uniform with it, next to `straight-on-primal` walls the circulation of the walls drifts, and on the
Galewsky jet with the smooth switch it takes ten times as long as `edge: weno5`. It is there for the
reconstructions that TRiSK lacks (TENO, limiters, wide stencils).

**Moving front** (`buoyancy-patch-curl-form.yaml`): a disc of 20% higher
buoyancy carried once through the periodic box. Relative L2 errors of $h$
for a smooth edge at $32^2$, $64^2$ and $128^2$ cells
([report](../verification/generated/tswe-patch.md)), and the range of $S/h$ for a
sharp edge at $64^2$, exactly 9.806 to 11.767
([report](../verification/generated/tswe-patch-sharp.md)):

| Depth and buoyancy | Smooth edge: error of $h$ | Sharp edge: range of $S/h$ |
|---|---|---|
| centred, `ratio-of-means` | 8.6e-3, 4.0e-3, 1.3e-3 | 8.96 to 12.91 |
| `upwind` | 1.9e-2, 1.3e-2, 8.9e-3 | 9.81 to 11.48 |
| `weno3` | 5.4e-3, 1.7e-3, 3.3e-4 | |
| `weno5` | 1.5e-3, 1.9e-4, 1.9e-5 | 9.802 to 11.776 |
| `lie`, `weno5` | 1.5e-3, 2.1e-4, 1.9e-5 | 9.806 to 11.767 with `mixing_ratios` |

**Coriolis force**: the steady jet in a channel (`channel-jet-curl-form.yaml`, one day), whose error comes from the edge
values of $f/h$ in the geostrophic balance. Relative L2 errors of $v$ at $16^2$, $32^2$ and $64^2$ cells
([report](../verification/generated/tswe-coriolis.md)):

| `edge`, `coriolis_edge` | `twisted-on-primal` | `straight-on-primal` |
|---|---|---|
| `centered`, `centered` | 3.0e-4, 7.8e-5, 2.0e-5 | 3.2e-4, 8.2e-5, 2.1e-5 |
| `weno5`, `centered` | 3.0e-4, 7.8e-5, 2.0e-5 | 3.2e-4, 8.2e-5, 2.1e-5 |
| `weno5`, `centered4` | 1.5e-4, 3.2e-5, 6.9e-6 | 7.3e-5, 2.2e-5, 5.8e-6 |
| `weno5`, `combined` | 9.9e-5, 2.3e-5, 5.7e-6 | 4.5e-4, 6.7e-5, 1.1e-5 |

**Galewsky jet** (`galewsky-curl-form.yaml`): two opposite jets on the periodic plane for six
days, one of them perturbed ([report](../verification/generated/tswe-galewsky.md)).
Largest relative change of the potential enstrophy at $64\times48$ and $128\times96$ cells; the energy
changes by less than 7e-7 and 4e-8 with RK4 (by 3e-6 at $64\times48$ with `sign`):

| `vorticity.edge` | Potential enstrophy | |
|---|---|---|
| `centered` | 1.0e-3, 2.2e-4 | grid noise in the vortices |
| `apvm` | 5.3e-3, 1.7e-2 | smooth; the instability grows more slowly on coarse grids |
| `weno5` | 1.9e-2, 1.2e-2 | the same vortices on both grids; the unperturbed jet stays straight |
| `weno5` with `coriolis_edge: combined` | 1.9e-2, 1.2e-2 | the same as `weno5` |
| `weno5` with `weno_upwind: sign` | 5.8e-2, 3.7e-2 | both jets break up everywhere |

(curl-form-walls)=
### Walls

The faces of a non-periodic axis are slip walls unless `mesh.boundaries` opens them. No fluid
crosses them, and the fluid moves freely along them. The grid mapping decides
where a wall cuts the staggered grid:

| | `twisted-on-primal` (default) | `straight-on-primal` |
|---|---|---|
| The wall runs through | the edges of the flux $F$ | the points of $h$ |
| Mass cells beside it | whole | halves, quarters in corners |
| No flux | $v = 0$ on the edges that cross the wall | the wall faces of the half cells carry none |
| Velocity along the wall | the variable `v_wall`, a 1-form on the boundary | part of $v$ |
| Measured order | 2 | 2; 1.4 in $v$ for waves along the wall |

On both, energy, mass and every other density are conserved exactly, lakes at
rest stay at rest, and with uniform buoyancy so does the circulation of each
wall. A uniform potential vorticity stays uniform up to the walls on `twisted-on-primal`, and up to the last
four cells on `straight-on-primal` (`half_cells` below). With a varying
buoyancy the circulation of a wall changes by the baroclinic source
$-\oint \sigma\,dB_S$ along it, and by nothing else.

- `vorticity.wall_circulation: hold` leaves `v_wall` out and keeps the
  velocity along the walls at zero in the vorticity, the free-slip mask of many ocean models.
  Energy and mass are still exact; the vorticity next to a wall is then
  wrong wherever the fluid moves along it. In the channel jet below, `error_v` at $32^2$
  is 2.4e-3 instead of 7.8e-5.
- `vorticity.wall_rule` sets the potential vorticity that couples two wall edges on
  `straight-on-primal` walls: for each wall the mean of the initial $q$ beside
  it (`boundary-data`), the mean of the current $q$ (`loop-mean`), or no rule
  (`plain`), with which the total circulation drifts. In the runs below the three differ by less than
  0.01%, and in a box with 20% variation in buoyancy the first two differed by a hundredth of the
  discretization error. With open faces the default is `plain`, because flow along a wall leaves through its ends.
- `vorticity.half_cells` chooses the vorticity term next to the half cells of `straight-on-primal`, at walls and
  open faces. TRiSK's $Q(q)F$ gives the first edges normal to the boundary half of the Coriolis term of a flow
  along it. `corrected` (default) uses $P^\dagger Q(q) P F$ instead, which extrapolates the value on these edges from the
  next two and does no work either. In exchange a uniform $q$ changes in the four cells next to the boundary
  wherever the flow converges there. `compatible` keeps $Q(q)F$ and a uniform $q$, at first order next to the boundary.

The half cells of `straight-on-primal` hold $|c|$ times the values of $h$, $S$ and the other densities on
the boundary, where the pressure acts, in the initial condition, the exterior states and the `error_*`
statistics.

With walls the statistics gain `wall_circulation` and
`baroclinic_wall_source`, its rate of change, for the wall around a box, or
per wall in a channel (`wall_circulation_y_low`, `wall_circulation_y_high`).
They are oriented so that the circulations add up to $\sum dv$. `v_wall` is
written to `fields.h5`; it has no `error_*`.

Relative L2 errors (`error_v`) at $16^2$, $32^2$ and $64^2$ cells, from the
[verification report](../verification/generated/tswe-walls.md):

| Config | Problem | `twisted-on-primal` | `straight-on-primal` |
|---|---|---|---|
| `channel-jet-curl-form.yaml` | M1b without moisture, uniform jet in a channel, one day | 3.0e-4, 7.8e-5, 2.0e-5 | 3.2e-4, 8.2e-5, 2.1e-5 |
| `kelvin-wave-curl-form.yaml` | coastal Kelvin wave, 12 hours | 3.1e-2, 7.8e-3, 2.0e-3 | 1.7e-1, 6.8e-2, 2.5e-2 |
| `geostrophic-gyre-curl-form.yaml` | steady gyre in a closed basin, one day | 3.8e-3, 1.0e-3, 2.7e-4 | 3.5e-3, 9.5e-4, 2.6e-4 |

Steady flows are as accurate on both mappings. Waves along a wall are not: the flow of the Kelvin wave converges
at the wall, where `straight-on-primal` keeps a first-order error. Prefer `twisted-on-primal` for coastal waves
and where a uniform potential vorticity matters up to the wall. With `half_cells: compatible` the three
errors at $64^2$ are 1.8e-3, 1.3e-2 and 5.6e-3.

(curl-form-open-faces)=
### Open faces

```yaml
mesh:
  periodic: false
  boundaries: {default: slip-wall, x-low: inflow, x-high: transmissive}
```

The types are those of the [Lie–Poisson bracket](#lp-boundaries). `inflow` compares the flow with an exterior state: the
initial condition of the run, another `state`, or with `moving: true` the state at each stage time.
`transmissive` compares it with the cells beside the face. Both let waves that travel outward leave.

The bracket stays closed and skew, and a term outside of it adds the flux through the faces. With the outward flux
$F_b$ through a piece $b$ of a face,

$$
h_t \mathrel{-}= F_b, \qquad a_t \mathrel{-}= \sigma_a F_b, \qquad
\frac{dH}{dt} = -\sum_b F_b\,B^*_b, \qquad B^* = K + s\,(h + b),
$$

where $\sigma_a = a/h$ is the value inside where the fluid leaves and the exterior one where it enters. The statistics
`boundary_energy_rate` and `boundary_mass_rate_<a>` give the rates, and the budgets close to round-off. One condition holds
at each open face, that for the wave that would travel inward. With the outward velocity $u$, the exterior state $T$
and $c = \sqrt{s h_T}$,

$$
B^* - B^*_T = (c + u_T)\,(u - u_T).
$$

Where the fluid leaves, $T$ has the buoyancy and the tangential velocity of the fluid inside and the pressure
$s h^2/2$ of the exterior state, so a front of buoyancy passes without a reflection. For `transmissive` faces the condition
becomes $u_t + (c + u)\,\partial_n u = 0$. The potential vorticity that enters is that of the exterior state, or $f/h$
through a `transmissive` face.

- The condition is exact for waves normal to the face. Oblique ones reflect in part: of a round hump of 10 m, 0.13 m or less are
  left in the box after one and a half crossings on `twisted-on-primal`, and 0.3 m or less on `straight-on-primal`.
- A `transmissive` face has no memory of a state to return to, and where fluid enters through one it brings the
  values of the cells beside it. Use `inflow` where fluid enters for long.
- The exterior state has to flow through the face more slowly than its gravity waves ($|u| < \sqrt{s h}$), and a whole face
  takes one type and one state.
- With a [`step_limiter`](time-integration.md#shallow-water-bounded-steps) what enters has the ratios of the exterior state, and
  what leaves takes $\sigma_a F_b$ as far as the bounds of its cell allow. `local` counts the exterior ratio among the neighbours, and `global` holds
  if the exterior state is within the bounds. The members of `sums` leave with the ratios of their cell. A disc of buoyancy
  that enters or leaves with `local` bounds has errors at most 7% larger in $S$ than without a limiter ($32^2$ cells, `ssprk3`).
- `vorticity.scheme: interior-product`, `transport.scheme: lie`, `vorticity.wall_circulation: hold` and `wall_rule:
  boundary-data` are errors with open faces, and `shallow-water-viscosity` and `moist-diffusion` take slip walls only.

Relative L2 errors (`error_v`) at $16^2$, $32^2$ and $64^2$ cells, from the
[verification report](../verification/generated/tswe-open.md):

| Config | Problem | `twisted-on-primal` | `straight-on-primal` |
|---|---|---|---|
| `open-channel-jet-curl-form.yaml` | sine jet through a channel with open ends, one day | 8.2e-3, 2.1e-3, 5.3e-4 | 1.4e-2, 3.0e-3, 7.2e-4 |
| the same, `profile: uniform` | uniform flow, not zero at the walls | 3.4e-3, 1.1e-3, 2.9e-4 | 8.3e-3, 1.9e-3, 4.1e-4 |
| the same, `boundaries: {default: inflow}` | uniform flow through two open faces and along the other two | 5.9e-3, 1.5e-3, 3.9e-4 | 8.8e-3, 2.0e-3, 4.2e-4 |
| `open-buoyancy-patch-curl-form.yaml` | a disc of 20% higher buoyancy leaves | 1.1e-4, 3.2e-5, 8.4e-6 | 6.0e-4, 1.6e-4, 4.1e-5 |
| the same, `center: [-0.5e+6, 0.0]` | the disc enters | 8.0e-5, 2.2e-5, 5.6e-6 | 2.8e-5, 8.5e-6, 2.2e-6 |

Every case is second order on both mappings. Where the velocity across a face changes along the flow, as for a uniform flow
through the sector of an annulus, the order falls to about 1.5 on `twisted-on-primal` and 1 on `straight-on-primal`: `error_h` at 64 cells
is $6.2\times10^{-6}$ and $3.5\times10^{-5}$. `open-box-waves-curl-form.yaml` is the hump that leaves the box.

(lp-boundaries)=
## Boundaries of the Lie–Poisson bracket

`mesh.boundaries` sets the type of every face of a non-periodic axis:

```yaml
mesh:
  periodic: [false, true]
  boundaries: {default: slip-wall, x-low: inflow, x-high: transmissive}
```

Keys are `default` and the faces `x-low`, `x-high`, `y-low`, `y-high`,
`z-low`, `z-high`; naming a face of a periodic axis is an error. Types:

- `slip-wall` (default): no flux through the face. The bracket closes its
  transport at the boundary: densities use $T_a = d\,P\,K_a$ with
  $K_a w = i_w a$ and $P$ DecLib++'s boundary projection (no flux through
  boundary faces), and the momentum blocks are closed the same way. Every
  block keeps its exact negative adjoint, so the bracket stays skew, energy
  and mass are conserved to round-off, and the wall pressure acts on the
  momentum. The force in a cell is the mean of those of its two faces across
  each axis, and a closed face has none. With `wall_cells: corrected`, the
  default in shallow water, the face inside therefore counts fully in the
  cells beside a wall, and flows along walls are second order. By adjointness the
  velocity across the wall then counts twice in the flux through that face. This keeps the
  conservation, and waves reflect at second order. With `velocity_order: 4` the
  velocities of the first three cells are combined such that the adjoint of the fourth-order interpolation gives
  every cell beside a wall its whole force, exactly where the force is linear. Between walls this halves
  the error of a developed flow. `compatible`, the default
  for the compressible Euler equations, leaves these cells with half of the pressure
  force, which makes flows along walls first order.
  With rotation the default `coriolis_force: balanced` has the same means at walls, see [there](#balanced-coriolis).
- `transmissive`: the exterior state is a copy of the boundary cell.
- `inflow`: the exterior state is the initial condition evaluated one cell
  beyond the face (fixed in time, unless the segment is `moving`).

A face can be split into **segments** of different types. Instead of a type
name, give one segment or a list of them:

```yaml
mesh:
  boundaries:
    x-low:                                   # a jet through part of the inlet
      - {type: inflow, y: [-0.05, 0.05],
         state: {name: uniform, params: {rho: 5.0, u: 30.0, p: 0.4127}}}
      - {type: transmissive}
    y-low:                                   # post-shock inflow, then a wall
      - {type: inflow, x: [0.0, 0.16666666666666666]}
      - {type: slip-wall}
    y-high: {type: inflow, moving: true}     # the initial condition's fields at each stage time
```

A segment has a `type`, optional ranges `[lo, hi]` of the coordinates
tangential to the face (`x`, `y`, `z`; a range of the face's normal
coordinate is an error), and for `inflow`:

- `state`: an `initial-conditions` block `{name, params}` whose fields give
  the exterior state (default the run's own initial condition);
- `moving` (default false): evaluate the exterior state at each stage time
  instead of once at t = 0. The state must define its fields at later times:
  initial conditions with an exact solution do, and so does `oblique-shock`
  (the translating shock); the run fails at the start otherwise.

Each boundary face of the grid belongs to the first segment whose box holds
its centre; faces in no segment are slip walls. `default` takes only a type
name. The time step from `cfl` counts the exterior states' wave speeds, so a
jet faster than anything in the initial state sets it.

Open faces (`transmissive`, `inflow`) add a boundary term outside the
bracket, $x_t = J\nabla H + M\nabla S + \beta(x)$: with the ghost state $g$,
the face velocity $u_f = \tfrac12(u_c + u_g)\cdot n$ and first-order upwind
values $\hat{\cdot}$,

$$
\begin{aligned}
a_c &\mathrel{-}= |f|\,\hat a\,u_f,\\
m_c &\mathrel{-}= |f|\,\hat m\,u_f - \tfrac{|f|}{2} n \sum_a \hat a\,(B_{a,c} - B_{a,g})
      - \tfrac{|f|}{2} n \sum_k \hat m_k\,(u_{c,k} - u_{g,k}).
\end{aligned}
$$

For a copied ghost only the advective fluxes remain. For `velocity-gradient`
the velocity gradient of the bracket has half the difference to the cell
inside in the cells beside an open face, and the last term adds the half to
the exterior state; at the other boundaries it is one-sided.

With `velocity_order: 4` the difference of $w$ across an open side, for the
transport and for the force alike, is

$$
\tfrac{1}{16}(-8 w_g - w_0 + 10 w_1 - w_2) \quad\text{and}\quad
\tfrac{1}{16}(w_g - 10 w_0 + 10 w_2 - w_3)
$$

in the first and the second cell counted inward: the weights of the other
cells with $2 w_g - w_0$ for a second exterior value. It is exact for a linear
$w$. The bracket has its skew part, with the weights $(8, 9, -1)/16$ for the
velocity through the first face inside, and the rest,
$(w_1 - w_0)/16$ and $(w_g - w_0)/16$, joins $\beta$. The energy and mass budgets
close exactly: $dH/dt = \langle \nabla H, \beta\rangle$, reported as the
statistics `boundary_energy_rate` and `boundary_mass_rate_<a>` (one per
advected density). Open faces need every advected quantity to be a density.
The viscous regularization carries no diffusive flux through any boundary
face; the entropy-variable dissipation dissipates at slip walls against the
mirror state ([below](#entropy-variable-dissipation)).

(lp-open-condition)=
**Waves that leave: `open_condition`.** With the mean velocity and pressure of the two cells (`central`, the default) an open
side sends back waves that should leave. An `inflow` side keeps all the energy of a wave in a fluid at rest, and a `transmissive` one
amplifies the short waves that arrive from the other side.

```yaml
model:
  poisson_brackets:
    - {type: lie-poisson, open_condition: characteristic}
```

`characteristic` takes from outside only the waves that travel inward. With the undisturbed flow $r$ in the cell inside, the
deviations $\delta u = (u_c - u_r)\cdot n$ and $\delta p = \sum_a a\,\delta B_a + m\cdot\delta u$, the speed $c$ of the waves (sound, or
$\sqrt{hs}$ in shallow water) and $Z = \rho c$, the face has

$$
u_f = \tfrac12(u_c + u_g)\cdot n + \frac{\delta p}{2Z}, \qquad
p_f = \tfrac12(p_c + p_g) + \tfrac12 Z\,\delta u
$$

for $|u\cdot n| < c$. A flow that leaves faster than $c$ takes both from inside, one that enters faster takes both from outside. For `inflow` the
undisturbed flow is the exterior state in the cell itself, so a steady exterior flow passes whatever its gradients and the bottom.
For `transmissive` it is the flow in the next cell inside. It works in shallow water and for the compressible Euler equations, on every grid,
with segments and a moving inflow, and with both orders of the velocity; the budgets above close as before.

Of a round hump of 10 m on 1000 m of water, 1.5 crossings after its start, the largest depth left in the box in metres ($64^2$ cells, WENO5):

| Sides | `velocity_order` | `central` | `characteristic` |
|---|---|---|---|
| `transmissive` | 2 | 1.49 | 0.14 |
| `transmissive` | 4 | grows (568) | 0.09 |

The condition is exact for waves normal to the side; oblique ones reflect in part.

Problems that use segments and moving inflow
(`configs/compressible-euler/`, studies in the verification report):
`double-mach-reflection.yaml` (segmented bottom face, moving top face),
`mach-80-jet.yaml` and `mach-2000-jet.yaml` (inflow segment with its own
`uniform` state), `noh-2d.yaml` and `noh-3d.yaml` (moving exact inflow).

(lp-mapped-meshes)=
### Mapped meshes

`mesh.geometry` maps the logical box of cells onto a curved grid (DecLib++'s
mapped manifolds); the cells keep their indices, faces and boundary names,
and `cells` still counts them per logical axis:

```yaml
mesh:
  dim: 2
  cells: [40, 80]
  periodic: false
  geometry: {type: annulus, radii: [0.5, 2.0], angles: [90, 270], center: [0, 0]}
  boundaries: {x-low: slip-wall, x-high: inflow, y-low: transmissive, y-high: transmissive}
```

- `rectilinear` (default): the box of `lengths` and `origin`.
- `annulus` (2D, or a cylindrical shell in 3D with z along axis 2): axis 0 is
  the radius from `radii[0]` to `radii[1]` (> 0), axis 1 the angle from
  `angles[0]` to `angles[1]` in degrees counterclockwise from the x axis,
  around `center` (the origin); `lengths` and `origin` are ignored on these
  axes. So `x-low` is the inner circle and `y-low` the first ray. A full
  circle needs `angles[1] = angles[0] + 360` and `periodic: [false, true]`;
  the radial axis cannot be periodic. The map is orthogonal with an analytic
  Jacobian.
- `perturbed-line`: the rectilinear box with the vertices of one grid plane
  normal to `axis` (1) at `position` (an interior vertex plane; default the
  middle one) moved along `axis` by `+-amplitude` cell widths in alternation
  (|amplitude| < 0.5; an even cell count on periodic axes), as in Quirk's
  odd-even decoupling test. Each cell is a bilinear (trilinear) map.

Four maps of the box serve grid studies. With $s_a = (\xi_a - o_a)/L_a$ the
position along axis $a$ relative to its length:

| `type` | Map of $s$ | Keys |
|---|---|---|
| `stretched` | $s_a + A_a \sin 2\pi s_a$ | `amplitude`: one number, or one per axis |
| `wavy`, `shape: product` (default) | $s_a + A \prod_b \sin 2\pi s_b$ | `amplitude`; dim 2 or 3 |
| `wavy`, `shape: transverse` | $s_a + A \sin 2\pi s_{a+1}$, axes taken cyclically | the same; walls become curved |
| `sheared` | $s_0 + S s_1$ | `shear`; axes 0 and 1 must be periodic |
| `rough` | every vertex moved at random by up to `amplitude` cell widths per coordinate | `amplitude`, `seed` (0) |

- `stretched` is orthogonal, so every Hodge star takes it. The others need
  a star for non-orthogonal grids where a model lets you choose one ([curl form](#shallow-water-stars)); `lie-poisson` in shallow water needs none.
- A grid that would fold is refused: `amplitude` must be below
  $1/2\pi \approx 0.159$ (`wavy` with `product` in 3D: below
  $\sqrt 3/4\pi \approx 0.138$), and at most $1/(2\,\mathrm{dim})$ for `rough`.
- `rough` cells have straight edges, and walls stay flat. A vertex's shift
  depends on `seed` and its number in the grid only, so the grid is the
  same on any number of ranks. Refining the grid gives new shifts of the
  same relative size: the cells never become smooth.
- The domain stays the box for `stretched`, `wavy` with `product`, `rough`,
  and a `sheared` grid with a whole number for `shear`. With other shears the
  periodic copies are shifted along axis 0, and initial conditions must
  have that period.
- `prescribed-advection` takes `inflow` faces on all four; other models take them on `stretched` only, with the exterior state one width of the cells beside the face away. The
  `viscous-regularization` does not take `sheared`.

`mesh.layout` places the cells along each axis with walls (one name, or one per
axis): `uniform-primal` (the default), `uniform-dual` (equal dual cells; the
cells at the walls are 3/2 as wide as the others), `shifted-dual` and `shifted-both` (the two
dual vertices next to a wall moved, with the first vertex plane too for
`shifted-both`; at least 6 cells). DecLib++'s high-order Hodge stars have their
best orders at walls on these. Periodic axes ignore the key. `hodge-laplacian` and
`prescribed-advection` take every layout; other models need equal cells and
refuse them.

On a mapped mesh the cell volumes, widths and centroids come from the map
(the width that the time step uses is, on the four maps of the box, the smallest
ratio of a cell's volume to its largest face),
the face means of the Lie–Poisson bracket (arithmetic and Gibbs–Duhem) are
taken on the rectilinear reference grid of the same topology, and an
`inflow` face evaluates its exterior state one cell beyond the face in the
logical coordinates (one radial or angular step on the annulus). Both metric
brackets apply: the viscous regularization with each face's normal, area and
the distance between the two cell centroids (the symmetric stress uses the
face-normal difference of the velocity plus the tangential part of the mean
of the cells' velocity gradients), and the entropy-variable dissipation with
the physical face areas. Momentum stays in Cartesian components.

The curl form uses the edges, cells and unit normals of the map in the same way on `stretched` and `annulus`, with $v$ along the edges, and conserves energy and mass there as on a uniform
grid. A vortex in a ring between two circular walls stays steady to second order (`twisted-on-primal`: relative errors of about $2\times10^{-6}$ at $16\times64$ cells).

A uniform flow is not exactly steady on a curved grid (DecLib++ evaluates the
Jacobian at face centres): on the annulus its error falls at second order; on
the perturbed grid line the Jacobian jumps by O(amplitude) across the moved
plane and the error is proportional to the amplitude, not to the cell size.

Problems (`configs/compressible-euler/`, studies in the verification report):
`quirk-duct.yaml` (a Mach 6 shock along a duct with a perturbed centre line),
`cylinder-bow-shock.yaml` (Mach 3 flow past a cylinder on a half annulus),
`polar-noh.yaml` (Noh's implosion on a quarter annulus with moving exact
inflow on both circles) and `polar-sedov.yaml` (Sedov's blast on a quarter
annulus around a small hole).

(compressible-euler-model)=
## Compressible Euler (Lie–Poisson with a viscous regularization)

The `lie-poisson` bracket with the `compressible-euler` Hamiltonian (1D, 2D
or 3D) evolves the mass density $\rho$, the momentum density $m$ and the
entropy density $s$ of a fluid with internal energy density
$U(\rho, s) = \rho e(\rho, s/\rho)$ (see [Equations of state](#equations-of-state)).
For the default ideal gas

$$
H = \int \frac{|m|^2}{2\rho} + U(\rho, s),\qquad
p = \rho^\gamma e^{s/(\rho c_v)},\quad U = \frac{p}{\gamma - 1},\quad
c_v = \frac{R}{\gamma - 1},
$$

so $T = \partial U/\partial s = p/(\rho R)$, $B_\rho = -|u|^2/2 + (c_p - \eta)T$
($\eta = s/\rho$) and $B_s = T$. With any equation of state
$B_\rho = -|u|^2/2 + \mu$, with the chemical potential $\mu = e + p/\rho - T\eta$,
and $B_s = T$. The entropy functional is `total-entropy`, $S = \int s$.

```yaml
mesh: {dim: 1, cells: [400], lengths: [1.0], periodic: false, boundaries: {default: transmissive}}
model:
  poisson_brackets:
    - type: lie-poisson
      transport: {reconstruction: centered}
      face_means: gibbs-duhem                  # momentum-conserving face values (default reconstruction)
      # expanding_faces: {width: 0.1}          # optional: upwind inside the bracket on expanding faces
      # point_jacobians: on-the-fly            # derivatives without stored blocks (default cached)
  metric_brackets:
    - type: viscous-regularization
      coefficient: {type: entropy-viscosity}   # wavespeed (default) | entropy-viscosity | constant
                                               # optional: residual, face, limiter, limiter_variable
      stress: symmetric                        # default (eps rho grad^s u); or full (eps rho grad u)
      heat_flux: {type: none}                  # none (default) | scaled | prandtl | constant
  hamiltonian: {type: compressible-euler, gamma: 1.4, gas_constant: 1.0}
  # or, with another equation of state:
  # hamiltonian: {type: compressible-euler, eos: {type: stiffened-gas, gamma: 4.4, p_inf: 6e8, cv: 1816}}
  entropy: {type: total-entropy}
```

### Equations of state

The Hamiltonian takes either the ideal-gas keys `gamma` (1.4) and
`gas_constant` (1) or an `eos` block, not both. Every type is a complete
fundamental relation $e(\rho, \eta)$ of the Grüneisen form

$$
e = e_c(\rho) + c_v T,\qquad T = \exp\bigl(L(\rho) + \eta/c_v\bigr),\qquad
p = \rho^2 e_c'(\rho) + \Gamma(\rho)\,\rho c_v T,\quad \Gamma = \rho L',
$$

with a constant specific heat $c_v$, so the temperature, the entropy and the
sound speed are defined everywhere the fluid is, and the bracket, the viscous
regularization and the Gibbs–Duhem face means work unchanged. `eos.type`:

| `type` | Pressure | Keys (defaults) |
|---|---|---|
| `ideal-gas` | $p = \rho R T$ | `gamma` (1.4), `gas_constant` (1) |
| `stiffened-gas` | $p = (\gamma - 1)\rho c_v T - p_\infty$ | `gamma`, `p_inf` (0), `cv` ($1/(\gamma-1)$), `q` (0) |
| `noble-abel` | $p = (\gamma - 1)\rho c_v T/(1 - b\rho)$ | `gamma`, `b` (0), `cv`, `q` |
| `noble-abel-stiffened-gas` | $p = (\gamma - 1)\rho c_v T/(1 - b\rho) - p_\infty$ | `gamma`, `p_inf`, `b`, `cv`, `q` |
| `van-der-waals` | $p = \rho R T/(1 - b\rho) - a\rho^2$ | `a` (0), `b` (0), `gamma` (1.4), `gas_constant` (1); $c_v = R/(\gamma - 1)$ |
| `jwl` | $p = A(1 - \tfrac{\omega}{R_1 V})e^{-R_1 V} + B(1 - \tfrac{\omega}{R_2 V})e^{-R_2 V} + \omega\rho e$, $V = \rho_0/\rho$ | `A`, `B`, `R1`, `R2`, `omega`, `rho0` (required), `cv` (1), `q` (0) |
| `mie-gruneisen` | $p = p_H(\rho) + \Gamma_0\rho_0(e - e_H(\rho))$, linear $U_s$–$u_p$ Hugoniot | `rho0`, `c0`, `s`, `Gamma0` (required), `cv` (1), `chi_range`, `table_cells` (4096) |

The stiffened and Noble–Abel energies are $e = c_v T + p_\infty(1/\rho - b) + q$;
van der Waals has $e = c_v T - a\rho$. JWL is completed with the constant
$c_v$ and $\Gamma = \omega$. Mie–Grüneisen uses
$p_H = \rho_0 c_0^2\chi/(1 - s\chi)^2$, $e_H = p_H\chi/(2\rho_0)$,
$\chi = 1 - \rho_0/\rho$ and $\Gamma\rho = \Gamma_0\rho_0$; its cold curve
solves a linear ODE in $\chi$ and is tabulated on `table_cells` intervals of
`chi_range` (default $[-1, 0.9/s]$, a run fails if a density leaves it) with
quintic Hermite interpolation (exact first and second node derivatives, so the
cold energy is $C^2$ and its third derivative is piecewise continuous). A state $(\rho, p)$ of an initial condition
must have a positive temperature ($p$ above the cold curve, $\rho < 1/b$),
otherwise the configuration is rejected.

With `face_means: gibbs-duhem` the bracket inverts $(\mu, T) \mapsto (\rho, s)$
at the face quadrature points by a safeguarded Newton iteration in
$\ln\rho$ that starts from the interpolated cell densities. It needs
$(\partial p/\partial\rho)_T > 0$: below the van der Waals critical
temperature $8a/(27bR)$ several densities share $\mu$ and $T$, and the
iteration stays on the branch of its starting density. The face values
are a node of the tendency graph with exact first and second derivatives:
the quadrature runs once more in dual numbers (first derivatives) and
hyper-dual numbers (second derivatives) of the face means and jumps of
$\mu$ and $T$, and the inversion is differentiated by the implicit
function theorem from the second and third derivatives of the Helmholtz
energy $F(\rho, T) = \rho e - Ts$ ($\partial(\rho, s)/\partial(\mu, T)$
is the inverse of its Hessian in $\rho$). The key `point_jacobians`
chooses how the first derivatives are applied: `cached` (the default)
stores a small dense block per face at each point, the fewest quadrature
runs; `on-the-fly` stores nothing and runs the quadrature in dual numbers
at every product (once per face, or once per input of a face for a
transposed product), which saves memory on large 3D grids. Both give the
same derivative to round-off. Expanding faces
(`expanding_faces`) keep the face values as a frozen coefficient, so their
linearization is approximate. The convergence
study [euler-eos-smooth](../verification/generated/euler-eos-smooth.md)
shows second order with every type on entropy waves; the 1D problems of
[Reference solutions](reference-solutions.md) cover shock tubes, Noh
problems and blast waves with these equations of state.

### Viscous regularization

`viscous-regularization` is the thermodynamically compatible parabolic
regularization of Abgrall, Busto and Dumbser, written as the metric bracket

$$
(F, G) = \int \epsilon T \sum_j (D_j F)^T A^{-1} (D_j G)\,dx,\qquad
D_j F = \partial_j F_q - \frac{F_s}{T}\partial_j \nabla H ,
$$

with $q = (\rho, m, s)$ and $A$ the Hessian of the energy density. In the
conservative variables $U = (\rho, m, E)$ it is common diffusion
$\partial_t U = \nabla\cdot(\epsilon\nabla U)$, Svärd's Eulerian model, and it
uses the full velocity gradient as the stress. By default GEMINA replaces that
stress with the symmetric one, $\tau = \epsilon\rho\nabla^s u$, Guermond and
Popov's stress, so that the regularization is rotation invariant. In 1D the
two are the same.

The discrete bracket is in Onsager form,
$(A, G) = \sum_k \sum \Phi_k(\nabla A)\cdot W_k\,\Phi_k(\nabla G)$, so it is
symmetric and positive, energy is conserved exactly and the entropy
production $(S, S)$ is nonnegative whatever the coefficients. Every channel
reads the cell values of the conservative-variable gradient
$\phi = (a_\rho - r a_s/T,\ a_m - u a_s/T,\ a_s/T)$ of a test gradient
$(a_\rho, a_m, a_s)$, with $r = \partial H/\partial\rho$. On $\nabla H$,
$\phi = (0, 0, 1)$ in every cell, so the jumps of $\phi$ vanish and the
bracket is degenerate cell by cell. On $\nabla S$, $\phi$ is the vector of
entropy variables $(-r/T, -u/T, 1/T)$. $[\cdot]$ is a jump across a face and
$\bar\cdot$ the mean of its two cells.

| Channel | Force $\Phi$ | Weight | Effect |
|---|---|---|---|
| mass and internal energy (`symmetric`) | $X_\rho = [\phi_\rho] + \bar u\cdot[\phi_m] + K[\phi_E]$, $X_E = [\phi_E]$ per face | $\tfrac{|f|}{h}\epsilon L$, $L$ the $2\times 2$ secant mobility | fluxes exactly $\epsilon[\rho]/h$ and $\epsilon[\rho e]/h$, carrying $\bar u$ and $K$ |
| stress (`symmetric`) | row $b$ of $\mathrm{sym}\,G(a_m) - \tfrac{\bar a_s}{\bar T}\mathrm{sym}\,G(u)$ per face normal to $b$ | $|c|\,\epsilon\bar\rho\bar T$ (times `stress_factor`) | $\nabla\cdot(\epsilon\rho\nabla^s u)$ |
| all of $U$ (`full`) | $[\phi]$ per face | $\tfrac{|f|}{h}\epsilon L$, $L$ the $(n+2)^2$ secant mobility | exactly $\epsilon\Delta_h(\rho, m, E)$ |
| heat (`heat_flux`) | $T_g[a_s/T]$ per face, $T_g = \sqrt{T_1T_2}$ | $\tfrac{|f|}{h}\kappa$ | Svärd's $\nabla\cdot(\kappa\nabla T)$, energy flux exactly $\kappa[T]/h$ |

The discretization choices, in detail:

- **Secant mobilities.** The continuous bracket uses the inverse entropy
  Hessian $K^{-1} = -\partial U/\partial v$. On a face GEMINA takes the mean
  $L_0$ of the two cells' $K^{-1}$ and applies the BFGS update
  $L = L_0 - L_0 zz^TL_0/(z^TL_0z) + dd^T/(z^Td)$, with $z$ the jump of the
  entropy variables and $d$ the jump of the matching conservative variables,
  so that $Lz = d$ exactly. $L$ stays symmetric positive definite because
  the entropy is strictly concave ($z^Td > 0$). The fluxes on $\nabla S$ are
  then exactly the discrete common-diffusion fluxes, so the mass flux is
  exactly $\epsilon[\rho]/h$ (the density minimum principle of
  Guermond–Popov). Where the jump is too small to resolve $z^Td$, $L = L_0$.
  $L_0$ only affects gradients other than $\nabla S$, so the tendency doesn't
  depend on it.
- **Kinetic energy on the face.** $K = |\bar u|^2 - \overline{|u|^2}/2$ makes
  $X(\nabla S)$ exactly the jump of the entropy variables $(-g/T, 1/T)$ of
  $(\rho, \rho e)$, $g = r + |u|^2/2$, by the product rule for arithmetic
  means. With the symmetric stress, the total energy flux therefore differs
  from $\epsilon[E]/h$ by $-\epsilon|[u]|^2[\rho]/(4h)$, which is third order
  in the jumps. Total energy is still conserved exactly.
- **Face gradient.** On a face normal to axis $b$, the face gradient
  $G(w)$ of a cell vector field takes the normal derivatives
  $\partial_b w_k$ from the compact jump $[w_k]/h_b$ and the tangential
  derivatives $\partial_k w_b$ from the face mean of DecLib++'s
  `VelocityGradient` (centered, one-sided at non-periodic boundaries). Each
  face carries row $b$ of $\mathrm{sym}\,G$, so summing the faces of every
  axis counts each entry of $\nabla^s u$ once. The compact normal jumps damp
  every odd–even velocity mode, and a rigid rotation produces no stress
  (both are unit tests). `stress_factor` (default 1) scales the stress:
  2 gives $2\epsilon\rho\nabla^s u$, whose $\partial_j(\epsilon\rho\partial_j u_i)$
  part equals that of the full-gradient stress.
- **Heat flux.** `heat_flux.type` is `scaled` ($\kappa = $ `coefficient`
  $\epsilon\rho c_v$), `prandtl` ($\kappa = \epsilon\rho c_p(1 - \Pr)/\Pr$,
  Svärd's choice with $\mu = \rho\epsilon$; `prandtl` in $(0, 1]$, default
  0.72) or `constant` (`value`).

Boundary faces carry no diffusive flux.

One viscosity $\nu = \epsilon$ per cell, shared by every channel. The coefficients
are computed once per stage and frozen, so the bracket properties hold
exactly. `coefficient.type`:

- `wavespeed`: $\nu = c_{max} h (|u| + c)$, `c_max` (0.5). First order.
- `entropy-viscosity`: $\nu = \min(c_{max} h(|u| + c), c_E h^2 R/n)$ with a
  residual $R$ per cell and $n = \max|q - \bar q|$ for the quantity $q$ whose
  residual it is; `c_E` (8, chosen on Sod's problem). Time derivatives come
  from the Poisson tendency, fluxes from a centered divergence. `residual`:
  - `energy` (default): $q = E$, $R = |\partial_t E + \nabla\cdot((E+p)u)|$.
    Because $s$ is a prognostic variable, the residual of $s$ itself
    vanishes identically (the bracket advances $s$ by its own flux
    divergence), and $E(\rho, m, s)$ plays the part of Guermond–Pasquetti–Popov's
    entropy.
  - `specific-entropy`: $q = \sigma = s/\rho$,
    $R = |\partial_t\sigma + u\cdot\nabla\sigma|$ with
    $u\cdot\nabla\sigma = \nabla\cdot(\sigma u) - \sigma\nabla\cdot u$.
  - `entropy-function`: $q = \eta = \rho(\sigma - \sigma_0)^2$, $\sigma_0$ the
    mean specific entropy, $R = |\partial_t\eta + \nabla\cdot(\eta u)|$.
  - a list, such as `[energy, specific-entropy]`: the largest normalized
    residual $R/n$ of the list, so that shocks (energy) and contacts
    (entropy) both switch the viscosity on.

  Both entropy residuals are large at contacts and small in smooth flow, but
  at shocks they grow only with the entropy jump, which is third order in the
  shock strength, so shocks get less viscosity than with `energy`.
- `constant`: $\nu = $ `value`.

`coefficient.face` sets the face viscosity: the `mean` of $\nu$ over the two
cells (default) or the larger value, `max` (Rusanov's local maximum).

`coefficient.limiter` (default `none`) multiplies the face viscosity by a
factor in $[0, 1]$ to reduce the dissipation where the flow is
smooth, as the `minbee` flux of DecLib's AdvDen does. It depends on the state
only, so the bracket stays symmetric and dissipative.

- `minbee`, `van-leer`, `van-albada`: $1 - \min(L(j_-/j), L(j_+/j))$ with $j$
  the jump of an indicator $q$ across the face, $j_-$, $j_+$ its jumps across
  the faces before and after it along the same axis, and $L$ the limiter
  clipped to $[0, 1]$: $r$ (minbee), $2r/(1+r)$ (van Leer),
  $(r^2+r)/(r^2+1)$ (van Albada). Smooth monotone data is barely diffused;
  local extrema, discontinuities and faces next to a boundary keep the full
  viscosity.
- `jameson`: $\min(1, k\max(\psi_1, \psi_2))$ over the two cells with
  $\psi = |q_- - 2q + q_+|/(q_- + 2q + q_+)$ along the face's axis (one-sided
  next to a boundary); $k$ = `switch_scale` (4, the best of 1, 4, 10 and 30 on
  Sod's problem).
- `compression`: $\max(\psi_1, \psi_2)$ with
  $\psi = (\nabla\cdot u)^2/((\nabla\cdot u)^2 + |\nabla\times u|^2 + (t(|u|+c)/h)^2)$
  where $\nabla\cdot u < 0$ and 0 elsewhere, from the centered velocity
  gradient; $t$ = `compression_threshold` (0.01). Shocks keep the viscosity,
  expansions (rarefactions) get none.

- `second-difference`: $\max(\psi_1, \psi_2)$ with
  $\psi = |j_+ - j_-|/(|j_+| + |j_-|)$, $j_\pm$ the jumps of $q$ across the
  cell's two faces along the face's axis, the largest over $q = \rho$, $p$
  and the Mach numbers $u_k/c$. Linear data gets no viscosity, local extrema
  and steps all of it.

`coefficient.limiter_variable` is the indicator $q$ of the ratio limiters and
of `jameson`: `energy` (the total energy density, default of the ratio
limiters, AdvDen's choice), `density` or `pressure` (default of `jameson`).
`configs/compressible-euler/riemann-sod-minbee.yaml` is Sod's problem with
the minbee-limited `wavespeed` coefficient. The verification report compares
coefficients and limiters on the 1D Riemann problems, with centered transport
and with WENO5 transport and the tanh upwind switch, and sweeps the switch
width.

`coefficient.speed` is the wave speed in all of this: `absolute` (default) is
$|u| + c$, which depends on the frame; `relative` is $\sqrt{c^2 + J}$ with $J$ the
squared jumps of $u$ to the neighbours, averaged over the two of an axis and
summed over the axes. With `relative` the bracket is the same in every
frame that moves with a constant velocity, if the limiter is too: `none`,
`jameson` or a ratio limiter on `pressure` or `density`, or `compression`.
The `guermond-popov` target needs `absolute`.

`coefficient.derivatives` says what a linearization sees of the viscosity.
`exact` differentiates it (piecewise, the active branch). That is the default
for the types `wavespeed` and `constant` with the limiter `none`, `jameson` or
`second-difference`, which are formulas of a few cells. `frozen` holds it, for
a sparser linearization; it is the only choice for everything else. The
tendency is the same.

```yaml
metric_brackets:
  - type: viscous-regularization
    coefficient: {type: wavespeed, face: mean, limiter: jameson, speed: absolute, derivatives: exact}
```

**Derivatives.** The bracket is a graph of DecLib++ operators and GEMINA
point nodes: the cell thermodynamics, the cell mobilities (with
`stress: full`, the conservative-variable $K^{-1}$ of each cell, a dense
solve) and the secant update on each face are
point nodes with exact first and second derivatives (`point_jacobians`:
`cached`, the default, stores each point's first-derivative block, and
`on-the-fly` recomputes it from the point), and the face gradients, means
and jumps are DecLib++ operators. With `coefficient.derivatives: exact` the
face viscosity is part of the graph too, so the bracket has the exact
derivatives of the active branches: of the viscosity's switches, and of the
faces whose jump is too small for the secant update (there $L = L_0$). With
`frozen` the face viscosity, with its limiter, is a frozen node: approximate
Jacobians and the time integrators' Newton solves hold it fixed at the
state, and tangents, adjoints and Hessian–vector products report the
derivative as approximate. With `target: guermond-popov` the bracket is
exact in $dS$, with every coefficient frozen at the state.

**Guermond–Popov target and convex limiter.** `target: guermond-popov`
(with `stress: full` and the Lie–Poisson bracket's `face_means: gibbs-duhem`)
changes the flux of the bracket through a face to

$$
c_f\,\big(F_c - F^* - |f|\,W\,[U]\big),\qquad W = c_{\max}\max(|u| + c),
$$

with $U = (\rho, m, E)$, $F_c$ the mean of the two cells' Euler fluxes and
$F^*$ the flux of the Lie–Poisson bracket (see
{ref}`the theory page <guermond-popov-target>`). At $c_f = 1$ the Poisson and
metric parts together are the local Lax–Friedrichs scheme of Guermond and
Popov; at $c_f = 0$ only the entropy-conservative Lie–Poisson flux is left.
The factor is $c_f = 1 - \theta_f(1 - c_{H,f})$, where
$c_H = \min(1, \epsilon/(hW))$ is the high-order target from the
`coefficient` block (`wavespeed` or `entropy-viscosity`, always with the
larger wave speed of the two cells, and any `limiter`).

`convex_limiter: true` chooses $\theta_f \in [0, 1]$ per face so that
$\rho \ge 0$ and $s \ge \sigma_{\min}\rho$ hold after a forward-Euler step
in $(\rho, m, s)$, with $\sigma_{\min}$ the smallest specific entropy of
the cell and its face neighbours. The factor uses no time step: it is
computed for the largest step $\tau_i$ the low-order scheme allows in each
cell, $\tau_i\sum_f 2|f|W_f = |{\rm cell}|$, and holds for every smaller
step. In one dimension with $c_{\max} = 1/2$ that is a CFL number of $1/2$;
in $n$ dimensions $1/(2n)$. The limiter bounds the specific entropy from
below only, so Toro's tests 3 and 4, LeBlanc's tube and the stationary
contact still fail with explicit steps in $(\rho, m, s)$ (the entropy
overshoots upwards). They run with the `energy-conserving` integrator and
`solver: sweeps`
([Time integration](time-integration.md#sweeps-that-keep-the-energy-and-the-bounds)).
Inside its steps the limiter is not step-free: it bounds each sweep of the
step with the step's own $\Delta t$, mixing the sweep's flux with the
low-order flux of the state at the start of the step, and the bounds then
hold for $\Delta t \le \tau_i$ in every sweep.

`low_order_substeps: K` (default 1) lifts that limit on the step of the
sweeps. A step longer than the smallest $\tau_i$ takes its low-order
update in up to $K$ forward-Euler substeps of the local Lax–Friedrichs
scheme, each within the budget of its own state and as few as the step
needs, and the low-order flux of the step is the time average of theirs.
Every substep keeps $\rho > 0$ and the smallest specific entropy of a cell
and its face neighbours, so the bounds of the step become $\rho > 0$ and
$s \ge \sigma_{\min}\rho$ with $\sigma_{\min}$ over the cells within as
many neighbours as there were substeps (two at a CFL number of 0.8 in one
dimension). A step within the budget is unchanged. If $K$ substeps do not
cover the step, the last one takes the rest without a guarantee, and
`low_order_violations` counts the cells that leave the set. Explicit
Runge–Kutta steps do not use the key: their limiter is step-free.

```yaml
poisson_brackets:
  - {type: lie-poisson, transport: {reconstruction: centered}, face_means: gibbs-duhem}
metric_brackets:
  - type: viscous-regularization
    stress: full
    target: guermond-popov
    convex_limiter: true
    coefficient: {type: wavespeed, limiter: second-difference}
```

`configs/compressible-euler/riemann-sod-convex-limiter.yaml` is Sod's problem
with this scheme, `riemann-toro-3-energy-conserving.yaml` Toro's third
problem with it and the energy-conserving step, and
`riemann-toro-3-energy-conserving-large-step.yaml` the same at a CFL
number of 0.8 with `low_order_substeps: 4`.

Statistics: `max_viscosity`, with a limiter `mean_limiter_factor` (the mean
factor over the interior faces), with the convex limiter
`mean_limiter_theta`, `min_limiter_theta` and `low_order_violations` (cells
whose low-order update left the invariant set), with `low_order_substeps`
above 1 `low_order_substeps` (the substeps of the last step); from the Hamiltonian `kinetic_energy`,
`internal_energy`, `min_rho`, `min_T`, `max_mach` and `momentum_x/y/z`; from
the system `mass_rho`, `mass_s` and, with open faces, the boundary rates.

(fourth-order-regularization)=
### Fourth-order regularization

`fourth-order-regularization` is a metric bracket on second differences:
hyperdiffusion of $x = (\rho, m, s)$ per volume with the heating that keeps
the total energy. It damps waves at the grid scale, which centered transport
leaves alone, and changes a smooth flow at third order in $h$. With $L$ the
undivided second difference along an axis and $\nabla H = (B, u, T)$, the
force of a gradient $a$ and the tendency on $\nabla S$, summed over the axes,
are

$$
\Phi(a) = a_s L\nabla H - T L a,\qquad
Q = w\,Lx\,(Lx\cdot\Phi(\nabla S)),\qquad
\partial_t x = -L(TQ) + (0, 0, Q\cdot L\nabla H) .
$$

- **Structure.** The mobility $w\,Lx\,Lx^T$ is symmetric with $w \ge 0$, and
  $\Phi(\nabla H) = 0$ in every cell, so energy is exact and entropy never
  falls. $L$ removes linear fields, so mass, momentum, angular momentum and
  the motion of the center of mass are exact too.
- **Weight.** $w = \nu\,\psi(z)/(T b)$, with $b = Lx\cdot H_{xx}Lx$ from the
  equation of state and $z = Lx\cdot L\nabla H/b$, which is near 1 where the
  flow is resolved. $\psi = 1/z$ above $z = 1/10$, where the tendency is
  $-L(\nu Lx)$ and the heating. Below it a cubic with one continuous
  derivative takes $\psi$ to 0 at $z = 0$.
- **Rate.** $\nu$ = `strength` × speed / $h$ per axis, with the speed
  $\sqrt{c^2 + |\delta u|^2}$ from the jumps of $u$ to the neighbours. It is
  the same in every frame moving with a constant velocity, unlike
  $|u| + c$. At the default `strength` of 1/16 a wave of two cells decays at
  the rate speed / $h$ per axis.
- **Limiter.** A factor in $[0, 1]$ per cell and axis multiplies $w$, so none
  of the properties above change. A cell sends its part of the tendency to itself
  and its neighbours. The factor is the largest one for which no part takes $\rho$
  out of the range of the receiving cell and its face neighbours, or $s/\rho$
  below their lowest value, when that cell gives each part an equal
  share of its room. `limiter` chooses the bounds:
  - `relaxed` (default) widens them by the curvature that a cell shares
    with its neighbours, and by 2 % of the range of its neighbourhood. The first is
    zero beside a jump. At a smooth extreme it is more than the bracket changes,
    so a smooth flow is not limited. The second lets Newton's method converge at
    jumps, where the bracket can then pass the bounds by that much.
  - `local` takes the bounds strictly. The factor then jumps at every smooth
    extreme, where it switches the bracket off, and Newton's method can stall.
    Use it with explicit integrators.
  - `none` lets the bracket overshoot at jumps.
- **Bounds.** With `local`, a forward Euler step (and so an SSP method) up to
  $h/(2\,\text{speed})$ keeps the bounds if the rest of the system keeps them
  over twice the step. Centered transport does not, so what is excluded are the
  overshoots of this bracket.
- **Derivatives.** Nothing is frozen: the linearization is that of the active
  branches of $\psi$ and of the limiter (piecewise).

```yaml
  metric_brackets:
    - type: fourth-order-regularization
      strength: 0.0625
      limiter: relaxed      # relaxed (default) | local | none
```

At walls and open boundaries the cells beside the boundary have no second
difference across it, so they have no force along that axis and are filtered only
through the parts that their neighbours send. Conservation, the entropy sign and the
bounds hold there too. On smooth flow the bracket's effect then falls at second
order in the $L^1$ norm instead of third.

The mesh has to be rectilinear or `stretched`. On a `stretched` one
$Lv = 2\,(d_-(v_+ - v) + d_+(v_- - v))/(d_- + d_+)$, with $d_\pm$ the distances to the
centers of the neighbours, removes linear fields too. The tendency takes its
transpose with the cell volumes, and $\nu$ the cell's own width, so everything
above holds. The other mapped grids are refused.

The bracket is a filter, not a
shock capturing term: shocks need `viscous-regularization` too. An explicit
integrator needs a step below about
$2.5\,h/(n \cdot \text{speed})$ in $n$ dimensions (`ssprk3`, default
strength). The example `isentropic-vortex-fourth-order.yaml` uses it with
centered transport. Its statistics are the entropy production,
`max_fourth_order_rate`, the largest $\nu$, and `min_fourth_order_factor` and
`mean_fourth_order_factor`, of the limiter's factor.

**When to use it.** Pair it with Jameson's switch, as in
`riemann-shu-osher-fourth-order.yaml` and `lax-liu-3-fourth-order.yaml`:

```yaml
  metric_brackets:
    - type: viscous-regularization
      coefficient: {type: wavespeed, limiter: jameson}
    - type: fourth-order-regularization
```

That switch adds little viscosity away from shocks, and leaves oscillations
behind them, which this bracket damps. At 400 cells the density
error falls by about 15 % on Sod's and Lax's problems and 4 times on the slow
shock ([shock problems with the fourth-order
bracket](../verification/generated/euler-fourth-order.md)). On Lax–Liu
configuration 3 at $64^2$ cells the errors against a $256^2$ run fall by 3 to
7 %. It does not remove the oscillations entirely, and it damps physical waves of
a few cells too: on the Titarev–Toro problem at 400 cells the density error
almost doubles. Next to the `second-difference` sensor it changes little. On a
smooth flow it only adds an error, of third order in $h$, which shows in long
runs ([vortex at rest and in
motion](../verification/generated/euler-fourth-order-vortex.md)).

### Gibbs–Duhem face means

With centered transport, the diamond terms $T_\rho^\dagger B_\rho + T_s^\dagger T$
and the fiber term of the Lie–Poisson bracket are a pressure gradient only
up to a defect cubic in the face jumps, so total momentum drifts at shocks
and the scheme converges to slightly wrong shock states (see
[Shocks and weak solutions](../theory/weak-solutions.md)).
`face_means: gibbs-duhem` replaces the face values of $\rho$, $s$ and $m$
by values with $\hat\rho_f[\mu]_f + \hat s_f[T]_f = [p]_f$ and
$\hat m_f = \hat\rho_f\bar u_f$: line integrals of $\rho$ and $s$ along the
straight path between the $(\mu, T)$ of the two cells
([Discrete brackets](../theory/discrete-brackets.md#gibbs-duhem-face-means)).
Then the momentum update is a difference of face fluxes and total momentum
is conserved to round-off on periodic meshes, as are mass,
entropy (up to the production) and energy. It needs the
`compressible-euler` Hamiltonian and `centered` transport for $\rho$, $s$
and $m$ (other reconstructions are refused). In [shallow water](#shallow-water-momentum) the same option changes the face value of $m$ alone. The generated
`configs/compressible-euler/` examples use it.

### Upwinding on expanding faces

The Gibbs–Duhem face values are symmetric: every bit of upwinding comes
from the metric brackets and heats the gas, also in rarefactions, where
the exact flow is isentropic. `expanding_faces` (with
`face_means: gibbs-duhem` and the default `momentum_advection`) moves the
upwinding of expanding faces into the bracket, where it produces no
entropy
([Discrete brackets](../theory/discrete-brackets.md#upwinding-on-expanding-faces)):

```yaml
poisson_brackets:
  - type: lie-poisson
    transport: {reconstruction: centered}
    face_means: gibbs-duhem
    expanding_faces:
      width: 0.1                # ramp of the compression indicator, in mean sound speeds
      switch_width: 0.05        # tanh upwind switch, in mean sound speeds (0: sign)
      defect_bound: 0.5         # momentum defect of a face, in rho c [u_n] of its expansion
      transport: {reconstruction: weno5, bound: positive}   # scheme of the upwind-biased values
```

| key | default | meaning |
|---|---|---|
| `width` | 0.1 | $\chi_f = 1 - \mathrm{clamp}(-[u_n]_f/(w\bar c_f), 0, 1)$: the face is fully upwinded where it expands by more than `width` mean sound speeds; 0 switches at $[u_n] = 0$ |
| `switch_width` | 0.05 | width $\delta$ of the upwind switch $\tfrac12(1 + \tanh(\bar u_n/(\delta\bar c_f)))$ between the reconstructions from the two sides; 0 is the sign switch |
| `defect_bound` | 0.5 | $\beta$: $\chi_f$ is raised where needed so that the momentum defect $(1-\chi_f)\,\lvert\rho^w_f[\mu] + s^w_f[T] - [p]\rvert$ of the face stays below $\beta\,\bar\rho_f\bar c_f$ times its expansion velocity difference; this returns the faces of strong contacts to the Gibbs–Duhem values. 0 turns the option off |
| `transport` | WENO5, `bound: positive` | scheme block (the keys of `transport` under `prescribed-advection` above) of the one-sided values of $\rho$ and of $s$ as a mixing ratio of $\rho$; `upwind`, `weno3` or `weno5` with the sign switch and `velocity_order: 2` |

On a face the values are
$\chi_f\times$ Gibbs–Duhem $+ (1 - \chi_f)\times$ upwind-biased. Compressed
faces ($\chi_f = 1$), and so shocks, contacts and shear layers, keep the
Gibbs–Duhem values. For every $\chi_f$ the bracket stays skew, conserves
energy with a local flux, conserves mass, and keeps a constant specific
entropy constant. Where $\chi_f < 1$ the momentum update is no longer a
difference of face fluxes: total momentum is conserved only up to a defect
on the expanding faces, which the statistics show (`momentum_x`). With
`target: guermond-popov` the viscous regularization multiplies its
high-order factor by $\chi_f$, so that fully expanding faces carry no
dissipation unless the convex limiter restores it. The statistic
`expanding_faces` is the mean of $1 - \chi_f$ over the interior faces.

`configs/compressible-euler/riemann-toro-2-expanding-faces.yaml` is Toro's
double rarefaction with this scheme.
[One scheme for compressible Euler](../theory/unified-scheme.md) compares
the scheme without and with the option on every one-dimensional problem.

Measured with the Guermond–Popov target, the `second-difference` sensor and
the convex limiter at 400 cells (SSPRK3, cfl 0.3; L1 errors of $\rho$, $u$,
$p$ without and with `expanding_faces`): on the double rarefaction (Toro
test 2) 7.25e-3, 2.62e-2, 4.15e-3 become 6.33e-3, 1.41e-2, 2.90e-3; on Sod's
tube 6.71e-3, 6.66e-3, 3.63e-3 become 6.43e-3, 6.15e-3, 3.31e-3; on Lax's
tube and the modified Sod problem the density error changes by 2% or less
and the velocity and pressure errors fall by 5 to 9%; the density error of
the slow shock is unchanged. The
total momentum of Sod's tube, exact to round-off without the option, is off
by 1.2e-3, 5.8e-4, 2.9e-4 and 1.5e-4 at 100, 200, 400 and 800 cells (of 0.18
gained by $t = 0.2$): the defect falls at first order. Without the bound
(`defect_bound` very large) it is 2.3 times larger and the contact of
density ratio 100 (`contact-100`) fails in the second step; with the default
bound that problem runs with density, velocity and pressure errors of 2.24,
2.8e-4 and 1.7e-3 against 2.56, 6.8e-4 and 3.5e-3 without the option, and a
momentum error of 1.1e-2. `width: 0` upwinds
more than half of the faces of these problems, lowers the density errors by
a further 3 to 7% and raises the velocity and pressure errors of Lax's
tube by 6%; with `width: 1` the errors of the double rarefaction are
7.7e-3, 1.70e-2 and 3.7e-3. The problems that fail in the first step without the option
(pressure ratios of $10^4$ and more) fail with it too: there the explicit
entropy update of the regularization overshoots.

### Entropy-variable dissipation

The `entropy-dissipation` metric bracket is the dissipation of a Rusanov
flux written in the entropy variables of the conservative system, applied
to WENO3-reconstructed jumps. It conserves mass, momentum and energy and
produces entropy for any coefficient, and its dissipation is third order
where the solution is smooth and first order at discontinuities (TeCNO
style; [Discrete brackets](../theory/discrete-brackets.md#entropy-variable-dissipation)).
Use it for oscillation control next to, or instead of, the viscous
regularization, with the Gibbs–Duhem face means, which have no upwinding
of their own:

```yaml
metric_brackets:
  - type: entropy-dissipation
    reconstruction: weno3     # weno3 (default) | jump (first-order Rusanov)
    coefficient: 0.5          # multiplies lambda / 2 (default 1)
    weno_epsilon: 1.0e-6      # relative to the largest squared jump of each component
  - type: viscous-regularization
    coefficient: {type: entropy-viscosity}
```

With `coefficient: 1` alone it needs `cfl` of about 0.1; with 0.5 next to
an `entropy-viscosity` regularization `cfl` 0.3 runs.

`linearization` chooses the face's dissipation matrix (the Hessian of the
entropy function that maps the jump of the entropy variables to the jump of
the conserved variables): `mean` (default) at the mean of the two cells'
entropy variables, `path` (ideal gas only) averaged over three Gauss points
on the straight path between them in entropy variables, which keeps a strong
jump (Quirk's Mach 6 duct, pressure ratio 42) from the nonpositive
temperatures of the mean state.

Slip-wall faces dissipate against the mirror state of the cell inside (the
normal momentum reversed): the jump of the entropy variables is
$2(A_m\cdot n)\,n$ in the momentum components, with weight
$c\,|f|\,\lambda\,\rho T$ of the cell, so walls damp the normal velocity
as a Rusanov wall flux would and the bracket stays symmetric, positive and
degenerate (it conserves energy and produces entropy); it acts as a force
normal to the wall. Without it, curved walls left an O(dtheta) angular
artefact on the polar Noh problem. Transmissive and inflow faces, and the
slip-wall segments of a segmented face, carry no dissipation.

**Derivatives.** The bracket is a graph of DecLib++ operators and GEMINA
point nodes: the cell thermodynamics, the face weights (the mean-state
matrix, the general equation of state's boosted matrix, or the path
quadrature, whose states come from the equation of state with derivatives
by the implicit function theorem) and the entropy variables have exact first
and second derivatives (`point_jacobians` as for the viscous
regularization). Its viscosity coefficients form one frozen node: the scale
$c/2\,|f|\,\lambda$, the WENO3 weights of the reconstructed jumps and the
wall weights $c\,|f|\,\lambda\rho T$. Approximate Jacobians hold them fixed,
and the derivative is reported as approximate.

Explicit stepping with viscosity needs `cfl` up to about 0.3 (0.4 fails with
`upwind` transport). Measured L1 errors at 400 cells with centered transport,
Gibbs–Duhem face means and `entropy-viscosity`
(`configs/compressible-euler/riemann-*.yaml`), and with
`entropy-dissipation` (coefficient 0.5) added (`riemann-sod-entropy-dissipation.yaml`
for Sod; CFL 0.1 for Toro 2 and Lax):

| Problem | $\rho$ | $u$ | $p$ | $\rho$, with ED | $u$, with ED | $p$, with ED |
|---|---|---|---|---|---|---|
| `sod` | 5.1e-3 | 1.2e-2 | 4.7e-3 | 3.0e-3 | 5.1e-3 | 2.3e-3 |
| `toro-1` | 5.7e-3 | 1.3e-2 | 5.0e-3 | 3.2e-3 | 5.0e-3 | 2.3e-3 |
| `toro-2` | 4.9e-3 | 3.0e-2 | 3.1e-3 | 4.3e-3 | 3.0e-2 | 3.0e-3 |
| `lax` | 1.6e-2 | 2.6e-2 | 4.0e-2 | 1.0e-2 | 7.9e-3 | 1.2e-2 |
| `modified-sod` | 1.0e-2 | 1.6e-2 | 1.1e-2 | 5.7e-3 | 1.0e-2 | 4.0e-3 |

[Shocks and weak solutions](../theory/weak-solutions.md#numerical-check)
compares these with centered face values and other brackets.

On Sod's problem the error in $\rho$ falls from 0.026 (100 cells) to 0.0075
(800 cells) with `wavespeed`, and to 0.0034 (800 cells) with
`entropy-viscosity` (Gibbs–Duhem face means). Problems with temperature ratios of $10^3$ or more across
a discontinuity (`toro-3`, `toro-4`, `stationary-contact`, `leblanc`) fail in
the first step: heat conducted into the cold cell changes its entropy density
by an amount whose exponential overflows. `toro-5` runs with large errors.
`slow-shock` needs the Gibbs–Duhem means: with them and `wavespeed` its
$\rho$ error is 1.2e-2, fourteen times smaller than with centered face values,
while with `entropy-viscosity` it is large (1.9). Smooth problems
converge at second order without the metric bracket: the entropy wave's
$\rho$ error falls by 4.0 per refinement (`entropy-wave.yaml`), and the
isentropic vortex's by 4.3 from $16^2$ to $32^2$ (`isentropic-vortex.yaml`).

Initial conditions supply `rho`, `p` and the velocity `u` (exact ones also
at later times):

- `riemann`: `axis` (0), `x0` (the domain centre), `left` and `right`
  states `{rho, u, p}`.
- `riemann-2d`: `center`, and the states `ne`, `nw`, `sw`, `se`
  `{rho, u, v, p}` of the four quadrants (`ne` is $x \ge x_c, y \ge y_c$).
  The 19 configurations of Lax and Liu are `configs/compressible-euler/lax-liu-<n>.yaml`.
- `piecewise`: `axis` (0), increasing `interfaces` and one more state
  `{rho, u, p}` than interfaces; a state may add
  `density_wave: {amplitude, wavenumber}`, which adds
  `amplitude sin(wavenumber x)` to its density (Shu–Osher, Titarev–Toro).
  Pressures may be negative where the equation of state allows it.
- `entropy-wave` (exact, any equation of state): `rho0`, `p0`, `amplitude`
  (0.2), `velocity`, `wavenumber` (one per axis; periodic axes along the wave).
- `simple-wave` (exact until the wave steepens; ideal gas): `axis` (0),
  `rho0` (1), `p0` (1), `u0` (0), `gamma` (1.4), `amplitude` (0.1, of the
  velocity), `wavenumber` (1, periods per domain). A right-moving isentropic
  wave with a uniform Riemann invariant $u - 2c/(\gamma - 1)$, solved by
  characteristics; it breaks at $t = 1/(k(\gamma + 1)\,\text{amplitude}/2)$
  with $k$ the angular wavenumber. Needs a periodic axis.
- `acoustic-wave` (exact solution of the linearization): `axis`, `rho0`,
  `p0`, `gamma`, `amplitude` (1e-4), `wavenumber`.
- `isentropic-vortex` (exact, 2D doubly periodic): `gamma`, `beta` (5),
  `center`, `velocity` ((1, 1)).
- `uniform` (exact): one state `{rho, u, v, w, p}` everywhere; the ambient
  gas of a jet, or the `state` of an inflow segment.
- `oblique-shock` (2D/3D, ideal gas): a planar shock at `angle` (60 degrees)
  to the x axis through `point` (the domain origin) at t = 0, moving along
  its normal $n = (\sin\theta, -\cos\theta)$ at $D = M c_1$ (`mach`, 10)
  into the gas at rest `pre` (`{rho: 1.4, p: 1}`), with the Rankine–Hugoniot
  state behind it; `gamma` (1.4). Its fields are defined at every time (the
  translating shock), for a `moving` inflow, but it is not marked as an
  exact solution, since walls change the flow (the double Mach reflection
  has `point: [1/6, 0]`).
- `noh` (exact as $p_0 \to 0$): Noh's implosion, planar, cylindrical or
  spherical by the mesh dimension $d$. Gas at `rho0` (1) and `p0` (1e-6)
  moves towards `center` (the zero vector) at `speed` (1); the shock leaves
  the centre at $D = (\gamma - 1)\,\text{speed}/2$ with
  $\rho = \rho_0((\gamma + 1)/(\gamma - 1))^d$ and
  $p = (\gamma - 1)\rho\,\text{speed}^2/2$ behind it, and
  $\rho = \rho_0(1 + \text{speed}\,t/r)^{d - 1}$ ahead; `gamma` (5/3).
- `sedov` (not exact): Sedov's point blast as a hot ball (disc) in gas at
  rest: density `rho0` (1), pressure `p0` (1e-5) outside and
  $p_0 + (\gamma - 1)E/|B_R|$ inside the ball of `radius` (0.05) around
  `center` (the zero vector), where `energy` $E$ (1) is the energy of the whole
  blast and $|B_R|$ the volume of the whole ball, so a domain that holds part
  of it (a quadrant, an annulus around a small hole) holds that part of the
  energy; `gamma` (1.4). The shock follows
  $R(t) = \xi_0 (E t^2/\rho_0)^{1/(d+2)}$ with $\xi_0$ = 1.004 (cylindrical)
  or 1.033 (spherical) for $\gamma$ = 1.4.

Examples: `riemann-<problem>.yaml` (every problem of
[Reference solutions](reference-solutions.md), with its equation of state),
`lax-liu-<n>.yaml`, `entropy-wave.yaml`, `eos-entropy-wave-<type>.yaml` (the
entropy wave with a stiffened gas, van der Waals, JWL and Mie–Grüneisen),
`simple-wave.yaml`, `isentropic-vortex.yaml` and `wall-reflection.yaml`
(inflow at one end, a slip wall at the other).
