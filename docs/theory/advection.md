# Advection of differential forms

The `prescribed-advection` model solves

$$
\partial_t \alpha + \mathcal{L}_X \alpha = 0, \qquad \alpha(0) = \alpha_0,
$$

for a $k$-form $\alpha$ on a box in $n = 1, 2, 3$ dimensions, $0 \le k \le n$,
carried by a prescribed velocity $X(x, t)$. The degree says what is
transported: a 0-form is a scalar carried along the flow, an $n$-form a
density whose mass is conserved, and the forms in between are line and
surface quantities that the flow stretches and turns. The keys are in
[Models](../user-guide/models.md); this page describes the discretization.

## Discrete forms and the Lie derivative

A discrete $k$-form is a cochain of DecLib++: one value per $k$-cell, the
integral of the form over that cell. The grid mapping places straight and
twisted forms on the primal or the dual complex (`mesh.grid_mapping`). Both
mappings work for every degree and orientation, on periodic and open grids.

$\mathcal{L}_X$ is Cartan's formula

$$
\mathcal{L}_X \alpha = d\, (i_X \alpha) + i_X (d \alpha),
$$

with DecLib++'s exterior derivative (exact on cochains) and its extrusion
interior product $i_X$ (`declib::LieDerivative`). For $k = 0$ only
$i_X d\alpha$ remains and for $k = n$ only $d\, i_X \alpha$, so densities are
conserved exactly. The interior product sweeps each target
$(k-1)$-cell $T$ along $X$:

$$
(i_X \alpha)(T) = \sum_{b \notin T} \pm\, |T|\, u^b(T)\, a_b(T),
$$

with $u^b(T)$ the velocity interpolated to $T$ (to order
`velocity_order`) and $a_b(T)$ the density of $\alpha$ on the cells beside
$T$ along $b$, reconstructed at $T$ by `reconstruction`: the average of the
two neighbours (`centered`, second order), the upwind neighbour (`upwind`,
first order, monotone for scalars and densities), or the upwind-biased
WENO reconstructions (`weno3`, `weno5`). A smooth `upwind_switch` blends the
reconstructions of both sides where $u^b$ changes sign, keeping the order.

The velocity is a flux (a twisted $(n-1)$-form, `representation: flux`) or a
straight vector-valued 0-form (`representation: vector`); both give the
same orders.

## Bundle-valued forms

With `bundle: trivial` each of the `rank` components is advected as a scalar
form. Vector-valued forms (`tangent`) and covector-valued forms
(`cotangent`) add the fiber term of the velocity gradient,

$$
\mathcal{L}_X T = (\mathcal{L}_X T^a) - (\partial_b X^a)\, T^b, \qquad
\mathcal{L}_X \omega = (\mathcal{L}_X \omega_a) + (\partial_a X^b)\, \omega_b,
$$

in DecLib++'s global Cartesian frame, so a vector field $Y$ moves by
$\mathcal{L}_X Y = [X, Y]$. The gradient is taken at cell centres, exact for
affine velocities and otherwise of fourth order with `velocity_order` 4 or 6
and of second order with 2; on open grids it uses one-sided stencils at the
boundary.

For a covector-valued density $m$ (a twisted $n$-form with cotangent fibers,
such as a momentum density) and a velocity given as a vector, `fiber_term:
adjoint` builds the fiber term as the adjoint of the transport term instead:
$\mathcal{L}_u m = d\, i_u m - K_m^\dagger u$ with $K_m w = d\, i_w m$. Then
$\langle \mathcal{L}_u m, u \rangle = 0$ to round-off for every
reconstruction: the discrete Lie derivative does no work on the velocity, as
in the continuum. On periodic meshes with `velocity_order` 4 or 6 this term is
fourth order as well: $K_m$ then acts on the average of the velocity over each
cell and its adjoint is averaged in the same way, while $u$ is paired through
the inverse of that average. Between walls it is second order.

## Density-weighted velocities

With `velocity.density` a profile $\rho$, the velocity form is the mass flux
$F$ (the flux of $\rho u$) and the forms are advected by $X = F / \bar\rho$,
with $\bar\rho$ the average of the densities on the two cells beside each
face (`density_order: 2`). For the centered reconstruction $i_X \rho = F$
exactly, so transporting $\rho$ itself is the continuity equation with mass
flux $F$. $X$ approximates $u$ at second order, which caps every
reconstruction at second order. `density_order: 4` takes $\bar\rho$ as the
fourth-order face average and corrects the quotient of face averages,

$$
X = \Big(F - \tfrac{1}{48} \textstyle\sum_c \Delta_c \bar\rho\, \Delta_c (F / \bar\rho)\Big) / \bar\rho,
$$

with $\Delta_c$ the difference across the face along each tangential axis,
so that with `velocity_order: 4` WENO5 reaches fourth order.

`density: advected` makes $\rho$ the advected form itself: the transport
$q \mapsto \mathcal{L}_{F/\bar q}\, q$ is nonlinear, with $F$ the flux of the
exact density times $u$. Implicit stages use the derivative through
$\bar q$ (exact for `centered`, Jacobian-free Newton–Krylov otherwise).

## Open boundaries

On a non-periodic axis the form leaves through the outflow faces and enters
through the inflow faces with inflow data: DecLib++'s exterior values, the
de Rham map of a continuous form onto the ghost-layer cells beyond the
boundary (and onto the outer halves of dual cells cut by it). The model
writes them, for every stage with `moving` data, into a copy of the state
before applying the tendency. The interior product reads exterior densities
only on the upwind side of a face. At outflow faces it reconstructs from
inside the box: WENO5 with its inner substencils (third order at the last
face), WENO3 by one-sided extrapolation, upwind from the inner cell. The
velocity's own exterior values feed the velocity interpolation, and
`LieDerivative` derives those of $d\alpha$ from $\alpha$'s. The tendency is
then affine in $\alpha$, and its linearization is the linear part. The halo
must be one cell deeper than the scheme reads for forms below degree $n$
(`mesh.stencil_width: 4` for WENO5), and at least three cells for forms on
the dual complex.

Forms on the dual complex have boundary cells cut in half; DecLib++ closes
them with boundary fluxes, from the inflow data on inflow faces and
extrapolated from inside on outflow faces. The cut cells are first order
locally for 1- and 2-forms, which costs WENO3 and WENO5 some order there;
0-forms have no cut cells.

## The energy-conserving split form

`lie_form: skew` replaces $\mathcal{L}_X$ by the skew-adjoint part of the
centered Lie derivative $A$,

$$
S = \tfrac12 \big(A - M^{-1} A^\dagger M\big),
$$

with $M$ the diagonal Hodge star and $A^\dagger$ the pairing adjoint
(`declib::SkewLieDerivative`). It is skew-adjoint in the energy inner product
$\langle \alpha, M \alpha \rangle$, so implicit midpoint conserves the
energy to round-off. It equals $\mathcal{L}_X$ in the continuum when
$\mathcal{L}_X$ is skew-adjoint in $L^2$: for divergence-free $X$ on 0-forms
and $n$-forms, and for Killing fields (translations, rotations) on every
degree.

On open grids it takes 0-forms on the primal complex. The centered $A$ then
extrapolates the form linearly beyond the boundary, which gives summation
by parts, $M A + A^T M = B$ with $B$ diagonal on the boundary vertices, split
into outflow $B_\text{out} \ge 0$ and inflow $B_\text{in} \le 0$. With the
inflow data $g$:

- `inflow: sat` adds the penalty
  $\tfrac12 M^{-1}\big(B_\text{out}\alpha + B_\text{in}(2g - \alpha)\big)$,
  so the energy changes by the outflow loss, the energy the data bring in
  and a dissipative penalty
  $\tfrac12 (\alpha - g)^T B_\text{in} (\alpha - g) \le 0$; with implicit
  midpoint each step changes it by exactly $\Delta t$ times these boundary
  terms at the midpoint;
- `inflow: strong` sets the inflow vertices to the data after every stage
  (`System::constrain`), and the rest evolve with the outflow term only.

The statistic `boundary_flux_<q>` holds the boundary terms of the energy
rate. Both converge at second order for translation and rotation. 1- and
2-forms are refused on open grids: for cells that extend along a boundary
axis the extrapolation along it is constant, zeroth order locally, and a
linear one makes $B$ indefinite.

## Exact solutions

The exact solution is the initial form pushed forward by the flow $\phi_t$
of $X$: $\alpha(t) = \psi_t^* \alpha_0$ with $\psi_t = \phi_t^{-1}$. In
components, with $y = \psi_t(x)$,

$$
\alpha(t)_I(x) = \sum_J \alpha_{0,J}(y)\, \det\Big(\frac{\partial y_J}{\partial x_I}\Big),
$$

the sum over increasing index sets $J$ of size $k$ and the determinant that
of the $k \times k$ minor of the Jacobian of $\psi_t$; fibers map by
$D\psi_t^{-1}$ (vectors) or $D\psi_t^T$ (covectors). It is known wherever the
flow map is, and on open grids when the inflow data are themselves the
exact solution.

## Measured orders

The tests in `tests/test_advection.cpp` and `tests/test_advection_open.cpp`
measure, between two grids:

| Case | Reconstruction | Order |
|---|---|---|
| translation across an open box, 1D, 0- and 1-forms (32 to 64 cells) | upwind, centered, WENO3; WENO5 at CFL 0.1 | 0.94, 2.00, 2.8 to 3.0; 4.67 to 4.71 |
| the same in 2D, every degree, orientation and representation (16 to 32) | centered | 2.00 |
| dual-hosted forms across an open box, 2D | centered; WENO5 for 0-forms; WENO5 for 1- and 2-forms (32 to 64) | 2.01; 4.18; about 2.15 |
| solid-body rotation through an open box, a twisted 2-form | centered (48 to 96); WENO5 (24 to 48) | 1.28; 2.40 |
| covector density, gradient and adjoint fiber terms, vortex and open box | WENO5 | 2.1 to 3.8 |
| density-weighted velocity, `density_order: 2` | centered, WENO5 | 1.97 to 2.00 |
| `density_order: 4`, `velocity_order: 4` | WENO5 | 4.75 to 4.79 |
| advected density, periodic and open (`density_order: 4`) | WENO5 | 4.36; 3.14 |
| skew form with implicit midpoint, periodic; open box with SAT and strong inflow | centered | 1.98; 1.96 to 1.99 |

The small step shows the order in space. In larger steps the order in time
depends on the inflow data that the stages take, see `stage_data` in
[Models](../user-guide/models.md).
At the last outflow face only WENO5's third-order substencil fits
inside the box.
