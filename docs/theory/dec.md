# Discrete exterior calculus

GEMINA-DEC discretizes every model with the discrete exterior calculus of
[DecLib++](https://github.com/celdredsandia/DecLib). This page summarizes
the parts the brackets use; DecLib++'s documentation has the details.

## Complexes, forms and grid mappings

The mesh is a uniform (periodic or bounded) box of cells: the **primal**
complex of vertices, edges, faces and cells, and the **dual** complex whose
$k$-cells are dual to the primal $(n-k)$-cells. A discrete $k$-form is one
number per $k$-cell: the integral of the continuous form over it. A
**straight** form has the orientation of its cells; a **twisted** form (a
density, such as mass or charge) has the outer orientation of the dual cells.

The grid mapping places each kind of form on one complex:

- `straight-on-primal` (the Yee layout): straight forms on primal cells,
  twisted forms on dual cells. Maxwell's $E$ lives on primal edges, $B$ on
  primal faces and $D$, $\mathsf H$ on the dual faces and edges.
- `twisted-on-primal` (the C-grid for fluids): twisted forms on primal cells.
  Densities ($\rho$, $s$, $h$, $S$) are twisted $n$-forms on the primal cells,
  and the momentum $m$ is a twisted $n$-form with values in covectors (one
  component per axis per cell).

## Exterior derivative, Hodge star and pairing

The exterior derivative $d$ is the signed incidence matrix (the coboundary):
exact, metric-free, and $dd = 0$. The **Hodge star** maps a $k$-form on one
complex to an $(n-k)$-form on the other; on a uniform box it is diagonal
(ratio of dual to primal cell measures), and material stars
$\star_{1/\varepsilon}$, $\star_{1/\mu}$ include the medium.

The **topological pairing** $\langle a, b\rangle = \sum s_i a_i b_i$ pairs a
$k$-form on one complex with an $(n-k)$-form on the other, with signs
$s_i = \pm1$ from the relative orientation. It is the discrete
$\int a\wedge b$. Its key property is the discrete Stokes theorem: with
$d^\dagger$ the pairing adjoint of $d$,
$\langle da, b\rangle = \pm\langle a, d b\rangle$ up to boundary terms, so
$d$ on one complex is (minus) the adjoint of $d$ on the other. Every
**pairing adjoint** $A^\dagger$ in the brackets is defined by
$\langle A a, b\rangle = \langle a, A^\dagger b\rangle$ and computed by DecLib++
from the operator and the pairing signs, so skewness of a bracket built as
$A - A^\dagger$ holds to round-off.

Functional derivatives are dual objects: the gradient of a functional of a
$k$-form is an $(n-k)$-form on the other complex, defined through the
pairing, $\delta F = \langle \delta F/\delta x, \delta x\rangle$. GEMINA-DEC
stores gradients with the pairing signs applied, so a physical point value
(a velocity or a temperature) is the sign times the stored entry.

## Interior product, reconstructions and the Lie derivative

The interior product $i_X a$ of a $k$-form with a vector field is computed
by **extrusion**: the flux of $a$ through the surface swept by each
$(k-1)$-cell moving with $X$, evaluated with a reconstruction of $a$:
`centered`, `upwind`, `weno5`, `mp5` and others (see the table under
`prescribed-advection` in [Models](../user-guide/models.md)). The Lie derivative follows from
Cartan's formula, $\mathcal L_X a = d\,i_X a + i_X da$; for a density (top
form) $da = 0$, so $\mathcal L_X a = d\,i_X a$, a flux-form update that
conserves the total exactly.

Upwind and WENO reconstructions depend on the sign of $X$ and on the data.
The brackets **freeze** these choices (upwind sides and WENO weights) at the
current state for each evaluation, so the transport operator is linear in
the advected quantity and has an exact pairing adjoint
(`approximate_jacobian_left`, `fix_left`). This is what keeps the
Lie–Poisson bracket skew for every reconstruction.

## Bundle-valued forms

The momentum is a density with values in covectors: a form in a vector
bundle. With the trivial connection of a uniform box, the bundle-valued
Lie derivative is the scalar Lie derivative of each component plus a
**fiber** term from the velocity gradient. DecLib++ offers two forms of the
fiber term: `LieFiber::Adjoint` (the negative adjoint of the transport of
each component, so the whole operator is skew) and `LieFiber::Gradient`
(the cell-centred velocity gradient $(\nabla u)^T m$). `VelocityGradient`
gives $\nabla u$ at the cell centres (centered, one-sided at bounded edges).
