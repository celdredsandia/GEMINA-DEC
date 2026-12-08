# Discrete brackets

A discrete bracket is a skew (Poisson) or symmetric positive (metric)
operator on the discrete state, built from DecLib++ operators and their
pairing adjoints so that the properties of [Geometric mechanics](geometric-mechanics.md)
hold to round-off. This page derives each bracket and states what it
conserves.

## Variables and gradients

The state $x$ is a DecLib++ `MultiForm`: one discrete form per variable. A
functional $F(x)$ has a gradient $\delta F/\delta x$ in the dual spaces,
defined by $F(x + \epsilon y) = F(x) + \epsilon\langle \delta F/\delta x, y\rangle + O(\epsilon^2)$
with the topological pairing. For a fluid on `twisted-on-primal`, the
densities and momentum are cell values (integrals over the cell), and their
gradients ($B_a$ and $u$) are point values at the cell centres. Hamiltonians
compute their gradients exactly, which the Taylor tests check.

## Freezing and skewness

A state-dependent bracket $J(x)$ is applied as a linear operator: every
reconstruction choice (upwind side, WENO weights), the velocity and the
advected forms inside $J$ are **frozen** at the current state and the
current energy gradient before each application. The frozen operator is
assembled from blocks $K$ and their pairing adjoints $K^\dagger$ in the
pattern

$$
J = \begin{pmatrix} -A & T_1^\dagger & \cdots \\ -T_1 & 0 & \\ \vdots & & \ddots \end{pmatrix},
\qquad A^\dagger = -A,
$$

so $\langle a, J b\rangle = -\langle b, J a\rangle$ for every pair of
gradients, whatever the reconstruction. Energy conservation of the
semi-discrete system follows: $dH/dt = \langle \nabla H, J\nabla H\rangle = 0$.
The energy-conserving time integrator keeps it in time.

## Lie–Poisson bracket

For the momentum $m$ and the advected forms $a$, with test gradients
$(w, B_a)$:

$$
m_t = -A\,w + \sum_a T_a^\dagger B_a - \rho f\times w,\qquad a_t = -T_a w,
$$

where $T_a w = \mathcal L_w a$ is DecLib++'s Lie derivative of $a$
linearized in the direction $w$ (`LieDerivative::vector_field_jacobian`) and
$A w$ is the Lie derivative of the momentum. At $w = u$ the blocks are
exactly the Lie derivatives that DecLib++ applies, and the diamond terms
$T_a^\dagger B_a$ are their exact adjoints, so the work done by the pressure
and the transport of energy cancel in the energy budget to round-off.

Densities satisfy $T_a w = d\,K_a w$ with $K_a w = i_w a$: the update
is a flux difference, so $\sum_{\rm cells} a$ is conserved exactly.

The momentum block offers two fiber terms:

- `adjoint-fiber`: $A = K_m - K_m^\dagger$ with $K_m w = d\,i_w m$ applied to
  each component. In the continuum $K_m^\dagger w = -(\nabla w)^T m$, so this
  replaces the fiber term by the adjoint of the transport. $A$ is skew by
  construction.
- `velocity-gradient`: $A = K_m + (\nabla w)^T m$ with the cell-centred
  velocity gradient, applied as its skew part $\tfrac12(A - A^\dagger)$.

The two agree to second order on smooth fields.

## Boundaries of the Lie–Poisson bracket

On a bounded mesh the transport would otherwise carry flux through the
boundary faces into an empty exterior. At a **slip wall** the bracket uses
the closed transport $T_a = d\,P\,K_a$, with $P$ DecLib++'s boundary
projection that zeroes the fluxes through boundary faces, and the momentum
blocks closed the same way (for `velocity-gradient`,
$A = \mathrm{VFJ} - dK + dPK$, still applied as its skew part). Each closed
block keeps its exact adjoint, so the bracket stays skew: energy and mass
are conserved to round-off, and the wall pressure enters the momentum
through $T_a^\dagger B_a$ (the boundary face values of $B_a$ that the
adjoint of $dP$ leaves).

At **open** faces the exterior state $g$ is a ghost (a copy of the cell, or
the initial condition one cell beyond), and the flux through the face is a
boundary term $\beta(x)$ outside the bracket: first-order upwind fluxes of
every density and of the momentum with the face velocity
$u_f = \tfrac12(u_c + u_g)\cdot n$, plus the diamond-term and fiber
corrections that make the face consistent with the closed bracket. The
energy and mass budgets $dH/dt = \langle\nabla H, \beta\rangle$ and
$d(\sum a)/dt = \sum\beta_a$ are computed and reported exactly.

| Boundary | Bracket | Conserved exactly |
|---|---|---|
| periodic | skew | energy, mass of every density |
| slip wall | skew ($T_a = dPK_a$) | energy, mass of every density |
| transmissive, inflow | skew bracket plus $\beta(x)$ | the budgets $dH/dt$ and $dM/dt$ equal the reported boundary rates |
| conducting wall (Maxwell) | $PJP$ | energy, $dB$, interior $dD$ |

## Born–Infeld bracket

On the Yee layout $E$ and $B$ are straight forms on primal edges and faces,
$D$ and $\mathsf H$ twisted forms on the dual faces and edges:

$$
D_t = d\,\mathsf H,\qquad B_t = -d\,E,\qquad
E = P\star_{1/\varepsilon}D,\qquad \mathsf H = \star_{1/\mu}B .
$$

The two $d$'s are pairing adjoints (discrete Stokes), so the bracket is
skew. Since $dd = 0$ on each complex, $d(B_t) = 0$ and $d(D_t) = 0$
identically: $dB$ and the free charge are conserved to round-off by any time
integrator whose updates are combinations of tendencies. Conducting walls
project $E$ (tangential components on wall edges) with $P$; the bracket
$PJP$ stays skew, and the surface charge on the walls changes as it should.

## Dissipative electrodynamics

On the Yee layout the entropy density $s$ is a twisted 3-form on the dual
cells, one per primal vertex, so $T$ and $a_s$ are straight 0-forms at the
primal vertices. The forces are discrete forms on the primal complex:

$$
\begin{aligned}
\Lambda_q &= a_s\wedge dT - T\wedge d a_s && \text{(primal edges)},\\
\Lambda_j &= a_s\wedge\mathsf E - T\wedge a_D && \text{(primal edges)},\\
\Lambda_H &= a_s\wedge d\mathsf E - T\wedge d a_D && \text{(primal faces)},\\
\Lambda_E &= a_s\wedge d\mathsf H - T\wedge d a_B && \text{(dual faces)},
\end{aligned}
$$

with $\wedge$ DecLib++'s symmetrized cup product: on an edge, the mean of
the 0-form at its two end vertices times the 1-form; on a face, the mean at
two opposite corners times the 2-form. The weight of each dof is
$|\star_{ii}|\,\hat C/\overline T$, with $\star$ the diagonal Hodge star of
the force's space and $\overline T$ averaged by the same product
($\overline T = T\wedge 1$); on the edges, the $2\times 2$ block
$[\hat C_{qq}\ \hat C_{qj};\ \hat C_{qj}\ \hat C_{jj}]/\overline T$.

$\Lambda_E$ multiplies straight 0-forms by the twisted 2-forms $d\mathsf H$
and $d a_B$, a product across the two complexes that DecLib++'s wedge does
not offer. On the Yee grid the dual face of a primal edge is bounded by the
dual cells of the edge's two end vertices, and the two share their dof
layout, so each dual face is identified with its primal edge and the
product is the edge mean of the 0-form, computed with the same cup product
as $\Lambda_j$. Its weight is $|\star_{ii}|\,\hat C_{EE}/\overline T$
with the star of the twisted 2-forms.

**Exactness.** Each $\Lambda_k$ is linear in the gradient (the frozen
$T$, $dT$, $\mathsf E$, $d\mathsf E$ come from the energy gradient passed
to the bracket, the averaged one in the energy-conserving methods), and at
$a = \nabla H$ the two terms are equal dof by dof:
$(T\wedge dT)_e = \overline T_e\,(dT)_e = (T\wedge dT)_e$, and likewise for
the others. So $M\nabla H = 0$ to round-off, the bracket
$\langle a, M g\rangle = \sum_k (\Lambda_k a)^T W_k (\Lambda_k g)$ is
symmetric, and it is positive for positive weights. The tendency of a
variable is $\sigma_v\odot L_v^T W L g$, with $\sigma_v$ the signs of the
topological pairing of its space and $L^T$ the transposes of DecLib++'s
exterior derivatives and fixed-argument wedge operators.

**Decoupling.** The field tendencies are $-\overline T\,W_j\Lambda_j$,
$-d^T(\overline T\,W_H\Lambda_H)$ and $-d^T(\overline T\,W_E\Lambda_E)$, in which $\overline T$ cancels the
$1/\overline T$ of the weight exactly; with constant `hat` coefficients and
no thermoelectric coupling the discrete fields evolve independently of $T$,
as the continuous ones do.

**Walls.** No primal edge crosses a wall, so the heat flux through the walls
is zero (adiabatic walls) and the total energy is conserved. The Ohmic,
thermoelectric and polarization weights are zero on wall edges, where the
constraint of the conducting wall keeps $D$ fixed and tangential
$\mathsf E + \mathsf E^*$ vanishes.

## Viscous regularization (Onsager template)

The metric bracket has three channels on the faces and cells of the primal
mesh. With $[\cdot]$ the jump across a face (the transpose of $d$),
$\overline{\cdot}$ the mean of the two cells of a face, $|f|$ the face area
and $h$ the cell width:

$$
\begin{aligned}
\Phi_{\rm mass} &= [a_\rho + u\cdot a_m - \tfrac{|u|^2}{2T}a_s] - \frac{\overline{a_s}}{\overline T}[\mu],
& W_{\rm mass} &= \tfrac{|f|}{h}\kappa\,\theta,\\
\Phi_{{\rm mom},k} &= [a_{m,k}] - \frac{\overline{a_s}}{\overline T}[u_k],
& W_{\rm mom} &= \tfrac{|f|}{h}\rho\nu\overline T,\\
\Phi_{\rm ent} &= T_g\,[a_s/T],\quad T_g = \sqrt{T_1T_2},
& W_{\rm ent} &= \tfrac{|f|}{h}\epsilon\rho c_v .
\end{aligned}
$$

**Degeneracy.** At the energy gradient, $a_\rho + u\cdot a_m - |u|^2a_s/(2T) = \mu$
cell by cell, and $\overline{a_s}/\overline T = \overline T/\overline T = 1$,
so $\Phi_{\rm mass} = [\mu] - [\mu] = 0$; likewise
$\Phi_{\rm mom} = [u_k] - [u_k] = 0$ and $\Phi_{\rm ent} = T_g[1] = 0$.
The identity uses only that the mean reproduces 1 for $a_s = T$, so any
such mean works; the temperature-weighted mean $\overline{a_s}/\overline T$
of $a_s/T$ and the geometric mean $T_g$ (for which $T_g^2[1/T] = -[T]$
exactly) keep the fluxes bounded across strong temperature jumps.

**Weights.** $\theta$ is chosen per face so that the mass flux for
$G = S$ is exactly $-\kappa[\rho]/h$, capped at $\rho T/c^2$ (the value
that gives this flux for isentropic variations) and zero where the force and
$[\rho]$ have the same sign. The weights may depend on the state in any
way, because they are frozen when the bracket is applied: symmetry
$(A, G) = (G, A)$ and positivity $(A, A) = \sum W\Phi(A)^2 \ge 0$ hold
for any nonnegative weights.

**Compact stress.** The face-jump momentum channel has a compact stencil, so
it damps the odd–even modes of centered transport; the alternative
`symmetric-gradient` channel uses DecLib++'s cell-centred
`VelocityGradient`, which is rotation invariant but blind to odd–even modes.

**Entropy production.** $dS/dt = (S, S) = \sum_k\sum W_k\Phi_k(\nabla S)^2 \ge 0$
for the semi-discrete system. With an explicit Runge–Kutta method the
entropy is monotone in practice (and checked in the tests); the
energy-conserving integrator conserves energy exactly and produces entropy.

Boundary faces carry no diffusive flux, so at slip walls the regularized
system still conserves energy and mass exactly.
