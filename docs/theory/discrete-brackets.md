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

(gibbs-duhem-face-means)=
## Gibbs–Duhem face means

For compressible Euler with centered transport, `face_means: gibbs-duhem`
replaces the face values $\bar\rho_f$, $\bar s_f$, $\bar m_f$ of the
transport by values that satisfy a discrete Gibbs–Duhem relation on every
face,

$$
\hat\rho_f[\mu]_f + \hat s_f[T]_f = [p]_f,\qquad \hat m_f = \hat\rho_f\,\overline u_f ,
$$

with $\mu = B_\rho + \tfrac12|u|^2$, $T$ and $u$ from the frozen energy
gradient and $p(\mu, T)$ from the equation of state. With these values the
diamond terms $T_\rho^\dagger B_\rho + T_s^\dagger T$ and the fiber term
combine into the difference of the face pressure $\overline p_f$, so the
momentum update is a difference of face fluxes and total momentum is
conserved exactly; the centered face values leave a defect cubic in the
face jumps ([Shocks and weak solutions](weak-solutions.md#what-is-not-the-momentum-defect)).

$\hat\rho_f$ and $\hat s_f$ are line integrals of $\rho = \partial p/\partial\mu$
and $s = \partial p/\partial T$ along the straight path from $(\mu, T)$ in
one cell to $(\mu, T)$ in the other, the average-vector-field discrete
gradient of $p$:

$$
\hat\rho_f = \int_0^1 \rho\big(\mu(\tau), T(\tau)\big)\,d\tau,\qquad
\hat s_f = \int_0^1 s\big(\mu(\tau), T(\tau)\big)\,d\tau .
$$

They are evaluated with 5-point Gauss quadrature and then projected along
$([\mu], [T])$ (scaled by $\overline\rho$ and $\overline p/\overline T$) so
that the identity holds to round-off. On the straight path $\mu/T$, and so
the specific entropy, stays between the values of the two cells, so the
equation of state is never evaluated far from the data; corner states such
as $(\mu_i, T_{i+1})$, which the Itoh–Abe quotients use, can lie far
outside it and overflow at strong rarefactions. For an ideal gas
$\rho(\mu, T) = \big(RT e^{-\eta/c_v}\big)^{1/(\gamma-1)}$ with
$\eta = \gamma c_v - \mu/T$.

The face values are symmetric in the two cells, so the bracket is
implemented as the centered bracket plus a correction block
$d\big((\hat a - \bar a)\odot G w\big)$ for each density and momentum
component, with $G w$ DecLib++'s centered normal face velocity, and its
pairing adjoint; the bracket stays skew. Boundary faces keep the centered
values. Like centered transport, the means have no upwinding: oscillation
control comes entirely from the metric brackets.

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

## Viscous regularization (Onsager template)

The metric bracket has three channels on the faces and cells of the primal
mesh. With $[\cdot]$ the jump across a face (the transpose of $d$),
$\overline{\cdot}$ the mean of the two cells of a face, $|f|$ the face area
and $h$ the cell width:

$$
\begin{aligned}
\Phi_{\rm mass} &= [a_\rho] + \overline u\cdot[a_m] - \frac{\overline{a_s}}{\overline T}[\mu],
& W_{\rm mass} &= \tfrac{|f|}{h}\kappa\,\theta,\\
\Phi_{{\rm mom},k} &= [a_{m,k}] - \frac{\overline{a_s}}{\overline T}[u_k],
& W_{\rm mom} &= \tfrac{|f|}{h}\rho\nu\overline T,\\
\Phi_{\rm ent} &= T_g\,[a_s/T],\quad T_g = \sqrt{T_1T_2},
& W_{\rm ent} &= \tfrac{|f|}{h}\epsilon\rho c_v .
\end{aligned}
$$

**Degeneracy.** At the energy gradient, $[B_\rho] + \overline u\cdot[u] = [\mu] - [\tfrac12|u|^2] + \overline u\cdot[u] = [\mu]$
exactly (the discrete product rule $[\tfrac12|u|^2] = \overline u\cdot[u]$),
and $\overline{a_s}/\overline T = \overline T/\overline T = 1$,
so $\Phi_{\rm mass} = [\mu] - [\mu] = 0$; likewise
$\Phi_{\rm mom} = [u_k] - [u_k] = 0$ and $\Phi_{\rm ent} = T_g[1] = 0$.
The identity uses only that the mean reproduces 1 for $a_s = T$, so any
such mean works; the temperature-weighted mean $\overline{a_s}/\overline T$
of $a_s/T$ and the geometric mean $T_g$ (for which $T_g^2[1/T] = -[T]$
exactly) keep the fluxes bounded across strong temperature jumps.

**Momentum.** At the gradient $(0, e, 0)$ of the total momentum every
force vanishes too, so the bracket conserves momentum. The mass channel's
momentum update is the face flux $\overline u\,Y$ of its mass flux $Y$: the
mass that diffuses across a face carries the face-mean velocity. (A force
$[a_\rho + u\cdot a_m - \dots]$ with the velocity inside the jump is also
degenerate, but it updates the momentum by the cell velocity times the
flux divergence, which leaves $\sum_f[u]_fY_f$ in the momentum budget; see
[Shocks and weak solutions](weak-solutions.md).)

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

(entropy-variable-dissipation)=
## Entropy-variable dissipation

The `entropy-dissipation` bracket is the dissipation of a Rusanov flux,
written as a metric bracket in the entropy variables of the conservative
system and applied to WENO-reconstructed jumps. A gradient
$a = (a_\rho, a_m, a_s)$ of the LP variables is, by the chain rule
$ds = (dE - u\cdot dm - B_\rho\,d\rho)/T$, the gradient

$$
\tilde a = \big(a_\rho - a_sB_\rho/T,\ a_m - a_su/T,\ a_s/T\big)
$$

in the conservative variables $(\rho, m, E)$. It is the constant
$(0, 0, 1)$ at $\nabla H$, the constant $(0, e, 0)$ at the gradient of the
momentum, and the entropy variables $v$ at $\nabla S$. On each face the
force is the reconstructed jump $\langle\!\langle\tilde a\rangle\!\rangle_f$
of each component and the weight is

$$
W_f = \frac{c}{2}\,|f|\,\lambda_f\,\frac{\partial U}{\partial v}\Big|_{\bar x_f},
$$

with $\lambda_f$ the larger of $|u| + c_s$ over the two cells, $\partial U/\partial v$
the symmetric positive definite Jacobian of the conservative variables in
the entropy variables (Barth), and $c$ the `coefficient`. For the plain jump
and small jumps, $W_f[v]_f \approx \tfrac c2\lambda_f[U]_f$, the Rusanov
dissipation.

With `reconstruction: weno3` the jump is the difference of the third-order
WENO values reconstructed from the two sides, with the nonlinear weights
frozen at $v$:

$$
\langle\!\langle q\rangle\!\rangle_f = [q]_f - \tfrac12\big(\omega_L j_- + (1 - \omega_L)[q]_f\big)
 - \tfrac12\big(\omega_R j_+ + (1 - \omega_R)[q]_f\big),
$$

where $j_\pm$ are the jumps on the neighbouring faces along the normal and
$\omega$ the weight of the one-sided stencil. Where $v$ is smooth
$\omega \approx \tfrac13$ and the jump is the third difference
$-\tfrac16(j_- - 2[q]_f + j_+)$; at a discontinuity $\omega \to 0$ and the
full jump is dissipated. This is the mechanism of the TeCNO schemes of
Fjordholm, Mishra and Tadmor.

Because the reconstructed jump of a constant is zero, the bracket is
degenerate ($\langle\!\langle\tilde{\nabla H}\rangle\!\rangle = 0$) and
conserves mass, momentum and energy, with face fluxes in $(\rho, m, E)$; its
entropy production $\sum_f\langle\!\langle v\rangle\!\rangle_f\cdot W_f\langle\!\langle v\rangle\!\rangle_f$
is nonnegative for any frozen weights. It is the natural partner of the
Gibbs–Duhem face means: the skew part is centered and exactly conservative,
and all upwinding is in a symmetric, degenerate bracket. The weight is
explicit, so with $c = 1$ explicit steps need a CFL number of about 0.1.
