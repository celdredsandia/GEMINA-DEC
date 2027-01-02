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

## Curl-form bracket

The curl form keeps the velocity as a straight 1-form $v$ and every density
$a$ (the depth $h$, the buoyancy density $S$, tracers) as a twisted 2-form.
The gradient of the energy is the mass flux $F = \delta H/\delta v$, a twisted
1-form, and the Bernoulli functions $B_a = \delta H/\delta a$, straight
0-forms. With DecLib++'s TRiSK operators,

$$
\begin{pmatrix} v_t \\ h_t \\ S_t \end{pmatrix} =
\begin{pmatrix} -Q(q) & -d & -\sigma\, d \\ -\tilde d & 0 & 0 \\ -\tilde d\,\sigma & 0 & 0 \end{pmatrix}
\begin{pmatrix} F \\ B_h \\ B_S \end{pmatrix},
\qquad q = \frac{dv + f}{R h},
$$

where $d$ and $\tilde d$ are the exterior derivatives of the straight and the
twisted complex, $R$ averages the depth to the vorticity cells and $\sigma$ is
one value of $s = S/h$ per edge, the same in the flux of $S$ and in the
gradient of $B_S$. $Q(q)F$ is the flux of potential vorticity,
$(Q(q)F)_e = \sum_{e'} W_{ee'}\,\tfrac12(\hat q_e + \hat q_{e'})\,F_{e'}$, with
the TRiSK weights $W$ and a value $\hat q_e$ of $q$ on each edge, by default the mean over its two ends.

**Skewness.** $W$ is skew and the coefficient $\tfrac12(\hat q_e + \hat q_{e'})$
symmetric, so $\langle Q(q)F, F\rangle = 0$. Summation by parts gives
$\langle \sigma\,dB, F\rangle = -\langle B, \tilde d(\sigma F)\rangle$ because
$\sigma$ multiplies edge by edge. Both hold for any $q$ and $\sigma$, so energy
is conserved for every choice of them.

**Hamiltonian.** In $v$ the thermal shallow water energy is

$$
H = \sum_c \frac{h_c}{|c|} K_c + \frac12 \frac{h_c S_c}{|c|} + S_c b_c,
\qquad K = \tfrac12\,\Phi(v, \star v),
$$

with the TRiSK map $\Phi$ from a pair of 1-forms to the density cells. Its
gradient is $F_e = h_e (\star v)_e$, $h_e = \sum_c \phi_{ce} h_c/|c|$, the
centred mass flux, and $B_h = (K + S/2)/|c|$, $B_S = h/(2|c|) + b$. It is a
polynomial of degree 3, which the energy-conserving integrator integrates
exactly.

**Other kinetic energies.** `kinetic_energy` replaces $\phi$ or takes
$K = (1 - \beta)\,\tfrac12\Phi(v, \star v) + \beta\,\tfrac12\Phi(Av, \star Av)$ with $A$ the
average across the flow; $F$ and $B_h$ follow as the derivatives of $H$, so the
argument above holds unchanged.

They were made against an instability (Hollingsworth et al. 1983): in height
coordinates the equations linearized about a uniform flow $U$ have, next to
$-U\zeta'$ from the vorticity term, the gradient of a kinetic energy that does not cancel it
at the grid scale. With the depth in the flux the linearized
equations are different. A Fourier analysis of the bracket with the centred $q$
about a uniform flow in geostrophic balance, over all waves of a $48^2$ grid, for
$U/c = 0.5$, 1.5 and 5 with the wave speed $c = \sqrt{s h}$, without rotation and
with $f\Delta x/c = 0.1$, gives growth rates of at most $10^{-12}\,c/\Delta x$ for `combinatorial`, `blended` and
`hollingsworth`. The same analysis in height coordinates (a constant depth in the vorticity flux and
in the wave term) gives $5\times10^{-3}$ to $0.15\,c/\Delta x$ for `combinatorial`, less for `blended` and for
$\beta = 1/3$, and zero for $\beta = 1/4$ only.

**The edge buoyancy.** The bracket offers three values of $\sigma$:

- `ratio-of-means`, $\sigma_e = S_e/h_e$ with the same mean $\sum_c \phi_{ce}$
  for both. On a uniform grid with a flat bottom the terms of the velocity
  equation without $K$ and $q$ add up to $d(hS/2)/h_e$ (point values), so a
  state at rest with uniform pressure is steady.
- `mean-of-ratios`, $\sigma_e = \sum_c \phi_{ce}\,s_c$. On a uniform grid this
  is $\tfrac12(s_1 + s_2)$, and
  $\frac{d}{dt}\sum_c S_c^2/h_c = \sum_e F_e\,(s_1 - s_2)(s_1 + s_2 - 2\sigma_e) = 0$:
  the buoyancy variance is a discrete Casimir.
- `entropy-conserving`, for the moist entropy; see below.

**Upwinding.** Every coefficient of the bracket may depend on the state and on the
direction of the flow, as long as the flux and the gradient term use the same one. With $r_e = \hat h_e/h_e$, $\hat h$
a depth reconstructed from the upwind side of $F_e$, the bracket

$$
h_t = -\tilde d(rF),\qquad S_t = -\tilde d(\hat\sigma F),\qquad
v_t = -Q(q)F - r\,dB_h - \hat\sigma\,dB_S
$$

has the mass flux $\hat h_e(\star v)_e$ and is skew. An upwinded buoyancy is $\hat\sigma_e = \hat S_e/h_e$, with $\hat S$
reconstructed like $\hat h$, and $S_t = \,-\tilde d(\hat S\star v)$; the centred
values become $\hat\sigma = r\sigma$. In both the density flux and the
pressure force follow the flow: no choice of $r$, $\hat\sigma$ or $\hat q$ changes the energy, and the
dissipation of upwinding acts on the variance of $S/h$ and on the potential enstrophy. WENO weights are not
invariant to a factor, because of their $\epsilon$. The bracket reconstructs $h$, $S$
and $\zeta/h$ divided by their means over the initial state, so $\hat S = s_0\hat h$ holds
exactly where $S = s_0h$, and the results do not depend on the units.

The vorticity term is linear in the edge values of $q = (dv + f)/Rh$, so the two parts can have different ones:

$$
Q(q)F = Q\big(\widehat{\zeta/h}\big)F + Q\big(\overline{f/h}\big)F,\qquad \zeta = dv .
$$

Each part is skew, thus energy and masses are conserved, and the circulation of each wall changes by the baroclinic source alone,
for any two reconstructions. Only the relative vorticity is upwinded. $f$ is not carried by the flow;
$Q(f/h)F$ is the Coriolis force, which balances the pressure gradient, and its edge values are centred, of
order 2, 4 or 6. The price is the balance $dW = R\tilde d$ for a uniform $q$: $d v_t = q\,R h_t$ needs
$\widehat{\zeta/h} + \overline{f/h} = q$ on the edges, which holds for equal linear reconstructions and otherwise up to their errors.

The edge value $\hat q_e$ of WENO has a one-sided value for each direction of the
velocity $v_e^\perp$ across the edge. On an edge along the flow $v^\perp_e$ is
round-off, and the two values differ by the size of the reconstruction error. In
$h$ and $S$ this does no harm, since the edge value multiplies the vanishing flux of the edge itself.
In $Q(q)F$ it does: $\tfrac12(\hat q_e + \hat q_{e'})$ multiplies the flux of the
neighbours $e'$ as well, which is that of the flow. `weno_upwind: smooth` therefore weighs the
two values with $\tfrac12(1\pm c)$, $c = v^\perp_e/|v_e|$, which is continuous
there and fully upwind for a flow across the edge.

**Lie transport.** With `transport.scheme: lie` the diagonal coefficients become the operators of the
Lie–Poisson bracket: $K_aF = i_X a$ with $X = F/h_e$ and the face values of $a$
frozen at the energy's own flux, $a_t = -\tilde dK_aF$ for $a = h, S,\dots$ and
$v_t = -Q(q)F - \sum_a K_a^\dagger dB_a$. With centred face values $K_h$ is the
identity and $K_S$ multiplies by the ratio of means. The `interior-product`
vorticity term is the skew part of the same construction for $\eta = dv$, next to $Q(\overline{f/h})F$:
with $K_\eta F = i_X\eta$ in 2D the pairing of 1-forms is antisymmetric, and
$Q F = \tfrac12(K_\eta F + K_\eta^\dagger F)$ satisfies $\langle QF, F\rangle = 0$. It has no
analogue of $dW = R\tilde d$, so a uniform potential vorticity is kept only to the order of the scheme.

**Walls.** Both complexes end at a wall, in different ways, and skewness needs
$F$ to vanish there.

*Walls through the points of $h$* (`straight-on-primal`). The density cells beside a
wall are cut, and $\tilde d F$ has a face in the wall that carries no flux;
this is the natural condition of $\tilde d$, so $v$ is free and
$\langle\sigma\,dB, F\rangle = -\langle B, \tilde d(\sigma F)\rangle$ has no
boundary term. The vorticity cells are whole. The sum of $d(Q(q)F)$ over
them is the sum of $Q(q)F$ along the walls, which vanishes if the pairs of
wall edges share one value of $q$ and the pairs of a wall edge with an interior edge use the
value of the interior edge. That value is `vorticity.wall_rule`.

The points of $h$ in a cut cell lie on the wall, where $B$ acts, so its value is $h$ there and not the mean of the
half cell. The other half of the cell is also missing in $Q(q)F$, which gives the first edge $e_1$ normal to the wall half of the
Coriolis term of a flow along it. With $e_1, e_2, e_3$ the first edges on the line inward from the cell $c$, the map
$P = 1 + N\tilde d$ adds $\mp(-1, 2, -1)$ times the outflow $(\tilde d F)_c$ to the flux through them, with the sign for which
$P^\dagger$ replaces the value on $e_1$ by the linear extrapolation from $e_2$ and $e_3$. The vorticity term is
$P^\dagger Q(q) P F$. It is skew because $Q$ is. $P^\dagger$ adds a gradient of values on the wall, so the
circulation of the wall is that of $Q$, and $P F = F$ for a steady flow, whose $\tilde d F$ vanishes. But
$dW\!PF = R\tilde d P F$ equals $R \tilde d F$ only where the cut cells have no outflow: a uniform $q$ is lost in the
four cells beside a wall where the flow converges. `vorticity.half_cells: compatible` leaves $P$ out. Open faces use the same
$P$, with the flux through the face in $\tilde d F$.

*Walls through the edges of $F$* (`twisted-on-primal`). The condition is
essential: with $P$ the projection that zeroes the crossing edges the bracket
is $PJP$, still skew. The velocity along the wall is not in $v$, but the half
vorticity cells beside the wall need it. It is a boundary 1-form $v_w$ with

$$
(v_w)_t = -d_\partial B_{h,w} - \sigma_w\, d_\partial B_{S,w},
$$

where $d_\partial$ is the exterior derivative along the wall. $B_{h,w}$ is
the multiplier of the condition, the wall value for which
$(Q(q)F + dB_h + \sigma\,dB_S)_e = 0$ on each crossing edge $e$; $B_{S,w}$ is
$B_S$ in the cell beside the wall; and $\sigma_w$ is the edge value of $s$ from the
two wall cells at the ends of a wall edge. The energy does not depend on
$v_w$, so its equation cannot break energy conservation. Summed along a
closed wall the first term drops out, and with $S = s_0h$ so does the second: circulation is
exact, and $dW = R\tilde d$ holds in the cut cells too. With a varying
buoyancy the circulation of each wall changes by $-\sum\sigma_w\,d_\partial B_{S,w}$, the
discrete $-\oint s\,dB_S$.

**What else holds.** $\sum h$, $\sum S$ and every tracer are conserved because
$\tilde d F$ is a flux difference, and $\sum(dv + f)$ because $dv$ is one.
Where $S = s_0 h$ cell by cell, $\sigma = s_0$ and $S_t = s_0 h_t$, so a uniform
buoyancy stays uniform, and the scheme is the TRiSK scheme of the shallow
water equations with gravity $s_0$. It then keeps two more of their
properties: a uniform potential vorticity stays uniform, since
$Q(1) = W$ and $dW = R\tilde d$, and a lake at rest over topography is steady,
since $d(B_h + s_0 B_S) = s_0\,d(h/|c| + b)$ and the topography $b$ is taken as means over the cells, like $h/|c|$. With a varying buoyancy the
vorticity equation is

$$
(dv + f)_t = -d\,(Q(q)F) - d(\sigma\, dB_S),
$$

whose last term is the discrete baroclinic source $ds\wedge dB_S$. Potential
enstrophy is not conserved by this $Q$.

(entropy-conserving-edges)=
## Edge values that conserve an entropy

Let the brackets carry the densities $h$, $S$ and $Q$ across the edge between
cells 1 and 2 with the mass flux $F$ and the edge ratios $s_e$, $q_e$. The
entropy $\mathcal S = \sum_c h_c\,\eta(s_c, q_c)$ then changes by

$$
\dot{\mathcal S} = \sum_e F_e\,\big[[\eta - s\,\eta_s - q\,\eta_q]\big] + F_e\,s_e\,[[\eta_s]] + F_e\,q_e\,[[\eta_q]],
$$

with $[[a]] = a_2 - a_1$ (Tadmor's condition for a flux that conserves the
entropy). For the moist entropy $\eta = \frac g\alpha(1 - y) - \frac{L}{q_0H_0}q^2$,
$\eta_s = y = e^{\alpha(1 - s/g)}$, the parts in $q$ and $s$ separate. The first
vanishes for $q_e = \tfrac12(q_1 + q_2)$ and the second for

$$
s_e = \frac{[[s\,y]] + \frac g\alpha[[y]]}{[[y]]}
    = \frac{s_1 + s_2}2 - \frac g\alpha\,(d\coth d - 1),\qquad d = \frac{\alpha(s_1 - s_2)}{2g} .
$$

$d\coth d - 1 = d^2/3 + O(d^4)$, so $s_e$ is a second-order centred value, below
the mean. The code evaluates $f(d) = d\coth d - 1$ without its $0/0$ at $d = 0$, which
would spoil second derivatives: a continued fraction at $d/16$, then four times
$f(2d) = f(d) + d^2/(1 + f(d))$. $s_e$ is $g - \frac g\alpha\ln I(y_1, y_2)$ with the identric mean $I$, and
lies between $s_1$ and $s_2$. The brackets stay skew, so energy is conserved
too. `curl-form` takes the value as $\sigma$ and `lie-poisson` as the ratio of
the mixing ratio transport with the centred mass flux.

For $\eta = g\ln(s/g) - Rq(\ln(q/q_*) - 1)$, $\eta_s = g/s$ and $\eta_q = -R\ln(q/q_*)$. Here $\eta - s\eta_s - q\eta_q = g\ln(s/g) - g + Rq$, so
the two parts separate again, and with the logarithmic mean $\ell(a, b) = (a - b)/\ln(a/b)$ they vanish for

$$
q_e = \ell(q_1, q_2),\qquad s_e = \frac{[[\ln s]]}{-[[1/s]]} = \frac{s_1s_2}{\ell(s_1, s_2)} .
$$

(shallow-water-dissipation)=
## Viscosity and diffusion of shallow water

Both brackets are sums of squares of forces that vanish on the energy. For a
functional $A$ with the gradients $A_S$, $A_{Q_v}$ and the velocity $u[A]$
($A_m$ on the cells for `lie-poisson`, $A_v/h_e$ on the edges for `curl-form`; $u[H] = u$), let

$$
\beta[A] = \frac{A_S}{\pi},\quad \pi = \frac{\delta H}{\delta S},\quad T = \frac{\pi}{\mathcal S_S},\quad
E[A] = D(u[A]) - \beta[A]\,D(u) .
$$

$\beta[H] = 1$, so $E[H] = 0$, $[[\beta[H]]] = 0$, and $[[H_{Q_v}]] = [[-L]] = 0$. The brackets are

$$
\begin{aligned}
(A, G)_{visc} &= \sum h\,T\,\big(2\nu\,E[A] : E[G] + \lambda\,\mathrm{tr}E[A]\,\mathrm{tr}E[G]\big),\\
(A, G)_{diff} &= \sum_e \frac{|f_e|}{\ell_e}\Big(h_e\kappa\,T_1T_2\,[[\beta[A]]]\,[[\beta[G]]]
  + \frac{h_e D\,q_0H_0}{2L}\,[[A_{Q_v}]]\,[[G_{Q_v}]]\Big) .
\end{aligned}
$$

They are symmetric, $(A, A) \ge 0$, and $(A, H) = 0$ to round-off, for every $A$ and $G$.
On the entropy $E[\mathcal S] = -D(u)/T$ and $\beta[\mathcal S] = 1/T$. The temperature then drops out of the stress,
and $T_1T_2\,[[1/T]] = -[[T]]$, $\mathcal S_{Q_v} = -\frac{2L}{q_0H_0}q_v$ make the fluxes
$-\frac{h_e\kappa}{\ell_e}[[T]]$ of heat and $-\frac{h_eD}{\ell_e}[[q_v]]$ of vapour, without an error in the coefficient.

For the entropy $\eta = g\ln(s/g) - Rq(\ln(q/q_*) - 1)$ the mobility $q_0H_0/(2L)$ of the vapour becomes $\ell(q_1, q_2)/R$, with
the logarithmic mean, so its flux is again exactly $-\frac{h_eD}{\ell_e}[[q_v]]$.

(shallow-water-cross-effects)=
**Cross effects.** Write each term of $(A, G)_{diff}$ as the product of the scaled forces $y_a[A] = \sqrt{K_a}\,X_a[A]$ of
heat and the waters on an edge. With a symmetric matrix $C$ of unit diagonal and an antisymmetric $C'$,

$$
(A, G) = \sum_e \sum_{ab} C_{ab}\,y_a[A]\,y_b[G]
 + \sum_c |c| \sum_{ab} C'_{ab}\,\big(\bar y_{a}^{y}[A]\,\bar y_{b}^{x}[G] - \bar y_{a}^{x}[A]\,\bar y_{b}^{y}[G]\big),
$$

where $\bar y^x$ is the mean over the two edges of a cell normal to $x$ of $y$ per root of the edge's area $\ell_e|f_e|$, and $\bar y^y$ the
same for $y$. The mean over two edges and two edges is one over the four corners of the cell. Each corner has one edge of each
direction, and the first sum also splits evenly over the corners. So

$$
(A, A) = \sum_{corners} \tfrac{|c|}4\;\begin{pmatrix} y^x\\ y^y\end{pmatrix}^T
\begin{pmatrix} C & -C'\\ C' & C\end{pmatrix}\begin{pmatrix} y^x\\ y^y\end{pmatrix},
$$

which is non-negative for every state exactly when the Hermitian matrix $C + iC'$ is positive semidefinite. The coefficients $K_a$ may
vary by any factor between the edges, because they are inside of $y$. That also allows a smaller root than $\sqrt{K_a}$ in the cross terms
alone, which only adds to the diagonal: for cloud, rain and the vapour of `ideal-gas-like`, whose $K_a$ go with their mixing ratio $q$, it is
$\sqrt{K_a}\sqrt{q/(q + q_{trace})}$, linear in $q$ where little is left. Pairing each edge with a mean of the forces of its neighbours instead loses the sign
where they vary. The coupling needs no force that is absent: $X[H] = 0$ makes the energy exact with cross effects too.

The scheme is second order. At a wall the discrete flux through the wall is zero. A smooth field that does not meet this
condition, which with $C'$ involves the gradient along the wall, sees a first-order error in the cells next to it.

**Reactions and the divergence of the flow.** `phase-change` with a `coupling` has the force
$N_r[A] - L\,t_r(\nabla\cdot u[A] - \beta[A]\nabla\cdot u)$ in each cell. The divergence of the curl form is the exterior derivative of the
$\star$-velocity, as above, and that of the Lie–Poisson form the trace of the centred gradient. Their transposes put the
viscous pressure into the momentum equation, so the force vanishes on $H$ and the work is returned as heat to round-off.

**Strain of the curl form.** In 2D $2D:D = (\nabla\cdot u)^2 + (u_x - v_y)^2 + (v_x + u_y)^2$.
Each part is an exterior derivative of an edge velocity: with $\varepsilon$ the
map that flips the sign of the values on the $y$ edges, $\nabla\cdot u$ and $u_x - v_y$
are the divergences of $\star$-velocities $u$ and $\varepsilon u$ at the mass points, and $v_x + u_y$ is the curl
of $\varepsilon u$ at the vorticity points. The transposed derivatives give the stress
divergence, so the operator is as compact as the vector Laplacian and has no
null modes. At a vorticity point $v$ the values of $\beta$ and $1/T$ are the
area-weighted means of the cells around it, and the weight $h_v/\overline{1/T}$ makes
the stress there exactly $\nu h_v(v_x + u_y)$ on the entropy.

**Strain of the Lie–Poisson form.** $D$ sits on the faces, as in the
[viscous regularization](#viscous-regularization-onsager-template): the derivative
across a face is the difference of its two cells, the one along it the mean of
their centred gradients. The bulk part uses the trace of the
cell's centred gradient.

**Free-slip walls.** The natural condition of the brackets is a wall
without tangential stress and without fluxes: no vorticity point on a wall has a weight and no
diffusive flux crosses one. The normal stress does no work since $u\cdot n = 0$ there. In the
Lie–Poisson form the momentum of the wall cell still feels it: the strain on the wall face
is $(0 - u_n)/(\ell/2)$ over half the volume of an interior face. Without this
term the stress divergence in the wall cells is inconsistent. With
`twisted-on-primal` the curl form carries the velocity along the walls,
`v_wall`. No functional of the metric brackets depends on it, and its viscous
tendency is the one that leaves the vorticity at the wall vertices unchanged.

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

In shallow water $\rho = h$, $s = S$, $T = h/2$ and $p = hS/2$ with $\mu = S/2$, and the arithmetic means satisfy the relation as they are:
$\bar h[S] + \bar S[h] = [hS]$. There the option changes the face value of the momentum alone, to
$\hat m_f = \bar h_f\,\bar u_f$, whose difference from $\overline{hu}_f$ is $-\tfrac14[h][u]$. The rest of this section is about compressible Euler.

$\hat\rho_f$ and $\hat s_f$ are line integrals of $\rho = \partial p/\partial\mu$
and $s = \partial p/\partial T$ along the straight path from $(\mu, T)$ in
one cell to $(\mu, T)$ in the other, the average-vector-field discrete
gradient of $p$:

$$
\hat\rho_f = \int_0^1 \rho\big(\mu(\tau), T(\tau)\big)\,d\tau,\qquad
\hat s_f = \int_0^1 s\big(\mu(\tau), T(\tau)\big)\,d\tau .
$$

They are evaluated with Gauss quadrature: one 5-point panel where the relative
jump of $(\mu, T)$ is below 0.2, and above that by bisecting the path until a
panel agrees with the sum of its halves to $10^{-8}$. Across strong jumps
$\rho$ and $s$ vary by orders of magnitude along the path, and a single panel
leaves a defect of the size of $[p]$ itself. For an ideal gas
$\rho(\mu, T) = \big(RT e^{-\eta/c_v}\big)^{1/(\gamma-1)}$ with
$\eta = \gamma c_v - \mu/T$.

On the straight path $\mu/T$ is monotone, and for an ideal gas the specific
entropy depends on $\mu/T$ only. So the mixing ratio of the face values,
$\hat\sigma_f = \hat s_f/\hat\rho_f$, lies between the specific entropies of
the two cells, the equation of state is never evaluated far from the data,
and between cells of equal specific entropy $\hat s_f = \sigma\hat\rho_f$
exactly: the transport keeps a constant specific entropy constant. (Corner
states such as $(\mu_i, T_{i+1})$, which the Itoh–Abe quotients use, can lie
far outside the data and overflow at strong rarefactions.) $\hat\rho_f$ is
positive and never above the larger cell density; it can lie below the
smaller one.

The remaining quadrature error is removed by a correction of
$(\hat\rho_f, \hat\sigma_f)$ that restores
$\hat\rho_f\,([\mu]_f + \hat\sigma_f[T]_f) = [p]_f$ to round-off: the
least-squares change with $\hat\rho_f$ measured relative to $\overline\rho$
and $\hat\sigma_f$ relative to $[\sigma]_f$. Between cells of equal specific
entropy it changes $\hat\rho_f$ alone, so it keeps
$\hat s_f = \sigma\hat\rho_f$. (A correction of $(\hat\rho_f, \hat s_f)$
along $([\mu], [T])$ would satisfy the identity too, but it changes the
mixing ratio by the size of the quadrature error.)

The face values are symmetric in the two cells, so the bracket is
implemented as the centered bracket plus a correction block
$d\big((\hat a - \bar a)\odot G w\big)$ for each density and momentum
component, with $G w$ DecLib++'s centered normal face velocity, and its
pairing adjoint; the bracket stays skew. Boundary faces keep the centered
values. Like centered transport, the means have no upwinding: oscillation
control comes entirely from the metric brackets.

(expanding-faces)=
## Upwinding on expanding faces

An upwind correction of a face value can enter the scheme in two places.
In the metric bracket it is a diffusive flux of $(\rho, m, E)$: it keeps
the momentum update a difference of face fluxes and it heats. In the skew
bracket it changes the face values $\hat\rho_f, \hat s_f$ of the transport
and, through the adjoint, of the diamond terms: it produces no entropy, but
the face values no longer satisfy the Gibbs–Duhem relation and the momentum
update is no longer a difference of face fluxes. Shocks need the first
(they must produce entropy, and the Rankine–Hugoniot relations need the
conservative form); in rarefactions the heat of the first is an error
(the anomalous heating of the double rarefaction), and the second is
exact there in the sense that it keeps the flow isentropic.
`expanding_faces` of the `lie-poisson` bracket makes that choice per face
with a compression indicator from the frozen velocity,

$$
\chi_f = 1 - \operatorname{clamp}\Big(\frac{-(u_A - u_B)\cdot\nu_f}{w\,\bar c_f},\, 0,\, 1\Big),
$$

with $\nu_f$ the unit normal from cell $A$ to cell $B$, $\bar c_f$ the mean
sound speed and $w$ the key `width`: $\chi_f = 1$ on every compressed face,
and it falls to 0 where the velocity difference of an expanding face
reaches $w\bar c_f$ ($w = 0$ is the sharp switch). In a smooth flow the
velocity difference is $O(h)$, so for $w > 0$ the scheme tends to the
Gibbs–Duhem one as the mesh is refined, except where a rarefaction is not
resolved. The face values are

$$
\hat\rho_f = \chi_f\hat\rho_f^{GD} + (1 - \chi_f)\rho_f^w,\qquad
\hat s_f = \chi_f\hat s_f^{GD} + (1 - \chi_f)s_f^w,\qquad
\hat m_f = \hat\rho_f\,\overline u_f .
$$

$\rho^w_f = \theta\rho_f^L + (1-\theta)\rho_f^R$ blends the reconstructions
from the two sides of the face with the upwind switch
$\theta = \tfrac12\big(1 + \tanh(\overline u_n/(\delta\bar c_f))\big)$ of the
centered normal velocity ($\delta$ = `switch_width`; 0 gives the sign
switch). The one-sided values are DecLib++'s: the interior products of the
unit fields $\pm e = \pm(1, \dots, 1)$, whose upwind cells are the two cells
of every face, divided by the face flux of $\pm e$. The default scheme is
WENO5 with `bound: positive` ($0 \le \rho_f^{L,R} \le \kappa\rho_{up}$),
and $s$ is reconstructed as a mixing ratio of $\rho$ with the local ratio
bounds, $s_f^{L,R} = \sigma_f^{L,R}\rho_f^{L,R}$ with $\sigma_f^{L,R}$
between the specific entropies of the neighbouring cells.

What holds for every $\chi_f$:

- The correction block $d\big((\hat a - \bar a)\odot G w\big)$ and its
  adjoint take any face values, so the bracket stays skew and conserves
  energy.
- $\rho_t = -d(\hat\rho_f U_f)$: mass is in flux form.
- The energy density $E_t = B\rho_t + u\cdot m_t + T s_t$ is in flux form
  with

  $$
  F_E = \big(\hat\rho_f(\overline B + |\overline u|^2) + \hat s_f\overline T\big) U_f
        - \tfrac14 |f|\,[u_n]\,\big(\hat\rho_f[\mu] + \hat s_f[T]\big),
  $$

  the flux of {ref}`the Gibbs–Duhem bracket <guermond-popov-target>` with
  $\hat\rho_f[\mu] + \hat s_f[T]$ in place of $[p]$.
- Between cells of equal specific entropy $\sigma$ both parts give
  $\hat s_f = \sigma\hat\rho_f$, so $s_t = \sigma\rho_t$: the transport
  keeps a constant specific entropy constant, and no part of the bracket
  produces entropy.

What is given up where $\chi_f < 1$: the diamond and fiber terms give the
force $\hat\rho_f[\mu] + \hat s_f[T]$ in place of $[p]$, so the momentum
tendency of the two cells of the face is not a difference of face fluxes.
The defect is second order in the jumps for the upwind values (third for
the centered ones). At a contact with $[u] = 0$, $\chi_f = 1$: contacts and
shear layers keep the Gibbs–Duhem values and the exact pressure flux.

A contact of a computed solution carries small velocity differences of
both signs, though, and across a strong contact the jumps of $\mu$ and $T$
are large while $[p]$ is small: upwind values there leave a force
$\rho^w_f[\mu] + s^w_f[T]$ that is not small against $[p]$ (at a density
ratio of 100 the scheme without a bound fails within two steps). So the
indicator is lowered only as far as the momentum defect of the face stays
within a budget,

$$
(1 - \chi_f)\,\big|\rho^w_f[\mu] + s^w_f[T] - [p]\big| \;\le\;
\beta\,\overline\rho_f\,\bar c_f\,\big(-(u_A - u_B)\cdot\nu_f\big),
$$

with $\beta$ the key `defect_bound` (default 0.5): the right side is
$\beta$ times the acoustic momentum flux $\rho c\,[u_n]$ of the expansion
that the face resolves. Where the budget is exceeded, $\chi_f$ is raised to
$1 - \text{budget}/\text{defect}$. In a rarefaction the defect is second
order in the jumps and the budget first order, so the bound is inactive
there on a fine enough mesh; at a contact the defect is first order in the
velocity wiggle times the jump of the contact, and the face returns to the
Gibbs–Duhem values. $\beta = 0$ gives $\chi_f = 1$ on every face (the
Gibbs–Duhem bracket). The bound is per face and does not bound the sum of
the defects over time.

A `viscous-regularization` bracket with `target: guermond-popov` reads
$\chi_f$ and uses $c_{H,f}\chi_f$ as its high-order factor, so a fully
expanding face carries no dissipation unless the convex limiter restores
it. The limiter's low-order update is then the local Lax–Friedrichs update
plus the momentum defect of the expanding faces, so its bounds are no
longer proved on the cells of such faces; the statistic
`low_order_violations` counts the cells where they fail.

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

A cell beside a wall has one open face across it, so its force would be half of what it should be. In shallow water
(`wall_cells: corrected`) every closed block therefore reads $Ew$ for the velocity $w$ and gives $E^\dagger$ of its force. $E$ acts on the
velocities of the cells next to the wall alone, so the blocks stay adjoint. With the mean of two cells for the velocity on a face, $E$ doubles the velocity
across the wall in the first cell. With `velocity_order: 4` DecLib++ takes the mean of two cells on the first face inside and
$(-1, 9, 9, -1)/16$ on the others, the matrix $V$ from cells to faces. The force of a cell is the column of $VE$ times the forces on the faces, and

$$
E = 1 + \begin{pmatrix} \tfrac34 & 0 & -\tfrac7{65} \\ \tfrac{157}{212} & -\tfrac{17}{265} & -\tfrac1{65} \\ -\tfrac{101}{212} & \tfrac{16}{265} & 0 \end{pmatrix}
$$

on the first three cells makes every column sum to 1 with its centre in the cell: the force is exact where it is linear. The price is an error
of 17% in the flux through the first face and of 2 to 3% in the next two, against 25% in the first with order 2, where the velocity across the wall falls to zero.
No $E$ has both the forces and the fluxes exact. The same order corrects the flux of a velocity along the wall by $(1, -2, 1)/24$ of the rows beside it, but not in the first row; there $E$ is
$w_1 + (w_2 - w_1)/25$, which keeps a uniform flow.

At **open** faces the exterior state $g$ is a ghost (a copy of the cell, or
the initial condition one cell beyond), and the flux through the face is a
boundary term $\beta(x)$ outside the bracket: first-order upwind fluxes of
every density and of the momentum with the face velocity
$u_f = \tfrac12(u_c + u_g)\cdot n$, plus the diamond-term and fiber
corrections that make the face consistent with the closed bracket. For
`velocity-gradient` the bracket's $\nabla w$ has, beside an open face, half the
difference to the cell inside, so that its adjoint takes the flux through the
face out of the last cell alone, as the closed transport does. With
`velocity_order: 4` the first two cells have the
[differences of order 4 with an extrapolated second exterior value](../user-guide/models.md#lp-boundaries),
for the transport and for the force; $E$ then acts only on the velocity along
the side. With [`open_condition: characteristic`](../user-guide/models.md#lp-open-condition)
the exterior velocity and $\delta H/\delta\rho$ are changed such that the face takes the outgoing wave
from inside and the incoming one from outside. For small waves $(\delta u, \delta p)$ on a state at rest the energy then falls,
at the rate $\tfrac12|f|\,(\delta p^2/Z + Z\,\delta u^2)$. The
energy and mass budgets $dH/dt = \langle\nabla H, \beta\rangle$ and
$d(\sum a)/dt = \sum\beta_a$ are computed and reported exactly.

| Boundary | Bracket | Conserved exactly |
|---|---|---|
| periodic | skew | energy, mass of every density |
| slip wall | skew ($T_a = dPK_a$) | energy, mass of every density |
| transmissive, inflow | skew bracket plus $\beta(x)$ | the budgets $dH/dt$ and $dM/dt$ equal the reported boundary rates |
| transmissive, inflow (curl form) | skew bracket plus the flux $F_b$ and the head $B^*_b$ of each open face | $dH/dt = -\sum_b F_b B^*_b$; the masses change by $\sigma_a F_b$ ([conditions](../user-guide/models.md#curl-form-open-faces)) |
| conducting wall (Maxwell) | $PJP$ | energy, $dB$, interior $dD$ |
| transmissive, inflow (Maxwell) | $PJP$ plus $-K\mathsf E + S$ on the [open faces](#open-faces-of-maxwells-equations) | $dH/dt = -\mathsf E^TK\mathsf E + \mathsf E^TS$, $dB$, interior $dD$ |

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

### Open faces of Maxwell's equations

On an open face nothing fixes $\mathsf E$, and the tendency of $D$ needs the tangential $\mathsf H$ there. Tested with a field $W$ on the edges,

$$
\int W\wedge D_t = \int dW\wedge\mathsf H - \int_{\partial M} W\wedge\mathsf H .
$$

The bracket is the first term alone, and its energy rate vanishes. The second has the natural boundary value of $\mathsf H$. A wave that leaves along the
outward normal $n$ has $\mathsf H_t = Y\,n\times\mathsf E$, or as forms on the boundary $\mathsf H = Y\star_\partial\mathsf E$, with $Y = \sqrt{\varepsilon/\mu}$. The
absorbing condition of first order (Silver–Müller) asks this of the field less a given incoming wave:

$$
\mathsf H = Y\star_\partial\mathsf E + g,\qquad g = \mathsf H_{in} - Y\star_\partial\mathsf E_{in}.
$$

With the mass matrix $M_\partial$ of the boundary star of the same scheme as the electric star, the trace $\mathrm{tr}$ and $p = \sqrt Y$ on the boundary edges, the
boundary term is, as a covector on the edges,

$$
-K\mathsf E + S,\qquad K = \mathrm{tr}^T p\,M_\partial\,p\;\mathrm{tr},\qquad S_i = -\int_{\partial M} W_i\wedge g,
$$

with $S$ integrated against the star's own basis. $K$ is symmetric and positive semidefinite, so the power $-\mathsf E^TK\,\mathsf E$ is never positive, for
any star, mesh and medium, and $-\mathsf E^TK\,\mathsf E$ is the Poynting flux of an outgoing wave. On the edges that an open face shares with a conducting wall $P$
holds $\mathsf E = 0$.

**Reflection.** Let a plane wave meet the face at the angle $\theta$ to the normal. With $\mathsf E$ normal to the plane of incidence the two waves give
$\mathsf H_t = Y\cos\theta\,n\times(\mathsf E_i - \mathsf E_r)$, and the condition asks for $Y\,n\times(\mathsf E_i + \mathsf E_r)$, so that

$$
\mathsf E_r = -\frac{1 - \cos\theta}{1 + \cos\theta}\,\mathsf E_i .
$$

With $\mathsf E$ in the plane of incidence its tangential part is reflected with the same factor and the other sign. For small angles the factor is
$\theta^2/4$, and the reflected energy $\theta^4/16$.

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

**Other Hodge stars.** A star that is not diagonal is an SPD mass matrix $M$ (up to the signs of the pairing), and
$W = \hat C\,\overline T^{-1}M$ would not be symmetric. The bracket uses

$$
W = \hat C\,p\,M\,p,\qquad p = \overline T^{-1/2},
$$

with $p$ diagonal, or $[\hat C_{kl}\,p_k M p_l]$ for the coupled processes on the edges, which is positive whenever
$\hat C$ is ($p_q = \overline T^{-2}$, $p_j = \overline T^{-1}$ for Öttinger's coefficients). Symmetry and
positivity hold for any positive $\overline T$, and degeneracy concerns $\Lambda_k$ alone, so all three stay exact. The
decoupling does not: the Ohmic flux is $\hat C_{jj}\,\overline T^{1/2}M\,\overline T^{-1/2}\mathsf E$, whose entries carry
the factors $(\overline T_i/\overline T_j)^{1/2}$. They are one where $T$ is uniform, and the
difference is $O(h^2)$ where it is smooth.

**The temperature at the vertices.** `temperature: vertices` keeps the decoupling with every star. DecLib++'s `WeightedMass` splits
the star's mass matrix by vertices, $M = \sum_v M_v$ with every $M_v$ symmetric and positive semidefinite, and each part gets a
force with the temperature of its own vertex:

$$
(A, G) = \sum_k\sum_v \frac{\hat C_k}{T_v}\,\bigl(a_{s,v}F_k - T_vG_k(a)\bigr)^T M_v^{(k)}\,\bigl(g_{s,v}F_k - T_vG_k(g)\bigr),
$$

with $F = (dT, \mathsf E, d\mathsf E)$ and $G(a) = (d a_s, a_D, d a_D)$ for heat conduction, Ohmic conduction and magnetization
relaxation. Each term is a product with a symmetric positive semidefinite matrix, and each force vanishes at $a = \nabla H$, so
symmetry, positivity and degeneracy are exact. With $M[w] = \sum_v w_vM_v$ the Ohmic part is

$$
r_D = -\hat C_{jj}\bigl(M[a_s]\mathsf E - M[T]a_D\bigr),\qquad
(r_s)_v = \hat C_{jj}\Bigl(\frac{a_{s,v}}{T_v}\,\mathsf E^TM_v\mathsf E - \mathsf E^TM_va_D\Bigr),
$$

and on the field equations, $a = (0, 0, 1)$, it is $r_D = -\hat C_{jj}M\mathsf E$: $T$ has cancelled at every vertex, and the
current has the order of the star. The heat $\hat C_{jj}\mathsf E^TM_v\mathsf E \ge 0$ that a vertex receives is nonnegative one by
one. The coupled processes on the edges use the same formula with a $2\times2$ coefficient matrix. Öttinger's coefficients and Fourier's
law change the power of $T_v$ in the weight ($\kappa/T_v^2$ for Fourier's law), so there a weight that varies stays inside $M[w]$,
which reads it as piecewise linear: second order.

Polarization relaxation has the inverse of a mass matrix, which is no such sum. But $f^TM^{-1}f = e^TMe$ with $e = M^{-1}f$, and $M$ is:
with $F = M^{-1}d\mathsf H$ and $G(a) = M^{-1}da_B$, both forms on the primal edges, $\Lambda_E$ enters the sum above like the others. It takes
one solve for each of the two and one for the transpose, and $T$ cancels again: $B$ feels $-\hat C_{EE}\,d^TM^{-1}MM^{-1}d\mathsf H$.

For $\Lambda_E$ the star of the dual faces is the inverse of the edges' matrix. With conducting walls it is
$\sigma P(PM_1P)^{-1}P\sigma$, where $P$ drops the wall edges and $\sigma$ are the signs of the pairing of the dual faces. The signs
matter: they differ between the directions of the edges, which $M_1$ couples on non-orthogonal grids.

**Coefficients that vary.** A coefficient $c(x)$, a number or a symmetric tensor, goes into the matrix of its process: $\int \alpha\cdot c\,\beta\,dx$ in the
place of $\int\alpha\cdot\beta\,dx$, for the edges or the faces. For polarization relaxation it is $f^TM_{1/c}^{-1}f$ with $1/c$ inside $M$. The
matrices stay symmetric and positive semidefinite, so the structure does not change.

**Hall current.** The current $J = h\times E$ across a strong magnetic field is the antisymmetric part of Öttinger's matrix (the Onsager–Casimir
relations). On the edges it is $KE$ with $a^TKE = \int a\cdot(h\times E)\,dx$ and $K^T = -K$. With the forces $a_sE - T a_D$ of Ohmic conduction and one
temperature $T_v$ for each part $K_v$ of $K$,

$$
(A,G)_H = \sum_v \frac1{T_v}(a_{s,v}E - T_va_D)^T K_v\,(g_{s,v}E - T_vg_D),
$$

which for the entropy, $g = (1, 0)$, is $-a_D^TKE$: the temperatures cancel, and $E^TK_vE = 0$ leaves no heat. So $D_t$ gains $-KE$, the energy changes by
$-E^TKE = 0$, and the entropy does not feel it. There are two matrices:

- On edge values the form is $\int h\wedge E\wedge a$, without a metric. The cup product gives $B$ with $a^TBE = \sum (h\cup E)\cup a$, and $K = (B - B^T)/2$: second
  order on every mesh.
- With a star that takes full tensors, let $S$ be symmetric with the entries of $h\times$ above its diagonal, in the directions of the grid. Its mass matrix $M$ has
  a block $M_{ij}$ for each pair of axes, and $K_{ij} = \pm M_{ij}$, with the plus sign for $i<j$: skew because $M$ is symmetric, and of the order of the star.

**Heat through the walls.** The bracket is closed. A wall adds to the heat of the vertex $i$ the integral of its basis function with the flux $q + h(T_w - T)$,

$$
T_i\,\dot s_i \mathrel{+}= q_i - b_iT_i, \qquad q_i = \int_\Gamma W_i\,(q + hT_w)\,dA, \quad b_i = \int_\Gamma W_i\,h\,dA,
$$

so the energy changes by the sum of these. A wall with a given temperature is a reservoir in contact with its vertices, $\dot s_i = 0$ there. The heat $T_i\dot s_i$ that the
bracket brings to such a vertex goes into the reservoir, whose entropy grows by that heat over $T_w$. With the reservoir the bracket is closed, symmetric and
positive as before, so the entropy of both together does not fall.

**Fourier's law.** With the diagonal star, $a_s = 1$ and the edge weight $w_e$, the heat that an edge $e = (1, 2)$ brings to
its first vertex is $T_1 (s_1)_t = w_e\,T_1T_2\,(T_2 - T_1)$, because
$\Lambda_q(a, \nabla H) = a_1T_2 - a_2T_1$ there. The weight $w_e = \kappa|\star_{ee}|/(T_1T_2)$ (`heat_law: fourier`) therefore
gives $U_t = -\kappa\,d^T|\star|\,dT$ exactly, for any temperature contrast. With a mass matrix, $p_q = (T_1T_2)^{-1/2}$, and
this holds to $O(h^2)$, as it does with `temperature: vertices`.

**Heat conduction in a potential.** In the forms above a mean of the temperatures sits between $d$ and the star, and that is what limits
heat conduction to second order. `heat_form: potential` has none. Let $L = d^TMd$, symmetric with $L1 = 0$, and $\varphi' = k$ the conductivity as a function of $T$:
$\varphi = \kappa T$ for Fourier's law, $\hat C_{qq}T^2/2$ for a constant $\hat C_{qq}$, $-C_{qq}/T$ for Öttinger's. The bracket is

$$
(A, G) = -\tfrac12\sum_{i,j}L_{ij}\,k_{ij}\,T_iT_j\Bigl(\frac{a_i}{T_i} - \frac{a_j}{T_j}\Bigr)\Bigl(\frac{g_i}{T_i} - \frac{g_j}{T_j}\Bigr),
\qquad k_{ij} = \frac{\varphi(T_i) - \varphi(T_j)}{T_i - T_j},
$$

with $a_i$ the value of $a_s$ at vertex $i$. It is symmetric, vanishes at $g = T$, and gives $T_i(s_i)_t = -(L\varphi(T))_i$: the divergence of the exact heat flux, with the
order of the star on a smooth grid. $k_{ij}$ is $\kappa$, $\hat C_{qq}(T_i + T_j)/2$ or $C_{qq}/(T_iT_j)$, so no division by a small difference occurs, and the sum is a few products with $L$.

It is positive when every $L_{ij}$ off the diagonal is at most zero, as with the diagonal star, where it is the form of the edges above. Stars of higher order have
positive entries too, and there the entropy production is positive for resolved temperatures but not for every one. Öttinger's case is the exception: $k_{ij}T_iT_j$ is
constant and the bracket is the square $C_{qq}\,(a/T)^TL\,(g/T)$, positive with every star.

**Walls.** No primal edge crosses a wall, so the heat flux through the walls
is zero (adiabatic walls) and the total energy is conserved. The Ohmic,
thermoelectric and polarization weights are zero on wall edges, where the
constraint of the conducting wall keeps $D$ fixed and tangential
$\mathsf E + \mathsf E^*$ vanishes.

## Viscous regularization (Onsager template)

The metric bracket is a sum of channels on the faces of the primal mesh.
With $[\cdot]$ the jump across a face (the transpose of $d$),
$\overline{\cdot}$ the arithmetic mean of the two cells of a face, $|f|$ the
face area and $h$ the cell width, every channel reads the cell values of
the conservative-variable gradient

$$
\phi = \Big(a_\rho - \frac{B_\rho a_s}{T},\ a_m - \frac{u\,a_s}{T},\ \frac{a_s}{T}\Big).
$$

With the symmetric stress (default):

$$
\begin{aligned}
X &= \big([\phi_\rho] + \overline u\cdot[\phi_m] + K[\phi_E],\ [\phi_E]\big),
& W_{\rm th} &= \tfrac{|f|}{h}\epsilon L,\quad K = |\overline u|^2 - \tfrac12\overline{|u|^2},\\
\Psi_k &= \mathrm{sym}\,G(a_m)_{kb} - \frac{\overline{a_s}}{\overline T}\,\mathrm{sym}\,G(u)_{kb},
& W_{\rm st} &= |c|\,\epsilon\,\overline\rho\,\overline T,
\end{aligned}
$$

with $b$ the axis normal to the face and $G$ the face gradient (normal
derivatives from the compact jump, tangential ones from the face mean of the
cell-centred `VelocityGradient`). With `stress: full` there is one channel,
$X = [\phi]$ with an $(n+2)\times(n+2)$ mobility. Svärd's heat flux adds
$\Phi_{\rm heat} = T_g[a_s/T]$, $T_g = \sqrt{T_1T_2}$, with weight
$\tfrac{|f|}{h}\kappa$.

**Degeneracy.** At the energy gradient $\phi = (0, 0, 1)$ in every cell, so
every jump of $\phi$ vanishes; $\overline{a_s}/\overline T = 1$, so
$\Psi = 0$; and $T_g[T/T] = 0$. This holds for any face means.

**Momentum.** At the gradient $(0, e, 0)$ of the total momentum,
$\phi = (0, e, 0)$ is constant, so every force vanishes and the bracket
conserves momentum. The momentum update of the thermodynamic channel is the
face flux $\overline u\,Y_\rho$ of its mass flux.

**Secant mobilities.** On $\nabla S$, $\phi$ is the vector of entropy
variables, and by the product rule for arithmetic means
$X(\nabla S) = ([-g/T], [1/T])$ exactly, the jump of the entropy variables of
$(\rho, \rho e)$. The mobility $L$ is the BFGS update of the face mean $L_0$ of
the cells' inverse entropy Hessians with the secant condition $Lz = d$,
$z = -X(\nabla S)$, $d = ([\rho], [\rho e])$; strict concavity of the entropy
gives $z\cdot d > 0$, so $L$ is symmetric positive definite. The fluxes are
then exactly $\epsilon[\rho]/h$ and $\epsilon[\rho e]/h$, and the momentum
flux $\overline u\,\epsilon[\rho]/h + \epsilon\overline\rho[u]/h = \epsilon[\rho u]/h$:
the scheme diffuses $\rho$ and $\rho u$ by the exact discrete Laplacian (a
unit test checks this). With `stress: full` the same construction on
$(\rho, m, E)$ makes the whole tendency $\epsilon\Delta_h U$. The weights may
depend on the state in any way, because they are frozen when the bracket is
applied: symmetry and positivity hold for any positive semidefinite
mobilities.

**Stress.** The compact normal jumps damp every odd–even velocity mode;
the symmetric part kills rigid rotations exactly, since the face gradient
is exact for linear fields.

**Invariant domain.** In $(\rho, m, s)$ the invariant set of the Euler
equations, $\{\rho > 0,\ s \ge \sigma_{\min}\rho\}$, is linear. Without the
heat flux the bracket's tendency satisfies, with
$w_{ij} = \epsilon_f|f|/(h|c|) \ge 0$ for the face $f$ between cells $i$ and $j$,

$$
\dot\rho_i = \sum_j w_{ij}(\rho_j - \rho_i),\qquad
\dot s_i \ge \sum_j w_{ij}(s_j - s_i).
$$

The first is the exact secant mass flux. For the second, the kinetic energy
exchanged by the mass flux cancels face by face: from cell $i$'s side the
face carries $Y_\rho(K - u_i\cdot\overline u + \tfrac12|u_i|^2)$, and
$K - u_i\cdot\overline u + \tfrac12|u_i|^2 = 0$ for
$K = |\overline u|^2 - \tfrac12\overline{|u|^2}$. So $\rho e$ gets the same
Laplacian as $\rho$, and concavity of $s(\rho, \rho e)$ gives
$\nabla s(W_i)\cdot(W_j - W_i) \ge s_j - s_i$. The stress (symmetric or full)
changes only $m$ and adds nonnegative heat to $s$ in every cell. With
`stress: full`, concavity of $s(U)$ gives the same inequality directly. A
forward-Euler step with $\Delta t\sum_j w_{ij} \le 1$ therefore stays in the
set, and so does every SSP Runge–Kutta method in $(\rho, m, s)$. A unit test
checks both the inequality at the cell of smallest specific entropy and the
forward-Euler step on rough states. Svärd's heat flux breaks the entropy
minimum principle, as Fourier conduction does in the continuum. Where the
secant falls back to $L_0$ (jumps at rounding level), the identities hold to
rounding.

With the Lie–Poisson transport the set is kept when $\rho$ and $s$ use the
same face velocity with arithmetic-mean (centered) or upwind face values,
$\epsilon_f \ge h|\overline u\cdot n|/2$ on every face (the `wavespeed`
coefficient with $c_{\max} \ge 1/2$), and an advective CFL condition. It is
not kept with Gibbs–Duhem face means, whose face values are not convex
combinations shared by $\rho$ and $s$, with WENO face values, or with the
entropy-viscosity coefficient, which is too small in smooth regions.

**Entropy production.** $dS/dt = (S, S) = \sum_k\sum W_k\Phi_k(\nabla S)^2 \ge 0$
for the semi-discrete system. With an explicit Runge–Kutta method the
entropy is monotone in practice (and checked in the tests); the
energy-conserving integrator conserves energy exactly and produces entropy.

Boundary faces carry no diffusive flux, so at slip walls the regularized
system still conserves energy and mass exactly.

(guermond-popov-target)=
## Guermond–Popov target and convex limiter

**Conservative fluxes of the Lie–Poisson bracket.** With Gibbs–Duhem face
means the tendency $J\,\nabla H$ is a difference of face fluxes for the mass
density, every momentum component and the energy density, whose rate in a
cell is $\dot E = B\dot\rho + u\cdot\dot m + T\dot s$. On a face with
orientation $\nu$, normal velocity $u_n = u\cdot\nu$ and
$\mathcal U_f = |f|\,\overline{u_n}$ the centered normal face velocity,

$$
F^*_\rho = \rho_f\,\mathcal U_f,\qquad
F^*_{m} = \rho_f\,\overline u\,\mathcal U_f + \overline p\,|f|\,\nu,\qquad
F^*_E = \big(\rho_f(\overline B + |\overline u|^2) + s_f\overline T\big)\,\mathcal U_f
        - \tfrac14\,|f|\,[u_n][p].
$$

The mass and momentum fluxes are those of the section on Gibbs–Duhem face
means. For the energy, write $B_i = \overline B \pm \tfrac12[B]$ (and the
same for $T$ and $u$) in the cell's rate: the means give the first term of
$F^*_E$, and the jumps combine to
$\tfrac12\mathcal U_f(\rho_f[B] + s_f[T] + m_f\cdot[u]) = \tfrac12\mathcal U_f[p]$
by the Gibbs–Duhem identity, which with the pressure work
$u_{n,i}\,\overline p$ telescopes into $-\overline{u_n p} + \overline{u_n}\,\overline p
= -\tfrac14[u_n][p]$. This is Tadmor's entropy-conservative two-point flux
for $(\rho, m, E)$ that belongs to the face values $(\rho_f, s_f)$.
`LiePoissonBracket::conservative_fluxes()` returns it, and a unit test
checks the three flux differences against the bracket's tendency cell by
cell in one and two dimensions.

**Target.** `viscous-regularization` with `stress: full` has the flux
$\epsilon|f|[U]/h$ on $\nabla S$ through the secant mobility $L z = d$,
$z$ the jump of the entropy variables and $d = [U]$. With
`target: guermond-popov` the secant condition becomes

$$
L z = d + \frac{F_c - F^*}{|f|\,W},\qquad
F_c = |f|\,\overline{F(U)\cdot\nu},\qquad W = c_{\max}\max(|u| + c),
$$

and the weight of the face is $c_f|f|W$, so the flux of the bracket on
$\nabla S$ is $c_f(F_c - F^* - |f|W(U_j - U_i))$ along $\nu$ from cell $i$
to cell $j$. At $c_f = 1$ the Poisson and the metric part together advance
$(\rho, m, E)$ by the local Lax–Friedrichs flux
$\overline{F(U)\cdot\nu} - W(U_j - U_i)$ (checked to round-off in a unit
test), and $s$ by $(\dot E - B\dot\rho - u\cdot\dot m)/T$. Energy is
conserved in flux form and momentum and mass too, for every $c_f$. The
secant update keeps $L$ symmetric positive definite and needs
$z\cdot(d + (F_c - F^*)/(|f|W)) > 0$, which is the entropy production of
the Lax–Friedrichs flux relative to the entropy-conservative one: it is
positive whenever $2W$ bounds the wave speeds of the face's Riemann problem
(Tadmor's comparison), and where it is not the face falls back to the mean
mobility $L_0$ (diffusion only). The difference $F_c - F^*$ is second
order in the jumps, so in smooth flow it is small against $W[U]$.

The factor is $c_f = 1 - \theta_f(1 - c_{H,f})$ with
$c_H = \min(1, \epsilon_f/(hW_f))$ from the `coefficient` block, so the
high-order target is the Lie–Poisson flux plus the fraction $c_H$ of the
low-order dissipation. The coefficients do not depend on the entropy
gradient the bracket acts on, so the bracket stays symmetric, positive and degenerate on $\nabla H$.

**Convex limiter.** Let $R_i = R^L_i - \sum_f \iota_{if}\,\theta_f a_f$ be the
tendency of cell $i$ in $(\rho, m, E)$, with $R^L$ the low-order tendency,
$a_f = (1 - c_{H,f})Y_f$ the part of the low-order dissipative flux $Y_f$
the high-order target removes and $\iota_{if} = \pm1$ the incidence. With
$\tau_i = |{\rm cell}|/\sum_f 2|f|W_f$,

$$
x_i + \tau_i R_i = \frac{1}{2n}\sum_f\big(x^L_i - 2n\,\tau_i\,\iota_{if}\,\theta_f\,a_f\big),
\qquad x^L_i = x_i + \tau_i R^L_i,
$$

in the variables $x = (\rho, m, s)$, where a flux $a$ changes $s$ by
$(a_E - B_i a_\rho - u_i\cdot a_m)/T_i$. The two constraints
$\rho \ge 0$ and $q = s - \sigma_{\min,i}\rho \ge 0$, with $\sigma_{\min,i}$
the smallest specific entropy of the cell and its face neighbours, are
linear in $x$, so the largest admissible $\theta_f$ of each term has a
closed form, and $\theta_f$ is the smallest over the two constraints and
the two cells of the face.

*Invariant domain.* If $2W_f$ bounds the wave speeds of every face's Riemann
problem, then for every forward-Euler step $\Delta t \le \min_i\tau_i$ in
$(\rho, m, s)$ the limited scheme keeps $\rho_i > 0$ and
$s_i \ge \sigma_{\min,i}\rho_i$. First, $x^L_i$ satisfies the constraints:
in $(\rho, m, E)$ the low-order update is a convex combination of $U_i$ and
the bar states of Guermond and Popov, each of which has positive density
and specific entropy at least $\sigma_{\min,i}$; and because $s(U)$ is
concave, the tangent update $s_i + \nabla s(U_i)\cdot\Delta U$ of the
entropy variable is at least $s(U_i + \Delta U)$. Second, the limiter
keeps every term of the mean above in the (convex) set. Third,
$x_i + \Delta t R_i$ is a convex combination of $x_i$ and
$x_i + \tau_i R_i$. Strong-stability-preserving Runge–Kutta methods are
convex combinations of such steps. The factor therefore contains no time
step, as DecLib's transport limiter. A unit test takes a forward-Euler step
at $\Delta t = h/(2n\max(|u| + c))$ on rough states with $c_H = 0$: the
bounds fail by 1 to 30 percent without the limiter and hold to round-off
with it, in one and two dimensions.

What the statement does not cover: $\max(|u| + c)$ over the two cells is
not a guaranteed bound of the wave speeds (a strong shock moving into a
quiet state is faster); the statistic `low_order_violations` counts the
cells where the low-order update left the set. The boundary terms of open
faces are added outside the bracket and are not part of $R^L$. And the
limiter bounds the specific entropy from below only: the tangent update of
$s$ can overshoot upwards without bound when a cell's temperature changes
by orders of magnitude in one step, which is why Toro's tests 3 and 4,
LeBlanc's tube and the stationary contact fail in the first steps with
explicit stages in $(\rho, m, s)$.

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
