# Shocks and weak solutions

The Lie–Poisson (LP) compressible Euler model steps the entropy density $s$
instead of the total energy $E$. For smooth flow the two are equivalent,
but across a shock the entropy equation is not a conservation law, and a
scheme that is conservative in the wrong variables can converge to shocks
with the wrong speed (Hou and LeFloch). This page asks whether the LP model
and its discretization still give the right shocks:

1. With finite viscosity, is the regularized LP system the same as a viscous
   regularization of the conservative $(\rho, m, E)$ equations?
2. In the vanishing-viscosity limit, are limits weak solutions of the
   conservative Euler equations, with the Rankine–Hugoniot conditions and
   the entropy inequality?
3. Does a Lax–Wendroff theorem hold for the discrete LP scheme: if the
   discrete solutions are bounded and converge almost everywhere, is the
   limit an entropy weak solution?

## Summary

| Question | Answer |
|---|---|
| Finite viscosity, smooth solutions | Yes for mass and energy. For momentum only if the mass-diffusion channel conserves momentum; the current channel does not, and adds a source $(Y\cdot\nabla)u$ to the momentum equation ([Theorem 1](#thm-finite)). A one-line change of the channel's force fixes it. |
| Vanishing viscosity | With the fixed channel: yes, under the usual assumptions (uniform bounds, positivity, a.e. convergence) ([Theorem 2](#thm-vanishing)). With the current channel the momentum Rankine–Hugoniot condition picks up a term of order $\kappa[\rho][u]/\delta$ ($\delta$ the shock width), which stays finite as the viscosity vanishes: $O(1)$ for strong shocks, $O(\varepsilon^3)$ for shocks of strength $\varepsilon$. |
| Lax–Wendroff for the scheme | Mass, entropy production and (with the energy-conserving integrator) energy: yes, exactly ([Theorem 3](#thm-lw)). Momentum: the discrete diamond terms are a non-conservative product. Its defect is cubic in the face jumps for centered transport and quadratic for upwind; it vanishes in the limit only if shocks spread over more and more cells. With the $h\times$wavespeed viscosity they do not, so the scheme converges to slightly wrong shocks. Face means that satisfy a discrete Gibbs–Duhem relation would make momentum exactly conservative ([Proposition 4](#prop-gd)). |
| Explicit Runge–Kutta | Energy is not a state variable, so it is not locally conserved; the defect at a shock is $O((\lambda/N)^p)$ with $\lambda$ the CFL number, $N$ the cells per shock and $p$ the order. |

The [numerical check](#numerical-check) measures each defect: on a periodic
shock tube the total momentum drifts by an amount that converges to a
nonzero limit under refinement, 1.3% of the total with the current channel
and 0.17% with the fixed one (centered transport).

So the LP formulation is sound in the continuum, after the fix to the mass
channel. The discrete scheme is "almost" conservative: its shock errors are
third order in the shock strength, the same order as the entropy jump, and
a discrete Gibbs–Duhem mean would remove them. What no theorem here
provides, for LP or for any scheme for the Euler equations, is the
compactness: that the discrete or viscous solutions converge at all.

## Setting

Write $x = (\rho, m, s)$, $u = m/\rho$, $H = \int \tfrac12|m|^2/\rho + U(\rho, s)$,
$E = \tfrac12|m|^2/\rho + U$, $T = U_s$, $\mu = U_\rho$, and
$p = \rho\mu + sT - U$, so that the Gibbs–Duhem relation
$dp = \rho\,d\mu + s\,dT$ holds (see [Continuous models](continuous-models.md)).
The energy gradient is $\nabla H = (B_\rho, u, T)$ with
$B_\rho = \mu - \tfrac12|u|^2$. The mathematical entropy of the
conservative system is $\eta = -s$ written as a function of $(\rho, m, E)$;
it is strictly convex for an ideal gas wherever $\rho, T > 0$.

The regularized LP system is $x_t = J(x)\nabla H + M(x)\nabla S$ with the
Lie–Poisson bracket $J$ and the metric bracket of
[Continuous models](continuous-models.md#viscous-regularization), in Onsager
form $(A, G) = \int \sum_k W_k\,\Phi_k(A)\cdot\Phi_k(G)$ with nonnegative
weights $W_k$ and forces $\Phi_k$ that vanish at $\nabla H$. For a channel
with force $\Phi$, write $Y = W\Phi(\nabla S)$ for the flux it drives: then
$\langle a, M\nabla S\rangle = \int \Phi(a)\cdot Y$ for every test gradient
$a$.

## Finite viscosity

Since $E$ is a function of the state, any smooth solution gives
$E_t = B_\rho\rho_t + u\cdot m_t + T s_t = \langle\nabla H, x_t\rangle$
pointwise. The Lie–Poisson part gives the Euler fluxes; the question is
whether each channel's contribution to $\rho_t$, $m_t$ and $E_t$ is a
divergence.

**Lemma (local balances of a channel).** Let $\Phi(a)$ be linear in $a$,
with state-dependent coefficients, and involve at most first derivatives
of $a$. Then:

- its contribution to $E_t$ is a divergence whenever $\Phi(\nabla H) = 0$.
  Against a test function $\varphi$,
  $\int\varphi\,\langle\nabla H, M\nabla S\rangle = \int\Phi(\varphi\nabla H)\cdot Y$,
  and $\Phi(\varphi\nabla H) = \varphi\,\Phi(\nabla H) + (\text{terms linear in }\nabla\varphi)$,
  so only $\nabla\varphi$ terms remain;
- its contribution to $\tfrac{d}{dt}\int m\cdot e$ (a constant direction $e$)
  vanishes for every state if and only if $\Phi(\delta P_e) = 0$, where
  $\delta P_e = (0, e, 0)$ is the gradient of the total momentum $P_e$; the
  same argument with $\varphi\,\delta P_e$ shows that the momentum
  contribution is then a divergence.

The first item is the local form of the degeneracy; the second is
Noether's condition for the dissipative part.

**The current mass channel.** Its force is

$$
\Phi_{\rm mass}(a) = \nabla\Big(a_\rho + u\cdot a_m - \frac{|u|^2}{2T}a_s\Big) - \frac{a_s}{T}\nabla\mu .
$$

Integrating by parts, $\rho_t \ni -\nabla\cdot Y$, $m_t \ni -u\,\nabla\cdot Y$
and $s_t \ni \tfrac{|u|^2}{2T}\nabla\cdot Y - Y\cdot\nabla\mu/T$. With the
Guermond–Popov weight, $Y = -\kappa\nabla\rho$, so

$$
m_t + \nabla\cdot(m\otimes u + pI - \rho\nu\nabla u) = u\,\nabla\cdot(\kappa\nabla\rho)
= \nabla\cdot(u\otimes\kappa\nabla\rho) - \kappa(\nabla\rho\cdot\nabla)u .
$$

The last term is not a divergence: $\Phi_{\rm mass}(\delta P_e) = \nabla(u\cdot e) \ne 0$,
so total momentum is not conserved. The entropy production
$\kappa\theta|\nabla(|u|^2/2T) + \nabla\mu/T|^2$ is also not Galilean
invariant, a second symptom of the same term.

**The momentum-invariant mass channel.** Replace $\nabla(u\cdot a_m)$ by
$(\nabla a_m)^T u$, the velocity outside the gradient, and drop the
$|u|^2 a_s/(2T)$ term:

$$
\Phi^{\rm cons}_{\rm mass}(a) = \nabla a_\rho + (\nabla a_m)^T u - \frac{a_s}{T}\nabla\mu .
$$

At $\nabla H$: $\nabla B_\rho + (\nabla u)^T u - \nabla\mu = \nabla\mu - \nabla\tfrac{|u|^2}{2} + \nabla\tfrac{|u|^2}{2} - \nabla\mu = 0$,
so the bracket is still degenerate. $\Phi^{\rm cons}_{\rm mass}(\delta P_e) = 0$,
so momentum is conserved. The channel now gives

$$
\rho_t \ni -\nabla\cdot Y,\qquad m_t \ni -\nabla\cdot(u\otimes Y),\qquad
s_t \ni -\frac{Y\cdot\nabla\mu}{T},\qquad
E_t \ni -\nabla\cdot\Big(\big(\mu + \tfrac12|u|^2\big)Y\Big),
$$

and produces entropy at the rate $W|\nabla\mu|^2/T^2 \ge 0$, which is
Galilean invariant. With $Y = -\kappa\nabla\rho$ this is exactly Guermond and
Popov's mass flux carrying momentum $u$ and kinetic energy; its thermal
energy flux is $-\mu\kappa\nabla\rho$ instead of their $-\kappa\nabla(\rho e)$,
a difference of a heat-flux-like term that the entropy inequality does not
restrict.

The momentum channel $\Phi = \nabla a_m - (a_s/T)\nabla u$ and the entropy
channel $\Phi = T\nabla(a_s/T)$ already satisfy $\Phi(\delta P_e) = 0$ and
give the stress $\nabla\cdot(\rho\nu\nabla u)$ and the heat flux
$\nabla\cdot(\epsilon\rho c_v\nabla T)$, with the matching viscous work and
heat in the energy equation.

(thm-finite)=
**Theorem 1 (finite viscosity).** Let $x$ be a classical solution of the
regularized LP system with $\rho, T > 0$, and $(\rho, m, E)$ the
corresponding conservative variables.

1. $\rho$ and $E$ satisfy conservation laws:
   $\rho_t + \nabla\cdot(\rho u + Y) = 0$ and
   $E_t + \nabla\cdot\big((E + p)u + \mathcal F_E\big) = 0$, with $\mathcal F_E$
   the sum of the channels' energy fluxes (each vanishing with its weight).
2. With the momentum-invariant mass channel, $m$ satisfies
   $m_t + \nabla\cdot(m\otimes u + pI + u\otimes Y - \rho\nu\nabla u) = 0$,
   and $(\rho, m, E)$ is a classical solution of a viscous regularization of
   the Euler equations in conservation form. Conversely, a classical
   solution of that system with $\rho, T > 0$ defines $s$ and solves the LP
   system. With the current mass channel the momentum equation has the
   extra source $-(Y\cdot\nabla)u$.
3. In both cases $s_t + \nabla\cdot(su + \mathcal F_s) = \Pi \ge 0$, with
   $\Pi = \sum_k W_k|\Phi_k(\nabla S)|^2$ (pointwise, after a divergence is
   moved into $\mathcal F_s$).

*Proof.* Items 1 and 3 follow from the lemma and the Onsager form. Item 2
is the computation above; the converse holds because the change of
variables $(\rho, m, s)\leftrightarrow(\rho, m, E)$ is a smooth bijection
where $T > 0$ ($\partial E/\partial s = T$). $\square$

So the user's premise holds with one correction: shock layers of finite
width are smooth solutions of both formulations, but only if the mass
channel conserves momentum are the two formulations the same viscous
system.

## Vanishing viscosity

Take a family of regularizations indexed by $\varepsilon \to 0$ with
weights $0 \le W_k^\varepsilon \le C\varepsilon$ (the coefficients
$\nu, \kappa, \epsilon$ proportional to a length scale $\varepsilon$ times a
wave speed), and classical solutions $x^\varepsilon$ on $[0, \mathcal T]$ with
periodic or compactly supported data.

(thm-vanishing)=
**Theorem 2 (vanishing viscosity).** Assume

- (A1) uniform bounds: $0 < \rho_* \le \rho^\varepsilon \le \rho^*$,
  $0 < T_* \le T^\varepsilon \le T^*$, $|u^\varepsilon| \le u^*$;
- (A2) compactness: $x^\varepsilon \to x$ almost everywhere (along a
  subsequence);
- (A3) the momentum-invariant mass channel.

Then $(\rho, m, E)$ is a weak solution of the Euler equations in
conservation form, and it satisfies the entropy inequality
$s_t + \nabla\cdot(su) \ge 0$ in the sense of distributions. In particular
its shocks satisfy the Rankine–Hugoniot conditions of mass, momentum and
energy and produce entropy.

*Proof.* Integrate Theorem 1's conservation laws against a test function
$\varphi$. The inviscid fluxes are continuous functions of $x^\varepsilon$,
bounded by (A1), so they converge in $L^1_{\rm loc}$ by (A2) and dominated
convergence. Every viscous flux is a linear combination of the channel
fluxes $Y_k = W_k\Phi_k(\nabla S)$ with bounded coefficients (by A1), and

$$
\int_0^{\mathcal T}\!\!\int |Y_k|^2 \le \sup W_k\int_0^{\mathcal T}\!\!\int W_k|\Phi_k(\nabla S)|^2
\le C\varepsilon\int_0^{\mathcal T}\!\!\int \Pi^\varepsilon
= C\varepsilon\,\big(S(\mathcal T) - S(0)\big) \le C'\varepsilon ,
$$

since total entropy is bounded under (A1). So the viscous fluxes vanish in
$L^2$ and their terms $\int Y_k\cdot\nabla\varphi$ go to zero. For the
entropy, $\int\Pi^\varepsilon\varphi \ge 0$ for $\varphi \ge 0$, and the
entropy flux $\mathcal F_s$ is again a combination of the $Y_k$. $\square$

**Without (A3).** The current channel leaves the source
$-(Y^\varepsilon\cdot\nabla)u^\varepsilon$, which the estimate above does not
control: $\|Y\|_{L^2} = O(\varepsilon^{1/2})$ but
$\|\nabla u\|_{L^2} = O(\varepsilon^{-1/2})$ in a shock layer. On a viscous
shock profile of width $\delta$ the source integrates to

$$
\sigma = \int\kappa\,\rho_x u_x\,dx \sim \frac{\kappa[\rho][u]}{\delta},
$$

so a limit, if it exists, satisfies
$m_t + \nabla\cdot(m\otimes u + pI) = \sum_{\rm shocks}\sigma\,\delta_\Sigma$:
the momentum Rankine–Hugoniot condition is perturbed by an amount that
depends on the profile, the Hou–LeFloch mechanism. For a strong shock
$\delta \sim \kappa/c$ and $\sigma \sim c[\rho][u] = O(1)$. For a weak shock
of strength $\varepsilon_s$, $\delta \sim \nu/\varepsilon_s$, so
$\sigma = O(\varepsilon_s^3)$, the same order as the entropy jump across the
shock; the shock speed is then off by $O(\varepsilon_s^2)$ and the states by
$O(\varepsilon_s^3)$.

**What Theorem 2 does not give.** (A1) and (A2) are assumptions, as they are
for every vanishing-viscosity theorem for the multidimensional Euler
equations. Guermond and Popov prove positivity and a minimum entropy
principle for their regularization; that proof is for their exact fluxes,
and the LP channels (the heat flux $T_g$, the weight cap) would need their
own. Compactness is known only in special cases, such as 1D isentropic flow
(compensated compactness) and small-BV data with the identity viscosity
(Bianchini–Bressan); neither covers this regularization. Theorem 2 is the
statement that *if* the viscous solutions converge, they converge to the
right thing.

## The discrete scheme

On a Cartesian mesh with `twisted-on-primal` the densities and momentum are
cell values and every flux lives on a face, so the algebra is face by face;
it is written in 1D, with cells $i$, faces $f = i+\tfrac12$, the jump
$[q]_f = q_{i+1} - q_i$ and the mean $\bar q_f = \tfrac12(q_i + q_{i+1})$.
The frozen transport of a density $a$ is $(T_a w)_i = F_{i+1/2} - F_{i-1/2}$
with $F_f = \hat a_f\,\bar w_f$, where $\hat a_f$ is the reconstructed face
value (centered: $\bar a_f$; upwind: the upwind cell). Its pairing adjoint
is $(T_a^\dagger B)_i = -\tfrac12\sum_{f\ni i}\hat a_f[B]_f$, the discrete
$-a\nabla B$. The momentum block is $A = K_m - K_m^\dagger$ with
$(K_m w)_i = \Delta(\hat m\bar w)_i$ (`adjoint-fiber`).

### What is exactly conservative

**Mass and entropy.** $\rho_t$ and $s_t$ from the bracket are flux
differences, and the metric bracket's mass and entropy updates are face
fluxes too, so $\rho$ is conserved cell by cell and $s$ is transported in
conservation form plus the production below.

**Energy (telescoping lemma).** The energy is a sum of cell energies,
$H = \sum_i h(x_i)$, so $\tfrac{d}{dt}h(x_i) = g_i\cdot\dot x_i$ with
$g = \nabla H$. For a skew operator with a finite stencil,

$$
g_i\cdot(Jg)_i = \sum_j F_{ij},\qquad F_{ij} = g_i\cdot J_{ij}\,g_j = -F_{ji},
$$

($J_{ii}$ is skew, so $F_{ii} = 0$). Pairwise antisymmetric terms telescope
into face fluxes: in 1D, $\mathcal E_{i+1/2} = -\sum_{j\le i<k}F_{jk}$ gives
$g_i\cdot(Jg)_i = \mathcal E_{i-1/2} - \mathcal E_{i+1/2}$. With the blocks
above, the nonzero couplings are between neighbours, and

$$
\mathcal E_f = \tfrac12\hat\rho_f(B_{\rho,i}u_{i+1} + u_iB_{\rho,i+1})
 + \tfrac12\hat s_f(T_iu_{i+1} + u_iT_{i+1}) + \hat m_f\,u_iu_{i+1},
$$

which for a constant state is $u(\rho B_\rho + sT + \rho u^2) = (E + p)u$:
the energy flux is consistent. For the metric bracket, each face $f$ adds
$\Phi_f(a)$ terms in its two cells only, and
$\sum_{i\in f}g_i\cdot\partial\Phi_f/\partial a_i = \Phi_f(g) = 0$ by the
degeneracy, so the two cells' energy changes cancel: a face flux, which is
$O(W_f\,|[\cdot]_f|)$. Hence the semi-discrete energy is locally
conserved with a consistent flux.

**Entropy production.** Each face contributes $c_{f,i}$ to the entropy rate
of its two cells with $c_{f,i} + c_{f,i+1} = W_f\Phi_f(\nabla S)^2 = P_f \ge 0$.
Splitting $c_{f,i} = \tfrac12P_f + G_f$ and $c_{f,i+1} = \tfrac12P_f - G_f$
writes the entropy equation as a flux difference (the transport flux
$\hat s\bar u$ plus $G$) plus the nonnegative production
$\tfrac12\sum_{f\ni i}P_f$.

### What is not: the momentum defect

Collect the momentum update. With $[|u|^2/2] = \bar u[u]$,
$[B_\rho] = [\mu] - \bar u[u]$, and the face terms of $-Au + \sum_a T_a^\dagger B_a$
combine to

$$
\dot m_i = -\Delta(\hat m\bar u)_i - \tfrac12\sum_{f\ni i}\big(\hat\rho_f[\mu]_f + \hat s_f[T]_f + (\hat m_f - \hat\rho_f\bar u_f)[u]_f\big).
$$

Since $\tfrac12([p]_{i-1/2} + [p]_{i+1/2}) = \bar p_{i+1/2} - \bar p_{i-1/2}$,

$$
\dot m_i = -\Delta(\hat m\bar u + \bar p)_i - \tfrac12\sum_{f\ni i}D_f,
\qquad
D_f = \hat\rho_f[\mu]_f + \hat s_f[T]_f - [p]_f + (\hat m_f - \hat\rho_f\bar u_f)[u]_f .
$$

The first term is a consistent conservative flux; $D_f$ is the defect of a
discrete Gibbs–Duhem relation. With the exact product rule
$[ab] = \bar a[b] + \bar b[a]$,

$$
D_f = (\hat\rho_f - \bar\rho_f)[\mu]_f + (\hat s_f - \bar s_f)[T]_f
 + \big([U]_f - \bar\mu_f[\rho]_f - \bar T_f[s]_f\big) + (\hat m_f - \hat\rho_f\bar u_f)[u]_f .
$$

- Centered transport: the first two terms vanish, the third is the
  trapezoidal-rule error of $U$ along the segment from $x_i$ to $x_{i+1}$,
  and $\bar m - \bar\rho\bar u = \tfrac14[\rho][u]$, so
  $D_f = O(|[x]_f|^3)$.
- Upwind (and WENO near discontinuities): $\hat a - \bar a = \pm\tfrac12[a]$,
  so $D_f = O(|[x]_f|^2)$.

The discrete mass channel adds its own defect: it updates the momentum by
$u_i\,(dY)_i$, cell velocity times flux divergence, which leaves
$\sum_f [u]_f Y_f$; the momentum-invariant force
$\Phi_f = [a_\rho]_f + \bar u_f\cdot[a_m]_f - \tfrac{\overline{a_s}}{\overline T}[\mu]_f$
is still degenerate ($[B_\rho] + \bar u\cdot[u] = [\mu]$ exactly) and makes
it a face flux $\bar u_fY_f$.

(thm-lw)=
**Theorem 3 (Lax–Wendroff for the LP scheme).** Let $x_h$ be the discrete
solutions on meshes of width $h \to 0$ at a fixed CFL number $\lambda$,
advanced by the energy-conserving collocation integrator (or any
integrator, for the mass, momentum and entropy statements), with weights
$W_f \le C h$. Assume

- (B1) uniform bounds as in (A1);
- (B2) $x_h \to x$ in $L^1_{\rm loc}$ (equivalently, by (B1), a.e.);
- (B3) the defect vanishes: $\int_0^{\mathcal T}\sum_f |D_f| + |[u]_fY_f|\,dt \to 0$.

Then $(\rho, m, E)$ is a weak solution of the conservative Euler equations
and $s_t + \nabla\cdot(su) \ge 0$. Without (B3), the limit satisfies the
mass and energy equations and the entropy inequality, and the momentum
equation with the source $-\lim\tfrac12\sum_f D_f\,\delta_f$, a measure
concentrated on shocks.

*Proof.* This is the classical argument (Lax and Wendroff; LeVeque, ch. 12)
applied to each conservative equation. Multiply the cell update by
$h\varphi_i^n$, sum by parts in space and time. Each conservative face flux
is a Lipschitz function of a bounded stencil of states, consistent with the
Euler flux, so by (B2) its sum converges to $\int\!\!\int \mathcal F(x)\cdot\nabla\varphi$;
(B2) also gives $\sum_f h|[x]_f| \to 0$ locally in $L^1$ in time
(continuity of translations in $L^1$ for a compact family), which disposes
of the differences between neighbouring states inside the fluxes. The
viscous face fluxes are $O(W_f|[x]_f|/h) = O(|[x]_f|)$ and vanish by the
same estimate. For the energy, the collocation integrator keeps the local
balance: $h(x_i^{n+1}) - h(x_i^n) = \int_0^1 g_i(\tau)\cdot\dot x_i(\tau)\,d\tau$
along the stage polynomial, and because $J$ is frozen over the step and the
projection onto the stage polynomials acts cell by cell, this is
$\Delta t$ times a sum of pairwise antisymmetric terms evaluated at the
projected gradient, which telescopes as in the lemma. The projected gradient
differs from $\nabla H(x^n)$ by $O(|x^{n+1} - x^n|)$, which tends to zero in
$L^1$ by (B2), so the telescoped flux is consistent. Entropy: the
production term is nonnegative and the fluxes converge as above. The
momentum defect is the only term outside conservation form. $\square$

**When does (B3) hold?** On a shock spread over $N$ cells with jump $[x]$,
$\sum_f|D_f| \sim N(|[x]|/N)^3 = |[x]|^3/N^2$ (centered) or $|[x]|^2/N$
(upwind), per unit time per shock, and the mass channel's
$\sum_f|[u]_fY_f| \sim (\kappa/h)|[u][\rho]|/N$. The defect vanishes if
$N \to \infty$, that is, if the viscosity spreads shocks over more and more
cells: $\nu \sim h^\alpha$ with $\alpha < 1$, at the price of a lower
convergence rate. With the $h\times$wavespeed coefficient $N$ stays bounded
and (B3) fails for strong shocks. The entropy-viscosity coefficient gives
even thinner shocks. Contacts are smeared over a growing number of cells
by numerical diffusion and do not obstruct (B3); rarefactions are smooth,
where $D_f = O(h^3)$.

(prop-gd)=
**Proposition 4 (discrete Gibbs–Duhem means).** Choose the face values of
the transport as $\hat m_f = \hat\rho_f\bar u_f$ and $(\hat\rho_f, \hat s_f)$
with

$$
\hat\rho_f[\mu]_f + \hat s_f[T]_f = [p]_f ,
$$

for example the line integrals $\hat\rho_f = \int_0^1\rho\,d\tau$,
$\hat s_f = \int_0^1 s\,d\tau$ along the straight path from $(\mu_i, T_i)$
to $(\mu_{i+1}, T_{i+1})$ (the average-vector-field discrete gradient of
$p(\mu, T)$, whose partial derivatives are $\rho$ and $s$), or the Itoh–Abe
quotients. Then $D_f = 0$: with the momentum-invariant mass channel the
semi-discrete LP scheme is locally conservative in $\rho$, $m$, $E$ and $s$
up to the nonnegative entropy production, it stays skew (the same face
values appear in $T_a$ and $T_a^\dagger$), and Theorem 3 holds without (B3).

*Proof.* Substitute into $D_f$. $\square$

These means are centered and symmetric, so all upwinding moves into the
metric bracket, which is how Guermond–Popov-type schemes work anyway.
They play the role that Tadmor's entropy-conservative fluxes play for
energy-based schemes, with the roles of energy and entropy exchanged.
Reconstructions such as WENO would need the same identity at each face,
which is open.

**Explicit Runge–Kutta methods.** $\rho$, $m$ and $s$ are state variables,
so any Runge–Kutta method keeps their flux form. $E$ is not: forward Euler
changes the cell energy by $\Delta t\,g_i\cdot f_i + \tfrac12\delta_i^T\nabla^2h\,\delta_i$,
and the second term is not a flux difference. For an order-$p$ method the
cell defect at a shock is $O((\lambda c/N)^{p+1}|[x]|^2)$ per step, which
summed over a shock and over the $\mathcal T/\Delta t$ steps gives a source of
size $O(\mathcal T c\,(\lambda c/N)^p|[x]|^2)$, independent of $h$. The
energy equation of the limit then holds only up to this measure on shocks.
Relaxation Runge–Kutta methods restore the global energy but not its local
balance.

## Numerical check

A periodic shock tube makes the momentum defect directly measurable: total
momentum $P = \sum_i m_i$ is conserved by the Euler equations and by every
conservative scheme, so its drift is $-\tfrac12\int\sum_f D_f\,dt$ plus the
mass channel's term. The test has $\rho, u, p = 1, 0.75, 1$ on
$[0, \tfrac12)$ and $0.125, 0, 0.1$ on $[\tfrac12, 1)$, periodic, so that
a shock runs right from $x = \tfrac12$ and a rarefaction from $x = 0$
(the nonzero velocity breaks the mirror symmetry that would cancel the
drift). $P(0) = 0.375$. SSPRK3 at CFL 0.3 to $t = 0.15$, $\gamma = 1.4$,
the `wavespeed` coefficient unless noted. "Fixed mass channel" is an
experimental build with the momentum-invariant force; it is not in the
code.

| Transport, mass channel | 200 | 400 | 800 | 1600 | 3200 |
|---|---|---|---|---|---|
| centered, current | $-1.08\times10^{-2}$ | $-8.39\times10^{-3}$ | $-6.94\times10^{-3}$ | $-6.10\times10^{-3}$ | $-5.62\times10^{-3}$ |
| centered, off (`mass: 0`) | $-5.08\times10^{-4}$ | $1.18\times10^{-4}$ | $4.29\times10^{-4}$ | $5.83\times10^{-4}$ | $6.60\times10^{-4}$ |
| centered, fixed | $2.78\times10^{-4}$ | $4.52\times10^{-4}$ | $5.39\times10^{-4}$ | $5.82\times10^{-4}$ | $6.03\times10^{-4}$ |
| upwind, current | $4.62\times10^{-3}$ | $3.84\times10^{-3}$ | $3.34\times10^{-3}$ | $2.97\times10^{-3}$ | $2.73\times10^{-3}$ |
| upwind, fixed | $1.49\times10^{-2}$ | $1.15\times10^{-2}$ | $9.53\times10^{-3}$ | $8.32\times10^{-3}$ | $7.58\times10^{-3}$ |
| centered, current, `entropy-viscosity` | $-3.96\times10^{-3}$ | $-3.29\times10^{-3}$ | $-2.94\times10^{-3}$ | $-2.78\times10^{-3}$ | $-2.71\times10^{-3}$ |

*Momentum drift $P(0.15) - P(0)$ against the number of cells. Mass is
conserved to $10^{-13}$ in every run.*

Every row converges to a nonzero limit; for the first and third rows the
successive differences shrink by a factor of about 0.58 and 0.5,
extrapolating to about $-5.0\times10^{-3}$ (1.3% of $P$) and
$6.3\times10^{-4}$ (0.17%). The rows match the analysis:

- The current mass channel is the dominant defect with centered transport;
  switching it off or fixing it leaves the same small drift, the centered
  transport defect $D_f = O(|[x]_f|^3)$.
- The upwind transport defect, $O(|[x]_f|^2)$, is about ten times larger
  and of the opposite sign to the mass channel's, so the two partly cancel
  in the "upwind, current" row.
- The energy-conserving integrator (Gauss $s = 1$, 4 quadrature points)
  with the fixed channel conserves energy to $10^{-9}$ and gives the same
  momentum drift ($3.0$, $4.8$, $5.7\times10^{-4}$ at 200, 400, 800 cells):
  the defect is spatial.
- With SSPRK3 the energy drift is small with `wavespeed` ($|\Delta E| \le 2\times10^{-5}$
  at 3200 cells) but grows under refinement with `entropy-viscosity`
  ($-1.9$, $-2.8$, $-3.5$, $-4.1$, $-4.5\times10^{-4}$), whose shocks are
  thinner: the Runge–Kutta energy defect grows as $N$ shrinks.

Each run uses this configuration, with the cell count, `reconstruction`,
`mass` and `coefficient.type` varied:

```yaml
mesh: {dim: 1, cells: [800], lengths: [1.0], origin: [0.0], periodic: true,
       grid_mapping: twisted-on-primal}
model:
  poisson_brackets: [{type: lie-poisson, transport: {reconstruction: centered}}]
  metric_brackets: [{type: viscous-regularization, coefficient: {type: wavespeed}, mass: 1.0}]
  hamiltonian: {type: compressible-euler, gamma: 1.4}
  entropy: {type: total-entropy}
initial-conditions:
  name: riemann
  params: {x0: 0.5, left: {rho: 1.0, u: 0.75, p: 1.0}, right: {rho: 0.125, u: 0.0, p: 0.1}}
timestepping: {method: ssprk3, cfl: 0.3, final_time: 0.15}
```

The drift is `momentum_x` at the last row of `statistics.csv` minus the
first. A 3200-cell run takes about two minutes on one core.

## Conclusions

- **Continuum.** The entropy-based LP model is a valid basis for shock
  computations: with a momentum-invariant mass channel, its viscous shock
  layers are smooth solutions of a conservative viscous Euler system, and
  its vanishing-viscosity limits (when they exist) are entropy weak
  solutions with the correct Rankine–Hugoniot conditions. The current mass
  channel breaks momentum conservation and should be replaced by
  $\Phi = [a_\rho] + \bar u\cdot[a_m] - \tfrac{\overline{a_s}}{\overline T}[\mu]$.
- **Discrete.** The LP scheme is exactly conservative in mass and entropy
  (with nonnegative production) and, with the energy-conserving integrator,
  in energy. Momentum carries a Gibbs–Duhem defect, cubic in the face jumps
  for centered transport, which does not vanish at fixed shock width: the
  current scheme converges to shocks whose momentum balance is off by a
  small, measurable amount. Discrete Gibbs–Duhem face means would make it
  vanish exactly and give a full Lax–Wendroff theorem.
- **Open.** Compactness and positivity are assumed, as in every
  Lax–Wendroff and vanishing-viscosity theorem for the Euler equations.
  The Gibbs–Duhem means are proposed, not implemented, and their stability
  without upwinding rests on the metric bracket alone. Open boundaries
  carry an upwind boundary term outside the bracket and are not covered.

## References

- P. D. Lax and B. Wendroff, Systems of conservation laws, *Comm. Pure
  Appl. Math.* 13 (1960) 217–237.
- R. J. LeVeque, *Finite Volume Methods for Hyperbolic Problems*,
  Cambridge University Press (2002), ch. 12.
- T. Y. Hou and P. G. LeFloch, Why nonconservative schemes converge to
  wrong solutions: error analysis, *Math. Comp.* 62 (1994) 497–530.
- M. J. Castro, P. G. LeFloch, M. L. Muñoz-Ruiz and C. Parés, Why many
  theories of shock waves are necessary: convergence error in formally
  path-consistent schemes, *J. Comput. Phys.* 227 (2008) 8107–8129.
- J.-L. Guermond and B. Popov, Viscous regularization of the Euler
  equations and entropy principles, *SIAM J. Appl. Math.* 74 (2014)
  284–305.
- R. Herbin, W. Kheriji and J.-C. Latché, On some implicit and
  semi-implicit staggered schemes for the shallow water and Euler
  equations, *ESAIM: M2AN* 48 (2014) 1807–1857 (consistency of schemes in
  internal energy through a local kinetic energy balance).
- E. Tadmor, Entropy stability theory for difference approximations of
  nonlinear conservation laws, *Acta Numer.* 12 (2003) 451–512.
- T. C. Fisher, M. H. Carpenter, J. Nordström, N. K. Yamaleev and
  C. Swanson, Discretely conservative finite-difference formulations for
  nonlinear conservation laws in split form, *J. Comput. Phys.* 234 (2013)
  353–375 (telescoping fluxes from pairwise antisymmetric forms).
- S. Bianchini and A. Bressan, Vanishing viscosity solutions of nonlinear
  hyperbolic systems, *Ann. of Math.* 161 (2005) 223–342.
- H. Ranocha, M. Sayyari, L. Dalcin, M. Parsani and D. I. Ketcheson,
  Relaxation Runge–Kutta methods, *SIAM J. Sci. Comput.* 42 (2020)
  A612–A638.
