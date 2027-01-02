# Continuous models

Each model is a choice of variables, a bracket and a Hamiltonian (and, for
dissipative models, a metric bracket and an entropy). This page gives the
continuous equations; [Discrete brackets](discrete-brackets.md) gives their
DEC forms.

## Maxwell's equations (Born–Infeld bracket)

The variables are the electric displacement $D$ (a twisted 2-form) and the
magnetic induction $B$ (a straight 2-form). The bracket of Born and Infeld,

$$
\{F, G\} = \int \frac{\delta F}{\delta D}\wedge d\,\frac{\delta G}{\delta B}
         - \frac{\delta G}{\delta D}\wedge d\,\frac{\delta F}{\delta B},
$$

is skew, and with the energy of a linear medium

$$
H = \frac12\int D\wedge\star_{1/\varepsilon} D + B\wedge\star_{1/\mu} B,\qquad
E = \frac{\delta H}{\delta D} = \star_{1/\varepsilon} D,\qquad
\mathsf H = \frac{\delta H}{\delta B} = \star_{1/\mu} B,
$$

it gives the source-free Maxwell equations $D_t = d\mathsf H$,
$B_t = -dE$. Since $dd = 0$, $dB$ and $dD$ (the free charge) are Casimirs.
A perfectly conducting wall sets the tangential $E$ to zero; the bracket
becomes $PJP$ with $P$ the projection onto fields with zero tangential $E$,
which is still skew. Through [open faces](discrete-brackets.md#open-faces-of-maxwells-equations) waves leave and
enter. The nonlinear Born–Infeld Hamiltonian uses the same
bracket (see TODO.md).

## Dissipative electrodynamics

Adding the entropy density $s$ (a twisted 3-form) with $S = \int s$ and an
internal energy, $H[D, B, s] = H_{EM}[D, B] + \int u(s)$, the temperature is
$T = \delta H/\delta s$ and $s$ is a Casimir of the Born–Infeld bracket.
The irreversible part follows Öttinger's factorization of the metric bracket,

$$
(A, G) = \sum_k \int \Lambda_k\!\left(\tfrac{\delta A}{\delta x}, \tfrac{\delta H}{\delta x}\right)
\wedge \star\,\frac{\hat C_k}{T}\,
\Lambda_k\!\left(\tfrac{\delta G}{\delta x}, \tfrac{\delta H}{\delta x}\right),
$$

with forces antisymmetric in their two arguments:

| process | force $\Lambda_k(a, b)$ | at $a = \delta S/\delta x$, $b = \delta H/\delta x$ |
|---|---|---|
| heat conduction | $a_s\,db_s - b_s\,da_s$ | $dT$ |
| Ohmic conduction | $a_s\,b_D - b_s\,a_D$ | $\mathsf E$ |
| magnetization relaxation | $a_s\,db_D - b_s\,da_D$ | $d\mathsf E$ |
| polarization relaxation | $a_s\,db_B - b_s\,da_B$ | $d\mathsf H$ |

Antisymmetry makes every force vanish at $a = \delta H/\delta x$, so the
bracket is degenerate on $H$; the weight is symmetric and positive when the
coefficient matrix is, so $(S, S) \ge 0$. The thermodynamic forces at
$a = \delta S/\delta x$ are those of the electrodynamics notes,
$\Gamma = (dT, \mathsf E, d\mathsf E, d\mathsf H)$, and the weight
$\hat C/T$ gives $T\Pi = \Gamma\cdot\hat C\,\Gamma$. Heat and Ohmic
conduction are both 1-forms and may couple (the thermoelectric $\hat C_{qj}$);
$d\mathsf E$ is a straight 2-form and $d\mathsf H$ a twisted one, so Curie's
principle leaves the matrix block diagonal. Integrating by parts gives the
equations of the [user guide](../user-guide/models.md#dissipative-electrodynamics),
with the local balances

$$
\partial_t h + d\big(\mathsf E\wedge\mathsf H + \mathsf E\wedge\mathsf H^* + \mathsf E^*\wedge\mathsf H
 - T\,\hat C_{qq}\star dT - T\,\hat C_{qj}\star\mathsf E\big) = 0,\qquad
\partial_t s + d\mathcal S = \Pi \ge 0 .
$$

Öttinger's own coefficients are $\hat C_{qq} = C_{qq}/T^3$,
$\hat C_{qj} = -C_{qj}/T^2$, $\hat C_{jj} = C_{jj}/T$ and
$\hat C_{EE,HH} = C_{EE,HH}/T$.

## Thermal shallow water

The variables are the depth $h$, the entropy density $S = hs$ (with $s$ the
buoyancy) and the momentum density $m = hu$. All three are densities ($m$
covector-valued). The Lie–Poisson bracket of
[Geometric mechanics](geometric-mechanics.md) with

$$
H = \int \frac{|m|^2}{2h} + \frac{hS}{2} + S\,b,\qquad
u = \frac mh,\quad B_h = -\frac{|u|^2}{2} + \frac S2,\quad B_S = \frac h2 + b,
$$

gives

$$
h_t + \nabla\cdot(hu) = 0,\qquad S_t + \nabla\cdot(Su) = 0,\qquad
m_t + \nabla\cdot(m\otimes u) + \tfrac12\nabla(hS) + S\nabla b + f\times m = 0 ,
$$

the thermal shallow water equations (pressure $hS/2$, topography $b$).
Mass $\int h$ and $\int S$ are Casimirs, as is $\int h\,F(s, q)$ for any $F$
of the buoyancy and potential vorticity $q = (\nabla\times u + f)/h$ in the
continuum.

The same system in curl form takes the velocity 1-form $v$ instead of $m$.
The energy is $H = \int \tfrac12 h|v|^2 + \tfrac12 hS + S\,b$ with

$$
F = \frac{\delta H}{\delta v} = hu,\qquad
B_h = \frac{|u|^2}{2} + \frac S2,\qquad B_S = \frac h2 + b,
$$

and the bracket gives

$$
h_t + \nabla\cdot F = 0,\qquad S_t + \nabla\cdot(sF) = 0,\qquad
v_t + q\,\hat z\times F + \nabla B_h + s\,\nabla B_S = 0 .
$$

For smooth solutions the two forms are equivalent.

The moist model adds the water densities $Q_v$, $Q_c$, $Q_r$ (vapour, cloud,
rain), advected like $S$, and the latent energy to the Hamiltonian,

$$
H = \int \dots - L\,Q_v,\qquad \frac{\delta H}{\delta S} = \pi = \frac h2 + b,\qquad
\frac{\delta H}{\delta Q_v} = -L,\quad \frac{\delta H}{\delta Q_c} = \frac{\delta H}{\delta Q_r} = 0 .
$$

Every function of the specific quantities is a Casimir,
$\mathcal S = \int h\,\eta(s, q_v)$ among them, and phase changes are a metric
bracket for it. With $\beta[A] = \pi^{-1}\,\delta A/\delta S$ the change of $A$
in a reaction that evaporates condensed water at constant energy is

$$
N[A] = \frac{\delta A}{\delta Q_v} - \frac{\delta A}{\delta Q_c} + L\,\beta[A],\qquad
(A, G) = \int \Lambda\,N[A]\,N[G],\quad \Lambda \ge 0 .
$$

$N[H] = -L + L = 0$, so energy is conserved; $N[\mathcal S]$ is the affinity of
the reaction, so $\dot{\mathcal S} = \int\Lambda N[\mathcal S]^2 \ge 0$; and with
$G = \mathcal S$ the equations are

$$
(Q_v)_t = J,\qquad (Q_c)_t = -J,\qquad S_t = \frac L\pi J,\qquad J = \Lambda\,N[\mathcal S] .
$$

The reaction stops where $N[\mathcal S] = 0$, so the entropy determines the
saturation curve. For

$$
\eta = \frac g\alpha(1 - y) - \frac{L}{q_0H_0}q_v^2,\qquad y = e^{\alpha(1 - s/g)},
$$

$N[\mathcal S] = \frac{2L}{q_0H_0}(q_{sat} - q_v)$ with
$q_{sat} = q_0H_0\,y/(2\pi)$, and $\Lambda = h\,q_0H_0/(2L\tau)$ is the linear
relaxation $J = h(q_{sat} - q_v)/\tau$. The evaporation of rain is a second
reaction of the same form. The conversion of cloud into rain changes neither
$H$ nor $\mathcal S$ and is a forcing.

A second entropy, $\eta = g\ln(s/g) - Rq_v(\ln(q_v/q_*) - 1)$, has $\mathcal S_S = g/s$, so $T = \pi s/g$, and
$\mathcal S_{Q_v} = -R\ln(q_v/q_*)$. The affinity $L/T - R\ln(q_v/q_*)$ vanishes at $q_{sat} = q_*e^{L/(RT)}$, and
$\Lambda = h\,(q_{sat} - q_v)/(\tau N[\mathcal S])$, which is positive on both sides of saturation, gives the same
linear relaxation.

**Cross effects.** Any positive semidefinite matrix may couple the forces of one point,
$(A, G) = \int \sum_{ab} \mathcal L_{ab}\,X_a[A]\,X_b[G]$. By Curie's principle an isotropic fluid couples scalars with scalars and
vectors with vectors. The scalars are the two reactions and the bulk strain $\nabla\cdot u[A] - \beta[A]\,\nabla\cdot u$, the
vectors the gradients of $\beta[A]$ and of $\delta A/\delta Q_a$. The two reactions have
$\mathcal L_{cr} = c\,\min(m_c, m_r)\,hk/\sqrt{\tau_c\tau_r}$ with $|c| \le 1$, $k$ the mobility and $m_r$ the share of its
rate that a reaction has with the water there is. As $\min(m_c, m_r) \le \sqrt{m_cm_r}$ the matrix is positive semidefinite, and its entries end linearly with
the waters. Where the strain drives the two with different times, $\mathcal L_{cr}$ has the further factor $\min(1, d_r^+/|d_c|)$ of their distances to saturation, at most 1, with which it ends
where rain would take vapour. In two dimensions vectors may also couple through the
rotation by 90 degrees, with an antisymmetric matrix, if the fluid has a sense of rotation; that part is still symmetric in $A$ and $G$.

## Compressible Euler

The variables are the mass density $\rho$, the entropy density $s$ and the
momentum density $m$. With the internal energy density $U(\rho, s)$,

$$
H = \int \frac{|m|^2}{2\rho} + U(\rho, s),\qquad
T = \frac{\partial U}{\partial s},\qquad
\mu = \frac{\partial U}{\partial \rho},\qquad
p = \rho\mu + sT - U,
$$

($T$ the temperature, $\mu$ the chemical potential and $p$ the pressure by
the Gibbs–Duhem relation). The functional derivatives are
$u = m/\rho$, $B_\rho = -|u|^2/2 + \mu$ and $B_s = T$, and the Lie–Poisson
bracket gives $\rho_t + \nabla\cdot(\rho u) = 0$, $s_t + \nabla\cdot(su) = 0$
and $m_t + \nabla\cdot(m\otimes u) + \nabla p = 0$: the diamond terms
$\rho\nabla B_\rho + s\nabla B_s$ equal $\nabla p - \rho\nabla|u|^2/2$. For
an ideal gas with ratio of specific heats $\gamma$ and gas constant $R$,

$$
p = \rho^\gamma e^{s/(\rho c_v)},\qquad U = \frac{p}{\gamma - 1},\qquad
c_v = \frac{R}{\gamma-1},\qquad T = \frac{p}{\rho R},\qquad
\mu = (c_p - \eta)\,T,
$$

with $c_p = \gamma c_v$ and the specific entropy $\eta = s/\rho$. Total
entropy $S = \int s$ is a Casimir of the Lie–Poisson bracket, so smooth flow
conserves it exactly; shocks need dissipation.

## Viscous regularization

Abgrall, Busto and Dumbser regularize the Euler equations in the variables
$q = (\rho, m, s)$ by diffusing every component with one coefficient
$\epsilon$ and adding the entropy source
$\Pi = \tfrac{\epsilon}{T}\sum_j(\partial_j q)^T A(\partial_j q) \ge 0$, with
$A$ the Hessian of the energy density $h(q)$:

$$
\partial_t q + \dots = \nabla\cdot(\epsilon\nabla q) + (0, 0, \Pi).
$$

The source makes the total energy obey
$\partial_t E + \dots = \nabla\cdot(\epsilon\nabla E)$, so in the conservative
variables $U = (\rho, m, E)$ the regularization is common diffusion, which is
Svärd's Eulerian model. With $w = \nabla_q h = (B_\rho, u, T)$ it is generated
by the metric bracket

$$
(F, G) = \int \epsilon T\sum_j (D_jF)^T A^{-1}(D_jG)\,dx,\qquad
D_jF = \partial_j F_q - \frac{F_s}{T}\partial_j w ,
$$

which is symmetric and positive semidefinite, and degenerate:
$D_jH = \partial_j w - \partial_j w = 0$. In the $U$ variables it reads
$(F, G) = \int\epsilon\sum_j(\partial_jF_U)^TK^{-1}(\partial_jG_U)$ with
$K = -\sigma_{UU}$ the negative Hessian of the entropy density as a function
of $U$, and $F_U = (F_\rho - B_\rho F_s/T,\ F_m - uF_s/T,\ F_s/T)$.

In the common flux notation the regularization splits into a mass flux
$j = \epsilon\nabla\rho$, the momentum it carries $u\otimes j$, an
internal-energy flux $\ell = \epsilon\nabla(\rho e)$, and the stress
$\tau = \epsilon\rho\nabla u$, which is the full velocity gradient. With equal
mass and thermal diffusivities this is Guermond and Popov's thermodynamic
flux, but their stress is the symmetric one. GEMINA uses the symmetric
stress $\tau = \epsilon\rho\nabla^s u$ by default (`stress: symmetric`), so
that the regularization is rotation invariant, and keeps the full
gradient as `stress: full`. The bracket splits accordingly into two Onsager
channels:

- mass and internal energy, with forces
  $X_\rho = \nabla\phi_\rho + u\cdot\nabla\phi_m + \tfrac{|u|^2}{2}\nabla\phi_E$
  and $X_E = \nabla\phi_E$ ($\phi = F_U$), which on $\nabla S$ are
  $(-\nabla(g/T), \nabla(1/T))$, $g = B_\rho + |u|^2/2$, and the mobility
  $\epsilon$ times the inverse entropy Hessian in $(\rho, \rho e)$;
- the stress, with force $\nabla^s F_m - \tfrac{F_s}{T}\nabla^s u$ and weight
  $\epsilon\rho T$, producing entropy $\epsilon\rho|\nabla^s u|^2/T$.

Svärd adds a Fourier heat flux $\nabla\cdot(\kappa\nabla T)$ to the energy
equation (with $\kappa = \mu c_p(1-\Pr)/\Pr$). Its channel is the force
$T\nabla(F_s/T)$ with weight $\kappa$, producing entropy
$\kappa|\nabla T|^2/T^2$ (`heat_flux`).

Every force vanishes at the momentum gradient $(0, e, 0)$ for a constant
vector $e$, so the bracket conserves total momentum (Noether's condition for
the dissipative part; see
[Shocks and weak solutions](weak-solutions.md#finite-viscosity)). The
coefficient $\epsilon$ is either the first-order $c_{\max} h(|u| + c)$ or an
entropy-viscosity coefficient that is small where the solution is smooth. The
discretization (secant face mobilities, the face gradient of the stress) is
described in the [user guide](../user-guide/models.md#viscous-regularization).

## Exact solutions

The verification uses these exact solutions:

- **Plane wave** (Maxwell, periodic box): $E = E_0\,\hat e\cos(k\cdot x - \omega t)$,
  $\omega = |k|/\sqrt{\varepsilon\mu}$, $\hat e\perp k$.
- **Cavity mode** (Maxwell, conducting box): products of sines and cosines
  with $E$ tangential zero on every wall.
- **Entropy wave** (Euler): $\rho = \rho_0(1 + A\sin(2\pi k\cdot(x - ut)/L))$,
  constant $u$ and $p$.
- **Isentropic vortex** (Euler, 2D): $\rho = \big(1 - \tfrac{(\gamma-1)\beta^2}{8\gamma\pi^2}e^{1-r^2}\big)^{1/(\gamma-1)}$,
  $p = \rho^\gamma$, $u = u_\infty + \tfrac{\beta}{2\pi}e^{(1-r^2)/2}(-y, x)$,
  translated with $u_\infty$.
- **Riemann problems** (Euler, 1D): the self-similar solution of two constant
  states, from Toro's exact solver (see [Reference solutions](../user-guide/reference-solutions.md)).
