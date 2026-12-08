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
which is still skew. The nonlinear Born–Infeld Hamiltonian uses the same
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

The moist model adds the water densities $Q_v$, $Q_c$, $Q_r$ (vapour, cloud,
rain), advected like $S$ and absent from the Hamiltonian. The
`three-way-physics` forcing exchanges water between them and heats $S$; it
lies outside the bracket, so the model is no longer Hamiltonian, but total
water $\int Q_v + Q_c + Q_r$ is conserved cell by cell.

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

Guermond and Popov regularize the Euler equations with a mass diffusion
$\kappa\nabla\rho$, a viscous stress $\rho\nu\nabla^s u$ (with the momentum
carried by the mass flux) and a heat flux, and show that the result satisfies
a minimum entropy principle and an entropy inequality. GEMINA-DEC writes the
regularization as a metric bracket in Onsager form with three channels. For
a test gradient $(a_\rho, a_m, a_s)$:

| Channel | Force $\Phi$ | Weight $W$ | Flux it drives |
|---|---|---|---|
| mass | $\nabla\big(a_\rho + u\cdot a_m - \tfrac{|u|^2}{2T} a_s\big) - \tfrac{a_s}{T}\nabla\mu$ | $\kappa\,\theta$ | mass flux $-\kappa\nabla\rho$, carrying momentum $u$ |
| momentum | $\nabla a_m - \tfrac{a_s}{T}\nabla u$ (or symmetric parts) | $\rho\nu T$ | stress $\rho\nu\nabla u$ |
| entropy | $T\,\nabla(a_s/T)$ | $\epsilon\,\rho c_v$ | heat flux $-\epsilon\rho c_v\nabla T$ |

At the energy gradient $(u, B_\rho, T)$ every force vanishes:
$a_\rho + u\cdot a_m - |u|^2 a_s/(2T) = B_\rho + |u|^2 - |u|^2/2 = \mu$, so the
mass force is $\nabla\mu - \nabla\mu = 0$; the momentum force is
$\nabla u - \nabla u = 0$; and the entropy force is $T\nabla(T/T) = 0$. The
bracket is therefore degenerate, energy is conserved, and the entropy
production is

$$
(S, S) = \int \kappa\theta\,\Big|\nabla\frac{|u|^2}{2T} + \frac{\nabla\mu}{T}\Big|^2
       + \frac{\rho\nu}{T}|\nabla u|^2 + \frac{\epsilon\rho c_v}{T^2}|\nabla T|^2 \ \ge 0 .
$$

The mass weight $\theta$ is chosen so that the mass flux is $-\kappa\nabla\rho$
(Guermond and Popov's form) wherever that has the right sign; with
$\theta = \rho T/c^2$ this holds for isentropic variations, since
$\nabla\mu = (c^2/\rho)\nabla\rho$ at fixed specific entropy. The viscosity
$\nu$ (and $\kappa$, $\epsilon$ in proportion) is either the first-order
$c_{\max} h(|u| + c)$ or an entropy-viscosity coefficient that is small where
the solution is smooth.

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
