# Time integration

The integrators act on the whole state vector, so they work for every model.
[Time integration](../user-guide/time-integration.md) in the user guide
lists their keys, orders and stability limits. This page explains what each
family preserves.

## Explicit Runge–Kutta methods

The SSPRK methods (Shu–Osher form) are convex combinations of forward Euler
steps. They keep any convex property of forward Euler, such as positivity or
a maximum principle, under a reduced step. The Kinnmark–Gray methods are
low-storage methods with maximal intervals on the imaginary axis, which suits
the oscillatory spectra of Poisson systems. They have linear order 2 or 3 and
nonlinear order 2; the near-optimal ones give up a little of the interval for
nonlinear order 3. Every Runge–Kutta method conserves linear invariants
(mass, $dB$, $dD$) exactly, because each stage is a linear combination of
tendencies. Quadratic invariants such as the energy change by the truncation
error.

The SSP families `ssprkS2` and `ssprkS3` are Ketcheson's optimal methods
(SIAM J. Sci. Comput. 30, 2008): $S - 1$ forward Euler steps of
$\Delta t/(S-1)$ averaged with the initial state (SSP coefficient $S - 1$),
and for $S = m^2$ a chain of Euler steps of $\Delta t/(S - m)$ with one
stage that blends in an earlier one (SSP coefficient $S - m$). Their
effective SSP coefficients $C/S$ approach 1 as $S$ grows.

## Diagonally implicit Runge–Kutta methods

A diagonally implicit method solves its stages one after the other, each a
system $Y - hF(t_i, Y) = R$ of the size of the state. Linear invariants are
kept to the solver tolerance, because the stage derivatives
$K_i = (Y_i - R_i)/h$ equal $F(t_i, Y_i)$ only up to the residual. The
implicit midpoint rule is symplectic and conserves every quadratic invariant
of the semi-discrete system; on a linear system the trapezoidal rule
(`crank-nicolson`) is the same map, $(I - \tfrac{h}{2}L)^{-1}(I + \tfrac{h}{2}L)$,
so both keep the $\ell^2$ norm of skew-symmetric transport. For a linear
system $x' = Lx$ whose $L$ is dissipative ($\langle Lx, x\rangle \le 0$),
von Neumann's theorem makes every A-stable method contractive,
$\lVert x^{n+1}\rVert \le \lVert x^n\rVert$, at every step size; upwind
transport is such a system. `sdirk2` is also L-stable, so it damps the
stiffest modes in one step, which the midpoint and trapezoidal rules do not.

The methods see the model through `LinearizableSystem`, whose
`linearization(t, x)` is a DecLib++ `MultiOperator` with both its action
and a matrix-free transpose. Its quality is `Exact` (the derivative),
`Piecewise` (the derivative of the active branch of a switch) or
`Approximate` (a Picard linearization, such as WENO weights frozen at $x$,
which still satisfies $J(x)\,x = f(x)$). Newton's method converges
quadratically for the first two; for the third the assembled operator only
preconditions a Jacobian-free Newton–Krylov solve. The tests check
$\langle Jv, w\rangle = \langle v, J^T w\rangle$ to round-off and the
Taylor remainder of the linearization against the tendency.

## Staggered methods for partitioned systems

Maxwell's system is partitioned: $D_t = f_0(B)$, $B_t = f_1(D)$.
**Störmer–Verlet** applies half a kick to one group, a drift to the
other, and a second half kick; it is the Yee scheme split into half steps
so that both groups are at the same time. The **Yee scheme** itself stores
one group half a step ahead. It is symplectic and
time-reversible, so the energy error stays bounded over long times. Every
update of $B$ is $-\Delta t\,dE$ and every update of $D$ is
$\Delta t\,d\mathsf H$, so $dB$ and $dD$ are conserved exactly.

The higher-order staggered methods keep this structure:

- **Symmetric compositions** (Yoshida, Suzuki, Kahan–Li) chain Störmer–Verlet
  steps with tuned step fractions. They raise the order to 4, 6 or 8 and stay
  symplectic.
- **Partitioned RK splittings** (Blanes–Moan) are symplectic with optimized
  error constants.
- **Fourth-order Yee and Störmer–Verlet** use the same corrected tendencies;
  Störmer–Verlet synchronizes $B$ with the operator
  $1 - \tfrac{\Delta t^2}{8}L$, inverted iteratively, so that it is fourth
  order at whole steps too.
- **Modified-equation leapfrog** of order 4 corrects leapfrog with the third
  time derivative from the equation. It works for linear systems only.
- A **time-only forcing** $x' = f(x) + r(t)$ (the external current) enters
  each update at the midpoint of the interval it covers. The fourth-order
  methods also take $r'$ and $r''$, because the third time derivative they
  take from the equation contains them.

All of them update each group by $\Delta t$ times a combination of
tendencies of the other group, so $dB$ and $dD$ stay at round-off. The
verification report measures each method's temporal order and invariants.

On a linear system the symplectic ones, and the modified-equation leapfrog,
conserve a quadratic *shadow energy* exactly. For Störmer–Verlet it is the
mixed-time-level energy
$\tfrac12\langle D^n, \star_{1/\epsilon} D^n\rangle + \tfrac12\langle B^{n+1/2}, \star_{1/\mu} B^{n-1/2}\rangle$.
[Shadow energies](shadow-energy.md) derives the form for each method.

## Energy-conserving collocation

For a Poisson system $x_t = J(x)\nabla H(x)$, the average vector field
method

$$
x^{n+1} = x^n + \Delta t\,J(\bar x)\int_0^1 \nabla H\big(x^n + \tau(x^{n+1} - x^n)\big)\,d\tau
$$

conserves $H$ exactly for any skew $J$ (with $J$ frozen at some
$\bar x$). Write $\bar g$ for the integral. Then

$$
H(x^{n+1}) - H(x^n) = \int_0^1\langle\nabla H(x^n + \tau\delta), \delta\rangle\,d\tau
 = \langle \bar g, \Delta t\,J\bar g\rangle = 0 .
$$

Cohen and Hairer's collocation family generalizes this to $s$ stages. It
has order $2s$ with Gauss nodes and conserves the energy by the same
argument applied to the stage polynomial. For a metriplectic system the
metric part $M(x; \bar g)\bar\sigma$, frozen at the averaged energy
gradient, annihilates $\bar g$, so the energy is still conserved exactly and
the entropy is produced. The integrals are computed with Gauss–Legendre
quadrature. For polynomial Hamiltonians, such as Maxwell's quadratic one,
they are exact. For the rational kinetic energy of the fluids they converge
quickly with the number of points. The stage equations are solved by
matrix-free Newton–Krylov to a set tolerance, which sets the energy error
in practice.

(bounded-energy-conserving-step)=
## A bound-preserving iteration for the energy-conserving step

Explicit steps in $(\rho, m, s)$ fail on strong shocks: the entropy rate of
the metric bracket is $s_t = (E_t - B\rho_t - u\cdot m_t)/T$, and a cold
cell that receives much more energy than it holds overshoots the entropy of
the conservative update without bound (see
[the unified scheme](unified-scheme.md)). The average vector field step
($s = 1$) does not have this defect, but Newton's method and the plain
fixed-point iteration for it do, because their first iterate is the
explicit step. `solver: sweeps` is an iteration for the same step that
stays in $(\rho, m, s)$, conserves mass and energy in every sweep, and
carries the convex limiter of the metric bracket inside the step.

### The step is a conservative update

The energy is a sum of cell energies, $H = \sum_c H_c(x_c)$. With
$\bar g = \int_0^1 \nabla H(x^n + \tau(x^{n+1} - x^n))\,d\tau$ the chain
rule holds cell by cell,

$$
H_c(x^{n+1}) - H_c(x^n) = \langle \bar g, x^{n+1} - x^n\rangle_c ,
$$

and for the Lie–Poisson bracket with Gibbs–Duhem face values the pairing of
the bracket's tendency with the gradient it was applied to is, in every
cell, a difference of face fluxes, for any frozen face values and any
gradient. So the converged step with $Y = (x^n + x^{n+1})/2$ is an implicit
conservative update of $U = (\rho, m, E)$,

$$
U^{n+1} = U^n - \frac{\Delta t}{|c|}\sum_{f\in\partial c} F_f(Y; \bar g),
\qquad s^{n+1} = s(U^{n+1}),
$$

with the mass and momentum fluxes of the bracket and its local energy flux.
The metric bracket adds its own fluxes of $(\rho, m, E)$ in the same form.

### Sweeps with the entropy from the cell's energy balance

The fixed-point iteration $x^{k+1} = x^n + \Delta t\,R(Y^k; \bar g^k)$ sets
the entropy from the lagged average temperature,
$\Delta s = Q/\bar T^k$. Its first sweep is the explicit step. For an ideal
gas at fixed density its contraction factor at the fixed point is
$1 - r\ln r/(r - 1)$ with $r = e^{n+1}/e^n$ the ratio of internal energies,
so it diverges once a cell's internal energy rises by more than a factor of
about 4.9 in a step. Taking $\bar T$ implicitly does not help: the lagged
$Q$ can ask for more cooling than the cell holds, and the scalar equation
then has no root.

`solver: sweeps` keeps the bracket's update of every variable but the
entropy, and takes the entropy of each cell from that cell's own energy
balance:

$$
\tilde x = x^n + \Delta t\,R(Y^k; \bar g^k),\qquad
(\rho, m)^{k+1} = (\tilde\rho, \tilde m),\qquad
H_c(\rho^{k+1}, m^{k+1}, s^{k+1}) = H_c(x^n) + \langle\bar g^k, \tilde x - x^n\rangle_c .
$$

The last relation is one scalar equation per cell. $H_c$ is increasing and
convex in $s$, and the equation is solved with values of $H$ only: for the
equations of state $e = e_0(\rho) + c_v T$ with $T \propto e^{\eta/c_v}$ one
step $\Delta\eta = c_v\ln\big((e^* - e_0)/(e - e_0)\big)$ is exact, and it
is Newton's method in $\ln(e - e_0)$ otherwise. No state in $(\rho, m, E)$
is formed and the equation of state is not inverted. In metriplectic terms
the sweep is followed by a shift along $\nabla S$ onto the local energy
balance.

- At the fixed point the chain rule above makes the energy balance an
  identity, so the fixed point is the energy-conserving step.
- Every sweep conserves the total energy to round-off, for any number of
  quadrature points in $\bar g$ and any number of sweeps, because the
  pairing $\langle\bar g, R(Y; \bar g)\rangle$ vanishes for the brackets.
  Mass is conserved because the bracket's update of $\rho$ is in flux form.
- One sweep is the forward-Euler step of the conservative scheme. Two
  sweeps are second-order accurate; so is the converged step.

### The limiter inside the step

With `target: guermond-popov` and `convex_limiter` the metric bracket
limits the step itself. Write $\Phi_f = -F^*_f + c_{H,f}\,Y^1_f$ for the
flux of a sweep through a face (the Lie–Poisson flux and the metric
bracket's flux at the high-order factor), and $\Phi^0_f$ for the flux of
the low-order scheme at the start of the step ($c_H = 1$, state $x^n$,
gradient $\nabla H(x^n)$): the forward-Euler local Lax–Friedrichs flux. The
sweep uses

$$
\Phi^0_f + \theta_f\,(\Phi_f - \Phi^0_f),\qquad 0 \le \theta_f \le 1 .
$$

The low-order update $U^L = U^n + \Delta t\,d(\Phi^0)$ does not depend on
the iterate. It keeps $\rho > 0$ and the specific entropy above its
smallest value $\sigma_{\min}$ over the cell and its face neighbours when
$\Delta t\sum_{f\in\partial c} 2|f|W_f \le |c|$ and $W_f$ bounds the wave
speeds of the face (a CFL number of $1/2$ in one dimension with
$c_{\max} = 1/2$). The update of a cell with $2n$ faces is the mean of the
states $U^L + 2n\,\Delta t\,\theta_f\,(\Phi_f - \Phi^0_f)$, and $\theta_f$ is
the largest factor for which these states keep both bounds in the two cells
of the face. The set is convex in $U$, so the update keeps the bounds in
every sweep, whether or not the iteration has converged. The entropy bound
is evaluated as

$$
E - \frac{|m|^2}{2\rho} \ge U_{\rm int}(\rho, \sigma_{\min}\rho),
$$

a concave condition along the segment, found by bisection with values of
the internal energy alone.

Three choices make the iteration settle. The high-order factor $c_H$ (the
sensor or the entropy viscosity) and $\sigma_{\min}$ are those of $x^n$, and
from the fourth sweep on $\theta_f$ can only decrease. Smaller factors are
admissible, so the bounds are not affected.

The Gibbs–Duhem face values are built from the chemical potential and the
temperature of the gradient the bracket is applied to, here $\bar g$, so
the momentum balance of every face closes in the step as it does
semi-discretely, and the step conserves momentum to round-off (measured
$2\cdot 10^{-15}$ relative on a periodic Sod problem moving at $u = -1$,
200 cells, converged and with three sweeps). What the bracket's tendency
has outside the divergence of $F^*$ is left unlimited: the boundary term
of open faces, and what the projection of the face values leaves of the
Gibbs–Duhem defect (round-off, or the bounded defect of
{ref}`expanding faces <expanding-faces>`). On limited
faces the flux mixes in the fluxes of $x^n$ and is no longer of bracket
form: conservation of mass and energy and the two bounds hold, and the
entropy inequality is the minimum principle rather than the positivity of
the metric bracket.

(ec-steps-above-the-limit)=
### Steps above the low-order limit

The limit $\Delta t\sum_f 2|f|W_f \le |c|$ belongs to the low-order update,
not to the sweeps. `low_order_substeps` replaces the single forward-Euler
step $U^L = U^n + \Delta t\,d(\Phi^0)$ by $K$ substeps of the local
Lax–Friedrichs scheme,

$$
U^{j+1} = U^j + \delta_j\,d\big(\Phi^{LF}(U^j)\big),\qquad
\sum_j \delta_j = \Delta t,\qquad
\delta_j\sum_{f\in\partial c} 2|f|W_f(U^j) \le |c| ,
$$

each within the budget of its own state, with the entropy of $U^j$
recovered from its energy. The update is still one flux-form step,
$U^L = U^n + \Delta t\,d(\Phi^0)$ with the time average
$\Phi^0 = \sum_j \delta_j\Phi^{LF}(U^j)/\Delta t$, so the limiter is used
unchanged. Every substep keeps $\rho > 0$ and the smallest specific entropy
of a cell and its face neighbours; after $K$ substeps the bound of $U^L$ is
the smallest specific entropy of $x^n$ within $K$ neighbours, and that is
the $\sigma_{\min}$ the limiter then enforces. The substeps are equal parts
of what is left of the step, as few as the current budget allows, so a step
within the budget of $x^n$ takes one and is the scheme above. The cost is
$K$ evaluations of the equation of state and of a two-point flux per
step, small next to a sweep.

How far the sweeps themselves can go follows from the test equation
$y' = \lambda y$: one sweep maps the iterate $y^k$ to
$y^n + z\,(y^n + y^k)/2$, $z = \lambda\Delta t$, so $k$ sweeps have the
stability function $R_k = 1 + z\,(1 + R_{k-1})/2$, $R_0 = 1$. Three sweeps
give $R_3 = 1 + z + z^2/2 + z^3/4$, with $|R_3| \le 1$ for $|z| \le 2$ both
on the imaginary axis (transport) and on the negative real axis
(dissipation). Viscosity of local Lax–Friedrichs strength has $z$ down to
$-2\,{\rm CFL}$, so three sweeps are stable up to a CFL number of about 1
of the current state; three and four sweeps are stable on the imaginary
axis, one, two, five and six are not. The converged step is the implicit
average vector field step and has no such limit, but its iteration
converges more slowly as the step grows.

### Anderson acceleration of the sweeps

One limited sweep is a map $x^{k+1} = \Phi(x^k)$ whose output conserves
mass and energy and satisfies the bounds for any input it can be evaluated
at. A solver for the fixed point is therefore free in how it chooses the
inputs, as long as the step ends with an output. `anderson: m` uses the
type-II Anderson step: with $f_j = \Phi(x_j) - x_j$ and $g_j = \Phi(x_j)$,

$$
x_{k+1} = g_k - \sum_{j=k-m}^{k-1}\gamma_j\,(g_{j+1} - g_j),\qquad
\gamma = \arg\min\Big\|f_k - \sum_j \gamma_j\,(f_{j+1} - f_j)\Big\|_w ,
$$

a multisecant quasi-Newton step without a Jacobian. The norm weights every
entry of the state by its size (per cell $\rho$, $\sqrt{2\rho E}$ for the
momentum and $U_{\rm int}/T$ for the entropy), and the least-squares
problem is solved by modified Gram–Schmidt on the differences, newest
first, dropping columns that are dependent to $10^{-10}$. Two safeguards
keep the iteration that of the plain sweeps where it matters: the first
three sweeps are plain, because the limiter's factors only become
monotone from the fourth, and an extrapolated input is replaced by $g_k$
when it has a nonpositive density or a specific entropy below the bound of
the step by more than $c_v\ln 2$ (half the temperature at the bound for an
ideal gas). The rule that $\theta_f$ only decreases from the fourth sweep
on applies to the accelerated iteration as it does to the plain one.

### Strong stability of the collocation family

No strong-stability theory was found for continuous-stage Runge–Kutta
methods. For the average vector field method applied to $y_t = F(y)$,
$y^{n+1} = \int_0^1 \big(y_\xi + \tfrac{\Delta t}{2}F(y_\xi)\big)\,d\xi$
with $y_\xi$ on the segment from $y^n$ to $y^{n+1}$: the step is an average
of forward-Euler steps of size $\Delta t/2$ from states on the segment, so
a convex set that forward Euler keeps for $\Delta t \le \tau$ and that
contains the segment is kept for $\Delta t \le 2\tau$. The collocation
methods with $s \ge 2$ have a kernel that changes sign and no such
property, which is why `solver: sweeps` is restricted to $s = 1$. The
energy-conserving step of a bracket freezes $J$ at $Y$ and applies it to
$\bar g$, so it is partitioned, and the argument needs a forward-Euler
property that is uniform in the gradient. Limited transport has it; the
local Lax–Friedrichs flux does not, because the entropy-conservative part
uses $\bar g$ and not $\nabla H(Y)$. The limiter above therefore bounds
each sweep directly.

(bounded-shallow-water-step)=
## Bounded steps of the shallow water models

Shallow water has no entropy variable whose value the energy balance of a cell could set, and it does not
need one: the bounds and the energy separate. In both forms, curl form and Lie–Poisson, one mass flux $M$
on the faces $f$ of a cell $c$ carries every density $a$,

$$
\partial_t h = -\sum_f M_f, \qquad \partial_t a = -\sum_f \sigma^a_f M_f,
$$

and the same face ratios $\sigma^a$ multiply the differences of $\partial H/\partial a$ in the equation of the velocity
or momentum. They are coefficients of a skew operator. Whatever values they take, the
bracket conserves the energy, so the limiter may choose them freely.

**The limiter.** In sweep $k$, with the state at the start of the step $x^0$ and the mass flux $M$ of the
sweep, `step_limiter` uses

$$
\sigma_f = c^{\rm up}_f + \theta_f\,(\sigma^H_f - c^{\rm up}_f), \qquad 0 \le \theta_f \le 1,
$$

with $\sigma^H$ the bracket's own face ratio and $c^{\rm up}_f$ the ratio $a^0/h^0$ of the cell that $M_f$
leaves. For $\theta = 0$,

$$
a^1_c = c^0_c\Big(h^0_c - \Delta t\sum_{\rm out}|M_f|\Big) + \Delta t\sum_{\rm in}|M_f|\,c^0_{c'},
$$

a combination of the old ratios with weights that sum to $h^1_c$, and none is negative while the outflow
number $\Delta t\sum_{\rm out}|M_f|/h^0_c$ is at most 1. So $c_{\min}h^1 \le a^1 \le c_{\max}h^1$ for any
bounds that contain the ratios of the cell and its neighbours. DecLib++'s `FluxLimiter` (Zalesak's) returns
the largest $\theta$ that keep this. It bounds against $h^1$ of the same sweep, so no assumption on
$\nabla\cdot u$ or on the convergence of the iteration enters. A uniform ratio stays uniform, because
the low-order and the high-order flux are then both that ratio times $M$. For a larger outflow number the donor-cell part is
split into $K$ substeps with the same $M$. Since $h$ moves linearly in them, each has a smaller outflow number,
and $c^{\rm up}$ is the mean over the substeps.

**Sums of densities.** Let $W^a_f = \theta^a_f(\sigma^{a,H}_f - c^{a,\rm up}_f)$ be what the limiters add to the donor ratios.
A sum $\Sigma = \sum_a w_a a$ has the donor ratio $\sum_a w_a c^{a,\rm up}$ and the addition $A = \sum_a w_a W^a$, so
Zalesak's limiter gives it a factor $\theta^\Sigma$ for bounds of its own (`sums`). The excess $(1 - \theta^\Sigma)|A|$
is taken from the members whose $w_a W^a$ has the sign of $A$, with $P$ the sum of their $|w_a W^a|$:

$$
W^a \leftarrow W^a\,\Big(1 - (1 - \theta^\Sigma)\,\frac{|A|}{P}\Big).
$$

As $P \ge |A|$ this only shrinks the members' additions, so their bounds stay, and the result is another face ratio, so the energy
does too. One common factor $\theta^\Sigma$ would bound the sum as well, but in air with uniform total water, where
the members' additions cancel and the sum has no room, it would take away all of the high-order flux of a cloud.

**Settling.** From the fourth sweep on $\theta$ may only decrease, and the upwind sides of $h$, of the
momentum and of $S$ are held. The flux $\sigma M$ is continuous where $M_f$ changes sign, but the force
$\sigma^S_f\,\delta(\partial H/\partial S)$ jumps with the side, and the iteration would
not converge there. $S$ is then within its bounds up to the flux through the faces that turn later. The energy is
linear in the water, and does not depend on passive tracers, so for them no force jumps, the
sides follow $M$, and the bounds hold without exception.

**Phase changes and diffusion.** The metric brackets move water too. They come after the transport in a
sweep and see what it leaves, $a^T = a^0 - \Delta t\,\nabla\cdot(\sigma M) \ge 0$, as a budget, that of $S$ included:
condensation takes $L/\pi$ per mass of vapour from it. Factors per face scale the terms of `moist-diffusion` on
that face, one for heat, vapour, cloud and rain each; factors per cell scale the reactions of `phase-change`.
A symmetric positive semidefinite matrix $L$ times a number in $[0, 1]$ is still one, so energy
is conserved and the entropy production is non-negative, as without the factors.

With the cross effects of `moist-diffusion` the factors $t_a$ of the kinds differ, and $L$ becomes $TLT + R$ with $T = \mathrm{diag}(t_a)$
and a diagonal $R \ge 0$: symmetric and positive again. So $t_a$ is on the flux of $a$ and on its force in the fluxes of the others. Heat is limited
first, then vapour, then cloud and rain, each by the flux that is left with the factors before it. Cloud and rain have no force, and a cell
that has none of them holds up neither heat nor vapour. The flux of vapour, $t_v(P + Q)$ with the part $P$ of its own force and $Q$ of that of heat,
is $dP + eQ$ with $e = t_v + (1 - t_v)\,r$, $r = \min(|P|, |Q|)/\max(|P|, |Q|)$ where the two oppose each other and 0 elsewhere, and
a $d \ge e^2$. The coupling in the flux of heat takes $e$, which does not jump where the flux of vapour turns towards a dry cell.

A forcing that turns cloud into rain comes between the transport and these brackets. With its rate $R$ it moves
$\min(\Delta t\,R,\ \max(q_c^T - q_0h^T, 0))$ for a threshold $q_0$, or without the caps below at most the cloud
$q_c^T$ that the transport leaves. It changes neither the energy nor the entropy.

**Sources that stop at their equilibrium.** That is a statement about rates. Over a step longer than its own time a
source passes its equilibrium, and the entropy of the new state can be lower than before. The same factors prevent it
(`equilibrium: cap`):

- *Phase change.* Let $e^*$ be the vapour that condenses when the cell that transport and diffusion leave goes
  to saturation at the $\pi$
  of the sweep, $q_v - e^* = q_{sat}(\pi, s - (L/\pi)e^*)$. The reaction takes what its rate gives, but at most
  $e^*$, and nothing if
  the rate has the other sign. Rain follows with what the cloud leaves. At fixed $h$, $\pi$ and total water the
  entropy of the cell is concave in the condensed mass with its maximum at $e^*$, so a step towards $e^*$ that
  does not pass it raises the entropy. (Six Newton iterations find $e^*$.)
- *Exchange between two cells.* Let $q^*$ be the amount of heat that gives both cells one temperature, or of
  vapour one mixing ratio. An
  edge moves at most $q^*/(2n)$ in $n$ dimensions. The new state of a cell is the mean over its $2n$ edges
  of the cell after $2n$ times the exchange over that edge alone. Each of these raises the entropy of its pair, and by
  concavity the entropy of a mean is at least the mean of the entropies.

- *Coupled phase changes.* The entropy depends on the vapour that both reactions form together, not on where it comes from. So each
  is limited to its water, and one factor keeps the sum between nothing and $-e^*$. Rain takes no vapour, but may grow by
  what evaporates from the cloud.

So these brackets do not lower the entropy in a step of any size. With a Soret and Dufour effect in `moist-diffusion`, or a coupling of phase changes to
the flow, the terms of an edge or a cell share one more factor, the one for which the entropy they produce, $\sum_a J_aX_a$, does
not change its sign within the step to first order; for the phase changes that includes what their pressure makes of the flow. The antisymmetric $C'$ between heat and vapour joins the edges of a cell, and then the entropy is
the one of all of them; the other cross effects do not change it.

**Sources faster than the step.** A sweep takes the rate in the middle of the step, which holds half of what the
sweep before it moved. Let $F = \Delta t\,J$ be the vapour that a reaction forms by that rate, and
$r = \Delta t\,(1 + (L/\pi)\,|\partial_s q_{sat}|)/\tau$ its reaction number. $F$ falls by $r/2$ for each unit of vapour that the
sweep before it formed, so the plain iteration jumps between all and nothing for $r > 2$. Instead a sweep solves in
each cell for the amounts $G_k$ of the reactions

$$
G_k = F_k - a_k\sum_l (G_l - F'_l) - c_k\,(G_k - F'_k),
$$

where $F'$ are the amounts in the state that the sweep starts from, $a_k = r_k/2$ where the reaction goes by the distance to
saturation, and $c_k = \Delta t/(2\tau_k)$ where it goes by the water that is left. Where one reaction runs out of water, the
others are solved for with that water. The matrix is a diagonal plus one of rank one. $G = F' = F$ solves it, so
the converged step is the same as before, with a slope of 0 instead of $-r/2$. Then the limits above apply to $G$. There is no
memory of earlier sweeps, so Anderson mixing and derivatives see a map of the state alone.
With $\tau = 0$ the sweep takes $e^*$ itself.

*Coupled reactions* have a full matrix. With a strong negative $c$ one water feeds its own growth out of the other, the equation of the middle of
the step has several solutions, and the sweeps would jump between them. So for them a sweep takes no rate from the middle of the step. It integrates the
reactions of a cell over $\Delta t$ in three implicit steps of $\tfrac12T$, $4T$ and the rest, with $1/T = 1/\tau_c + 1/\tau_r$ (fewer if $\Delta t$ is
shorter). Each is a diagonally implicit step of two stages with $\gamma = 1 - 1/\sqrt2$, second order and L-stable, and stops at the waters
and at saturation. The rates are linear in pieces, so without a cross term each stage has its exact solution in closed form: the sum of the two amounts follows from what it is
without rain, with rain at its full rate and with rain that runs out. A cross term takes two passes with the switches of the pass before, each with a symmetric positive
matrix. Linearized steps would jump where a reaction starts, ends or runs out of water.
They start from the cell half way through the transport, or from its end where the reactions are fast, with the weight
$w = \Delta t^2/(\Delta t^2 + T^2)$ between the two.
The result depends on the transport alone, so the iteration settles as it does without reactions, and the step stays second order.

*With a coupling to the flow*, of one reaction or two, the reactions also push the fluid, and the divergence $d = \nabla\cdot u$ of the middle of the step drives them. The sweep integrates
the reactions of a cell three times in the way above: without the flow, which gives the amounts $F^0$, and with the saturation values for a divergence $\pm S$, which gives
$F^0 + D^\pm$. It takes

$$
F = F^0 + \min\Big(\frac{|d|}{S},\ \frac{|d|}{K\,|P|}\Big)\,D^{\pm},\qquad P = \frac1h\sum_r t_rD_r^{\pm},\qquad S = |d| + w\,(|d^0| - |d|),
$$

with the sign of $d$ and the divergence $d^0$ at the start of the step. For reactions that the step resolves $S = |d|$, and this is the integral with the actual divergence, second order. For fast ones $S$ does not change between sweeps,
so what the flow drives is linear in $d$, however steeply it rises there. The pressure $-L\sum_rt_rD_r$ turns against the flow: $K$ bounds twice the
fall of $d$ in the middle of the step per unit of $P$, by the largest row of the discrete $\nabla\cdot\nabla$ and $L$. So the second bound stops the reactions half way to where nothing of $d$ is left, and a
sweep brings two divergences closer to each other. Like the last factor on the reactions of a cell, it only falls from sweep to sweep.

**One map with derivatives.** A sweep, from the transport to the last source, is one expression graph,

$$
(x^0, x^1, Y, g, \sigma, \Delta t) \mapsto \frac{x - x^0}{\Delta t},
$$

with the start $x^0$, the end $x^1$ that the sweep starts from, the state $Y$ of the coefficients and the
gradients $g$ of the energy and $\sigma$ of the entropy (and, from the fourth sweep, what is held). The bounds hold for all
values of these, and the graph has a tangent and an adjoint in all of them, with the derivative of the active branch where
a limit switches. They stay of the size of the rates also in cells without water, because no factor stands alone: the rate of
a reaction that runs out of water, $\min(1, q/d)\,d/\tau$ with the distance $d$ to saturation, is computed as
$\min(d, q)/\tau$, and every limited flux as a share of the content of its cell. The cross effects of `moist-diffusion` go with the root of a content, and
end linearly below a trace of it ({ref}`cross effects <shallow-water-cross-effects>`).

**Explicit methods.** With the coefficients and the gradients at $x^0$ and $x^1 = x^0$ the stage is a forward Euler step, and
the solve for reactions faster than the step falls away: the rate is that of $x^0$, up to the equilibrium. Let
$F_k = (x - x^0)/\Delta t_k$ be its tendency from the stage value $x^0 = u^{(k)}$ of a Runge–Kutta method in Shu–Osher form,

$$
u^{(i)} = \sum_k \alpha_{ik}\Big(u^{(k)} + \frac{\beta_{ik}}{\alpha_{ik}}\Delta t\,F_k\Big),
\qquad \Delta t_k = \Delta t\,\max_i\frac{\beta_{ik}}{\alpha_{ik}}.
$$

The bounds are linear in the densities, $c_{\min}h \le a \le c_{\max}h$. They hold at $u^{(k)}$ and at $u^{(k)} + \Delta t_kF_k$, so
they hold at $u^{(k)} + sF_k$ for $0 \le s \le \Delta t_k$, a mean of the two, and at $u^{(i)}$, a mean of such states. One evaluation
serves every stage that uses $F_k$. The entropy is concave, so that of $u^{(i)}$ is at least the mean of the entropies of what it combines.

An explicit step changes the energy by its time error, and the factor on the velocity below takes that away. With forcings the
target is $H(x^n) + \Delta t\sum_j b_j\langle f(u^{(j)}), \partial H(u^{(j)})\rangle$, in which the weights $b_j$ of the method integrate the
work to its order. The factor is $1 + O(\Delta t^{p+1})$ for order $p$, so the order stays.

**A fixed number of sweeps.** Every sweep conserves the densities and keeps their bounds. Only the energy
is left over, by $O(\Delta t^4)$ in a step of three sweeps. The kinetic energy is quadratic in the velocity
at fixed densities, so one number closes it:

$$
v \leftarrow \alpha v, \qquad
\alpha^2 = \frac{H(x^0) - H(0, h^1, a^1)}{H(v^1, h^1, a^1) - H(0, h^1, a^1)},
$$

and the same with $m$ in the Lie–Poisson form. It is a global correction that changes the circulation by the
factor $\alpha$ as well. A relaxation along the whole step, $x^0 + \gamma(x^1 - x^0)$, would break the bounds for $\gamma > 1$.

**Derivatives of whole steps.** A step is a sequence of linear combinations of forms and of expression graphs: the gradients of the
energy and the entropy, the stage, the forcings outside it, and the closure $\alpha$ above as a function of the state and its
target. `StepTape` records that sequence with the values that the graphs read. The tangent goes through it forward,
the adjoint backward with the transpose of every operation, so $\langle w, \mathrm{d}x^{n}/\mathrm{d}x^0\, v\rangle = \langle
(\mathrm{d}x^{n}/\mathrm{d}x^0)^T w, v\rangle$ to round-off. It is the derivative of the steps as they ran, for sweeps the one of the
number that was taken, with the active branch of every limit. Where two branches tie, as between equal neighbours in a symmetric
flow, a difference of two runs gives the mean of the two and does not converge to it.

For a wave of frequency $\omega$ the plain iteration contracts by $\omega\Delta t/2$, and three sweeps are stable for
$\omega\Delta t \le 2$ (`ssprk3`: 1.73).

## Splitting

A model with forcings is advanced by Lie or Strang splitting over groups of
terms, each with its own method and substeps. The bracket group can use the
energy-conserving method, so its energy change is exact, while the forcing
group changes the energy and entropy by its physics. Strang splitting is
second order.

### Exact Ohmic conduction

Maxwell's equations with conductivity $\sigma$ can be split into the waves and the metric bracket, whose part
with conduction alone has the exact solution $D(t) = e^{-\sigma t/\varepsilon}D(0)$ at fixed $B$. Over a step each edge $e$ loses the
field energy

$$
q_e = \tfrac12 D_e \mathsf E_e\,\bigl(1 - e^{-2\sigma\Delta t/\varepsilon}\bigr),
$$

and `exact-ohmic` gives half of it to each end, where the entropy grows by $c V \ln(1 + q/(c V T))$. The energy is conserved to
round-off for any $\Delta t$. The bracket shares the entropy production of an edge equally instead of its heat, so the two differ
by $O(h^2)$ where $T$ varies.

The splitting itself limits the step. In a good conductor $\mathsf E \approx d\mathsf H/\sigma$ is a balance of both parts, which lets $B$
diffuse. For $\sigma\Delta t/\varepsilon \gg 1$ the decay removes $\mathsf E$ before the waves see it, and $B$ stays where it is.

### Conduction in the step of D

`leapfrog-ohmic` keeps the two together. It is Störmer–Verlet with half steps of $B$, in which the step of $D$ solves

$$
D' = a - J, \qquad J = M_\sigma \mathsf E, \qquad a = d\mathsf H^{n+1/2} - J_{ext}^{n+1/2}\ \text{fixed}.
$$

With one rate $r = \sigma/\varepsilon$ per edge and $z = r\Delta t$, both rules have the form $D^{n+1} = e\,D^n + \varphi\,\Delta t\,a$:

| `conduction` | $e$ | $\varphi$ | heat of an edge |
|---|---|---|---|
| `midpoint` | $\dfrac{1 - z/2}{1 + z/2}$ | $\dfrac{1}{1 + z/2}$ | $z\,\bar D\,\bar{\mathsf E}$, with $\bar D = \tfrac12(D^n + D^{n+1})$ |
| `exact` | $e^{-z}$ | $\dfrac{1 - e^{-z}}{z}$ | $\int_0^{\Delta t} r\,D\,\mathsf E\,\mathrm dt$ |

The heat goes to the ends of the edge as above. With a star that is not diagonal and coefficients that vary, `midpoint` solves
$(M_\varepsilon + \tfrac{\Delta t}{2} M_\sigma)\,\bar{\mathsf E} = D^n + \tfrac{\Delta t}{2} a$, the star of a medium with the permittivity
$\varepsilon + \tfrac{\Delta t}{2}\sigma$, and $D^{n+1} = D^n + \Delta t\,(a - M_\sigma\bar{\mathsf E})$.

**Energy.** For either rule the field energy of the step of $D$ changes by the work of $a$ less the heat. The step of $B$ takes the
work at the mean of $\mathsf E^n$ and $\mathsf E^{n+1}$. For `midpoint` that is the $\bar{\mathsf E}$ of the step of $D$, so without forcings

$$
\tfrac12\langle D^n, \mathsf E^n\rangle + \tfrac12\langle B^{n+1/2}, \star_{1/\mu} B^{n-1/2}\rangle + U(s^n)
$$

is conserved exactly, for any $\sigma \ge 0$ that may vary in space, and with the diagonal star the entropy grows in every step.

**Open faces.** The waves that leave, $-K\mathsf E$ ([open faces](discrete-brackets.md#open-faces-of-maxwells-equations)), are a loss of the same kind, and
$M_\sigma + K$ takes the place of $M_\sigma$ in the step of $D$. Only the part of $M_\sigma$ is heat. The energy above then falls by
$\Delta t\,\bar{\mathsf E}^T K\,\bar{\mathsf E}$ per step, and gains $\Delta t\,\bar{\mathsf E}^T S$ from incoming waves $S$ at the middle of the step.

**Stability.** For a frequency $\omega$ of the equations without losses the amplification factors solve
$\lambda^2 - (1 + e - \varphi\,\omega^2\Delta t^2)\,\lambda + e = 0$, which is stable for $\omega^2\Delta t^2 \le 2(1 + e)/\varphi$. That is 4 for
`midpoint` and $2z\coth(z/2) \ge 4$ for `exact`: the losses never lower the limit $\omega\Delta t \le 2$.

**Good conductors.** The exact rule is the midpoint rule with the permittivity $\tfrac z2\coth\tfrac z2\;\varepsilon$ in place of $\varepsilon$. For small
$z$ the factor is $1 + z^2/12$, and both are of second order. For large $z$ it is $z/2$: the displacement current is then
$\tfrac{\Delta t}{2}\sigma\,\partial_t\mathsf E$, which holds $\mathsf E$ half a step behind $d\mathsf H/\sigma$, and the diffusion of $B$ is of
first order in $\Delta t$. The midpoint rule has no such lag. In return it damps the part of $\mathsf E$ that is not in balance only by
$|e| \to 1$ in a step, with alternating signs.

### The other losses

**Magnetization relaxation.** The tendency $-C_{HH}\,C^T M_f\,C\,\mathsf E$ of $D$, with $C$ the curl of the edge values and $M_f$ the mass matrix of
the faces, is one more loss of the step of $D$. The midpoint rule solves
$(M_\varepsilon + \tfrac{\Delta t}{2}(M_\sigma + C_{HH} C^T M_f C))\,\bar{\mathsf E} = D^n + \tfrac{\Delta t}{2} a$, and the heat of a face,
$\Delta t\,C_{HH}\,(C\bar{\mathsf E})\,(M_f C\bar{\mathsf E})$, goes to its four corners. The energy above is conserved as before.

**A Hall current** adds its skew matrix $K$ to $M_\sigma$ in the same place. It makes no heat, $\bar{\mathsf E}^TK\bar{\mathsf E} = 0$, so the energy above stays as it
is. The matrix is then not symmetric but still has a positive definite symmetric part, so the step exists for every $\Delta t$.

**Polarization relaxation** is a loss of $B$: $B' = -C(\mathsf E + \mathsf E^*)$ with $M\mathsf E^* = C_{EE}\,C^T M_\mu B$. With the roles
of the fields swapped, half steps of $D$ around one of $B$, the midpoint rule for $B$ with $b = -C\mathsf E^{n+1/2}$ is

$$
\bigl(\tfrac{1}{C_{EE}} M + \tfrac{\Delta t}{2} C^T M_\mu C\bigr)\,\mathsf E^* = C^T M_\mu\,(B^n + \tfrac{\Delta t}{2} b), \qquad
B^{n+1} = B^n + \Delta t\,(b - C\mathsf E^*),
$$

and the energy with $\tfrac12\langle D^{n+1/2}, \mathsf E^{n-1/2}\rangle$ for the electric part is conserved. The product of the staggered
values belongs to the field without losses, so a step with losses of both fields has no such energy.

**Heat conduction** leaves the fields alone, so it changes none of this. The temperatures of the vertices follow
$c|V|\,T' = -G^T M G\,\varphi(T) + q/\Delta t$ over the step, with $G$ the gradient, $q$ the heat of the losses and $\varphi = \kappa T$ for Fourier's law or
$C_{qq}T^2/2$ for a constant $C_{qq}$. `sdirk2` is L-stable, so a large step smooths $T$ without swings, and the heat is the sum of the $q$ to
round-off. With Fourier's law and the diagonal star this is the bracket's own semi-discrete equation; for a constant $C_{qq}$ and for other stars the two differ by $O(h^2)$. The heat through the walls is part of each stage: $b_iT_i$ joins the
matrix, the vertices with a given temperature have no equation, and what flows to them is added up with the weights of the stages, so the energy less that heat is constant.
