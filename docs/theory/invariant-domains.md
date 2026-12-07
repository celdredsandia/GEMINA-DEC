# Invariant domains

The compressible Euler equations keep the density and the internal energy
positive, and the specific entropy $\sigma = s/\rho$ satisfies a minimum
principle: $\sigma(x, t) \ge \min_y \sigma(y, 0)$ (Tadmor). The set
$\mathcal A = \{\rho > 0,\ e > 0,\ \sigma \ge \sigma_{\min}\}$ is an
*invariant domain*: entropy solutions starting in it stay in it. Guermond
and Popov showed that a first-order scheme with a graph viscosity large
enough keeps every cell average in $\mathcal A$ under a CFL condition, and
convex limiting extends that to second order (Guermond, Nazarov, Popov and
Tomas). All of that is written for the conservative variables
$U = (\rho, m, E)$.

The Lie–Poisson (LP) model steps $x = (\rho, m, s)$ instead. This page asks
whether the choice of the transport's face values and of the regularization
can make the LP scheme invariant-domain preserving (IDP), what that costs,
and what conflicts with the exact energy conservation and the bracket
structure.

## Summary

| Question | Answer |
|---|---|
| What is $\mathcal A$ in $(\rho, m, s)$? | Two **linear** constraints, $\rho > 0$ and $s - \sigma_{\min}\rho \ge 0$. The internal energy $U(\rho, s) = \rho^\gamma e^{s/(\rho c_v)}/(\gamma - 1)$ is positive for every finite $s$, so $e > 0$ and $T > 0$ need no constraint, and momentum does not enter at all. |
| Can the spatial choices keep the lower bounds? | Yes. A forward Euler step keeps $\rho > 0$ and the local minimum entropy principle if $\rho$ and $s$ are transported by the same positive two-point rule (upwind, or centered with mass viscosity at least $\lvert u\rvert/2$), and the regularization diffuses $\rho$ by $W_f[\rho]_f$ and gives $s$ at least $W_f[s]_f$ ([Theorem 1](#thm-lower)). The `graph-viscosity` bracket satisfies this by concavity of $s(U)$ ([Lemma 2](#lem-dominance)); the `viscous-regularization` channels do not. WENO does not. |
| Then why do Toro 3, 4, the stationary contact and LeBlanc fail? | Not through the lower bounds. Explicit steps in $s$ follow the tangent of the concave $s(E)$, so a cold cell that receives heat gains entropy $\Delta E/T$ instead of $\int dE/T$. With temperature ratios of $10^5$ the exponent of $U(\rho, s)$ overflows in the first step, at any practical CFL number ([Proposition 3](#prop-tangent)). No spatial choice fixes this; it is a property of the time discretization. |
| What fixes it? | Runge–Kutta in **energy coordinates**: form the stages in $(\rho, m, E)$ with $\dot E_i = B_{\rho,i}\dot\rho_i + u_i\cdot\dot m_i + T_i\dot s_i$ and recover $s$ cell by cell. Same semi-discrete system and order; total energy conserved to round-off by every explicit method ([Theorem 4](#thm-energy)). The upper side is then bounded, but the lower bound is no longer guaranteed, so an **entropy floor** $s \leftarrow \max(s, \sigma_{\min}\rho)$ restores it ([Proposition 5](#prop-floor)). |
| Measured | With centered transport, `graph-viscosity`, SSPRK3 in energy coordinates and the local floor, all eleven 1D Riemann problems run at 20 to 400 cells; the floor adds $2\times10^{-4}$ of the energy on Toro 3 at 400 cells and only round-off on seven problems ([table](#numerical-results)). |
| Conflicts | The bracket structure is untouched (the graph viscosity is a metric bracket; coordinates and floor belong to the integrator). Energy is exact except for what the floor adds, which is reported. The scheme is first order; high order needs limiting, which the linear constraints make simple but which is not implemented ([open problems](#open-problems)). |

## The invariant domain in entropy-density variables

For an ideal gas with $p = \rho^\gamma e^{\sigma/c_v}$,
$e = c_v T = p/((\gamma - 1)\rho)$ is positive whenever $\rho > 0$ and
$\sigma$ is finite. In the variables of the LP model,

$$
\mathcal A = \{(\rho, m, s):\ \rho > 0,\ s - \sigma_{\min}\rho \ge 0\},
$$

a convex cone cut out by linear inequalities. The local form of the minimum
principle, which the scheme should keep cell by cell, uses
$\sigma_{\min, i} = \min_{j \in \mathcal N(i)} \sigma_j$ over the cell and its
face neighbours.

Two consequences:

- **Positivity of internal energy is free.** In $(\rho, m, E)$ the constraint
  $E - |m|^2/(2\rho) > 0$ couples momentum and energy, and kinetic energy
  errors can make it fail. In $(\rho, m, s)$ the momentum can do anything
  without leaving $\mathcal A$; what can go wrong instead is that $s$ becomes
  too large and $U(\rho, s)$ overflows.
- **Limiting is linear.** The entropy constraint is quasiconcave in $U$, so
  convex limiting in conservative variables needs a nonlinear line search
  per face (GNPT 2018). In $(\rho, s)$ it is a linear inequality, and the
  largest admissible limiter factor has a closed form.

## Forward Euler in $(\rho, m, s)$: the lower bounds

Write the semi-discrete scheme on cells $i$ with faces $f$ and the cell
measure $|c_i|$; for each face $f = (i, j)$, $\bar u_f$ is the face velocity
of the transport and $W_f \ge 0$ a diffusion weight (rates of cell integrals,
as in the code).

(thm-lower)=
**Theorem 1 (lower bounds of a forward Euler step).** Let one step
$x' = x + \Delta t\,(J\nabla H + M\nabla S)$ be taken with the bracket frozen
at $x$, and assume

- (T) **transport**: $\rho$ and $s$ are transported by the same flux rule
  $F_f(a) = \hat a_f\,\bar u_f |f|$, where $\hat a_f$ is the upwind value, or
  the centered mean $\tfrac12(a_i + a_j)$;
- (D) **dissipation**: the metric bracket changes $\rho_i$ by
  $\sum_{f \ni i} W_f(\rho_j - \rho_i)$ and $s_i$ by at least
  $\sum_{f \ni i} W_f(s_j - s_i)$, with $W_f \ge \tfrac12|\bar u_f||f|$ for
  centered transport ($W_f \ge 0$ for upwind);
- (C) **CFL**: $\Delta t\,\big(\sum_{f\ni i} W_f + \sum_{f \ni i} (\bar u_f\cdot n_{f,i})^+|f|\big) \le |c_i|$.

Then $\rho_i' > 0$ and $\sigma_i' \ge \sigma_{\min, i}$ in every cell.

*Proof.* Under (T) and (D) the density update is linear,
$\rho_i' = \sum_{j} \alpha_{ij}\rho_j$, with
$\alpha_{ij} = \Delta t\,(W_f - \tfrac12\bar u_f\cdot n_{f,i}|f|)/|c_i| \ge 0$ for the
neighbour across $f$ (centered; upwind analogously) and
$\alpha_{ii} \ge 0$ by (C). The entropy update satisfies
$s_i' \ge \sum_j \alpha_{ij} s_j$ with the same coefficients, because the
transport is the same linear map and the dissipation gives at least the
same diffusion. With $q = s - \sigma_{\min, i}\rho$,
$q_i' \ge \sum_j \alpha_{ij}\,\rho_j(\sigma_j - \sigma_{\min, i}) \ge 0$.
$\square$

Nothing here involves momentum: the momentum advection fiber, the diamond
terms and their Gibbs–Duhem defect ([Shocks and weak solutions](weak-solutions.md))
are irrelevant to $\mathcal A$ in these variables. The conditions are on two
things only: the face values of $\rho$ and $s$, and how the regularization
treats them.

**Reconstructions.** Centered and upwind face values satisfy (T). WENO
face values are not a positive two-point rule, and the theorem does not
apply; LeBlanc's tube with WENO5 and the graph viscosity reaches a negative
density at 400 cells. Centered transport without enough mass viscosity
fails (D): a regularization that acts only in compression drains the two
center cells of Toro's test 2 to negative density (observed in another
study), which is exactly a face where $W_f < \tfrac12|\bar u_f||f|$.

(lem-dominance)=
**Lemma 2 (entropy dominance of the identity viscosity).** Let the
regularization diffuse every conservative variable with one weight,
$\dot U_i = \sum_{f\ni i} W_f (U_j - U_i)$, so that $\dot\rho$ and
$\dot m$ are these and $\dot s_i = v_i\cdot\dot U_i$ with the entropy variables
$v = \partial s/\partial U = (-B_\rho, -u, 1)/T$. Then
$\dot s_i \ge \sum_{f\ni i} W_f(s_j - s_i)$.

*Proof.* $s(U)$ is concave, so $s(U_j) \le s(U_i) + v_i\cdot(U_j - U_i)$. Multiply by
$W_f \ge 0$ and sum. $\square$

This is the dissipation of Guermond and Popov's first-order scheme, and the
`graph-viscosity` bracket implements it with
$W_f = c_{\max}\,h\,\max(\lambda_i, \lambda_j)\,|f|/h$, $\lambda = |u| + c$. As a metric bracket, with
$w(a) = (a_\rho - B_\rho a_s/T,\ a_m - u\,a_s/T,\ a_s/T)$ the gradient of a
functional in the coordinates $U$,

$$
(A, G) = \sum_f [w(dA)]_f\cdot L_f\,[w(dG)]_f,\qquad
L_f = \frac{W_f\,[U]_f[U]_f^T}{-[v]_f\cdot[U]_f},
$$

symmetric, positive semidefinite ($-[v]\cdot[U] > 0$ by strict concavity),
and degenerate ($w(dH) = (0, 0, 1)$ in every cell, so $[w(dH)] = 0$);
$L_f[v]_f = -W_f[U]_f$ reproduces the identity viscosity for $G = S$.
With $c_{\max} = \tfrac12$, $W_f \ge \tfrac12|\bar u_f||f|$ always, so (D) holds
for centered transport.

The `viscous-regularization` channels do not satisfy (D). The mass flux is
$-\kappa[\rho]$ only up to the cap $\rho T/c^2$, and is zero where the
thermodynamic force and $[\rho]$ disagree in sign; the heat flux
$\epsilon\rho c_v[T]$ changes $s_i$ by $q_i/T_i$, which is not bounded below by a
diffusion of $s$. LeBlanc's tube with these channels reaches a negative
density even in energy coordinates with the floor below.

## The upper side: why the failing problems overflow

(prop-tangent)=
**Proposition 3 (tangent overshoot).** For any forward Euler step,
$s_i + \Delta t\,\dot s_i \ge s(U_i + \Delta t\,\dot U_i)$, where $\dot U_i$ is the
tendency in conservative coordinates.

*Proof.* $\dot s_i = v_i\cdot\dot U_i$ is the chain rule, and concavity gives
$s(U + \delta) \le s(U) + v\cdot\delta$. $\square$

So the step in $s$ is the step in $U$ plus extra entropy, hence extra
internal energy, and the excess is
$\tfrac12\Delta t^2\,\dot U^T(-\nabla^2 s)\,\dot U \approx \tfrac12\Delta t^2\,\dot E^2/(T\,\rho c_v)$
for a heating term: it grows like $1/T$ in cold cells. Concretely, a cell of
internal energy $U_i$ that receives $\delta E$ in one step changes its
specific entropy by $c_v\,\delta E/U_i$ instead of $c_v\ln(1 + \delta E/U_i)$.
On Toro's test 3 (pressures $10^3$ and $10^{-2}$) the cold cell next to the
jump receives a fraction of order $\lambda\cdot\tfrac12$ of its neighbour's
internal energy per step, $\delta E/U_i \sim 10^4$, and $e^{\delta E/U_i}$
overflows. The run stops in the first step at CFL 0.3, 0.1 and 0.01 alike,
with either regularization; at $\Delta t \lesssim (h/\lambda)(T_{\rm cold}/T_{\rm hot})$
it would not.

The lower bounds of Theorem 1 are not what fails: $\rho$ and $\sigma$ are
fine; $\sigma$ becomes enormous. This is why the remedy is in the time
discretization.

## Energy coordinates

The map $(\rho, m, s) \mapsto (\rho, m, E)$, $E = |m|^2/(2\rho) + U(\rho, s)$, is a
cellwise diffeomorphism wherever $\rho, T > 0$ ($\partial E/\partial s = T$).
The semi-discrete system written in these coordinates has the tendency
$(\dot\rho, \dot m, \dot E)$ with

$$
\dot E_i = B_{\rho,i}\,\dot\rho_i + u_i\cdot\dot m_i + T_i\,\dot s_i ,
$$

the cell's share of $\langle\nabla H, \dot x\rangle$. A Runge–Kutta method
applied in these coordinates (`coordinates: energy`) forms every stage
combination in $(\rho, m, E)$ and recovers $s_i = s(\rho_i, m_i, E_i)$.

(thm-energy)=
**Theorem 4 (explicit energy conservation).** For a model whose brackets
conserve energy (skew $J$, degenerate $M$) on a periodic or walled mesh,
every explicit Runge–Kutta method in energy coordinates conserves
$\sum_i E_i$ to round-off, and the change of each $E_i$ is a sum of face
fluxes. Its order is the order of the method.

*Proof.* $\sum_i \dot E_i = \langle\nabla H, J\nabla H + M\nabla S\rangle = 0$
at every stage, and explicit Runge–Kutta methods conserve linear invariants.
The telescoping lemma of [Shocks and weak solutions](weak-solutions.md#what-is-exactly-conservative)
writes each $\dot E_i$ as a difference of face fluxes. The order is a
property of the method applied to a smooth ODE, and a smooth change of
variables gives another smooth ODE with the same solution. $\square$

This removes the explicit-Runge–Kutta energy defect of the
[weak-solutions page](weak-solutions.md#the-discrete-scheme): in energy
coordinates the energy equation of the limit holds for any explicit method,
which there needed the implicit energy-conserving integrator. Measured: SSPRK3,
RK4 and SSPRK(10,4) on a periodic shock tube conserve energy to $10^{-13}$
with either regularization, while the same runs in state coordinates drift
by more than $10^{-9}$; on a smooth acoustic wave RK4 in the two coordinates
differs by $O(\Delta t^4)$ (unit tests).

The upper side is now bounded: $E$ is the stepped variable, so no cell can
gain more energy than the fluxes deliver, and $s(U')$ never exceeds the
tangent. What is lost is the guarantee of the lower bound: by Proposition 3,
$s(U') \le s_x'$ (the state-coordinate value), and Theorem 1 bounds only
$s_x'$. Guermond and Popov's argument for a step in $U$ needs the update to
be a convex combination of averages of exact Riemann solutions (bar states),
which requires the inviscid fluxes to be $\tfrac12(F(U_i) + F(U_j))$. The LP
fluxes are not: the mass flux is $\bar\rho\bar u$ rather than
$\overline{\rho u}$, the momentum carries the Gibbs–Duhem defect and the
energy flux is the LP one. Toro's tests 3 and 4 and the stationary contact
reach negative internal energy in energy coordinates without a floor
(LeBlanc and Sod run).

## The entropy floor

(prop-floor)=
**Proposition 5 (floor).** After each stage set
$s_i \leftarrow \max\big(s(U_i),\ \sigma_{\min,i}\,\rho_i\big)$, with
$\sigma_{\min,i}$ the smallest specific entropy over the cell and its face
neighbours in the states the stage combines (`entropy_floor: local`), or
over the domain (`global`), and $s = \sigma_{\min}\rho$ where the internal
energy would not be positive. Then:

1. every stage is in $\mathcal A$ (with the local bound for forward Euler
   stages; SSP methods are convex combinations of forward Euler stages, and
   $\mathcal A$ is convex in $U$, so the bound of a stage is the smallest bound
   of the states it combines);
2. for a forward Euler step under the conditions of Theorem 1,
   $s(U') \le s' \le s_x'$: the floor never gives more entropy than the step
   in state coordinates would have, so it never overflows;
3. energy is conserved except in floored cells, which gain
   $U(\rho, \sigma_{\min}\rho) - U$; the integrator reports the total
   (`entropy_floor_energy`, weighted by how each stage enters the step).

The floor is outside the bracket structure: it is a projection onto
$\mathcal A$ after a stage, the same kind of operation as a positivity limiter,
and it adds energy where it acts.

## What conflicts with what

- **Skew and metric structure.** Unchanged. The graph viscosity is a metric
  bracket in Onsager form (symmetric, positive semidefinite, degenerate, frozen
  in `prepare()`), and the LP bracket is untouched; energy coordinates and the
  floor belong to the integrator.
- **Exact energy conservation.** Energy coordinates give it for every
  explicit method. The floor breaks it where it acts; the amount is reported
  and shrinks under refinement (Toro 3: $4\times10^{-3}$ of the energy at 20
  cells, $2\times10^{-4}$ at 400).
- **The energy-conserving collocation integrator** iterates in $(\rho, m, s)$,
  so its first Newton iterate is the overflowing explicit step: it fails in
  the first step on Toro 3 and LeBlanc. A collocation method in energy
  coordinates would combine exact energy with an implicit discrete gradient,
  but positivity of its stages is not known.
- **Entropy production.** The semi-discrete production is nonnegative. In
  energy coordinates a step's entropy change is $s(U') - s$, which by
  Proposition 3 is at most the semi-discrete production times $\Delta t$; it is
  not guaranteed nonnegative cell by cell.
- **Accuracy.** The identity viscosity $h\lambda$ is first order, like the
  `wavespeed` coefficient. At 400 cells the density errors agree within 1% on
  Sod and Toro test 1; the graph viscosity is 6% worse on Toro test 2 and 9%,
  24% and 53% better on modified Sod, Lax and the slow shock. On the strong problems the graph viscosity is more accurate than the
  `viscous-regularization` channels with the floor (Toro 3: L1 density error 0.154 against 0.245 at 400
  cells; slow shock 0.149 against 0.361).

## Numerical results

`workflows/verification/euler-riemann-idp.yaml`: centered transport,
`graph-viscosity` ($c_{\max} = \tfrac12$), SSPRK3 in energy coordinates with the
local floor, cfl 0.3, transmissive ends. L1 density error against the exact
solution, and in parentheses the energy the floor added relative to the
initial energy:

| Problem | 20 | 100 | 400 |
|---|---|---|---|
| `sod` | 4.78e-2 | 2.62e-2 | 1.19e-2 |
| `toro-1` | 4.96e-2 | 2.92e-2 | 1.29e-2 |
| `toro-2` | 1.40e-1 | 4.53e-2 | 1.89e-2 |
| `toro-3` | 3.49e-1 (4e-3) | 2.54e-1 (8e-4) | 1.54e-1 (2e-4) |
| `toro-4` | 3.47e-1 (9e-4) | 2.54e-1 (2e-4) | 1.43e-1 (5e-5) |
| `toro-5` | 2.54 | 1.55 | 0.903 |
| `stationary-contact` | 4.38e-1 (1e-4) | 2.41e-1 (3e-5) | 1.15e-1 (7e-6) |
| `leblanc` | 3.60e-1 (1e-7) | 1.41e-1 | 7.58e-2 |
| `slow-shock` | 1.15 | 1.74e-1 | 1.49e-1 |
| `lax` | 1.38e-1 | 6.64e-2 | 3.21e-2 |
| `modified-sod` | 4.91e-2 | 3.17e-2 | 1.54e-2 |

Where no floor energy is given it is at round-off ($10^{-13}$ or less).
Before these options, `toro-3`, `toro-4`, `stationary-contact` and `leblanc`
failed in the first step with every regularization.

Which ingredient does what, at 400 cells (L1 density error, or how the run
fails):

| Configuration | `toro-3` | `stationary-contact` | `leblanc` | `sod` |
|---|---|---|---|---|
| `viscous-regularization`, state coordinates | overflow | overflow | overflow | 1.18e-2 |
| `viscous-regularization`, energy coordinates + floor | 0.245 (floor 1.2e-3) | 0.247 (8.7e-4) | $\rho < 0$ | 1.15e-2 |
| `graph-viscosity`, state coordinates | overflow | overflow | overflow | 1.19e-2 |
| `graph-viscosity`, energy coordinates, no floor | $e < 0$ | $e < 0$ | 7.6e-2 | 1.19e-2 |
| `graph-viscosity`, energy coordinates + floor | 0.154 (2e-4) | 0.115 (7e-6) | 7.6e-2 | 1.19e-2 |
| same with WENO5 transport | 0.175 | 0.129 | $\rho < 0$ | 1.19e-2 |

Each ingredient answers one failure: energy coordinates the overflow, the
graph viscosity the density (Theorem 1's condition (D)), and the floor the
remaining entropy undershoots of the LP transport in energy coordinates.

## Open problems

- **A floor-free IDP step.** Choose the graph viscosity per face large
  enough that the bar states of the step in energy coordinates, perturbed by
  the difference between the LP fluxes and $\tfrac12(F_i + F_j)$, are
  admissible ("greedy" viscosity). Any face admits such a value, since the
  bar state tends to $\tfrac12(U_i + U_j)$ as the viscosity grows. That gives
  an energy-exact IDP step with no floor; it needs the LP face fluxes in the
  metric bracket.
- **High order.** Blend the graph viscosity with the low-dissipation
  regularization (or WENO transport with less viscosity) face by face, with
  the blending factor computed in `prepare()` so that the provisional state
  satisfies the linear constraints of $\mathcal A$. A face-wise convex
  combination of two metric brackets with frozen weights is again a metric
  bracket, so this keeps the structure. In $(\rho, s)$ the constraints are linear,
  so the factors have closed forms.
- **Toro 5 and the slow shock** run but with large errors, as with every
  coefficient; they are not invariant-domain problems.

## References

- E. Tadmor, A minimum entropy principle in the gas dynamics equations,
  *Appl. Numer. Math.* 2 (1986) 211–219.
- J.-L. Guermond and B. Popov, Viscous regularization of the Euler equations
  and entropy principles, *SIAM J. Appl. Math.* 74 (2014) 284–305.
- J.-L. Guermond and B. Popov, Invariant domains and first-order continuous
  finite element approximation for hyperbolic systems, *SIAM J. Numer. Anal.*
  54 (2016) 2466–2489.
- J.-L. Guermond, M. Nazarov, B. Popov and I. Tomas, Second-order invariant
  domain preserving approximation of the Euler equations using convex
  limiting, *SIAM J. Sci. Comput.* 40 (2018) A3211–A3239.
- X. Zhang and C.-W. Shu, On positivity-preserving high order discontinuous
  Galerkin schemes for compressible Euler equations on rectangular meshes,
  *J. Comput. Phys.* 229 (2010) 8918–8934.
- D. Kuzmin, R. Löhner and S. Turek (eds.), *Flux-Corrected Transport*,
  Springer (2012).
