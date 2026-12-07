# Bound-preserving energy conservation

The [invariant-domain page](invariant-domains.md) makes the semi-discrete LP
Euler scheme keep $\rho > 0$ and the minimum entropy principle, and steps it
with explicit Runge–Kutta methods in energy coordinates. The
energy-conserving collocation integrator ([time integration](time-integration.md))
does not: it iterates in $(\rho, m, s)$ and fails in the first step of Toro's
test 3 and LeBlanc's tube. This page asks whether an energy-conserving time
integrator can keep the solution in the invariant domain whenever the
semi-discrete scheme does, and how.

## Summary

| Question | Answer |
|---|---|
| What can "the semi-discrete scheme preserves the domain" transfer to a time integrator? | Only the **forward Euler property**: $U + \tau F(U) \in \mathcal A$ for $U \in \mathcal A$ and $0 \le \tau \le \tau_{FE}$. Strong-stability-preserving (SSP) theory transfers it to every method whose steps are convex combinations of forward Euler steps, under $\Delta t \le C\,\tau_{FE}$ with the method's SSP coefficient $C$. Forward invariance of the ODE alone transfers to no method of order above one. |
| Can the existing state-coordinate integrator be made bound preserving? | Not with a proof. It is not a Runge–Kutta method (no Runge–Kutta method conserves a non-quadratic invariant such as $H(\rho, m, s)$), its graph-viscosity tendency is evaluated with path-averaged entropy variables, which breaks the dominance argument of the IDP theorem, and for Euler its energy is exact only up to quadrature error ([obstructions](#why-the-state-coordinate-method-cannot-be-certified)). |
| What works? | Implicit Runge–Kutta methods with $C > 0$ **in energy coordinates** $(\rho, m, E)$. There $H = \sum_i E_i$ is linear, so every Runge–Kutta method conserves it exactly and cell by cell, and the Cohen–Hairer collocation methods reduce to classical collocation. The implicit midpoint rule (Gauss, $s = 1$) and the trapezoidal rule (Lobatto IIIA, $s = 2$) have $C = 2$; the two-stage third-order SSP SDIRK method has $C = 1 + \sqrt 3$ ([Theorem 2](#thm-ssp)). |
| And the nonlinear solver? | Newton or Picard iterates can leave $\mathcal A$ even when the solution is inside. The **SSP fixed-point iteration** (`solver: ssp`) reads the Shu–Osher form as a fixed-point map: every iterate is a convex combination of the old state and forward Euler steps of size $\Delta t / C$, so every iterate is in $\mathcal A$ and has exactly the old energy whenever $\Delta t \le C\tau_{FE}$ ([Theorem 3](#thm-iteration)). It converges at a rate $1 - \min_i v_i$ ($\tfrac12$ for the midpoint rule) when the forward Euler map is nonexpansive. |
| What can't be had? | Order above 2 with $C > 0$ in the collocation family (Gauss $s \ge 2$ and Lobatto IIIA $s \ge 3$ have negative coefficients, $C = 0$); unconditional bound preservation at any order above one (Spijker); a per-step sign of the entropy production in energy coordinates, which the state-coordinate method has. Implicit methods buy only the constant $C$ in the step size, at the cost of a nonlinear solve. |
| Does the LP scheme have the forward Euler property in energy coordinates? | Not provably: the invariant-domain theorem holds in state coordinates, and explicit methods in energy coordinates need the entropy floor on Toro 3, 4 and the stationary contact. So the guarantee of Theorem 3 is conditional, and an iterate that leaves $\mathcal A$ stops the run with a message (or the floor is used). |
| Measured | Without any floor, the midpoint rule with the SSP iteration runs Toro 3 up to CFL 0.4, Toro 4, the stationary contact, LeBlanc and Sod up to at least 0.8, where forward Euler and SSPRK3 in energy coordinates reach negative internal energy beyond 0.1 to 0.2 on the strong problems; energy is exact to round-off and the global minimum entropy principle holds ([results](#numerical-results)). |

## What transfers from the semi-discrete scheme

Write the semi-discrete scheme as $\dot U = F(U)$, in whichever coordinates
the integrator works, and let $\mathcal A$ be a closed convex set. Two
properties of $F$ are commonly called "preserving $\mathcal A$":

1. **Forward invariance**: solutions of the ODE starting in $\mathcal A$ stay
   in it (the tangent condition on $\partial\mathcal A$).
2. **The forward Euler property**: there is $\tau_{FE} > 0$ with
   $U + \tau F(U) \in \mathcal A$ for all $U \in \mathcal A$ and
   $0 \le \tau \le \tau_{FE}$.

Only the second is a property a time integrator can inherit. A Runge–Kutta
method $(A, b)$ with SSP coefficient $C > 0$ can be written in Shu–Osher form
as nonnegative combinations of forward Euler steps of size $\Delta t / C$
(Ferracina and Spijker 2004, Higueras 2005), and inherits the forward Euler
property for $\Delta t \le C\tau_{FE}$. $C$ is the largest $r$ such that,
with $K = \begin{pmatrix} A & 0 \\ b^T & 0\end{pmatrix}$, the matrix $I + rK$
is invertible, $K(I + rK)^{-1} \ge 0$ and $(I + rK)^{-1}e \ge 0$
elementwise (Kraaijevanger 1991). Two consequences matter here:

- $C > 0$ needs $A \ge 0$ and $b \ge 0$. Gauss collocation with $s = 2$
  has $a_{12} = \tfrac14 - \tfrac{\sqrt3}{6} < 0$, Lobatto IIIA with $s = 3$
  has $a_{13} = -\tfrac1{24}$: $C = 0$, so they keep no bound at any step
  size, however small.
- Every method of order above one has finite $C$ (Spijker 1983), and implicit
  methods with $C > 0$ have order at most six. An implicit method buys at most
  a constant factor in the step, never unconditional bound preservation
  (only backward Euler has $C = \infty$).

$\mathcal A = \{\rho > 0,\ s - \sigma_{\min}\rho \ge 0\}$ is convex in both
coordinate systems: it is cut out by linear inequalities in $(\rho, m, s)$,
and in $U = (\rho, m, E)$ it is the superlevel set of the concave function
$s(U) - \sigma_{\min}\rho$. The coordinates differ in which functional is
linear: in $(\rho, m, s)$ the entropy $S = \sum_i s_i$ is linear and the
energy convex; in $(\rho, m, E)$ the energy is linear and the entropy
concave.

## Why the state-coordinate method cannot be certified

The `energy-conserving` method in $(\rho, m, s)$ (Cohen and Hairer 2011)
solves $x_1 = x_0 + \Delta t\,\big(J(Y)\bar g + M(Y; \bar g)\,\sigma\big)$
with the path average $\bar g = \int_0^1 \nabla H(x_0 + \tau(x_1 - x_0))\,d\tau$
($s = 1$). Four things stand in the way of a bound-preservation theorem:

1. **It is not a Runge–Kutta method.** No Runge–Kutta method conserves every
   cubic or non-polynomial invariant (Calvo, Iserles and Zanna 1997), and
   $H(\rho, m, s)$ is exponential in $s$. The SSP framework, which rests on the
   Shu–Osher form, does not apply.
2. **The entropy dominance is lost.** One can still read the step as a forward
   Euler step with frozen data. The LP bracket is linear in the state, so the
   transport of $\rho$ and $s$ is a Crank–Nicolson step with the common
   velocity $\bar u$, which is positive for $\Delta t \le 2\tau_{FE}$. But
   condition (D) of the [IDP theorem](invariant-domains.md#thm-lower) needs
   $v_i\cdot(U_j - U_i) \ge s_j - s_i$, which holds for the entropy variables
   $v_i = v(U_i)$ by concavity. To annihilate $\bar g$ exactly (and so conserve
   energy), the `graph-viscosity` bracket builds its entropy variables from
   $\bar g$, $\bar v = (-\bar B_\rho, -\bar u, 1)/\bar T$, which is not the
   gradient of $s$ at the state being diffused, and the inequality can fail.
3. **Energy is exact only with exact integrals.** For Euler the path average
   needs quadrature (`quadrature_points`), so energy is conserved only to the
   quadrature error.
4. **Its iterates overflow.** The first Newton iterate is the explicit tangent
   step in $s$ ([Proposition 3](invariant-domains.md#prop-tangent) of the IDP page).

## Energy coordinates: exact energy for every Runge–Kutta method

(prop-linear)=
**Proposition 1.** Apply any Runge–Kutta method, explicit or implicit, to the
LP scheme written in $U = (\rho, m, E)$, with
$\dot E_i = B_{\rho,i}\dot\rho_i + u_i\cdot\dot m_i + T_i\dot s_i$ and $s$
recovered cell by cell. Then $\sum_i E_i$ is conserved to round-off, its change
in each cell is a sum of face fluxes, and the Cohen–Hairer collocation method
with nodes $c_i$ is the collocation Runge–Kutta method on the same nodes.

*Proof.* $\sum_i \dot E_i = \langle \nabla H, J\nabla H + M\nabla S\rangle = 0$
for every state, and Runge–Kutta methods conserve linear invariants: the new
energy is the old one plus $\Delta t\sum_j b_j\sum_i \dot E_i(Y_j)$. The flux
form is the telescoping lemma of [Shocks and weak solutions](weak-solutions.md#what-is-exactly-conservative).
$\nabla H$ is constant in these coordinates, so every path average equals
$\nabla H$ and the Cohen–Hairer stage equations become
$K_i = F(x + \Delta t\sum_j a_{ij}K_j)$ with $a_{ij} = \int_0^{c_i} l_j$.
$\square$

Two practical consequences: no quadrature is needed whatever the
nonlinearity of $H$, and the energy does not depend on how accurately the
stage equations are solved, provided the stage derivatives used in the update
are tendencies (the code re-evaluates them at the converged stages after a
Newton solve).

(thm-ssp)=
**Theorem 2 (SSP transfer).** Suppose the LP scheme in energy coordinates has
the forward Euler property on $\mathcal A$ with $\tau_{FE}$. Then the implicit
midpoint and trapezoidal rules ($C = 2$) and `sspirk3` ($C = 1 + \sqrt3$),
applied in energy coordinates, keep $\mathcal A$ for
$\Delta t \le C\tau_{FE}$, provided the stage equations have a solution in
$\mathcal A$, and conserve energy exactly.

*Proof.* The midpoint rule is $Y = U_0 + \tfrac{\Delta t}{2}F(Y)$,
$U_1 = Y + \tfrac{\Delta t}{2}F(Y)$: a backward Euler step and a forward
Euler step of size $\Delta t/2$. The trapezoidal rule is the same two steps in
the other order. `sspirk3` is the optimal two-stage third-order SDIRK method
of Ketcheson, Macdonald and Gottlieb (2009), $A = \begin{pmatrix}\gamma & 0\\ 1 - 2\gamma & \gamma\end{pmatrix}$,
$b = (\tfrac12, \tfrac12)$, $\gamma = (3 - \sqrt3)/6$. For each, the Shu–Osher
form at $r = C$ writes every stage and the update as a convex combination of
$U_0$ and forward Euler steps of size $\Delta t/C$ from the stages. Energy:
Proposition 1. $\square$

The proviso is the weak point of the classical theory: it assumes a solution
of the implicit equations in $\mathcal A$ without saying how to find one. The
next result replaces it by a constructive statement.

## The SSP fixed-point iteration

With $v = (I + CK)^{-1}e \ge 0$ and $P = CK(I + CK)^{-1} \ge 0$ (rows
$1..s$ for the stages, row $s + 1$ for the update; $v_i + \sum_j P_{ij} = 1$),
define the iteration

$$
Y_i^{k+1} = v_i U_0 + \sum_j P_{ij}\big(Y_j^k + \tfrac{\Delta t}{C}F(Y_j^k)\big),\qquad
U_1^k = v_{s+1}U_0 + \sum_j P_{s+1,j}\big(Y_j^k + \tfrac{\Delta t}{C}F(Y_j^k)\big),
$$

from $Y_i^0 = U_0$. Its fixed points are the Runge–Kutta stages, and then
$U_1^k$ is the Runge–Kutta update. For the midpoint rule,
$Y^{k+1} = \tfrac12 U_0 + \tfrac12\big(Y^k + \tfrac{\Delta t}{2}F(Y^k)\big)$ and
$U_1 = Y + \tfrac{\Delta t}{2}F(Y)$.

(thm-iteration)=
**Theorem 3 (bounds and energy at every iterate).** If the LP scheme in
energy coordinates has the forward Euler property on $\mathcal A$ with
$\tau_{FE} \ge \Delta t / C$, then every iterate $Y_i^k$ and every $U_1^k$ is
in $\mathcal A$ and has exactly the energy of $U_0$, cell changes in flux
form. If moreover $G(U) = U + \tfrac{\Delta t}{C}F(U)$ is Lipschitz on
$\mathcal A$ with constant $L$ in the maximum norm, the iteration converges
for $L\,\rho(P_{\rm st}) < 1$, asymptotically with that factor, where
$P_{\rm st}$ is the stage block of $P$: $\rho = \tfrac12$ for the midpoint
and trapezoidal rules and $\gamma(1 + \sqrt3) = 0.366$ for `sspirk3`.

*Proof.* Induction on $k$. $Y^0 = U_0 \in \mathcal A$. If every $Y_j^k$ is in
$\mathcal A$, each forward Euler step $G(Y_j^k)$ is, by the forward Euler
property, and $Y_i^{k+1}$ and $U_1^k$ are convex combinations of points of the
convex set $\mathcal A$. Each forward Euler step keeps $\sum_i E_i$
(Proposition 1), and the weights sum to one, so every combination has the
energy of $U_0$. The contraction: the difference of two iterates is
$P_{\rm st}$ applied blockwise to differences of $G$, and a nonnegative matrix
has a weighted maximum norm within any $\epsilon$ of its spectral radius.
$\square$

So bound preservation, exact energy and convergence of the solver come
together: whenever forward Euler steps of $\Delta t/C$ are admissible and
nonexpansive, which is what the semi-discrete IDP property means, every
iterate is admissible and energy-exact, and the iteration converges to the
implicit Runge–Kutta solution. A forward Euler step $G$ of a monotone first
order scheme is a convex combination of neighbouring values and nonexpansive
in the maximum norm, so $L \le 1$ and the midpoint iteration contracts by at
least $\tfrac12$ per sweep. Measured: 17 to 26 sweeps per step for a
relative tolerance of $10^{-10}$ on the Riemann problems below.

For `sspirk3` the Shu–Osher form at $r = 1 + \sqrt3$ has
$v = (0.634, 0, 0.134)$: the second stage is a combination of forward Euler
steps of the two stages only. For the trapezoidal rule the first stage is
$U_0$ itself, so its second stage contains a forward Euler step of
$\Delta t/2$ from the old state, as in an explicit method; this is why it
tolerates smaller steps than the midpoint rule below.

## What it means for the LP scheme

The forward Euler property in energy coordinates is what the
[IDP page](invariant-domains.md#energy-coordinates) leaves open: a step in
$U$ stays below the step in $(\rho, m, s)$ in entropy (concavity), and
Theorem 1 there bounds only the latter. The floor-free per-face ("greedy")
graph viscosity proposed there would establish it, and then Theorem 3 gives an
energy-exact, floor-free, bound-preserving implicit method with no further
work. Until then:

- `solver: ssp` without a floor stops with a message when an iterate leaves
  $\mathcal A$, which tells the user that forward Euler steps of
  $\Delta t / C$ are not admissible at that state.
- `entropy_floor: local|global` recovers the stage states with
  $s = \max(s(U), \sigma_{\min}\rho)$, which changes where $F$ is evaluated
  but not the energy of the combination, and floors the new state, the only
  place the floor adds energy (reported as `entropy_floor_energy`).

The **local** minimum entropy principle does not transfer. Its bound
$\sigma_{\min,i}$ is computed from the old state over the cell and its
neighbours, the domain of dependence of one explicit stage; an implicit step
couples every cell, and the forward Euler steps of the iteration start from
stage states, not from the old state. What transfers is the **global**
principle $\sigma \ge \min\sigma(U_0)$, a convex set independent of the
stage. The measurements agree: at CFL 0.6 the `local` floor adds energy
($6\times10^{-5}$ of it on Sod) where the floor-free run keeps the global bound.
So `entropy_floor: global` is the floor that matches the implicit methods.

In practice the condition is far less restrictive than for explicit methods,
because the forward Euler steps of the iteration start from the stage states,
which are averages of old and new states, not from the old state.

## What is lost

- **Per-step entropy production.** In $(\rho, m, s)$ the entropy is linear and
  the state-coordinate method gives $S_1 - S_0 = \Delta t\,\langle\sigma, M\sigma\rangle \ge 0$
  in every step. In energy coordinates $S$ is concave and a step's entropy
  change matches $\Delta t\,\dot S(Y)$ only to $O(\Delta t^3)$; its sign is
  not guaranteed. In the runs below the total entropy never decreased in a
  step, except on the stationary contact, where entropy leaves through the
  outflow boundary.
- **Order.** The collocation family with $C > 0$ stops at order 2; `sspirk3`
  gives order 3. Order 4 with $C > 0$ needs at least three implicit stages
  (optimal SSP SDIRK methods with numerically optimized coefficients).
- **Cost.** One step of the midpoint rule costs 17 to 26 tendency evaluations
  with the SSP iteration against 3 for SSPRK3; it allows two to four times the
  step without a floor. Newton (`solver: newton`) needs fewer evaluations on
  smooth problems but its finite-difference Jacobian action perturbs
  near-vacuum states out of the domain (LeBlanc), and its iterates carry no
  guarantee.

## Alternatives considered

- **Relaxation Runge–Kutta in state coordinates** (Ketcheson 2019, Ranocha et al.
  2020). Take an SSP step $x_0 \to x_1$ and set $x_\gamma = x_0 + \gamma(x_1 - x_0)$
  with $H(x_\gamma) = H(x_0)$. Since $H$ is convex in $(\rho, m, s)$ and
  forward Euler steps raise it ([Proposition 3](invariant-domains.md#prop-tangent)),
  typically $\gamma \in (0, 1]$, so $x_\gamma$ is a convex combination of two
  admissible states and keeps the linear constraints; the entropy production
  keeps its sign because $S$ is linear. But energy is then conserved only
  globally, not in flux form, which the [weak-solution analysis](weak-solutions.md)
  needs, and the stages still overflow on Toro 3.
- **Flux-corrected blending** of a high-order energy-conserving step with a
  low-order bound-preserving one. Both are conservative in flux form, so a
  face-wise blend keeps exact energy; but it needs a low-order step that is
  energy-exact and bound-preserving, which is the greedy viscosity again.
- **A dual discrete gradient in energy coordinates**: average $\nabla S$ along
  the path and build the Poisson bracket so that it annihilates the average,
  mirroring how the state-coordinate method builds the metric bracket from
  $\bar g$. That would restore the per-step entropy production but is not an
  SSP method either.

## Numerical results

Largest CFL number (of 0.1, 0.2, ..., 0.6, 0.8) at which a run completes
without any floor (no negative density or internal energy anywhere), centered
transport and `graph-viscosity`, 100 cells, transmissive ends:

| Problem | forward Euler | SSPRK3 | midpoint | trapezoidal | `sspirk3` |
|---|---|---|---|---|---|
| `toro-3` | 0.1 | 0.1 | 0.4 | 0.2 | 0.3 |
| `toro-4` | 0.2 | 0.2 | $\ge 0.8$ | 0.4 | 0.6 |
| `stationary-contact` | 0.2 | 0.2 | $\ge 0.8$ | 0.5 | 0.6 |
| `leblanc` | 0.2 | 0.4 | $\ge 0.8$ | $\ge 0.8$ | $\ge 0.8$ |
| `sod` | 0.5 | 0.6 | $\ge 0.8$ | $\ge 0.8$ | $\ge 0.8$ |

All explicit columns are in energy coordinates; the implicit ones use the SSP
iteration. In every completed run the energy is exact to round-off (closed
problems, unit tests) and the specific entropy stays above its initial
minimum to $5\times10^{-9}$ (the round-off of recovering the internal energy as
$E - |m|^2/(2\rho)$ in cold, fast gas). The implicit methods' advantage is
larger than their SSP coefficients alone predict, for the reason given above.

At 400 cells (the problems and setup of the
[IDP table](invariant-domains.md#numerical-results)), L1 density error against
the exact solution. The implicit columns use the SSP iteration with no floor
(`rtol` $10^{-10}$); in parentheses the energy the floor added, relative to
the initial energy, where it is above round-off. The last column is the wall
time of the midpoint rule at CFL 0.6 relative to SSPRK3 at 0.3 (single-threaded runs):

| Problem | SSPRK3 + local floor, 0.3 | midpoint, 0.3 | midpoint, 0.6 | `sspirk3`, 0.3 | time, midpoint 0.6 / SSPRK3 |
|---|---|---|---|---|---|
| `sod` | 1.190e-02 | 1.189e-02 | 1.188e-02 | 1.190e-02 | 2.2 |
| `lax` | 3.209e-02 | 3.209e-02 | 3.208e-02 | 3.209e-02 | 3.2 |
| `modified-sod` | 1.536e-02 | 1.536e-02 | 1.534e-02 | 1.536e-02 | 2.9 |
| `toro-1` | 1.292e-02 | 1.292e-02 | 1.290e-02 | 1.292e-02 | 2.2 |
| `toro-2` | 1.895e-02 | 1.894e-02 | 1.892e-02 | 1.894e-02 | 2.6 |
| `toro-3` | 1.537e-01 (2e-04) | 1.530e-01 | $e<0$ | 1.533e-01 | n/a |
| `toro-4` | 1.425e-01 (5e-05) | 1.423e-01 | 1.421e-01 | 1.424e-01 | 3.5 |
| `toro-5` | 9.034e-01 | 9.021e-01 | 8.978e-01 | 9.035e-01 | 3.2 |
| `stationary-contact` | 1.146e-01 (7e-06) | 1.138e-01 | 1.137e-01 | 1.138e-01 | 3.2 |
| `leblanc` | 7.583e-02 | 7.593e-02 | 7.585e-02 | 7.591e-02 | 3.5 |
| `slow-shock` | 1.486e-01 | 1.486e-01 | 1.486e-01 | 1.486e-01 | 2.2 |

The implicit methods without a floor are as accurate as SSPRK3 with it (within
1%, slightly better on Toro 3 and the stationary contact, where the floor
acts), conserve energy exactly, and cost two to three and a half times as
much. Toro 3 at CFL 0.6 reaches negative internal energy in an iterate: the
condition of Theorem 3 fails there.

## References

- E. Hairer, C. Lubich and G. Wanner, *Geometric Numerical Integration*, 2nd ed.,
  Springer (2006), §IV.3 (no Runge–Kutta method conserves all polynomial
  invariants of degree three or more).
- M. P. Calvo, A. Iserles and A. Zanna, Numerical solution of isospectral flows,
  *Math. Comp.* 66 (1997) 1461–1486.
- D. Cohen and E. Hairer, Linear energy-preserving integrators for Poisson
  systems, *BIT* 51 (2011) 91–101.
- J. F. B. M. Kraaijevanger, Contractivity of Runge–Kutta methods, *BIT* 31
  (1991) 482–528.
- M. N. Spijker, Contractivity in the numerical solution of initial value
  problems, *Numer. Math.* 42 (1983) 271–290.
- L. Ferracina and M. N. Spijker, Stepsize restrictions for the total-variation-diminishing
  property in general Runge–Kutta methods, *SIAM J. Numer. Anal.* 42 (2004) 1073–1093.
- I. Higueras, Representations of Runge–Kutta methods and strong stability
  preserving methods, *SIAM J. Numer. Anal.* 43 (2005) 924–948.
- D. I. Ketcheson, C. B. Macdonald and S. Gottlieb, Optimal implicit strong
  stability preserving Runge–Kutta methods, *Appl. Numer. Math.* 59 (2009) 373–392.
- S. Gottlieb, D. I. Ketcheson and C.-W. Shu, *Strong Stability Preserving
  Runge–Kutta and Multistep Time Discretizations*, World Scientific (2011).
- D. I. Ketcheson, Relaxation Runge–Kutta methods: conservation and stability
  for inner-product norms, *SIAM J. Numer. Anal.* 57 (2019) 2850–2870.
- H. Ranocha, M. Sayyari, L. Dalcin, M. Parsani and D. I. Ketcheson, Relaxation
  Runge–Kutta methods: fully discrete explicit entropy-stable schemes for the
  compressible Euler and Navier–Stokes equations, *SIAM J. Sci. Comput.* 42
  (2020) A612–A638.
