# One scheme for compressible Euler, in two variants

This page collects the design of the Lie–Poisson scheme for compressible
Euler with a general equation of state: which choices are made, why they
cannot be made independently, and what the scheme does on every
one-dimensional test problem of the repository. The parts are described in
detail on [Discrete brackets](discrete-brackets.md); the question whether
the scheme converges to the right shocks is on
[Weak solutions](weak-solutions.md).

## Summary

The scheme works in the predicted variables $(\rho, m, s)$ and advances
them with explicit Runge–Kutta steps. It has two variants, which differ
only on faces that the flow expands.

- **Transport (Lie–Poisson bracket).**
  {ref}`Gibbs–Duhem face values <gibbs-duhem-face-means>`. Mass, momentum
  and energy are conserved with local face fluxes, and a constant specific
  entropy stays constant.
- **Dissipation (metric bracket).** The
  {ref}`Guermond–Popov flux with a step-free convex limiter <guermond-popov-target>`.
  It keeps the density positive and the specific entropy above its local
  minimum.
- **Variant A, fully conservative.** The two parts above on every face.
- **Variant B, expanding faces.** Where the velocity expands a face, the
  upwinding moves into the Lie–Poisson bracket (bounded WENO5 face values)
  and the face carries no dissipation from the target
  ({ref}`expanding_faces <expanding-faces>`). Rarefactions are then not
  heated, and momentum is conserved only up to a defect on those faces,
  which is bounded per face.

The tradeoff in numbers, at 400 cells: on the double rarefaction (Toro's
test 2) B halves the velocity error of A (2.62e-2 to 1.41e-2) and lowers
the pressure error by 30%. On Sod's tube the total momentum of B is off by
2.9e-4 (0.16% of the momentum gained), where that of A is exact to
round-off; the defect falls at first order under refinement.

Of the 38 one-dimensional problems, both variants run the same 24. At 400
cells the density error of B lies between 22% below and 0.6% above that of
A. Neither variant runs the 14 strongest ones at CFL 0.3 (Toro's tests 3, 4 and 5, LeBlanc's tube, the stationary
contact, Noh's problems and others, [listed below](#what-fails-and-why)).
They fail in the first steps because of the explicit entropy update, not
because of the spatial scheme: with the
{ref}`energy-conserving step and its limited sweeps <bounded-energy-conserving-step>`
in place of SSPRK3, still in $(\rho, m, s)$, all 38 run
([below](#what-fails-and-why)).

## Choices

| Question | Choice | Consequence |
|---|---|---|
| Variables | $(\rho, m, s)$ with explicit Runge–Kutta steps. No energy coordinates and no entropy floor. | The constraints of the invariant domain ($\rho \ge 0$, $s \ge \sigma_{\min}\rho$) are linear, so the limiter has a closed form. A constant specific entropy holds to round-off. |
| Local energy conservation | Semi-discretely, for any Runge–Kutta method. | Both variants have a local energy flux. The fully discrete energy defect of SSPRK3 is third order in the step. The energy-conserving step with `solver: sweeps` conserves the energy to round-off in these variables; it is an option of the time integrator. |
| Constant specific entropy | A requirement on the transport only. The metric bracket necessarily produces entropy. | Both variants meet it exactly. |
| Limiter of the metric bracket | Step-free: from each cell's CFL budget, with no time step in the bracket. | The bracket depends on the state alone, and the bounds hold for every step up to the budget. |
| Conservative form (Lax–Wendroff) | Kept on every face by A; given up by B on expanding faces. | A needs no assumption on a momentum defect. B has one, bounded per face. |
| A or B | A is the default; B is the option `expanding_faces` of the `lie-poisson` bracket. | One code path: B is A with the option. |

## The scheme

### One decision per face

Every face flux of a density $a$ is a centered part plus an upwind
correction,

$$
\hat a_f\,\bar u_f \;=\; \underbrace{a^{GD}_f\,\bar u_f}_{\text{centered, exactly conservative}}
\;-\; \underbrace{W_f\,[a]_f}_{\text{upwind correction}} ,
$$

and the only real choice is which bracket carries the correction.

- **In the metric bracket** it is a diffusive flux of $(\rho, m, E)$, and
  the energy it moves is paid by heat. Mass, momentum and energy stay in
  flux form and entropy is produced. Shocks need this.
- **In the Lie–Poisson bracket** it changes the frozen face values of the
  transport and, through the adjoint, of the pressure force. It produces no
  entropy, but the force is no longer a difference of face fluxes, so
  momentum is not conserved. Rarefactions are isentropic, so this is the
  right place for them.

The reconstruction and the bound limiter of the Lie derivative, and the
coefficient and the limiter of the metric bracket, are this one decision
and the size of the correction on each side.

### Transport: Gibbs–Duhem face values

On a face between cells $A$ and $B$ the face values of $\rho$, $s$ and $m$
satisfy a discrete Gibbs–Duhem relation, with $\mu = B_\rho + |u|^2/2$, $T$
and $u$ from the frozen energy gradient:

$$
\hat\rho_f\,[\mu]_f + \hat s_f\,[T]_f = [p]_f,\qquad \hat m_f = \hat\rho_f\,\bar u_f .
$$

- The values are line integrals of $\rho = \partial p/\partial\mu$ and
  $s = \partial p/\partial T$ along the straight path in $(\mu, T)$ between
  the two cells, with adaptive Gauss quadrature across strong jumps.
- The remaining quadrature error is removed by a correction of
  $(\hat\rho_f, \hat\sigma_f)$ with $\hat s_f = \hat\sigma_f\hat\rho_f$.
  Between cells of equal specific entropy it changes $\hat\rho_f$ alone, so
  $\hat s_f = \sigma\hat\rho_f$ and the transport keeps a constant specific
  entropy constant.
- With these values the pressure force telescopes, and the bracket is a
  difference of face fluxes for mass, momentum and energy. In $n$
  dimensions, with $U_f$ the centered normal face velocity times the face
  area,

$$
F_\rho = \hat\rho_f U_f,\qquad
F_m = \hat\rho_f\,\bar u\,U_f + \bar p\,|f|\,\nu,\qquad
F_E = \big(\hat\rho_f(\bar B + |\bar u|^2) + \hat s_f\,\bar T\big)U_f - \tfrac14|f|\,[u_n]\,[p] .
$$

This is Tadmor's entropy-conservative two-point flux in $(\rho, m, E)$ for
these face values. The bracket conserves the entropy exactly, so every
result for "entropy-conservative flux plus dissipation" applies to it.

### Dissipation: Guermond–Popov target with a step-free convex limiter

The metric bracket is the common diffusion of $(\rho, m, E)$ (the viscous
regularization with the full stress) with one flux correction. Its flux
through a face is

$$
c_f\,\big(F_c - F^{*} - |f|\,W_f\,[U]_f\big),\qquad
W_f = c_{\max}\max(|u| + c),\qquad
c_f = 1 - \theta_f\,(1 - c_{H,f}) .
$$

- $F_c$ is the mean of the two cells' Euler fluxes and $F^*$ the flux of
  the Lie–Poisson bracket. At $c_f = 1$ the two brackets together are the
  local Lax–Friedrichs scheme of Guermond and Popov. At $c_f = 0$ only the
  entropy-conservative flux is left.
- $c_H$ is the high-order target. Two are implemented: the wave-speed
  viscosity times a second-difference sensor of $\rho$, $p$ and the Mach
  number, and the entropy viscosity.
- $\theta_f$ is the convex limiter: the largest factor in $[0, 1]$ for
  which a forward-Euler stage keeps $\rho \ge 0$ and
  $s \ge \sigma_{\min}\rho$ in both cells of the face, with $\sigma_{\min}$
  the smallest specific entropy of a cell and its face neighbours. Both
  constraints are linear in $(\rho, m, s)$, so $\theta_f$ has a closed form.
- The limiter uses no time step. It is computed for the largest step
  $\tau_i$ that the low-order scheme allows in each cell,
  $\tau_i\sum_{f\in\partial i} 2\,|f|\,W_f = |\text{cell}_i|$, and it holds
  for every smaller step. In one dimension with $c_{\max} = 1/2$ the budget
  is a CFL number of $1/2$, and $1/(2n)$ in $n$ dimensions.

### Time step

Explicit strong-stability-preserving Runge–Kutta (SSPRK3) in
$(\rho, m, s)$. The entropy is advanced by the bracket's own rate,
$s_t = (E_t - B\rho_t - u\cdot m_t)/T$. Semi-discretely the energy is
conserved with the local flux above; with SSPRK3 the fully discrete energy
defect is third order in the step.

The alternative is the average vector field step with
{ref}`limited sweeps <bounded-energy-conserving-step>`
(`method: energy-conserving`, `solver: sweeps`). It stays in
$(\rho, m, s)$, takes the entropy of each cell from the cell's energy
balance, conserves mass, momentum and energy to round-off in every sweep,
and applies the convex limiter to the step itself. Three sweeps cost about
as much as SSPRK3.

### Variant B: upwinding on expanding faces

A compression indicator from the frozen velocity decides, face by face,
where the correction goes. With $\nu$ the unit normal from cell $A$ to cell
$B$, $\bar c$ the mean sound speed and $w$ the key `width` (default 0.1):

$$
\chi_f = 1 - \operatorname{clamp}\Big(\frac{-(u_A - u_B)\cdot\nu_f}{w\,\bar c_f},\,0,\,1\Big),
$$

$$
\hat\rho_f = \chi_f\hat\rho_f^{GD} + (1-\chi_f)\rho_f^{w},\qquad
\hat s_f = \chi_f\hat s_f^{GD} + (1-\chi_f)s_f^{w},\qquad
\hat m_f = \hat\rho_f\,\bar u_f,\qquad
c_{H,f} \to \chi_f\,c_{H,f} .
$$

- Compressed faces ($\chi = 1$) are exactly variant A, so shocks keep the
  Gibbs–Duhem values and the exact pressure flux.
- Faces that expand by more than $w$ mean sound speeds take upwind-biased
  values $\rho^w$, $s^w$ and no dissipation from the target. The convex
  limiter can still restore dissipation.
- The upwind-biased values are DecLib++'s WENO5 reconstructions with its
  positivity bound. The entropy is reconstructed as a mixing ratio of the
  density with the local ratio bounds, so cells of equal specific entropy
  give $s^w = \sigma\rho^w$.
- The indicator is a ramp and not a sharp switch at $[u_n] = 0$. With a
  sharp switch round-off picks the face values in uniform flow, and more
  than half of the faces of a shock tube are upwinded. With $w > 0$ the
  velocity difference of a smooth flow is $O(h)$, so B tends to A under
  refinement except where a rarefaction is not resolved.
- **The momentum defect of a face is bounded.** Upwind values leave the
  force $\rho^w_f[\mu] + s^w_f[T]$ in place of $[p]$. $\chi_f$ is lowered
  only as far as

  $$
  (1 - \chi_f)\,\big|\rho^w_f[\mu] + s^w_f[T] - [p]\big| \;\le\;
  \beta\,\bar\rho_f\,\bar c_f\,\big(-(u_A - u_B)\cdot\nu_f\big),
  $$

  with $\beta$ the key `defect_bound` (default 0.5): the defect stays below
  a fraction of the acoustic momentum flux of the expansion that the face
  resolves. In a rarefaction the defect is second order in the jumps and
  the budget first order, so the bound is inactive there. At a contact the
  jumps of $\mu$ and $T$ are large and $[p]$ is small, and the velocity
  wiggles of a computed contact expand some of its faces: there the bound
  returns the face to the Gibbs–Duhem values. Without it B fails on the
  contact of density ratio 100 in the second step.
- The momentum face value is not upwinded.

## The two variants against the goals

| Goal | Variant A | Variant B |
|---|---|---|
| Lax–Wendroff (conservative form) | Mass, momentum and energy are in flux form semi-discretely. No assumption on a defect is needed. | Mass and energy are in flux form. Momentum has a defect on expanding faces, bounded per face and measured at first order in $h$ in total. No theorem. |
| Local energy conservation | Yes, semi-discretely, with the flux $F_E$ above. | Yes, semi-discretely, with $\hat\rho_f[\mu] + \hat s_f[T]$ in place of $[p]$ in $F_E$. |
| Invariant domain | $\rho \ge 0$ and $s \ge \sigma_{\min}\rho$ to round-off with the convex limiter, as long as $W$ bounds the wave speeds of the face. | The same on compressed faces. Not proved on cells with expanding faces. Measured: no failure of the low-order bounds in the runs with the sensor. |
| 1D Riemann problems | See the results. | See the results. Better where the flow expands. |
| Constant specific entropy (transport) | Exact. | Exact, for every $\chi$. |
| Other advected quantities (MHD, Euler–Maxwell, GPR) | Needs a discrete chain rule for each advected form. | The upwinding works for any face values without change. |

Unit tests check, for both variants in 1D and 2D, that the bracket is skew,
that energy is conserved and that mass and energy are in flux form; in 1D,
that a constant specific entropy stays constant across density jumps of
$10^3$; for A in 1D and 2D, the flux form of momentum and the limiter's
bounds; and for B, that the momentum defect of every face is within its
budget.

## Why the tradeoff cannot be avoided

Three structural results fix the shape of the scheme.

1. **The Gibbs–Duhem relation leaves no room for upwinding in the
   Lie–Poisson bracket.** Momentum is in flux form exactly when the
   relation holds on every face. It pins the density face value in
   homentropic flow ($\hat\rho_f = [p]/[h]$, a centered mean) and the mixing
   ratio at a contact (the isobaric mean). So exact momentum conservation
   and entropy-neutral upwinding exclude each other face by face. This is
   why B must give up one of them where it upwinds.
2. **The heating of the double rarefaction is the price of exact
   conservation.** Any dissipative coupling of the two center cells turns
   their relative kinetic energy into heat. Only upwinding in the skew
   bracket avoids it. This is why A keeps the heating of Toro's test 2 and
   B does not.
3. **Explicit, exactly energy conserving, exactly homentropic: pick two.**
   In $(\rho, m, s)$ with explicit steps the specific entropy is exact and
   the energy is conserved semi-discretely. Its cost is the failure on very
   strong pressure jumps [described below](#what-fails-and-why).

## Results

### A against B on the classic problems

400 cells, SSPRK3 at CFL 0.3, sensor as high-order target with the convex
limiter. L1 errors of $\rho$ / $u$ / $p$; the momentum error is the largest
difference between the total momentum and the boundary pressure balance.

| Problem | A | B ($w = 0.1$) | B ($w = 0$) | Momentum error of B ($w = 0.1$) |
|---|---|---|---|---|
| Toro 2 | 7.25e-3 / 2.62e-2 / 4.15e-3 | 6.33e-3 / 1.41e-2 / 2.90e-3 | 6.15e-3 / 1.43e-2 / 2.80e-3 | cancels by symmetry |
| Sod | 6.71e-3 / 6.66e-3 / 3.63e-3 | 6.43e-3 / 6.15e-3 / 3.31e-3 | 6.11e-3 / 6.49e-3 / 3.48e-3 | 2.9e-4 |
| Lax | 2.71e-2 / 1.12e-2 / 1.33e-2 | 2.71e-2 / 1.05e-2 / 1.24e-2 | 2.63e-2 / 1.12e-2 / 1.31e-2 | 4.5e-4 |
| Modified Sod | 8.74e-3 / 6.33e-3 / 3.25e-3 | 8.57e-3 / 6.02e-3 / 2.95e-3 | 7.93e-3 / 5.62e-3 / 2.74e-3 | 1.2e-4 |
| Toro 1 | 7.29e-3 / 6.74e-3 / 3.74e-3 | 7.02e-3 / 6.25e-3 / 3.42e-3 | 6.66e-3 / 6.61e-3 / 3.61e-3 | 2.9e-4 |

- **Momentum.** The total momentum of A agrees with the boundary pressure
  balance to 1e-11 or better. The error of B on Sod's tube is 1.2e-3,
  5.8e-4, 2.9e-4 and 1.5e-4 at 100, 200, 400 and 800 cells, of 0.18 gained
  by $t = 0.2$: it falls at first order. Without the bound on the defect it
  is 2.3 times larger.
- **Width.** The sharp switch ($w = 0$) lowers the density errors by a
  further 3 to 7% and gives back the gain in velocity and pressure on Sod's
  and Lax's tubes. With $w = 1$ most of the gain on Toro 2 is lost (7.7e-3 /
  1.70e-2 / 3.7e-3).
- **Reconstruction.** First-order upwind values in place of WENO5 make
  Toro 2 worse than A (density 1.16e-2).
- **Contact of density ratio 100.** B: 2.24 / 2.8e-4 / 1.7e-3 with a
  momentum error of 1.1e-2 (of a total momentum of about 26). A: 2.56 /
  6.8e-4 / 3.5e-3.
- **Bounds.** The count of cells whose low-order update leaves the
  invariant set is zero in every run of the table. With the entropy
  viscosity as target, B had one such cell once on Lax's tube.

### All 38 one-dimensional problems

The problems of `tools/riemann/problems.toml` and `problems-general.toml`
(see [Reference solutions](../user-guide/reference-solutions.md)) with
both variants at 100, 200 and 400 cells, CFL 0.3, with the sensor and with
the entropy viscosity as high-order target. These are the verification
studies
[`euler-riemann-conservative`](../verification/generated/euler-riemann-conservative.md)
(A) and
[`euler-riemann-expanding-faces`](../verification/generated/euler-riemann-expanding-faces.md)
(B), whose pages hold the solution profiles and the observed orders. Values
are L1 errors against the exact cell averages, or against the fine-grid
reference where the problem has no exact solution; "fail" marks a run that
stopped.

**Second-difference sensor as high-order target.** L1 error of $\rho$ at 100, 200 and 400 cells.

| Problem | A, 100 | A, 200 | A, 400 | B, 100 | B, 200 | B, 400 |
|---|---|---|---|---|---|---|
| contact-100 | 5.41e0 | 3.84e0 | 2.56e0 | 4.76e0 | 3.27e0 | 2.24e0 |
| jwl-shock-tube | 1.09e1 | 7.47e0 | 5.39e0 | 1.11e1 | 7.42e0 | 5.37e0 |
| lax | 5.43e-2 | 3.85e-2 | 2.71e-2 | 5.46e-2 | 3.86e-2 | 2.71e-2 |
| mie-gruneisen-shock-tube | fail | fail | fail | fail | fail | fail |
| modified-sod | 1.95e-2 | 1.28e-2 | 8.74e-3 | 1.87e-2 | 1.23e-2 | 8.57e-3 |
| nasg-water-shock-tube | 1.17e1 | 7.56e0 | 4.92e0 | 1.13e1 | 7.41e0 | 4.89e0 |
| noh-stiffened | 1.45e-2 | 7.48e-3 | 3.64e-3 | 1.45e-2 | 7.48e-3 | 3.64e-3 |
| shock-contact-shock | 2.50e-2 | 1.42e-2 | 9.53e-3 | 2.50e-2 | 1.42e-2 | 9.59e-3 |
| shu-osher | 1.36e0 | 1.30e0 | 9.73e-1 | 1.36e0 | 1.30e0 | 9.72e-1 |
| slow-shock | 2.86e-2 | 1.31e-2 | 5.87e-3 | 2.86e-2 | 1.31e-2 | 5.87e-3 |
| sod | 1.58e-2 | 1.04e-2 | 6.71e-3 | 1.45e-2 | 9.81e-3 | 6.43e-3 |
| sod-galilean | 1.50e-2 | 9.83e-3 | 6.16e-3 | 1.48e-2 | 9.33e-3 | 5.96e-3 |
| sod-gamma-3 | 2.42e-2 | 1.61e-2 | 1.12e-2 | 2.20e-2 | 1.54e-2 | 1.08e-2 |
| sod-gamma-5-3 | 1.93e-2 | 1.24e-2 | 8.38e-3 | 1.78e-2 | 1.19e-2 | 8.08e-3 |
| sod-gamma-6-5 | 1.21e-2 | 7.14e-3 | 4.46e-3 | 1.07e-2 | 6.74e-3 | 4.10e-3 |
| stationary-shock-m2 | 2.40e-2 | 1.23e-2 | 6.16e-3 | 2.40e-2 | 1.23e-2 | 6.16e-3 |
| titarev-toro | 9.39e-2 | 1.85e-1 | 2.21e-1 | 9.39e-2 | 1.85e-1 | 2.21e-1 |
| toro-1 | 1.73e-2 | 1.09e-2 | 7.29e-3 | 1.58e-2 | 1.03e-2 | 7.02e-3 |
| toro-2 | 2.03e-2 | 1.19e-2 | 7.25e-3 | 1.73e-2 | 1.06e-2 | 6.33e-3 |
| vacuum-generation | 1.95e-2 | 1.51e-2 | 1.35e-2 | 1.68e-2 | 1.30e-2 | 1.05e-2 |
| vdw-bzt | 7.15e-3 | 4.46e-3 | 2.74e-3 | 6.47e-3 | 4.05e-3 | 2.60e-3 |
| vdw-shock-tube | 1.97e-2 | 1.13e-2 | 6.50e-3 | 1.83e-2 | 1.06e-2 | 6.11e-3 |
| water-expansion | 2.72e0 | 1.76e0 | 1.12e0 | 2.59e0 | 1.70e0 | 1.09e0 |
| water-shock-tube | 1.15e1 | 7.61e0 | 4.72e0 | 1.14e1 | 7.58e0 | 4.68e0 |

L1 errors of $u$ and $p$ at 400 cells, same target.

| Problem | A, u | A, p | B, u | B, p |
|---|---|---|---|---|
| contact-100 | 6.76e-4 | 3.48e-3 | 2.76e-4 | 1.67e-3 |
| jwl-shock-tube | 1.37e0 | 4.05e0 | 1.29e0 | 3.74e0 |
| lax | 1.12e-2 | 1.33e-2 | 1.05e-2 | 1.24e-2 |
| mie-gruneisen-shock-tube | fail | fail | fail | fail |
| modified-sod | 6.33e-3 | 3.25e-3 | 6.02e-3 | 2.95e-3 |
| nasg-water-shock-tube | 2.29e0 | 4.87e6 | 2.23e0 | 4.74e6 |
| noh-stiffened | 4.89e-3 | 1.46e-2 | 4.89e-3 | 1.46e-2 |
| shock-contact-shock | 2.72e-3 | 4.13e-3 | 2.72e-3 | 4.13e-3 |
| shu-osher | 2.74e-1 | 1.64e0 | 2.73e-1 | 1.64e0 |
| slow-shock | 7.55e-3 | 1.59e-2 | 7.55e-3 | 1.59e-2 |
| sod | 6.66e-3 | 3.63e-3 | 6.15e-3 | 3.31e-3 |
| sod-galilean | 7.08e-3 | 4.08e-3 | 6.59e-3 | 3.90e-3 |
| sod-gamma-3 | 6.04e-3 | 4.52e-3 | 5.49e-3 | 4.06e-3 |
| sod-gamma-5-3 | 6.28e-3 | 3.77e-3 | 5.85e-3 | 3.45e-3 |
| sod-gamma-6-5 | 6.37e-3 | 3.44e-3 | 5.92e-3 | 3.05e-3 |
| stationary-shock-m2 | 4.84e-3 | 9.73e-3 | 4.84e-3 | 9.73e-3 |
| titarev-toro | 5.21e-2 | 9.61e-2 | 5.21e-2 | 9.61e-2 |
| toro-1 | 6.74e-3 | 3.74e-3 | 6.25e-3 | 3.42e-3 |
| toro-2 | 2.62e-2 | 4.15e-3 | 1.41e-2 | 2.90e-3 |
| vacuum-generation | 5.01e-2 | 7.47e-3 | 7.01e-2 | 5.72e-3 |
| vdw-bzt | 3.74e-3 | 1.80e-3 | 3.57e-3 | 1.71e-3 |
| vdw-shock-tube | 8.79e-3 | 1.07e-2 | 8.26e-3 | 9.96e-3 |
| water-expansion | 1.62e0 | 2.46e6 | 1.58e0 | 2.41e6 |
| water-shock-tube | 2.85e0 | 6.32e6 | 2.80e0 | 6.22e6 |

**Entropy viscosity as high-order target.** L1 error of $\rho$ at 100, 200 and 400 cells.

| Problem | A, 100 | A, 200 | A, 400 | B, 100 | B, 200 | B, 400 |
|---|---|---|---|---|---|---|
| contact-100 | 4.18e0 | 2.36e0 | 1.25e0 | 3.77e0 | 2.06e0 | 1.14e0 |
| jwl-shock-tube | 6.52e0 | 4.30e0 | 2.73e0 | 6.30e0 | 4.20e0 | 2.63e0 |
| lax | 2.86e-2 | 1.87e-2 | 1.12e-2 | 2.78e-2 | 1.84e-2 | 1.08e-2 |
| mie-gruneisen-shock-tube | 2.62e1 | 1.51e1 | 8.78e0 | 2.65e1 | 1.51e1 | 8.76e0 |
| modified-sod | 1.40e-2 | 7.75e-3 | 4.47e-3 | 1.34e-2 | 7.37e-3 | 4.33e-3 |
| nasg-water-shock-tube | 7.17e0 | 4.10e0 | 2.26e0 | 7.06e0 | 4.05e0 | 2.24e0 |
| noh-stiffened | 1.35e-2 | 7.31e-3 | 3.38e-3 | 1.35e-2 | 7.32e-3 | 3.38e-3 |
| shock-contact-shock | 2.37e-2 | 1.24e-2 | 6.30e-3 | 2.36e-2 | 1.23e-2 | 6.34e-3 |
| shu-osher | 1.02e0 | 8.97e-1 | 6.72e-1 | 1.00e0 | 8.96e-1 | 6.68e-1 |
| slow-shock | 1.39e-1 | 5.12e-2 | 7.08e-2 | 2.22e-2 | 1.31e-2 | 6.41e-3 |
| sod | 1.28e-2 | 7.42e-3 | 4.16e-3 | 1.24e-2 | 7.26e-3 | 4.13e-3 |
| sod-galilean | 1.40e-2 | 8.44e-3 | 4.84e-3 | 1.41e-2 | 8.24e-3 | 4.72e-3 |
| sod-gamma-3 | 1.36e-2 | 7.70e-3 | 4.43e-3 | 1.34e-2 | 7.63e-3 | 4.33e-3 |
| sod-gamma-5-3 | 1.33e-2 | 7.61e-3 | 4.29e-3 | 1.30e-2 | 7.38e-3 | 4.20e-3 |
| sod-gamma-6-5 | 1.24e-2 | 7.13e-3 | 4.24e-3 | 1.15e-2 | 6.68e-3 | 3.87e-3 |
| stationary-shock-m2 | 1.68e-2 | 8.52e-3 | 4.26e-3 | 1.68e-2 | 8.51e-3 | 4.26e-3 |
| titarev-toro | 1.29e-1 | 2.31e-1 | 2.20e-1 | 1.26e-1 | 1.99e-1 | 2.20e-1 |
| toro-1 | 1.33e-2 | 7.61e-3 | 4.31e-3 | 1.28e-2 | 7.18e-3 | 4.28e-3 |
| toro-2 | 1.77e-2 | 1.11e-2 | 6.59e-3 | 1.70e-2 | 1.05e-2 | 6.29e-3 |
| vacuum-generation | 1.77e-2 | 1.35e-2 | 8.95e-3 | 1.50e-2 | 1.07e-2 | 6.88e-3 |
| vdw-bzt | 7.92e-3 | 5.09e-3 | 3.12e-3 | 7.56e-3 | 4.84e-3 | 3.00e-3 |
| vdw-shock-tube | 2.23e-2 | 1.21e-2 | 7.07e-3 | 2.05e-2 | 1.16e-2 | 6.55e-3 |
| water-expansion | 3.14e0 | 2.10e0 | 1.30e0 | 3.13e0 | 2.11e0 | 1.30e0 |
| water-shock-tube | 6.71e0 | 4.04e0 | 2.45e0 | 6.64e0 | 4.01e0 | 2.45e0 |

L1 errors of $u$ and $p$ at 400 cells, same target.

| Problem | A, u | A, p | B, u | B, p |
|---|---|---|---|---|
| contact-100 | 1.77e-3 | 5.17e-3 | 1.91e-3 | 5.38e-3 |
| jwl-shock-tube | 1.55e0 | 5.24e0 | 1.60e0 | 5.01e0 |
| lax | 1.34e-2 | 1.93e-2 | 1.30e-2 | 1.79e-2 |
| mie-gruneisen-shock-tube | 1.49e1 | 3.04e8 | 1.49e1 | 3.03e8 |
| modified-sod | 8.01e-3 | 4.39e-3 | 7.56e-3 | 4.07e-3 |
| nasg-water-shock-tube | 2.99e0 | 6.51e6 | 2.98e0 | 6.50e6 |
| noh-stiffened | 5.70e-3 | 2.11e-2 | 5.71e-3 | 2.12e-2 |
| shock-contact-shock | 4.49e-3 | 8.26e-3 | 4.50e-3 | 8.32e-3 |
| shu-osher | 1.59e-1 | 9.66e-1 | 1.59e-1 | 9.50e-1 |
| slow-shock | 7.01e-2 | 2.86e-1 | 4.01e-3 | 2.16e-2 |
| sod | 7.99e-3 | 4.19e-3 | 8.05e-3 | 4.14e-3 |
| sod-galilean | 9.86e-3 | 5.29e-3 | 9.69e-3 | 5.25e-3 |
| sod-gamma-3 | 6.32e-3 | 4.76e-3 | 6.10e-3 | 4.60e-3 |
| sod-gamma-5-3 | 7.29e-3 | 4.35e-3 | 7.13e-3 | 4.16e-3 |
| sod-gamma-6-5 | 9.01e-3 | 4.42e-3 | 7.61e-3 | 3.95e-3 |
| stationary-shock-m2 | 3.37e-3 | 6.52e-3 | 3.37e-3 | 6.53e-3 |
| titarev-toro | 5.94e-2 | 1.05e-1 | 5.91e-2 | 1.05e-1 |
| toro-1 | 7.87e-3 | 4.24e-3 | 8.01e-3 | 4.20e-3 |
| toro-2 | 2.10e-2 | 3.29e-3 | 1.45e-2 | 2.83e-3 |
| vacuum-generation | 4.55e-2 | 4.05e-3 | 7.13e-2 | 2.87e-3 |
| vdw-bzt | 4.84e-3 | 2.36e-3 | 4.68e-3 | 2.27e-3 |
| vdw-shock-tube | 1.03e-2 | 1.36e-2 | 9.53e-3 | 1.26e-2 |
| water-expansion | 2.09e0 | 3.00e6 | 2.09e0 | 3.01e6 |
| water-shock-tube | 3.46e0 | 7.73e6 | 3.46e0 | 7.73e6 |

What the tables show:

- **Both variants run the same 24 problems**, with all equations of state
  among them. The Mie–Grüneisen shock tube runs with the entropy viscosity
  only.
- **Density, sensor target, 400 cells.** B is lower than A by about 2% or
  more on 13 problems: by 22% on the vacuum generation, 13% on Toro 2 and on the
  contact of density ratio 100, 3 to 8% on the six Sod-type tubes and the
  two van der Waals problems, and 2% on the water expansion and the
  modified Sod problem. The other 10 are within 1%; the largest increase
  is 0.6% (shock–contact–shock).
- **Velocity and pressure.** B lowers both wherever there is a rarefaction:
  by 4 to 11% on the gas shock tubes, and by 46% and 30% on Toro 2. The
  exception is the vacuum generation, where the velocity error rises by 40%
  (5.0e-2 to 7.0e-2) while density and pressure fall by 22%.
- **Problems without expansion** (the slow shock, the Mach 2 stationary
  shock, the stiffened Noh problem) are the same to three digits with the
  sensor, and the shock collision within 0.6%: their faces are compressed.
- **Entropy viscosity as target.** It gives lower density errors than the
  sensor on most problems (Sod 4.2e-3 against 6.7e-3, Lax 1.1e-2 against
  2.7e-2, the contact 1.25 against 2.56). The gains of B over A are of the
  same kind: up to 9%, and 23% on the vacuum generation. On the slow shock A
  does not converge with it (0.139, 5.1e-2, 7.1e-2) and B does (2.2e-2,
  1.3e-2, 6.4e-3).
- **Not converging at these resolutions.** The density of the Titarev–Toro
  problem (its wave behind the shock has about five cells per wavelength at
  400 cells) and, slowly, of the Shu–Osher problem, for both variants.
- **The bound on the defect matters.** Without it (`defect_bound` very
  large) B fails on the contact of density ratio 100 and is 5% (sensor) and
  17% (entropy viscosity) worse than A on the JWL shock tube; with it B is
  13% better than A on the contact and within 1% (sensor) or 4% better
  (entropy viscosity) on the JWL tube.

## What fails, and why

Fourteen problems fail with A and with B alike, with either high-order
target and at every resolution: Toro's tests 3, 4 and 5, LeBlanc's tube,
the stationary contact, the contact of density ratio $10^4$, the three
planar Noh problems, the peak problem, the stationary shocks of Mach 5 and
20, the Woodward–Colella blast waves and the JWL blast wave. Every one of
these runs stops when a cell reaches a state with no positive temperature,
which the Gibbs–Duhem face values report. For Toro's tests 3, 4 and 5,
LeBlanc's tube and the stationary contact this happens in the first step,
and the cause was traced; the other nine were not examined one by one.

The traced cause is the explicit entropy update of the metric bracket. It
advances the entropy by $ds = dE/T$ with the old temperature. When a cold
cell next to a very strong jump (pressure ratios of $10^4$ and more in
Toro's tests 3 and 4, LeBlanc's tube and the stationary contact) receives
orders of magnitude more energy than it holds in one stage, that tangent
overshoots the entropy of the conservative update without bound: the cell
needs the logarithm of the energy ratio and gets the ratio itself. The
convex limiter bounds the specific entropy from below only, so it cannot
help, and no choice of transport changes it. With A, Toro's test 5 runs at
CFL 0.1.

The spatial scheme of A, with each stage formed in $(\rho, m, E)$, runs all
11 classic problems in a one-dimensional prototype, so the spatial scheme
is not what fails. Within $(\rho, m, s)$ this needs a step that is not
linear in $s$.

The energy-conserving step with `solver: sweeps` is such a step
({ref}`theory <bounded-energy-conserving-step>`): the entropy of a cell is
the root of the cell's energy balance, which exists whenever the
conservative update has a positive internal energy, and the convex limiter
inside the step sees to that. With A, the sensor, 200 cells and CFL 0.3,
SSPRK3 fails on 15 problems (the 14 above and the Mie–Grüneisen tube); the
energy-conserving step runs all 38, with three sweeps per step and with the
converged iteration. L1 errors of the 15 with three sweeps:

| Problem | $\rho$ | $u$ | $p$ |
|---|---|---|---|
| Contact, density ratio $10^4$ | 375 | 3.23e-05 | 1.26e-03 |
| JWL blast wave | 1.38e-01 | 7.00e-01 | 11.3 |
| LeBlanc | 5.98e-02 | 3.44e-01 | 3.58e-03 |
| Mie–Grüneisen tube | 24.2 | 18.6 | 3.72e+08 |
| Noh, Noble–Abel | 1.06e-02 | 5.30e-03 | 6.35e-03 |
| Noh, planar | 3.73e-02 | 9.72e-03 | 9.10e-03 |
| Noh, planar, $\gamma = 7/5$ | 5.27e-02 | 9.91e-03 | 8.14e-03 |
| Peak | 3.21e-01 | 2.32e-01 | 4.41 |
| Stationary contact | 1.35e-01 | 4.17e-01 | 8.83 |
| Stationary shock, Mach 20 | 2.75e-02 | 1.42e-01 | 2.21 |
| Stationary shock, Mach 5 | 2.24e-02 | 3.23e-02 | 1.33e-01 |
| Toro 3 | 1.94e-01 | 4.32e-01 | 9.05 |
| Toro 4 | 1.84e-01 | 1.38e-01 | 9.35e-01 |
| Toro 5 | 7.54e-01 | 1.24e-01 | 9.04 |
| Woodward–Colella | 3.25e-01 | 5.90e-01 | 14.9 |

On the 23 problems that SSPRK3 runs, the density errors with three sweeps
lie between 15% below (water expansion) and 9% above (contact of density
ratio 100, whose velocity error falls from 2.7e-3 to 1.0e-4) those of
SSPRK3, and within 2% on 10 of them. The limiter's low-order update left
its bounds in 515 cell updates on the Titarev–Toro problem and in 1 to 3
on Noh's problem, LeBlanc's tube and the JWL blast wave: the step is fixed
from the initial wave speeds, and $\max(|u| + c)$ is not a bound.

The study
[`euler-riemann-energy-conserving`](../verification/generated/euler-riemann-energy-conserving.md)
has these runs at 100, 200 and 400 cells with both high-order targets.
With the sensor all 114 runs complete. With the entropy viscosity every
problem runs except LeBlanc's tube at 200 and 400 cells, where the
low-order update leaves its bounds and a cell is then left without a state
in its energy balance; it runs at CFL 0.2.

B runs all 38 with three sweeps as well. Its density errors lie between
19% below (LeBlanc) and 1.4% above (Toro's test 3) those of A with the same
step, lower by more than 2% on 15 problems, and on Toro's test 2 the
velocity error falls from 4.0e-2 to 1.7e-2. The bounds of the step are not
proved on the cells of expanding faces, where the low-order update is not
the local Lax–Friedrichs one: the low-order update left its bounds at
least once on 25 of the 38 problems (1 to 8 cell updates, apart from
Titarev–Toro), and with the converged iteration the contact of density
ratio $10^4$ fails (a cell is left without a state in its energy balance).

## Extension to MHD, Euler–Maxwell and GPR

The Gibbs–Duhem relation is a discrete chain rule, and that is the form in
which it generalizes (derived, not tested). For densities $a$ with energy
gradients $B_a$, momentum is conserved exactly when

$$
\sum_a \hat a_f\,[B_a]_f = [p]_f,\qquad p(B) = \sum_a a\,B_a - U .
$$

- **Collocated densities** (species, entropy, any number): the face values
  are the line integral of the gradient of $p$ in the dual variables,
  exactly as for $(\rho, s)$.
- **Quadratic energies** (magnetic and electric): the product rule
  $[b^2/2] = \bar b\,[b]$ is exact, so arithmetic means satisfy the chain
  rule with no line integral. What needs checking is that the staggered
  averages inside DecLib++'s interior product and its adjoint are
  transposes of each other on faces and edges.
- **Staggered advected forms** ($B$ on faces, the GPR distortion): the
  upwinding of variant B works for any of them without change, which is its
  advantage. Variant A needs the chain rule form by form. On the metric
  side, a common diffusion of a 2-form has to be a curl-curl term to keep
  the divergence constraint, and whether the invariant-domain theory covers
  it is open.

## Open points

1. **Time stepping for strong pressure jumps.** The energy-conserving step
   with limited sweeps runs the 14 failing problems. Open there: steps that
   end unconverged on stationary shocks, bounds beyond the low-order
   scheme's step, and an explicit method with the same property.
2. **A guaranteed wave-speed bound.** $\max(|u| + c)$ over the two cells is
   not a bound for the Riemann problem of a face. The statistic
   `low_order_violations` counts the cells this costs.
3. **A bound on the total momentum defect of B.** The defect is bounded per
   face and measured at first order in total. A Lax–Wendroff theorem for B
   needs the sum bounded.
4. **Tracer consistency of the Gibbs–Duhem values for non-ideal equations
   of state.** For an ideal gas the specific entropy depends on $\mu/T$
   alone, which is monotone on the straight path, so the mixing ratio of
   the face values stays between the two cells' values. For other equations
   of state a path straight in $(\rho, \sigma)$ would keep that property.
5. **Open boundaries in the limiter.** The boundary flux of transmissive
   and inflow faces is not in the limiter's low-order update.
6. **Default high-order target.** The entropy viscosity gives the
   lower density errors on most problems and runs the Mie–Grüneisen tube,
   but with A it does not converge on the slow shock. The examples use the
   sensor.

## Where it lives

- **Options.** `face_means: gibbs-duhem` and `expanding_faces` of the
  `lie-poisson` bracket; `target: guermond-popov`, `convex_limiter` and
  `coefficient.limiter: second-difference` of `viscous-regularization`
  ([Models](../user-guide/models.md)).
- **Examples.** `configs/compressible-euler/riemann-sod-convex-limiter.yaml`
  (A), `riemann-toro-2-expanding-faces.yaml` (B) and
  `riemann-toro-3-energy-conserving.yaml` (A with the energy-conserving
  step).
- **Studies.** `euler-riemann-conservative` (A),
  `euler-riemann-expanding-faces` (B) and
  `euler-riemann-energy-conserving` (A with the energy-conserving step) of
  the verification report.
