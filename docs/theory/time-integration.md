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

## Splitting

A model with forcings is advanced by Lie or Strang splitting over groups of
terms, each with its own method and substeps. The bracket group can use the
energy-conserving method, so its energy change is exact, while the forcing
group changes the energy and entropy by its physics. Strang splitting is
second order.
