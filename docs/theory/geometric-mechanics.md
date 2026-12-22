# Geometric mechanics

Every model in GEMINA-DEC has the form

$$
\frac{dF}{dt} = \{F, H\} + (F, S)
$$

for every functional $F$ of the state $x$. Here $H$ is the energy (the
Hamiltonian), $S$ is the entropy, $\{\cdot,\cdot\}$ is a Poisson bracket and
$(\cdot,\cdot)$ is a metric bracket. This page states the properties of the
two brackets that the discretization keeps exactly. The next pages give the
brackets of each model and their discrete forms.

## Poisson brackets

A Poisson bracket is bilinear and skew,
$\{F, G\} = -\{G, F\}$, satisfies the Leibniz rule, and (for the exact
bracket) the Jacobi identity. Writing $\delta F/\delta x$ for the functional
derivative and $\langle\cdot,\cdot\rangle$ for the pairing between the state
space and its dual,

$$
\{F, G\} = \Big\langle \frac{\delta F}{\delta x},\, J(x)\,\frac{\delta G}{\delta x}\Big\rangle,
\qquad x_t = J(x)\,\frac{\delta H}{\delta x},
$$

with $J(x)$ skew-adjoint. Skewness alone gives energy conservation:
$dH/dt = \{H, H\} = 0$. A **Casimir** $C$ is a functional with
$\{F, C\} = 0$ for every $F$, so it is conserved whatever the Hamiltonian.
Total mass, the total of every advected density and (in 2D) the integral of
any function of potential vorticity are Casimirs of the fluid brackets; $dB$
and the free charge $dD$ are Casimirs of the Maxwell bracket.

The discrete brackets keep skewness exactly (so energy is conserved up to
time discretization) and the linear Casimirs exactly (mass, $dB$, $dD$). The
Jacobi identity is not kept in general.

## Lie–Poisson reduction and advected quantities

An ideal fluid's configuration is a diffeomorphism of the domain. Reducing
by the relabelling symmetry turns the canonical bracket into a Lie–Poisson
bracket on the momentum density $m$ (a one-form density, the dual of vector
fields) together with the advected quantities $a$ (densities and other
forms carried by the flow). With $u = \delta H/\delta m$ the velocity and
$B_a = \delta H/\delta a$,

$$
m_t = -\mathcal L_u m - \sum_a B_a \diamond a,
\qquad a_t = -\mathcal L_u a,
$$

where $\mathcal L_u$ is the Lie derivative and $\diamond$ is the diamond
operator, defined by duality from the Lie derivative:
$\langle B \diamond a, w\rangle = -\langle B, \mathcal L_w a\rangle$ for every
vector field $w$. For a density $a$ (a top form) $\mathcal L_u a = d\,i_u a$,
the conservation law $a_t + \nabla\cdot(a u) = 0$, and
$B\diamond a = a\,\nabla B$. For the momentum, $\mathcal L_u m$ is the Lie
derivative of a one-form density: transport of each component plus the
fiber term $(\nabla u)^T m$.

In bracket form, for gradients $(w, B_a)$ of $F$ and $(u, B'_a)$ of $G$:

$$
\{F, G\} = \langle m, [w, u]\rangle
 + \sum_a \big(\langle B_a, \mathcal L_u a\rangle - \langle B'_a, \mathcal L_w a\rangle\big),
$$

which is skew by construction: every transport term appears with its
negative adjoint. The discrete bracket copies this structure: each block is
paired with its exact discrete adjoint (see [Discrete brackets](discrete-brackets.md)).

The Coriolis force adds $-\rho f\times u$ to the momentum equation (a
rotation two-form in 3D), which is skew in $u$ and does no work.

## Metric brackets and metriplectic systems

A metric bracket is bilinear, symmetric, positive semi-definite,
$(F, F) \ge 0$, and **degenerate** with respect to the energy:
$(F, H) = 0$ for every $F$. Conversely the Poisson bracket is degenerate
with respect to the entropy: $\{F, S\} = 0$. Then

$$
\frac{dH}{dt} = \{H, H\} + (H, S) = 0,\qquad
\frac{dS}{dt} = \{S, H\} + (S, S) = (S, S) \ge 0 :
$$

energy is conserved and entropy is produced. These are the two laws of
thermodynamics for an isolated system. GEMINA-DEC builds metric brackets in
**Onsager form**,

$$
(F, G) = \sum_k \int \Phi_k\Big(\frac{\delta F}{\delta x}\Big)\, W_k\,
\Phi_k\Big(\frac{\delta G}{\delta x}\Big),
$$

with *forces* $\Phi_k$, linear in the gradient and depending on the state,
and *weights* $W_k \ge 0$. Symmetry and positivity hold for any forces and
weights. Degeneracy holds when every force vanishes on the energy gradient,
$\Phi_k(\delta H/\delta x) = 0$, which is an algebraic identity of each
channel rather than a property of the discretization. Each channel is one
dissipative process: viscosity, mass diffusion or heat conduction.

The tendency of the full system is

$$
x_t = J(x)\,\frac{\delta H}{\delta x} + M\Big(x; \frac{\delta H}{\delta x}\Big)\,\frac{\delta S}{\delta x},
$$

where $M$ depends on the energy gradient through the forces (the
single-generator form of the metriplectic system). Because $M$ is frozen at
the current state and $\delta H/\delta x$ when it is applied, symmetry,
positivity and degeneracy hold exactly for the frozen operator, and the
energy-conserving integrator conserves energy for metriplectic models too.

## Forcings and open boundaries

Physics outside the bracket structure, such as the conversion of cloud into
rain, is a **forcing**: a separate term $x_t = \dots + f(x)$. A forcing may change the
energy and entropy; the statistics report the bracket part and the forcing
separately. Fluxes through open boundaries are a boundary term of the same
kind, $\beta(x)$, whose energy and mass budgets
$dH/dt = \langle \delta H/\delta x, \beta\rangle$ are reported exactly.
