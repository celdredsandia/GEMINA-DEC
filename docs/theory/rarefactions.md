# Rarefactions and entropy-neutral regularization

Toro's test 2 (the "123 problem") sends two strong rarefactions away from
$x = \tfrac12$ and leaves a near-vacuum region between them. The initial data
are homentropic, so the exact specific entropy $\sigma = s/\rho$ is the same
everywhere for all time, and the star region has
$\rho_* = 0.02185$ and $T_* = p_*/\rho_* = 0.0865$. With the viscous
regularization, GEMINA-DEC (like most shock-capturing schemes) heats the
center instead: at 400 cells $T(\tfrac12) \approx 0.36$, four times too hot.
This page explains where that heat comes from, asks whether a regularization
can act in rarefactions without producing entropy, using Öttinger's
antisymmetric irreversible brackets, and gives a combination that removes
the heating.

## Summary

| Question | Answer |
|---|---|
| Where does the heat come from? | In the first few time steps the regularization closes the velocity jump between the two center cells and turns its kinetic energy, $(\Delta u/2)^2/2 = 2$ per unit mass, into heat. The cells are still dense ($\rho \approx 0.5$ to $0.8$), so $\sigma$ rises by about 3 (with $c_v = 2.5$), and the parcel then expands isentropically into the star region, keeping the excess ([Mechanism](#mechanism)). |
| Does it converge away? | No. The semi-discrete scheme with a viscosity proportional to $h$ depends only on $t/h$ at the start, so the center entropy error is the same at every resolution: $\Delta\sigma = 3.22$ at 100 cells and 3.14 at 400. It occurs with every coefficient and limiter tried (2.4 to 3.5). |
| Can a regularization act in rarefactions without producing entropy? | Yes: Öttinger's antisymmetric irreversible brackets, built from a completely antisymmetric three-index function, conserve energy and produce no entropy. On one face they are exactly the exchanges $F$ of mass, momentum and entropy with $F\cdot([B_\rho],[u],[T]) = 0$ ([Face channels](#face-channels)). |
| What can such a regularization do? | Not damp: it conserves $E - T_0S - \mu_0M - u_0\cdot P$, so it cannot damp small waves; whatever it smooths, it must steepen something else; and no two-cell channel can act at a symmetric expansion face ([Limits](#limits)). It can change which cell feeds which flux. |
| Is there one in the code already? | Yes. The Lie–Poisson bracket with upwind or WENO transport (frozen weights) is the centered bracket plus an antisymmetric irreversible bracket in Öttinger's sense, degenerate in energy and entropy ([Upwind transport](#upwind)). |
| A shock-only regularization plus an entropy-neutral one? | The compression switch (viscosity only where $\nabla\cdot u < 0$) with WENO5 transport and a smooth upwind switch. Toro test 2: $T(\tfrac12) = 0.087$ at 400 and 800 cells, L1 error of the internal energy $3.3\times10^{-3}$ against $0.21$; Sod and Toro test 1 close to the best earlier choice (density lower, velocity and pressure higher); Lax, modified Sod, Toro test 5 and the slow shock worse ([Results](#results)). |

(mechanism)=
## Mechanism

**Measurements.** Toro test 2 with centered transport, the `wavespeed`
coefficient, SSPRK3 at CFL 0.3. The excess specific entropy of the center
cell, $\Delta\sigma = \sigma - \sigma_0$, against time in units of
$h/\lambda$ ($\lambda = |u| + c = 2.75$):

| $t\lambda/h$ | 0.3 | 0.9 | 2.4 | 6 | 12 | final |
|---|---|---|---|---|---|---|
| $\Delta\sigma$, 100 cells | 1.76 | 2.68 | 3.20 | 3.32 | 3.30 | 3.22 |
| $\Delta\sigma$, 400 cells | 1.76 | 2.68 | 3.20 | 3.32 | 3.30 | 3.14 |
| $\rho$ of the center cell | 0.82 | 0.61 | 0.38 | 0.21 | 0.13 | 0.06 / 0.03 |

The entropy is made within about five steps, while the cell is still dense,
and is then kept: the center parcel has $u = 0$ by symmetry and never
leaves. The two resolutions agree to four digits until heat conduction
starts to spread the excess. Other settings, at 400 cells:

| Setting | $\Delta\sigma(\tfrac12)$ | $T(\tfrac12)$ |
|---|---|---|
| `wavespeed` | 3.14 | 0.356 |
| `wavespeed`, no heat conduction (`entropy: 0`) | 4.49 | 0.522 |
| `wavespeed`, no momentum channel (`momentum: 0`) | 2.25 | 0.251 |
| `wavespeed`, no mass channel (`mass: 0`) | 3.87 | 0.383 |
| `wavespeed`, per-channel van Leer | 2.85 | 0.280 |
| `entropy-viscosity` (energy residual) | 3.47 | 0.315 |
| `entropy-viscosity` (specific entropy), per-channel van Leer | 2.89 | 0.267 |
| exact | 0 | 0.0865 |

**Self-similarity.** Riemann data have no length scale. With the
`wavespeed` coefficient $\nu = c_{\max}h\lambda$, the diffusive terms
$\nu[\cdot]/h^2$ scale like $1/h$, the same as the transport terms
$[\cdot]/h$, so the cell values of the semi-discrete scheme are functions of
the cell index and of $t/h$ only. (The entropy-viscosity residual of a
discontinuity is $O(1/h)$, so it has the same scaling at the start.) The
entropy made while the initial jump is unresolved, $t \lesssim 5h/\lambda$,
is therefore independent of $h$. Since $\sigma$ is a Lagrangian invariant of
the smooth flow, the center keeps it: the error in $T$ does not converge in
the maximum norm, and converges slowly in $L^1$ because the hot fluid,
$O(h)$ in mass, is stretched by $\rho_0/\rho_* \approx 46$.

**Energy estimate.** The two center cells move apart with $u = \mp 2$. A
dissipative regularization that couples them (it must, see below) removes
their relative kinetic energy, $(\Delta u/2)^2/2 = 2$ per unit mass, and the
only place a metric bracket can put it is heat. At $\rho \approx 0.6$, where
the isentropic internal energy is $e \approx 0.6^{0.4} = 0.82$, this gives

$$
\Delta\sigma \approx c_v\ln\frac{e + (\Delta u)^2/8}{e} = 2.5\ln\frac{2.82}{0.82} \approx 3.1 ,
$$

and after isentropic expansion to the star density
$T(\tfrac12) \approx T_*e^{\Delta\sigma/c_v} \approx 0.3$, as measured. In
the exact solution the same parcels lose their kinetic energy (2) and most
of their internal energy ($1 \to 0.216$) through the pressure work flux
$pu$, which carries it out through the fans. No local dissipation can do
that.

**Why the dissipation is needed at all.** Without viscosity in the
expansion (the compression switch) and with centered transport, the run
stops after eight steps. The face between the two center cells has mean
velocity zero and carries no mass, while each cell empties through its
outer face at a rate set by the *mean* of its density and its neighbour's.
The cells drain faster than the pressure gradient can stop them, and the
density goes negative. The viscosity prevents this by braking the cells,
which is exactly what makes the heat.

**Heat conduction.** Turning it off makes the heating worse (4.49): the
center is the hottest point, so conduction carries some excess away, as
Noh's artificial heat flux does for wall heating, the compressive analogue
of this error. It cannot remove it, because the conductivity is
$O(h\lambda)$ and the excess sits in a cell that never moves.

(face-channels)=
## Antisymmetric irreversible brackets

In GENERIC (Grmela and Öttinger) the irreversible dynamics is $M\,dS$ with
$M\,dE = 0$. The Onsager–Casimir relations allow $M$ an antisymmetric part
$M_a$, which is irreversible (its contribution to $\dot x$ has the opposite
time-reversal parity from the Poisson part) yet produces no entropy, since
$\langle dS, M_a\,dS\rangle = 0$. Öttinger (2014) points to slip and to
turbulence models as examples and builds such brackets from a completely
antisymmetric function of three indices $\xi$:

$$
[A, B]_a = \xi(dA, dB, dE),\qquad \dot A \ni [A, S]_a = \xi(dA, dS, dE).
$$

Antisymmetry in the last two slots gives $M_a\,dE = 0$, so energy is
conserved for any $\xi$, and antisymmetry in the first two gives
$\dot S = \xi(dS, dS, dE) = 0$. Unlike the metric bracket, nothing forces a
sign, so nothing makes it dissipative either. (The metriplectic 4-bracket
of Morrison and Updike is the symmetric counterpart:
$(A, G) = (A, E; G, E)$ with curvature-like symmetries. The current
viscous regularization is of that form, with
$(A, B; C, D) = \sum_f W\,K(A, B)K(C, D)$ and, for the momentum channel,
$K(A, B) = [a_m]\overline{b_s} - \overline{a_s}[b_m]$.)

**One face.** Take two cells and a gradient $a = (a_\rho, a_m, a_s)$ per
cell, and collect the face jumps and the mean of $a_s$ into
$v(a) = ([a_\rho], [a_m], [a_s], \overline{a_s})$. Then
$v(dS) = (0, 0, 0, 1)$ and $v(dE) = (J, \overline T)$ with

$$
J = ([B_\rho], [u], [T]),\qquad B_\rho = \mu - \tfrac12|u|^2 .
$$

A tendency that conserves the total mass, momentum and entropy of the two
cells is an exchange: a flux $F = (F_\rho, F_m, F_s)$ out of one cell and
into the other. It conserves energy if and only if $F\cdot J = 0$. Every
such flux is an Öttinger bracket: with the 2-form
$\Omega = (JF^{\mathsf T} - FJ^{\mathsf T})/|J|^2$ on the jump components
and $\xi = \overline{(\cdot)_s}^{\,*}\wedge\Omega$,

$$
\xi(a, dS, dE) = -\Omega([a], J) = [a]\cdot F ,
$$

using $\Omega J = -F$ when $F\cdot J = 0$. The face family is
two-dimensional (in 1D), spanned for example by

$$
([u],\ -[B_\rho],\ 0),\qquad ([T],\ 0,\ -[B_\rho]),\qquad (0,\ [T],\ -[u])
$$

(any two of them). The first is a mass flux proportional to the velocity
jump with a momentum flux that pays for its energy; it is Galilean
covariant (under a boost $U$, $[B_\rho] \to [B_\rho] - U[u]$, so the
momentum flux gains $U F_\rho$, the momentum the mass flux carries). The
third moves entropy against a velocity jump. A natural candidate for a
rarefaction regularization is the Guermond–Popov flux $F^{\rm GP}$ with its
energy-dissipating part removed,
$F = F^{\rm GP} - (F^{\rm GP}\cdot J)\,GJ/(J\cdot GJ)$ for a positive
metric $G$.

(limits)=
## What an entropy-neutral regularization cannot do

**No damping of small waves.** Any dynamics that conserves $E$, $S$, the
mass $M$ and the momentum $P$ conserves
$\mathcal F = E - T_0S - \mu_0M - u_0\cdot P$. At a uniform state, with
$T_0, \mu_0, u_0$ its temperature, chemical potential and velocity,
$d\mathcal F = 0$ and
$\mathcal F(x_0 + \delta x) - \mathcal F(x_0) = \tfrac12\sum_{\rm cells}\delta x^{\mathsf T}\,\mathrm{Hess}\,e\;\delta x + O(|\delta x|^3)$,
with $e(\rho, m, s)$ the convex energy density. The perturbation's energy
norm is conserved to second order: no entropy-neutral term, symmetric or
antisymmetric, can damp acoustic noise or odd–even modes. It can only move
them.

**Smoothing one thing steepens another.** For small jumps
$J \approx \mathrm{Hess}\,e\;[x]$, so $F\cdot J = 0$ says the flux is
orthogonal to the state jump in the energy metric. A flux along $-[x]$
(diffusion of every variable) is never entropy-neutral; the projected
Guermond–Popov flux with $G = (\mathrm{Hess}\,e)^{-1}$ is the original flux
minus its component along $[x]$, that is, diffusion plus an equal amount of
anti-diffusion.

**Nothing at a symmetric expansion face.** Between the two center cells of
Toro test 2, $J = (0, [u], 0)$, so $F_m = 0$, and symmetry forces
$F_\rho = F_s = 0$. No two-cell entropy-neutral channel can act where the
heating happens. Braking the center cells is possible only through their
outer faces, by moving the jump outwards, which is what the reversible
dynamics should do on its own.

So a face-local "entropy-neutral viscosity" does not exist. What an
antisymmetric irreversible term can usefully change is the transport
itself: which cell's state feeds which flux.

(upwind)=
## Upwind transport is an antisymmetric irreversible bracket

The Lie–Poisson bracket freezes its upwind sides and WENO weights from the
state and $dH$ before it is applied, so it stays exactly skew
([Discrete brackets](discrete-brackets.md)). Write it as the centered
bracket plus a correction, $J_{\rm up} = J_c + \Delta J$. Then:

- $\Delta J$ is skew, and $S$ is a Casimir of both brackets (the entropy row
  multiplies $d$ of the constant $\delta S/\delta s = 1$), so
  $\Delta J\,dS = 0$.
- With $n = dS/|dS|^2$, $\xi = \Delta J\wedge n^\flat$ is completely
  antisymmetric and $\xi(a, b, dS) = \Delta J(a, b)$. Hence
  $\Delta J\,dE = \xi(\cdot, dE, dS) = M_a\,dS$ with
  $M_a = -\xi(\cdot, \cdot, dE)$, which is antisymmetric and has
  $M_a\,dE = 0$: Öttinger's form, degenerate in both $E$ and $S$.
- $\Delta J$ is irreversible. The upwind side follows the sign of the
  frozen velocity, which flips under time reversal; in the density
  equation the correction is a flux of the form $|u|h\,[\rho]/2$, even in
  $u$, while the reversible flux $\overline\rho u$ is odd.

So upwind and WENO transport are already the kind of regularization the
question asks for. Three consequences, all measured on Toro test 2:

- **Homentropic data stay homentropic.** Mass and entropy use the same
  frozen fluxes, so $\sigma$ is transported consistently. Inviscid WENO5
  (no metric bracket) keeps $|\sigma - \sigma_0| < 3\times10^{-14}$
  everywhere at 100, 400 and 800 cells, and runs: $T(\tfrac12) = 0.083$ at
  400 cells. Centered transport without viscosity fails at step 8.
- **It is not damping.** Inviscid WENO5 leaves grid-scale noise in the star
  region ($u$ wiggles of about 0.2 at 800 cells), as the first limit
  predicts.
- **Too much of it over-expands.** First-order upwind's correction is a
  density diffusion $|u|h/2$ paid for by anti-diffusion of momentum (the
  second limit); with the compression switch it empties the center
  ($\rho(\tfrac12) \approx 10^{-4}$, $T(\tfrac12) = 0.019$ at 400 cells).
  WENO5's correction is $O(h^5)$ in smooth flow and does not.

(results)=
## Shock-only dissipation with WENO transport

The combination is the existing compression switch,
`coefficient: {type: wavespeed, limiter: compression}`, which keeps the
Guermond–Popov bracket only where $\nabla\cdot u < 0$ (all three channels,
with a Ducros factor), together with `transport: {reconstruction: weno5,
upwind_switch: tanh, switch_width: 0.05}`. The smooth upwind switch
matters: with the sign switch the frozen side of the faces where $u$
changes sign is arbitrary, and Toro test 2 loses its mirror symmetry
(differences of 0.25 in $\sigma$ at 400 cells); with `tanh` it keeps it to
$10^{-8}$. Errors are nearly unchanged (below 1%) on the other problems.

Toro test 2, center temperature (exact 0.0865):

| Transport, coefficient | 100 | 400 | 800 |
|---|---|---|---|
| centered, `wavespeed` | 0.472 | 0.356 | |
| centered, `wavespeed` + per-channel van Leer | 0.373 | 0.280 | |
| WENO5, `wavespeed` + per-channel van Leer | 0.331 | 0.261 | |
| WENO5, `wavespeed` + compression switch | 0.049 | 0.087 | 0.087 |
| WENO3, `wavespeed` + compression switch | 0.074 | 0.085 | |
| centered, `wavespeed` + compression switch | fails | fails | |

L1 errors at 400 cells ($\rho$ / $e$; `vl` is per-channel van Leer, `comp`
the compression switch, WENO runs with the `tanh` switch):

| | Sod | Lax | Toro 1 | Toro 2 | mod. Sod | Toro 5 | slow shock |
|---|---|---|---|---|---|---|---|
| centered, ws | 1.18e-2 / 4.54e-2 | 4.21e-2 / 0.71 | 1.30e-2 / 5.14e-2 | 1.79e-2 / 0.211 | 1.69e-2 / 7.25e-2 | 1.58 / 13.2 | 0.316 / 0.474 |
| centered, ws vl | 4.16e-3 / 1.88e-2 | 2.31e-2 / 0.336 | 4.70e-3 / 2.19e-2 | 5.16e-3 / 0.105 | 7.10e-3 / 3.71e-2 | 1.43 / 9.11 | 0.445 / 0.953 |
| WENO5, ws vl | 3.48e-3 / 1.51e-2 | 1.50e-2 / 0.263 | 3.67e-3 / 1.63e-2 | 5.15e-3 / 9.37e-2 | 5.58e-3 / 2.73e-2 | 2.28 / 16.1 | 0.82 / 1.08 |
| WENO5, ws comp | 3.17e-3 / 1.56e-2 | 1.89e-2 / 0.362 | 3.67e-3 / 1.86e-2 | **3.00e-3 / 3.25e-3** | 8.57e-3 / 4.78e-2 | 1.61 / 22.6 | 0.577 / 0.975 |
| WENO3, ws comp | 3.11e-3 / 1.62e-2 | 1.74e-2 / 0.319 | 3.39e-3 / 1.80e-2 | 3.86e-3 / 4.29e-3 | 6.97e-3 / 3.79e-2 | 1.78 / 19.8 | 0.959 / 1.26 |
| centered, ws comp | 3.74e-3 / 1.92e-2 | 2.81e-2 / 0.45 | 4.35e-3 / 2.28e-2 | fails | 1.31e-2 / 5.46e-2 | 1.14 / 9.34 | 1.78 / 2.03 |

- Toro test 2: the internal-energy error falls by 65 against plain
  `wavespeed` and by 29 against the best earlier choice; the entropy made in
  the whole run falls from $8.7\times10^{-2}$ to $4\times10^{-4}$ (400
  cells). A residual bump of $\Delta\sigma \approx 0.15$ remains near the
  center at 800 cells, and $\sigma$ dips $0.006$ below $\sigma_0$ beside
  it: the entropy-neutral correction can lower $\sigma$, so the minimum
  entropy principle holds only approximately.
- Sod and Toro test 1: close to WENO5 with per-channel van Leer (density
  equal or 9% better, internal energy 3 to 14% worse, velocity and
  pressure 30 to 80% worse).
- Lax and modified Sod: density 25 to 55% worse than WENO5 with van Leer; the
  sonic rarefaction of modified Sod gets no viscosity.
- Toro test 5 and the slow shock are worse, and the slow shock fails at 100
  cells, as it does with WENO5 and any limiter.

The full comparison at 20 to 800 cells is the
`euler-riemann-rarefaction` study of the
[verification report](../verification/index.md).

## Conclusions

- The anomalous heating is the kinetic energy of the initial velocity jump,
  turned into heat by the dissipation that brakes the center cells in the
  first few steps. It is $O(1)$ and independent of resolution for every
  coefficient and limiter, because the scheme is self-similar in $t/h$
  until the jump is resolved.
- A regularization in Öttinger's antisymmetric irreversible class conserves
  energy and makes no entropy, but it cannot dissipate: it cannot damp small
  waves, it must steepen whatever it does not smooth, and no two-cell
  version can act at a symmetric expansion face.
- The upwind and WENO Lie–Poisson brackets already contain such a term.
  With it, viscosity is needed only in compression: the compression switch
  plus WENO5 with a smooth upwind switch solves Toro test 2 to within 1% in
  the center temperature at 400 and 800 cells, and is competitive on the
  shock tubes, but not on Toro test 5 and the slow shock.
- **Open.** A face-based compression indicator (the switch uses the
  centered cell divergence); a positivity argument for the WENO correction
  at drained cells; the 2D Lax–Liu rarefaction configurations; whether a
  minimum-entropy limiter on the antisymmetric part is needed.

## References

- H. C. Öttinger, Irreversible dynamics, Onsager–Casimir symmetry, and an
  application to turbulence, *Phys. Rev. E* 90 (2014) 042121.
- M. Grmela and H. C. Öttinger, Dynamics and thermodynamics of complex
  fluids. I. Development of a general formalism, *Phys. Rev. E* 56 (1997)
  6620–6632.
- P. J. Morrison and M. H. Updike, Inclusive curvaturelike framework for
  describing dissipation: metriplectic 4-bracket dynamics, *Phys. Rev. E*
  109 (2024) 045202.
- J.-L. Guermond and B. Popov, Viscous regularization of the Euler
  equations and entropy principles, *SIAM J. Appl. Math.* 74 (2014)
  284–305.
- W. F. Noh, Errors for calculations of strong shocks using an artificial
  viscosity and an artificial heat flux, *J. Comput. Phys.* 72 (1987)
  78–120.
- E. F. Toro, *Riemann Solvers and Numerical Methods for Fluid Dynamics*,
  3rd ed., Springer (2009), §4.3.3 (test 2) and ch. 6.
- F. Ducros et al., Large-eddy simulation of the shock/turbulence
  interaction, *J. Comput. Phys.* 152 (1999) 517–549.
