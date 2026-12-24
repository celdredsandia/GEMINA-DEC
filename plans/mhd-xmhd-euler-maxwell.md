# Plan: MHD, extended MHD and Euler–Maxwell on the Lie–Poisson model

2026-12-24. A plan, not documentation. Read against GEMINA-DEC `233bdbe` and DecLib++ `0a9fd12`. Nothing
of it is implemented. The pilot programs and their output are in the project files, folder
`mhd-euler-maxwell/` (section H).

**The ask.** Extend the Lie–Poisson (LP) model to ideal MHD, extended MHD (XMHD) and Euler–Maxwell with
one and with two charged fluids. Viscous regularization acts on the fluid only. $B$ and $D$ are the usual
DEC 2-forms. $B$ in MHD, and $B$ and $D$ in Euler–Maxwell, use the WENO and TENO transport operators.
Euler–Maxwell in three versions: canonical, total and fluid momentum. The schemes of interest conserve
mass, energy, momentum and the involutions ($dB = 0$, Gauss's law), charge above all. Many test problems
from the literature.

**How I read three points** (say so if one is wrong):

- *XMHD* is the extended MHD of Lüst in its Hamiltonian form (Kimura and Morrison 2014; Abdelhamid,
  Kawazoe and Yoshida 2015): quasi-neutral, no displacement current, Hall term (ion skin depth $d_i$) and
  electron inertia (electron skin depth $d_e$). Hall MHD is $d_e = 0$, inertial MHD is $d_i = 0$.
- *Single component* is one charged fluid on a fixed neutralizing background (the electron Euler–Maxwell
  system). *Binary* is two charged fluids, ions and electrons, each with its own density, momentum and
  entropy.
- *Viscous regularization on the fluid only* means that the metric bracket (`viscous-regularization`) has no
  resistive or curl-curl term on $B$ or $D$. It does not mean that $B$ and $D$ see no numerical dissipation:
  the upwind-biased transport of $B$ and $D$ is where their oscillation control comes from.

## Result in brief

1. **Ideal MHD needs no new bracket.** $B$ joins the advected quantities of `lie-poisson` as a straight
   2-form, the Lorentz force is its diamond term, and a new Hamiltonian adds the magnetic energy. $dB = 0$,
   mass and energy hold to round-off for every reconstruction. On periodic grids DecLib++ has every
   operator.
2. **The regularization of the fluid alone is enough in shocks, and is not enough at current sheets.**
   In the 1D pilot the Brio–Wu problem runs with centered, undamped transport of $B$ and converges to the
   reference solution, because inside a shock $B$ follows the smoothed velocity. An advected current sheet
   with centered transport undershoots by 14 to 17 % of its jump. WENO5 transport keeps it in bounds. So
   the transport of $B$ has to be upwind-biased, as asked.
3. **Momentum is where the choices are.** With centered face values of $B$ the total momentum is
   conserved to round-off on uniform grids (checked in 3D). An upwind-biased face value inside the skew
   bracket keeps the energy exact and produces no entropy, and leaves a momentum defect: 14 % of the momentum
   change on Brio–Wu with first-order upwind (states behind the waves wrong by up to 10 %, converging slowly),
   0.4 % with WENO5 and first order in $h$. Moving the upwind part of the electromotive force out of the
   bracket and giving its energy to the entropy as heat makes momentum exact again, at the price of an
   entropy source of no definite sign with WENO. This is the same choice as candidates A and B of the
   unified scheme. Proposed: WENO and TENO inside the bracket as the default, never first-order upwind, and
   the heating form as an option (section C.3).
4. **Charge conservation has one rule: the current in Ampère's law is the mass flux of the scheme
   times the charge-to-mass ratio.** $D$ sits on the primal faces, where the mass flux sits, so
   $d\,D_t = -a\,dF = a\,\rho_t$ holds to round-off for any reconstruction, limiter and time integrator of
   Runge–Kutta or collocation type. The rule includes the mass flux of the viscous regularization: the
   diffusion of a charged fluid's mass carries charge (section F.2). That is the one place where the
   regularization of the fluid has to reach into Ampère's law.
5. **The three Euler–Maxwell versions are three different schemes**, not one scheme in three sets of
   variables, because the discrete Lie derivative has no product rule. Section E.6 compares them. In short:
   - *Fluid momentum*: Maxwell stays the Yee scheme, the coupling is one new skew block, charge is exact for
     every transport scheme, and total momentum (fluid plus field) is exact with an edge-based magnetic
     force (checked in 3D). Nothing transports $D$ or $B$.
   - *Total momentum*: the bracket is the MHD bracket plus the Maxwell bracket, with $D$ and $B$
     transported by the fluid, so the WENO and TENO operators apply to them, and the charge does not appear
     in the bracket at all. It is the version that tends to MHD, and the only one whose total momentum is
     linear in the state, so explicit Runge–Kutta steps keep it.
   - *Canonical momentum*: the simplest bracket (LP plus a canonical pair $A$, $D$), but the charge is
     conserved only when the density is transported by the same centered flux that the Hamiltonian uses, which
     rules out WENO and the Gibbs–Duhem face values for $\rho$.
6. **XMHD is the MHD bracket plus one skew block** that transports $B^*$ by the current, which DecLib++'s
   Lie derivative with a density-weighted velocity already expresses. With $d_e > 0$ each evaluation needs
   one elliptic solve for $B$ from $B^*$.
7. **1D and 2D problems need a decision.** Maxwell is 3D only today, and MHD needs three components of
   $u$ and $B$ on 1D and 2D meshes. Either thin 3D meshes (no new code, 8 to 64 times the cost) or forms
   reduced along the ignorable directions (new variables and one coupling block). Proposed: thin meshes
   first, the reduction as its own step (section B.4).

What each version conserves in the semi-discrete system, on a periodic uniform grid:

| | Mass | Energy | $dB = 0$ | Charge | Total momentum | Entropy of the bracket |
|---|---|---|---|---|---|---|
| MHD, centered $B$ | exact | exact | exact | – | exact (with Gibbs–Duhem $\rho$, $s$) | conserved |
| MHD, WENO or TENO $B$ in the bracket | exact | exact | exact | – | defect, first order (pilot) | conserved |
| MHD, WENO or TENO induction with heating | exact | exact | exact | – | exact | source of either sign |
| XMHD | exact | exact | exact ($B^*$) | – | as MHD for $d_e = 0$; $O(d_e^2h^2)$ defect else | conserved |
| Euler–Maxwell, fluid momentum | exact | exact | exact | exact, any transport | exact with arithmetic face densities | conserved |
| Euler–Maxwell, total momentum | exact | exact | exact | exact | exact with product means (derived); defect with WENO | conserved |
| Euler–Maxwell, canonical momentum | exact | exact | exact ($B = dA$) | exact with centered $\rho$ only | not known, to measure | conserved |

"Exact" is round-off. Energy is exact in time only with the energy-conserving integrator; mass, charge
and $dB$ are linear invariants and hold for every Runge–Kutta method.

## A. What exists

- `lie-poisson` advects every scalar $k$-form of the model with `declib::LieDerivative`, linearized in the
  velocity with frozen upwind sides and weights, and pairs each transport with its adjoint (the diamond
  term). Nothing in it is specific to densities except the options (`mixing_ratios`, `face_means:
  gibbs-duhem`, `expanding_faces`, open boundaries, `step_limiter`).
- DecLib++'s extrusion interior product works "for straight and twisted forms of every degree $k \ge 1$ on
  either grid mapping", with centered (orders 2, 4, 6), upwind, WENO 3/5/7, WENO-Z, WENO-CU6, TENO 5/6/8,
  WENO-AO, MP5, PPM and limited reconstructions. GEMINA-DEC has keys for `centered`, `upwind`, `weno3` and
  `weno5` only; the others are planned with the advection study (PR 88).
- `born-infeld` ($D_t = dH$, $B_t = -dE$) and the `maxwell` Hamiltonian exist in 3D. Perfectly conducting
  walls need `straight-on-primal`. The fluids use `twisted-on-primal`.
- `viscous-regularization` (the ABD bracket with the Guermond–Popov target, convex limiter and low-order
  substeps) acts on $(\rho, m, s)$ and reads the fluid's thermodynamics.
- The unified-scheme memo (`plans/unified-lp-scheme.md`) already states the extension rule: momentum is
  exact when the face values satisfy a discrete chain rule, quadratic energies satisfy it with arithmetic
  means, and upwinding inside the bracket breaks it.

## B. Layout and operators

### B.1 Where the fields live

All models use `twisted-on-primal` in 3D.

| Field | Form | Lives on |
|---|---|---|
| $\rho$, $s$, charge density $a\rho$ | twisted 3-forms | primal cells |
| $m$ (or $P$, $M$) | covector-valued twisted 3-form | primal cells |
| $u$, $T$, $\mu$ | straight 0-forms | cell centres (dual vertices) |
| $D$, mass flux $F = i_u\rho$, current $J$ | twisted 2-forms | primal faces |
| $E$, $A$, $i_uB$ | straight 1-forms | dual edges (one per primal face) |
| $B$, $B^*$, vorticity $d u^\flat$ | straight 2-forms | dual faces (one per primal edge) |
| $H = \star B/\mu_0$ | twisted 1-form | primal edges |
| $dB$ | straight 3-form | dual cells |

Two collocations carry the plan. $dD$ and $\rho$ share the primal cells, and $D$, $F$ and $J = dH$ share
the primal faces, so Gauss's law and Ampère's law are statements between collocated numbers. $F$ on a primal
face pairs with $i_uB$ on its dual edge, so $\int \rho\,B(u, w)$ is a natural pairing.

### B.2 Operators and notation

- $I_a w = i_w a$: the interior product as a linear map of the velocity, reconstruction frozen at the
  prepared $(u, a)$ (`LieDerivative::vector_field_jacobian()` without its $d$). $I_\rho u = F$ is the mass
  flux.
- $T_a = d\,I_a + I_{da}$, the frozen Lie derivative. For closed forms ($B$, $B^*$) the plan uses
  $T_a = d\,I_a$ alone (key `closed: true`): $dB_t = 0$ then holds whatever $dB$ is, the second interior
  product is not computed, and the Lorentz force has no $B\,(\nabla\cdot B)$ term.
- $^\dagger$: the pairing adjoint. $\star$: the Hodge star, with the material where there is one.
- $i^c$: the centered interior product (bilinear, no frozen state).
- $a_\sigma = q_\sigma/m_\sigma$: charge-to-mass ratio of species $\sigma$.

### B.3 What DecLib++ and GEMINA-DEC lack

| Gap | Needed by | Where |
|---|---|---|
| `vector_field_jacobian` for forms on the dual complex next to a wall or open face (cut cells) | MHD and Euler–Maxwell with any boundary | DecLib++ |
| Perfectly conducting walls under `twisted-on-primal` | Euler–Maxwell with walls (GEM challenge, diocotron) | GEMINA-DEC, perhaps DecLib++ |
| The edge-based magnetic form $\Omega_B(F, G)$ (section E.2) | fluid-momentum Euler–Maxwell | a DecLib++ wedge, or assembled in GEMINA-DEC from averages |
| Keys for TENO, WENO-Z and the other reconstructions | everything here | GEMINA-DEC (PR 88's plan) |
| A second `lie-poisson` in one model (variable names per bracket) | binary Euler–Maxwell | GEMINA-DEC |
| Maxwell and the 3-component fluid on 1D and 2D meshes | most test problems | GEMINA-DEC (B.4) |
| Elliptic solve $B^* \to B$ inside a gradient evaluation | XMHD with $d_e > 0$ | GEMINA-DEC, on DecLib++'s solvers |
| Mapped grids for the transport of 2-forms with the diagonal star | later | both |

Until the first gap closes, Riemann problems run on a periodic domain of twice the length (the problem
and its mirror image), which is exact until the waves of the two interfaces meet.

### B.4 1D and 2D problems

Brio–Wu needs $u_y$ and $B_y$ on a 1D mesh, Orszag–Tang is 2D, and `maxwell` refuses anything but 3D.
Two ways:

- **Thin 3D meshes.** Periodic, the smallest number of cells the stencil allows in the ignorable
  directions. No new code. A 1D problem costs about 64 times its 1D price with WENO5, a 2D problem 8 times.
- **Reduced forms.** A form on $M \times \mathbb R$ that does not depend on $z$ is a pair of forms on $M$:
  $\Lambda^k(M) \oplus \Lambda^{k-1}(M)\,dz$. In 2D, $B$ becomes a straight 1-form $\beta$ (the in-plane
  field, $d\beta = 0$) and a straight 2-form $b$ (the out-of-plane component); $m$ becomes the 2D momentum
  and a scalar density $m_z$; $D$ splits the same way. The Lie derivative splits into the 2D Lie derivatives
  plus one coupling, $b_t \ni d(u_z\beta)$ with its adjoint in $m_z$, a wedge of a 0-form and a 1-form that
  DecLib++ has. In 1D the normal field is a constant and the transverse components are densities on the dual
  cells, which is the layout of the pilot.

Proposed: thin meshes for steps 1 and 2, reduced forms as step 3, before the test catalogue grows.

## C. Ideal MHD

### C.1 Continuum

State $(m, \rho, s, B)$, $H = \int \frac{|m|^2}{2\rho} + \rho e(\rho, s/\rho) + \frac{1}{2\mu_0}B\wedge\star B$.
With $u = \delta H/\delta m$ and $\mathsf H = \delta H/\delta B = \star B/\mu_0$, the Lie–Poisson bracket
with $B$ as an advected 2-form gives

$$
\rho_t = -L_u\rho,\quad s_t = -L_us,\quad B_t = -d\,i_uB,\quad
m_t = -L_um - \rho\,d\tfrac{\delta H}{\delta\rho} - s\,dT + (d\mathsf H)\times B .
$$

### C.2 Discrete

A Hamiltonian `mhd`: the `compressible-euler` energy (any equation of state) plus
$\frac{1}{2}\langle B, \star_{1/\mu_0} B\rangle$, with $B$ declared as an active straight 2-form. The bracket
is `lie-poisson` unchanged, with `closed: true` for $B$:

$$
B_t = -d\,I_B u, \qquad m_t \ni (d\,I_B)^\dagger\,\mathsf H = I_B^\dagger J,\quad J = d\mathsf H .
$$

The electromotive force $-I_Bu$ is a straight 1-form on the dual edges, the layout of constrained
transport. Properties:

- $dB_t = 0$ identically. Mass and entropy are flux differences.
- Energy: every block has its adjoint, for any reconstruction, as today.
- Pressure and temperature stay positive for any $B$: the state carries $s$, not the total energy, so
  $p(\rho, s) > 0$ whenever $\rho > 0$. The low-$\beta$ failure of total-energy schemes cannot happen. The
  invariant-domain argument for $\{\rho > 0,\ s \ge \sigma_{\min}\rho\}$ is that of Euler, because the
  Lorentz force changes $m$ only.
- Momentum: section C.3.

Statistics: `magnetic_energy`, `max_divB`, total momentum per component, cross helicity
$\langle u^\flat, B\rangle$. `max_wavespeed` is the fast magnetosonic speed. New initial conditions take
$B$ from a vector potential on the dual edges where one exists ($B = dA$, so $dB = 0$ to round-off) and
from face fluxes otherwise.

### C.3 Momentum and the face values of $B$

The total Lorentz force in a constant direction $e$ is $\langle d\,I_Be, \star B\rangle/\mu_0$, the pairing
of $B$ with its own discrete translation derivative.

- **Centered.** $d\,i^c_e B$ is the central difference of $B$ when $dB = 0$, the star commutes with it on a
  uniform grid, and the sum vanishes: $2\times10^{-16}$ in the 3D check (section H.1). With the Gibbs–Duhem
  face values for $\rho$ and $s$ the whole momentum equation is then a difference of face fluxes.
- **Upwind-biased inside the bracket** (what `lie-poisson` does today for every advected quantity). The
  translation derivative is one-sided along the frozen velocity, and the sum is
  $\tfrac12\sum(\Delta B)^2$ per upwind face in 1D: a force along the flow where $B$ jumps. It is
  first order in smooth flow and $O(1)$ per unit area in a captured shock. The bracket stays skew, so the
  magnetic energy that the upwinding removes becomes kinetic energy, with no entropy. This is variant B's
  mechanism.
- **Upwind-biased induction, centered force, heating** (key `induction: heating`, name open). The
  bracket keeps the centered $I^c_B$. The difference of the electromotive forces,
  $\delta\mathcal E = (I_B - I^c_B)u$ on the dual edges, enters Faraday's law alone, and its power
  $\langle J, \delta\mathcal E\rangle$, local to each primal face, goes to the entropy of the two cells
  beside it as heat. Mass, momentum, energy and $dB$ are exact. For first-order upwind in 1D the heat is
  $\tfrac12|u|h\,J^2 \ge 0$, a numerical resistivity with its Joule heating. For WENO5 the sign is not
  definite: the negative part was 15 to 30 % of the net heat in the pilot. This is candidate A's mechanism, with the
  difference that the dissipative flux is not limited.

Pilot (section H.2), Brio–Wu, momentum defect as a share of the momentum change at 200, 400, 800 cells:
first-order upwind 14, 10, 7 %; WENO5 1.2, 0.7, 0.4 %. With WENO5 the solution cannot be told from the
centered one, with first-order upwind the velocity behind the right-going slow shock is 10 % off at 3200
cells.

Proposed: the default follows the ask (WENO or TENO in the bracket, `weno5` first), first-order upwind is
refused for $B$ in the examples and documented as non-convergent in the momentum, `induction: heating` is
the option with exact momentum, and step 2 measures both in 3D before the default is fixed. Reconstructions
that fall back to the upwind cell next to walls need the same care when walls arrive.

Not proposed, but possible: blending to the centered value where the flow compresses, as
`expanding_faces` does. In the pilot it did not reduce the defect (0.45 % against 0.4 % at 800 cells).

### C.4 Mapped and non-uniform grids

On a non-uniform grid the star does not commute with the translation derivative and the centered
Lorentz force is not exactly conservative. The same holds for the pressure force today (first order next to
walls, TODO S4). Left for later.

## D. Extended MHD

### D.1 Continuum

State $(m, \rho, s, B^*)$ with $B^* = B + d_e^2\,d\big(\star\,\tfrac{d\star B}{\rho}\big)$, in Alfvén units.
$H = \int \frac{|m|^2}{2\rho} + \rho e + \frac12 B^*\wedge\star B$, which is
$\frac12|B|^2 + \frac{d_e^2}{2}\frac{|J|^2}{\rho}$ with $J = d\star B$. Then $\delta H/\delta B^* = \star B$
and $\delta H/\delta\rho$ gains $+d_e^2|J|^2/(2\rho^2)$. The bracket (Abdelhamid, Kawazoe and Yoshida 2015;
D'Avignon, Morrison and Lingam 2016) is the MHD bracket in $B^*$ plus

$$
\{F, G\}_{X} = -d_i\int \frac{B^*}{\rho}\cdot(\nabla\times F_{B^*})\times(\nabla\times G_{B^*})
 + d_e^2\int \frac{\nabla\times u}{\rho}\cdot(\nabla\times F_{B^*})\times(\nabla\times G_{B^*}),
$$

so that $B^*_t = -d\,i_uB^* + d_i\,d\,i_{J/\rho}B^* - d_e^2\,d\,i_{J/\rho}\,\omega$ with $\omega = du^\flat$.
For $d_e = 0$ this is $B_t = -d\,i_{u_e}B$ with the electron velocity $u_e = u - d_iJ/\rho$: the field is
frozen into the electrons. Lingam, Morrison and Miloshevich (2015) show that XMHD is two MHD-like brackets
in $B_\pm = B^* + \kappa_\pm\,\omega$, the canonical vorticities of the two species, which is the link to
the canonical-momentum version of section E.4.

### D.2 Discrete

$J = d\mathsf H$ is a twisted 2-form on the primal faces, like the mass flux, so $J/\rho$ is a velocity in
DecLib++'s flux representation: the Hall term is `LieDerivative` of $B^*$ with `LieOptions::density`
($L_{F/\bar\rho}$ with $F = J$). Write $Q$ for the division of a flux by the face density and
$S_Z = I_Z\,Q$ for a 2-form $Z$. The new block on $B^*$ is

$$
B^*_t \ni d\,\Big[d_i\,\tfrac12\big(S_{B^*} - S_{B^*}^\dagger\big) - d_e^2\,\tfrac12\big(S_\omega - S_\omega^\dagger\big)\Big]\,d\,a_{B^*},
$$

applied to $a_{B^*} = \mathsf H$. Taking the skew part is what makes the block energy-neutral: the
continuum form $\langle J, i_{J/\rho}B\rangle = 0$ does not hold for the discrete interior product, whose
two components are evaluated on different faces. It is the device `velocity-gradient` uses for the momentum
advection. Properties:

- $dB^* = 0$ and energy exact. The block does not act on $m$, so it adds no momentum defect: the Hall
  transport can be upwinded freely.
- The upwind side should come from the electron flux $F - d_iJ$ for the MHD and Hall parts together, one
  transport by $u_e$ instead of two upwinded separately. DecLib++'s frozen extrusion
  $E(s, \omega; w, \beta)$ reads the upwind side from its own argument $s$, so this is available.
- $B$ from $B^*$: solve $(1 + d_e^2\,d\,Q\star d\star)B = B^*$, symmetric positive definite on closed
  forms, once per gradient evaluation, with the frozen $\rho$. For $d_e = 0$ there is no solve.
- Momentum: exact in the cases where MHD is exact when $d_e = 0$. With $d_e > 0$ the magnetic energy
  depends on $\rho$ through $1/\bar\rho$, the chain rule for it is not satisfied by any mean I know, and the
  defect is $O(d_e^2h^2)$.
- Time step: whistlers have $\omega \propto d_i k^2$ for $d_e = 0$, so explicit steps scale with $h^2$.
  Electron inertia caps the whistler speed. The energy-conserving integrator is the natural one here.
- Thermodynamics: one entropy $s$, advected by $u$. An electron entropy advected by $u_e$ (the Biermann
  battery) fits the same framework as a density transported by the electron flux; not in the first version.

## E. Euler–Maxwell

### E.1 Common ground

One fluid: $\rho_t = -dF$, $D_t = d\mathsf H - aF$, $B_t = -dE$,
$m_t = \ldots + a\rho\,(E - i_uB)$, with Gauss's law $dD = a\rho + \varrho_b$, $\varrho_b$ the fixed
background charge. The residual $dD - a\rho$ is constant in time; on a periodic domain the total charge is
zero, so one fluid needs the background. Total momentum is conserved when the background feels no net
force (uniform background and $E$ of zero mean), and for two fluids without a background.

Charge: $dD_t = -a\,dF$ and $\rho_t = -dF$ with the same array $F$. This is constrained transport for
Gauss's law (Balsara, Amano, Garain and Kim 2016 do the same in finite volumes). It holds for whatever $F$
the scheme uses, so the rule is: **$J = \sum_\sigma a_\sigma \times$ (the complete mass flux of species
$\sigma$)**, bracket, metric bracket, limiter and boundary terms together. Statistic `gauss_residual`:
the largest change of $dD - \sum a_\sigma\rho_\sigma$ since the start.

### E.2 Fluid momentum

State $(m, \rho, s, D, B)$; $H$ is the sum of the fluid and the Maxwell energies. The bracket is
`lie-poisson` + `born-infeld` + a new block `charge-coupling` (Spencer and Kaufman 1982):

$$
\{F, G\} \ni a\int \rho\,\big(F_m\cdot G_D - G_m\cdot F_D\big) + a\int \rho\,B(F_m, G_m).
$$

Discrete:

- Electric part: $D_t \ni -a\,I_\rho u$ and $m_t \ni a\,I_\rho^\dagger E$. A pair of adjoints, so
  $J\cdot E$ leaves the field and enters the fluid exactly. $I_\rho$ is the bracket's own flux map (the
  Gibbs–Duhem face densities included).
- Magnetic part: an antisymmetric form $\Lambda(u, w) = \Omega_B(I_\rho u, I_\rho w)$ on face fluxes,
  evaluated where $B$ lives:
  $$\Omega_B(F, G) = \sum_{\text{edges } e \parallel k} B_e\,\frac{\tilde F_i\tilde G_j - \tilde F_j\tilde G_i}{\tilde\rho_e},$$
  with $\tilde F_i$ the mean of the two $i$-faces that share the edge and $\tilde\rho_e$ the mean of the four
  cells around it. Antisymmetry gives zero work.
- Maxwell is the Yee scheme with a current. Nothing transports $D$ or $B$, so there is nothing to upwind
  in the fields. Light waves are dispersive and undamped as in `maxwell` today.

Total momentum is $\sum m + \langle D, i^c_eB\rangle$ (the field momentum $D\times B$ as the pairing of $D$
with the centered $i_eB$). Checked in 3D on random data (section H.1): its rate is $3\times10^{-15}$ with the
edge form and arithmetic face densities; $7\times10^{-3}$ relative with the face-based skew form
$\tfrac12(\langle F_w, i_uB\rangle - \langle F_u, i_wB\rangle)$; $10^{-4}$ relative with the edge form and
logarithmic-mean face densities. So the Gibbs–Duhem face densities, which make the pressure force exact,
leave a small defect in the magnetic force, and upwind densities a larger one. I showed that no
antisymmetric form removes it for general face densities with $J = aF$; a divergence-free correction of the
current might (open question 5).

### E.3 Total momentum

State $(P, \rho, s, D, B)$ with $P = m + D\times B$, discretely $P = m + G$,
$\langle G, w\rangle = \langle D, i^c_wB\rangle$. With $H(P, \ldots) = \sum|P - G|^2/(2\rho) + \ldots$:

$$
\frac{\delta H}{\delta P} = u,\qquad
\frac{\delta H}{\delta D} = E - i_uB =: E',\qquad
\frac{\delta H}{\delta B} = \mathsf H + i_uD =: \mathsf H',
$$

the fields in the frame of the fluid. In these variables the bracket of the charged fluid is the
Lie–Poisson bracket of $P$ with $\rho$, $s$, $D$ and $B$ all advected, plus the Maxwell bracket (Holm 1986):

$$
D_t = -L_uD + d\mathsf H',\qquad B_t = -L_uB - dE',\qquad
P_t = -L_uP + \text{diamond terms of } \rho, s, D, B .
$$

$L_uD = d\,i_uD + i_u\,dD$ and $i_u\,dD = a\,i_u\rho$ by Gauss's law, which is how the current appears. The
charge is not in the bracket and not in the Hamiltonian, only in the data.

Discrete: `lie-poisson` with $D$ and $B$ as advected 2-forms, `born-infeld` fed with $E'$ and
$\mathsf H'$, and a Hamiltonian `charged-fluid` whose kinetic energy contains $G$. Three points:

- The non-closed term of $D$ is built from the mass flux, $I_{dD}w := a\,I_\rho w$ (complete mass flux,
  E.1), not by reconstructing $dD$. Gauss's law is then exact by construction instead of by the two
  densities following the same equation. Its diamond term is $a\,I_\rho^\dagger E'$, the Lorentz force.
- The centered transport of $D$ is defined as minus the transpose of $i^c$ on $B$-type forms. Then the
  transport of $D$ and the $i_uD$ inside $\mathsf H'$ cancel exactly and the field equations are those of
  E.2, Yee with the current $aF$. With WENO or TENO the difference from the centered map stays: an
  upwind dissipation of $D$ and $B$ along the flow, $O(|u|h^p)$. A light wave crossing a moving plasma is
  damped by it; test T6 measures how much.
- Momentum: $\sum P$ is exact when the face value of $G$ in the transport of $P$ is the product mean
  $\tfrac12\big(G(\tau B, D) + G(B, \tau D)\big)$ of the two cells ($\tau$ the shift across the face),
  the rule for bilinear energies (derived, not yet checked numerically). It needs the same kind of
  correction block as `face_means: gibbs-duhem`. With WENO or TENO for $D$ and $B$ the defect of C.3
  returns, and `induction: heating` applies in the same way.

Why this version: it is the one the ask describes ($B$ and $D$ on the transport operators), it becomes
MHD when $E' \to 0$, and $\sum P$ is linear in the state.

### E.4 Canonical momentum

State $(M, \rho, s, A, D)$, $M = m + a\rho A$, $B = dA$, temporal gauge. The bracket is `lie-poisson` for
$(M, \rho, s)$ plus the canonical bracket $A_t = -\delta H/\delta D$, $D_t = \delta H/\delta A$, with no
coupling term. The coupling is in $H = \int|M - a\rho A|^2/(2\rho) + \ldots$.

Discrete: $A$ and $D$ are collocated on the primal faces. "$\rho A$ in a cell" has to be chosen, and the
charge decides it: $\delta H/\delta A$ must contain $-aF$ with $F$ the mass flux of the continuity equation,
so $m = M - a\,I_\rho^\dagger A$, the transpose of the mass flux map. Consequences:

- $H$ is a function of the state only if $I_\rho$ is: centered, arithmetic face density. Then charge and
  energy are exact, and Gauss's law is the conserved generator of the discrete gauge symmetry
  $A \to A + d\varphi$, $M \to M + a\,I_\rho^\dagger d\varphi$.
- With WENO, a limiter or the Gibbs–Duhem values for $\rho$ the flux map depends on the frozen state or on
  $dH$ itself, and either the charge or the energy is lost. So this version has no upwinding of the density
  and no exact pressure force: all shock capturing is the metric bracket's.
- $\delta H/\delta\rho$ gains $-a\,(i_u)^\dagger A$ (the discrete $u\cdot A$). The regularization must read
  the fluid's own $\mu$ and $u$, not this gradient (section F.1).
- The magnetic force is not designed, it comes out of the transport of $M$. Whether total momentum is
  exact is not known.
- What it offers: the simplest bracket, potentials for helicities, and the route to XMHD through the
  canonical vorticities.

Proposed: implement it last and for smooth problems, as the reference point of the comparison.

### E.5 Two fluids

- **Fluid momenta.** Two `lie-poisson` brackets $(m_\sigma, \rho_\sigma, s_\sigma)$, one `born-infeld`,
  two `charge-coupling` blocks. $D_t = d\mathsf H - \sum_\sigma a_\sigma F_\sigma$. Everything of E.2
  holds species by species. Needs brackets that take their variable names from the configuration.
- **Canonical momenta.** $M_\sigma = m_\sigma + a_\sigma I_{\rho_\sigma}^\dagger A$ with one shared pair
  $(A, D)$; the restrictions of E.4 for each species.
- **Total momentum.** One of the two momenta is replaced by $P = m_i + m_e + G$, here the ions'. Then
  $\delta H/\delta P = u_i$ and $\delta H/\delta m_e = u_e - u_i =: w$. Everything is advected by $u_i$
  through the bracket of $P$ ($m_e$ as a covector-valued density), and the electrons keep their own bracket
  and a `charge-coupling` block for the relative motion: $D_t \ni -a_e I_{\rho_e}w$. The current is
  $i_{u_i}dD + a_e i_w\rho_e$. The electron density is then transported twice, by $u_i$ and by $w$,
  each with its own upwind side, which is poor when $|w| \gg |u_i|$. This is the least settled part of the
  plan; I would decide its form after the single-fluid comparison.

### E.6 The three versions side by side

| | Fluid momentum | Total momentum | Canonical momentum |
|---|---|---|---|
| State | $m, \rho, s, D, B$ | $P, \rho, s, D, B$ | $M, \rho, s, A, D$ |
| Bracket | LP + Maxwell + coupling block | LP (with $D$, $B$ advected) + Maxwell | LP + canonical pair |
| Hamiltonian | fluid + field | kinetic energy holds $D\times B$ | kinetic energy holds $\rho A$ |
| WENO or TENO on | $\rho$, $s$, $m$ | $\rho$, $s$, $P$, $D$, $B$ | $s$, $M$ (not $\rho$) |
| Charge | exact, any transport | exact (current from the mass flux) | exact with centered $\rho$ only |
| Total momentum | exact: edge form, arithmetic $\bar\rho$ | exact: product means, centered $D$, $B$ | not known |
| Total momentum in the state | quadratic | linear, kept by explicit RK | cubic |
| MHD limit | stiff | natural | stiff |
| New code | coupling block, $\Omega_B$ | Hamiltonian, Gauss term, product means | canonical bracket, Hamiltonian |

## F. Viscous regularization of the fluid

### F.1 What it reads

`viscous-regularization` keeps its form, per fluid. It must take the chemical potential, temperature and
velocity from the fluid's own thermodynamics (`FluidHamiltonian`), not from the full gradient, because
$\delta H/\delta\rho$ gains terms that are not thermodynamic ($d_e^2|J|^2/2\rho^2$ in XMHD,
$-a\,u\cdot A$ in the canonical version). The momentum it diffuses is the kinetic one, $m = P - G$ or
$M - a I_\rho^\dagger A$. To check in step 1 for MHD, where the gradient has no such term.

Wave speed of the coefficient and of the limiter's low-order update: the fluid's (Dao, Nazarov and Tomas
2024 make the same choice and prove the Euler invariant domain with it). The time step needs the fast
magnetosonic speed, or $c$ and $\omega_p$ for Euler–Maxwell.

### F.2 Mass diffusion carries charge

The regularization diffuses mass: $\rho_t \ni -dF^{v}$. For Gauss's law the current must contain
$aF^{v}$, so the metric bracket gets a row for $D$. Two ways to keep the energy:

- **Electrochemical force** (proposed). The force of the mass channel becomes the jump of
  $\mu + a\varphi$, discretely $[\mu] - a\,E_f\,|e_f|$ on each face, as for any charged species. The bracket
  stays symmetric, positive and degenerate, so energy is exact and the entropy grows. The regularization
  then also conducts, with a conductivity proportional to $a^2$ times its mass diffusivity, active where the
  sensor is.
- **Current plus heat.** $D_t \ni -aF^v$ with the Guermond–Popov flux unchanged, and the power
  $aF^v\cdot E$ put into the entropy. Energy exact, entropy source of either sign.

MHD and XMHD are quasi-neutral and have no such term. In the total-momentum version the same $F^v$ enters
through the Gauss term.

## G. Time integration

- Explicit SSP Runge–Kutta: MHD and XMHD without the Hall term at the fast-speed CFL; Euler–Maxwell only
  with $c$ and $\omega_p$ resolved (the normalized test problems are). Linear invariants (mass, charge,
  $dB$, $\sum P$ in MHD and in the total-momentum version) are exact.
- `energy-conserving` (AVF, Newton or Anderson): exact energy, unconditionally stable for the linear
  plasma and light oscillations, the integrator for Hall MHD. `solver: sweeps` rebuilds $s$ from each cell's
  energy balance; the magnetic energy is on the faces, so the hook `restore_local_energy` has to be shown
  to work with the Lorentz work as the only exchange (step 2).
- Splitting: a split that advances the densities in one substep and the current in another breaks Gauss's
  law unless the second substep uses the time-integrated mass flux of the first. Any `split` configuration
  for Euler–Maxwell must keep the transport of $\rho$ and the current together.
- Staggered integrators (Yee, Störmer–Verlet) for the Maxwell part of the fluid-momentum version are a
  later option; they refuse models with a metric bracket today.

## H. Pilot results

Programs in the project files, `mhd-euler-maxwell/`: `identities3d.py`, `mhd1d.py`, `tangential.py`,
`plateau.py`, with their output as text files and one figure.

### H.1 Identities in 3D (random smooth data, $8^3$ periodic cells, $dB = 0$, Gauss's law)

| Check | Result |
|---|---|
| MHD, centered: $\langle d\,i_eB, \star B\rangle$ | $2\times10^{-16}$ |
| Euler–Maxwell: $d(D_t) + a\,dF$ | $6\times10^{-16}$ |
| Fluid + field momentum rate, edge form $\Omega_B$, arithmetic $\bar\rho$ | $3\times10^{-15}$ (forces of size 2 to 13) |
| The same, face-based skew form | $5\times10^{-2}$ |
| The same, edge form, logarithmic-mean $\bar\rho$ | $1\times10^{-3}$ |

### H.2 Brio–Wu in 1D ($\gamma = 2$, $t = 0.1$, sensor viscosity on the fluid only, SSPRK3, CFL 0.3)

Layout of the 3D scheme reduced to $x$: fluid in the cells with Gibbs–Duhem face values, $B_y$ on the
faces. Reference: MUSCL–HLL finite volumes on 12800 cells. $L^1$ errors at 800 cells; momentum defect
after the boundary fluxes are subtracted (the momentum change is 0.09); energy drift is the time error.

| $B$ in the cell | $\rho$ | $u$ | $B_y$ | Momentum defect at 200, 400, 800 | Heat (negative part) |
|---|---|---|---|---|---|
| centered | 8.8e-3 | 1.02e-2 | 9.2e-3 | round-off | – |
| upwind, in the bracket | 1.10e-2 | 2.71e-2 | 1.74e-2 | 1.3e-2, 8.8e-3, 6.6e-3 | – |
| WENO5, in the bracket | 8.8e-3 | 1.12e-2 | 9.5e-3 | 1.1e-3, 6.0e-4, 3.5e-4 | – |
| WENO5, blended to centered in compression | 8.8e-3 | 1.10e-2 | 9.4e-3 | 1.4e-3, 7.3e-4, 4.0e-4 | – |
| upwind induction, heating | 9.4e-3 | 1.21e-2 | 1.08e-2 | round-off | 2.9e-3 (0) |
| WENO5 induction, heating | 8.8e-3 | 1.02e-2 | 9.2e-3 | round-off | 2.7e-4 (−7.9e-5) |

Every variant produces the compound wave of the reference. The states between the waves converge slowly:
$u$ behind the right-going slow shock is −0.230, −0.235, −0.237 at 800, 1600, 3200 cells for the centered
variant against −0.2397, and −0.203, −0.211, −0.215 for upwind in the bracket. The contact is much wider than
the reference's, as for Euler with this viscosity.

### H.3 Advected current sheet ($B_y$ from 0.2 to 1 and back, uniform total pressure, $u = 1$, $t = 0.3$)

| $B$ in the cell | $\min B_y$ at 200, 400 cells | Total variation (exact 1.6) |
|---|---|---|
| centered | 0.065, 0.084 | 3.7, 2.9 |
| upwind | 0.196, 0.197 | 1.55, 1.60 |
| WENO5 | 0.198, 0.198 | 1.59, 1.61 |

The fluid's viscosity, first order or with the sensor, does not remove the oscillations of the centered
transport, since the density and velocity are uniform across the sheet.

### H.4 What the pilot does not show

It is 1D, with one transverse component, an ideal gas and explicit steps. Not covered: rotational
discontinuities, 2D current sheets, TENO, strong shocks that need the energy-conserving step, Euler–Maxwell
in time, the total- and canonical-momentum versions, XMHD.

## I. Test problems

Units: $\mu_0 = 1$ for MHD (the $\sqrt{4\pi}$ of the references absorbed into $B$). "Exact" means an exact
solution to compare with; otherwise the reference is a published figure or a fine-grid run. Each problem
becomes an initial condition with a documented block, and the ones marked ✱ a study of the verification
report. Problems that need walls or open faces wait for step 9, or run on doubled periodic domains where
noted.

### I.1 Exact discrete properties (unit tests, every model)

| | Test |
|---|---|
| P1 | Bracket skew on random data: $\langle a, Jb\rangle = -\langle b, Ja\rangle$, every reconstruction |
| P2 | $dB_t = 0$ and `gauss_residual` to round-off on random data, with the limiter and the regularization on |
| P3 | Total momentum rate to round-off in the cases the table of the summary calls exact; its size in the others |
| P4 | Energy to solver tolerance with `energy-conserving`; mass, charge, $dB$ to round-off with every integrator |
| P5 | Metric bracket: symmetric, degenerate on $H$, $(S, S) \ge 0$; $B$ untouched by it |
| P6 | Limits: MHD with $B = 0$ equals Euler bit for bit; Euler–Maxwell with $a = 0$ equals Euler plus Maxwell; XMHD with $d_i = d_e = 0$ equals MHD |
| P7 | Linearization (tangent, adjoint) of every new block against differences |

### I.2 Ideal MHD, smooth and exact

| | Problem | Reference | Dim | Use |
|---|---|---|---|---|
| M1 ✱ | Circularly polarized Alfvén wave, travelling and standing: $\rho = 1$, $p = 0.1$, $\gamma = 5/3$, $B_\parallel = 1$, $u_\perp = B_\perp = 0.1\sin 2\pi x_\parallel$, $u_z = B_z = 0.1\cos 2\pi x_\parallel$ | Tóth 2000; Gardiner and Stone 2005, 2008 | 1, 2 (rotated), 3 | exact nonlinear solution: convergence of every reconstruction |
| M2 ✱ | Linear fast, slow, Alfvén and entropy waves, amplitude $10^{-6}$ on $\rho = 1$, $p = 1/\gamma$, $B = (1, \sqrt2, 1/2)$ | Stone et al. 2008 (Athena) | 1, 3 | exact: each wave family separately |
| M3 ✱ | Magnetized isodensity vortex, advected | Balsara 2004 | 2 | exact: convergence with shear |
| M4 | Magnetic field loop advection: $A_z = A_0(R - r)$, $R = 0.3$, $A_0 = 10^{-3}$, $\rho = p = 1$, $u = (2, 1)$, one period | Gardiner and Stone 2005, 2008 | 2, 3 | transport of $B$ alone; no out-of-plane field may appear; energy decay |
| M5 | Steady states: force-free (Beltrami, ABC) field with uniform pressure; sheared field with $p + B^2/2$ uniform | Arnold–Beltrami–Childress fields | 1, 3 | how well a balance is kept |
| M6 | Rotational discontinuity (180° rotation in the $y$–$z$ plane) and the pilot's current sheet | Falle, Komissarov and Joarder 1998 | 1 | undamped waves of $B$: oscillation, momentum defect |

### I.3 Ideal MHD, Riemann problems in 1D

| | Problem | Reference | Use |
|---|---|---|---|
| M7 ✱ | Brio–Wu: $\gamma = 2$, $B_x = 0.75$, left $(\rho, p, B_y) = (1, 1, 1)$, right $(0.125, 0.1, -1)$, $t = 0.1$; also $\gamma = 5/3$ (Ryu–Jones 5a) | Brio and Wu 1988 | compound wave; the pilot's problem |
| M8 ✱ | Ryu–Jones 1a to 5b (eleven problems, states in their table): strong fast shocks (1a, 1b), all seven waves (2a, the problem of Dai and Woodward 1994; 2b), magnetosonic rarefactions (3b), switch-on and switch-off waves (4a to 4d), compound waves (5a, 5b) | Ryu and Jones 1995; Dai and Woodward 1994 | the standard catalogue |
| M9 | Almost coplanar problems, twist angles near $\pi$ | Torrilhon 2003 | non-uniform convergence to the regular solution |
| M10 | Strong rarefactions of the Einfeldt type with a field | Miyoshi and Kusano 2005 | positivity near vacuum |
| M11 | Shu–Osher with a field | Susanto et al. 2013 | shock and smooth waves together |
| M12 | Isolated fast and slow shocks from the jump conditions, stationary and slowly moving | Falle, Komissarov and Joarder 1998 | shock speed against the momentum defect (C.3) |

### I.4 Ideal MHD in 2D and 3D

| | Problem | Reference | Use |
|---|---|---|---|
| M13 ✱ | Orszag–Tang: $[0, 1]^2$, $\rho = 25/(36\pi)$, $p = 5/(12\pi)$, $\gamma = 5/3$, $u = (-\sin 2\pi y, \sin 2\pi x)$, $B = B_0(-\sin 2\pi y, \sin 4\pi x)$, $B_0 = 1/\sqrt{4\pi}$, $t = 0.5$ | Orszag and Tang 1979; Dahlburg and Picone 1989; Tóth 2000 | shocks and turbulence; 3D version of Helzel, Rossmanith and Taetz 2011 |
| M14 ✱ | Rotor, first ($u_0 = 2$, $p = 1$, $B_x = 5/\sqrt{4\pi}$, $\gamma = 1.4$, $t = 0.15$) and second ($u_0 = 1$, $p = 0.5$, $B_x = 2.5/\sqrt{4\pi}$, $\gamma = 5/3$, $t = 0.295$); $\rho = 10$ for $r < 0.1$, tapered to 1 at $0.115$ | Balsara and Spicer 1999; Tóth 2000 | torsional Alfvén waves |
| M15 ✱ | Blast in a magnetized medium: $\rho = 1$, $p = 0.1$, $p = 10$ for $r < 0.1$, $B = (1/\sqrt2, 1/\sqrt2)$, $\gamma = 5/3$, $t = 0.2$; strong version $p = 1000$, $B_x = 100/\sqrt{4\pi}$, $\gamma = 1.4$, $t = 0.01$; low-$\beta$ version | Balsara and Spicer 1999; Londrillo and Del Zanna 2000; Stone et al. 2008; Balsara 2012 | positivity at low $\beta$ (section C.2) |
| M16 | Current sheet with a velocity perturbation | Hawley and Stone 1995; Gardiner and Stone 2005 | reconnection by numerical dissipation alone; robustness |
| M17 | Magnetized Kelvin–Helmholtz instability | Frank, Jones, Ryu and Gaalaas 1996 | growth rate, saturation |
| M18 | Shock–cloud interaction | Dai and Woodward 1998; Tóth 2000 | shock with a field crossing a contact |
| M19 | 2D Riemann problems with a field | Dedner et al. 2002 | 2D wave interactions |
| M20 | Magnetized Noh problem | Velikovich, Giuliani, Zalesak, Thornhill and Gardiner 2012 | exact; strong shock, needs the energy-conserving step |
| M21 | Taylor–Green vortex with a field, 3D | Lee et al. 2010; Derigs et al. 2018 | 3D, energy spectra |
| M22 | Mach 800 jets | Wu and Shu 2018, 2019 | needs inflow faces; later |

### I.5 Hall and extended MHD

| | Problem | Reference | Use |
|---|---|---|---|
| X1 ✱ | Whistler wave: $\rho = 1$, $u_x = -0.001$, $B_x = 100$, $p = 1$, $\gamma = 5/3$, ion mass per charge 35.1076, $k = \pi/100$, $\delta B = 10^{-3}$, one period $t \approx 1.181$; phase speed $c_w = W/2 + \sqrt{c_A^2 + W^2/4}$, $W = d_ik|B|/\rho$; rotated 2D version | Tóth, Ma and Gombosi 2008 | exact dispersion; convergence |
| X2 ✱ | Circularly polarized waves of Hall MHD and XMHD at finite amplitude, both polarizations | Mahajan and Krishan 2005; Abdelhamid and Yoshida 2016 | exact nonlinear solutions with $d_i$ and $d_e$ |
| X3 | Dispersion with electron inertia: whistler speed saturates at $kd_e \sim 1$ | Amano 2015 | the solve for $B$, time step |
| X4 | Brio–Wu with the Hall term, $d_i$ from 0 to the domain size | Srinivasan and Shumlak 2011; Amano 2015 | dispersive wave trains; limit to M7 |
| X5 ✱ | GEM reconnection challenge: Harris sheet $B_x = \tanh(y/\lambda)$, $\lambda = 0.5\,d_i$, $n = \operatorname{sech}^2(y/\lambda) + 0.2$, flux perturbation $\psi_0 = 0.1$, $L_x = 25.6$, $L_y = 12.8$ (in $d_i$); as two sheets on a periodic domain until walls exist | Birn et al. 2001; Tóth, Ma and Gombosi 2008 | reconnected flux against the published curves; quadrupolar out-of-plane field |
| X6 | Collisionless reconnection by electron inertia alone | Grasso, Tassi, Abdelhamid and Morrison 2017 | $d_e$ block; invariants |
| X7 | Orszag–Tang at ion scales | Amano 2015 | limit $d_i \to 0$ to M13 |
| X8 | Casimirs: generalized helicities of the two canonical vorticities as statistics | Lingam, Miloshevich and Morrison 2016 | how well Casimirs that are not built in are kept |

### I.6 Euler–Maxwell, one fluid

| | Problem | Reference | Use |
|---|---|---|---|
| S1 ✱ | Plasma oscillation, uniform and with a wavenumber: $\omega^2 = \omega_p^2 + c_s^2k^2$, $\omega_p^2 = a^2\rho_0/\varepsilon_0$ | Wang, Hakim et al. 2020 (uniform case); Miller et al. 2019 | exact; energy exchange between fluid and field; time integrators at $\omega_p\Delta t$ from 0.1 to 5 |
| S2 ✱ | Transverse light wave in a plasma: $\omega^2 = \omega_p^2 + c^2k^2$ | Miller et al. 2019 (O-wave) | exact; cutoff |
| S3 ✱ | With a uniform $B_0$: cyclotron rotation of a uniform flow; right- and left-handed circular waves, upper and lower branches; upper-hybrid oscillation $\omega^2 = \omega_p^2 + \omega_c^2$ | Miller et al. 2019; Stix, *Waves in Plasmas* | exact; the magnetic force block |
| S4 | Plasma wave beach: density rising to a cutoff, wave launched by a current | Smithe 2007; Wang, Hakim et al. 2020 | reflection at the cutoff; `current` forcing |
| S5 ✱ | Electrostatic shock tube and expansion into a low-density plasma | SAND2020-3112C (two-fluid form; here with a background) | shocks with charge separation; `gauss_residual` under the limiter |
| S6 | Light pulse on a plasma slab: radiation pressure | – (momentum budget is exact) | fluid plus field momentum, the three versions compared |
| S7 | Light wave across a uniformly drifting plasma | – | damping by the transport of $D$, $B$ in the total-momentum version (E.3) |
| S8 | Planar diocotron instability of an electron strip in a strong $B_0$ | Davidson, *Physics of Nonneutral Plasmas*; Crockatt and Shadid 2021 (cylindrical) | growth rate; cylindrical version needs walls |
| S9 | Rigid-rotor equilibrium of a non-neutral column | Davidson | steady state with $E$, $B$ and rotation balanced; needs walls |

### I.7 Euler–Maxwell, two fluids

| | Problem | Reference | Use |
|---|---|---|---|
| T1 ✱ | Two-fluid Brio–Wu: ions $\rho = 1 \mid 0.125$, electrons $\rho\,m_e/m_i$, $p_i = p_e = 5\times10^{-5} \mid 5\times10^{-6}$, $B = (0.75, \pm1, 0)$, $m_i/m_e = 1836$, Debye length 0.01, Larmor radius 10, 0.1, 0.001, $t = 0.1$ | Shumlak and Loverich 2003; Hakim, Loverich and Shumlak 2006; Kumar and Mishra 2012; Agnihotri et al. 2024 | from Euler-like to MHD-like with dispersive waves |
| T2 ✱ | Soliton: $\rho_i = 1 + \exp(-25|x - L/3|)$ on $[0, 12]$, $m_i/m_e = 25$, $t = 5$ | Baboolal 2001; Hakim, Loverich and Shumlak 2006 | ion-acoustic solitons |
| T3 ✱ | Longitudinal electron and ion plasma oscillations, ion-acoustic wave, circularly polarized waves, $m_i = 100\,m_e$ | Miller et al. 2019 | exact dispersion, convergence |
| T4 | Two-stream instability of two cold electron beams; Weibel (filamentation) instability of counter-streaming beams | cold-beam dispersion relations (Stix) | growth rates; two fluids of the same species |
| T5 | Two-fluid electrostatic shock: $n = 1 \mid 0.125$, $p_e = p_i = 0.5 \mid 0.05$, $m_e = 10^{-3}m_i$, $E = B = 0$ | SAND2020-3112C | Sod with charge separation |
| T6 ✱ | Two-fluid Orszag–Tang: $[0, 2\pi]^2$, $\rho = 25/9$ split 25:1, $m_i/m_e = 25$, $c = 20$, $d_i = 2\pi/25$ | Wang, Hakim et al. 2020; Agnihotri et al. 2024 | MHD limit and departures from it |
| T7 | Two-fluid rotor | Agnihotri et al. 2024 | as M14 |
| T8 ✱ | Two-fluid GEM challenge: $m_i/m_e = 25$, $T_i/T_e = 5$, $n_b = 0.2$, $\lambda = 0.5$, $L = 8\pi \times 4\pi$; two sheets on a periodic domain until walls exist | Birn et al. 2001; Hakim, Loverich and Shumlak 2006; Wang, Hakim et al. 2020 | reconnection rate against Hall MHD (X5) and published curves |
| T9 | Alfvén wave and vortex in the MHD limit ($d_i \to 0$, $c \to \infty$) | SAND2020-3112C (vortex in the MHD limit) | convergence to M1 and M3 |

## J. Steps

Each step is one pull request with its tests, user-guide section, examples and `TODO.md` rows. The pull
request of this plan touches only `plans/`, so it starts no CI run; step 1 points `TODO.md` item N1 here and
adds rows for XMHD, Euler–Maxwell and the gaps of section B.3.

1. **Ideal MHD on periodic 3D meshes.** Hamiltonian `mhd`; `closed: true`; initial conditions from a
   vector potential; statistics; the regularization reading the fluid's thermodynamics; keys for TENO and
   WENO-Z if PR 88's step has not landed. Tests P1 to P7, M1, M2, M4, M7 and M13 on thin meshes.
2. **Momentum and time stepping for MHD.** `induction: heating`; the 3D measurement of the momentum
   defect for every reconstruction; `energy-conserving` with `solver: sweeps`; the default for $B$. M6, M8,
   M12, M14, M15.
3. **Reduced forms for 1D and 2D** (if chosen, B.4), for `lie-poisson`, `born-infeld`, `mhd` and
   `maxwell`. Moves the studies of steps 1 and 2 to true 1D and 2D meshes; M3, M9 to M11, M16 to M19.
4. **Hall MHD**, then **electron inertia**: the skew Hall block with the electron upwind side; the solve
   for $B$. X1 to X8.
5. **Euler–Maxwell, one fluid, total momentum.** Hamiltonian `charged-fluid`; the Gauss term from the
   mass flux; product means; `gauss_residual`; charge in the regularization (F.2). S1 to S3, S5 to S7.
6. **Euler–Maxwell, one fluid, fluid momentum.** `charge-coupling` with $\Omega_B$. The same tests,
   compared with step 5.
7. **Euler–Maxwell, one fluid, canonical momentum.** Canonical bracket, Hamiltonian with
   $I_\rho^\dagger A$. Smooth tests, compared.
8. **Two fluids**: brackets with named variables; fluid momenta first, the other two after the comparison
   of steps 5 to 7 says which are worth it. T1 to T9.
9. **Boundaries**: transport of dual-hosted forms next to walls and open faces (DecLib++), conducting walls
   under `twisted-on-primal`, inflow of a field. M20, M22, S4, S8, S9, X5 and T8 with walls.
10. **Studies** in the verification report for the ✱ problems, and a written comparison of the three
    momentum versions.

Steps 4 and 5 to 7 do not depend on each other. Step 3 can move before step 2.

## K. Questions

1. **Readings.** XMHD, "single component" and "binary" as on the first page?
2. **Default for $B$ in MHD.** WENO or TENO inside the bracket (energy exact, no entropy, momentum defect of
   first order) with heating as the option, as proposed? Or heating (momentum exact, entropy source of either
   sign) as the default?
3. **1D and 2D.** Thin 3D meshes first and reduced forms as step 3, or reduced forms before anything else?
4. **Charge in the regularization.** The electrochemical force (the regularization then conducts) or current
   plus heat (F.2)?
5. **Magnetic force with Gibbs–Duhem densities** (fluid-momentum version): accept the measured defect
   ($10^{-4}$ relative on rough data), use arithmetic densities in the current, or should I look for a
   divergence-free correction of the current that restores exactness?
6. **Order of the Euler–Maxwell versions.** Total momentum first, as proposed, because it is the one with
   transport of $B$ and $D$?
7. **Two fluids in total-momentum form.** Ion frame as in E.5, or leave it out unless the single-fluid
   comparison favours the total-momentum version?
8. **Normalization.** Alfvén units for MHD and XMHD, and for Euler–Maxwell the Larmor radius and Debye length
   of Hakim et al., through the `scales` block?
9. **Biermann battery.** A separate electron entropy in XMHD now or later?

None of these blocks step 1.

## L. References

Brackets and models

- Abdelhamid, Kawazoe, Yoshida. Hamiltonian formalism of extended magnetohydrodynamics. J. Phys. A 48 (2015) 235502.
- Abdelhamid, Yoshida. Nonlinear Alfvén waves in extended magnetohydrodynamics. Phys. Plasmas 23 (2016) 022105.
- D'Avignon, Morrison, Lingam. Derivation of the Hall and extended magnetohydrodynamics brackets. Phys. Plasmas 23 (2016) 062101.
- Holm. Hamiltonian dynamics of a charged fluid, including electro- and magnetohydrodynamics. Phys. Lett. A 114 (1986) 137.
- Holm, Kupershmidt. Poisson brackets and Clebsch representations for magnetohydrodynamics, multifluid plasmas, and elasticity. Physica D 6 (1983) 347.
- Kimura, Morrison. On energy conservation in extended magnetohydrodynamics. Phys. Plasmas 21 (2014) 082101.
- Lingam, Morrison, Miloshevich. Remarkable connections between extended magnetohydrodynamics models. Phys. Plasmas 22 (2015) 072111.
- Lingam, Miloshevich, Morrison. Concomitant Hamiltonian and topological structures of extended magnetohydrodynamics. Phys. Lett. A 380 (2016) 2400.
- Mahajan, Krishan. Exact solution of the incompressible Hall magnetohydrodynamics. Mon. Not. R. Astron. Soc. 359 (2005) L27.
- Marsden, Weinstein. The Hamiltonian structure of the Maxwell–Vlasov equations. Physica D 4 (1982) 394.
- Spencer, Kaufman. Hamiltonian structure of two-fluid plasma dynamics. Phys. Rev. A 25 (1982) 2437.

Numerical methods

- Agnihotri, Bhoriya, Kumar, Chandrashekar, Balsara. Second order divergence constraint preserving entropy stable finite difference schemes for ideal two-fluid plasma flow equations. arXiv:2409.16004 (2024).
- Amano. Divergence-free approximate Riemann solver for the quasi-neutral two-fluid plasma model. J. Comput. Phys. 299 (2015) 863.
- Balsara, Amano, Garain, Kim. A high-order relativistic two-fluid electrodynamic scheme with consistent reconstruction of electromagnetic fields and a multidimensional Riemann solver for electromagnetism. J. Comput. Phys. 318 (2016) 169.
- Crockatt, Shadid. Sandia report SAND2021-7427 (2021): two-fluid Sod and Brio–Wu problems, cylindrical diocotron instability, GEM challenge.
- Dao, Lundgren, Nazarov. Viscous regularization of the MHD equations. arXiv:2402.03929 (2024).
- Dao, Nazarov, Tomas. Structure preserving numerical methods for the ideal compressible MHD system. arXiv:2310.18467 (2024).
- Evans, Hawley. Simulation of magnetohydrodynamic flows: a constrained transport method. Astrophys. J. 332 (1988) 659.
- Gardiner, Stone. An unsplit Godunov method for ideal MHD via constrained transport. J. Comput. Phys. 205 (2005) 509; in three dimensions, 227 (2008) 4123.
- Gawlik, Gay-Balmaz. A finite element method for MHD that preserves energy, cross-helicity, magnetic helicity, incompressibility, and div B = 0. J. Comput. Phys. 450 (2022) 110847.
- Hakim, Loverich, Shumlak. A high resolution wave propagation scheme for ideal two-fluid plasma equations. J. Comput. Phys. 219 (2006) 418.
- Kumar, Mishra. Entropy stable numerical schemes for two-fluid plasma equations. J. Sci. Comput. 52 (2012) 401.
- Laakmann, Hu, Farrell. Structure-preserving and helicity-conserving finite element approximations and preconditioning for the Hall MHD equations. J. Comput. Phys. 492 (2023) 112410.
- Miller, Cyr, Shadid, Kramer, Phillips, Conde, Pawlowski. IMEX and exact sequence discretization of the multi-fluid plasma model. J. Comput. Phys. 397 (2019) 108806.
- Sandia slides SAND2020-3112C (2020), on the scheme of Miller et al. 2019: electrostatic shock, plasma oscillations, circularly polarized waves, vortex in the MHD limit.
- Shumlak, Loverich. Approximate Riemann solver for the two-fluid plasma model. J. Comput. Phys. 187 (2003) 620.
- Srinivasan, Shumlak. Analytical and computational study of the ideal full two-fluid plasma model and asymptotic approximations for Hall-magnetohydrodynamics. Phys. Plasmas 18 (2011) 092113.
- Stone, Gardiner, Teuben, Hawley, Simon. Athena: a new code for astrophysical MHD. Astrophys. J. Suppl. 178 (2008) 137.
- Tóth. The $\nabla\cdot B = 0$ constraint in shock-capturing magnetohydrodynamics codes. J. Comput. Phys. 161 (2000) 605.
- Tóth, Ma, Gombosi. Hall magnetohydrodynamics on block-adaptive grids. J. Comput. Phys. 227 (2008) 6967.
- Wang, Hakim, Ng, Dong, Germaschewski. Exact and locally implicit source term solvers for multifluid-Maxwell systems. J. Comput. Phys. 415 (2020) 109510.
- Wu, Shu. A provably positive discontinuous Galerkin method for multidimensional ideal magnetohydrodynamics. SIAM J. Sci. Comput. 40 (2018) B1302.

Test problems

- Baboolal. Finite-difference modeling of solitons induced by a density hump in a plasma multi-fluid. Math. Comput. Simul. 55 (2001) 309.
- Balsara. Second-order-accurate schemes for magnetohydrodynamics with divergence-free reconstruction. Astrophys. J. Suppl. 151 (2004) 149.
- Balsara. Self-adjusting, positivity preserving high order schemes for hydrodynamics and magnetohydrodynamics. J. Comput. Phys. 231 (2012) 7504.
- Balsara, Spicer. A staggered mesh algorithm using high order Godunov fluxes to ensure solenoidal magnetic fields in magnetohydrodynamic simulations. J. Comput. Phys. 149 (1999) 270.
- Birn et al. Geospace Environmental Modeling (GEM) magnetic reconnection challenge. J. Geophys. Res. 106 (2001) 3715.
- Brio, Wu. An upwind differencing scheme for the equations of ideal magnetohydrodynamics. J. Comput. Phys. 75 (1988) 400.
- Dahlburg, Picone. Evolution of the Orszag–Tang vortex system in a compressible medium. Phys. Fluids B 1 (1989) 2153.
- Dai, Woodward. Extension of the piecewise parabolic method to multidimensional ideal magnetohydrodynamics. J. Comput. Phys. 115 (1994) 485; A simple finite difference scheme for multidimensional magnetohydrodynamical equations, 142 (1998) 331.
- Dedner, Kemm, Kröner, Munz, Schnitzer, Wesenberg. Hyperbolic divergence cleaning for the MHD equations. J. Comput. Phys. 175 (2002) 645.
- Derigs, Winters, Gassner, Walch, Bohm. Ideal GLM-MHD: about the entropy consistent nine-wave magnetic field divergence diminishing ideal magnetohydrodynamics equations. J. Comput. Phys. 364 (2018) 420.
- Falle, Komissarov, Joarder. A multidimensional upwind scheme for magnetohydrodynamics. Mon. Not. R. Astron. Soc. 297 (1998) 265.
- Frank, Jones, Ryu, Gaalaas. The magnetohydrodynamic Kelvin–Helmholtz instability: a two-dimensional numerical study. Astrophys. J. 460 (1996) 777.
- Grasso, Tassi, Abdelhamid, Morrison. Structure and computation of two-dimensional incompressible extended MHD. Phys. Plasmas 24 (2017) 012110.
- Hawley, Stone. MOCCT: a numerical technique for astrophysical MHD. Comput. Phys. Commun. 89 (1995) 127.
- Helzel, Rossmanith, Taetz. An unstaggered constrained transport method for the 3D ideal magnetohydrodynamic equations. J. Comput. Phys. 230 (2011) 3803.
- Lee, Brachet, Pouquet, Mininni, Rosenberg. Lack of universality in decaying magnetohydrodynamic turbulence. Phys. Rev. E 81 (2010) 016318.
- Londrillo, Del Zanna. High-order upwind schemes for multidimensional magnetohydrodynamics. Astrophys. J. 530 (2000) 508.
- Miyoshi, Kusano. A multi-state HLL approximate Riemann solver for ideal magnetohydrodynamics. J. Comput. Phys. 208 (2005) 315.
- Orszag, Tang. Small-scale structure of two-dimensional magnetohydrodynamic turbulence. J. Fluid Mech. 90 (1979) 129.
- Ryu, Jones. Numerical magnetohydrodynamics in astrophysics: algorithm and tests for one-dimensional flow. Astrophys. J. 442 (1995) 228.
- Smithe. Finite-difference time-domain simulation of fusion plasmas at radiofrequency time scales. Phys. Plasmas 14 (2007) 056104.
- Susanto, Ivan, De Sterck, Groth. High-order central ENO finite-volume scheme for ideal MHD. J. Comput. Phys. 250 (2013) 141.
- Torrilhon. Non-uniform convergence of finite volume schemes for Riemann problems of ideal magnetohydrodynamics. J. Comput. Phys. 192 (2003) 73.
- Velikovich, Giuliani, Zalesak, Thornhill, Gardiner. Exact self-similar solutions for the magnetized Noh Z pinch problem. Phys. Plasmas 19 (2012) 012707.

The parameters quoted in section I are the ones I could confirm; the others are to be taken from the
papers when the problem is implemented, and a few volume and page numbers above are from memory and should be
checked before they are cited elsewhere.
