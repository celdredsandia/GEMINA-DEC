# Plan: non-dimensional Maxwell, thermal shallow water and compressible Euler

2026-12-23. A plan, not documentation. Read against GEMINA-DEC `9eaa255` and
DecLib++ `6a7a8e7`. All five steps (section E) are done and the plan is finished; the user guide
describes them (`docs/user-guide/models.md`, "Scaled variables").

**What step 1 did differently, and found.**

- Quantities carry a `Unit` (a product of powers of length, time, ...), and `Scales::size(unit)` gives its
  size. Statistics and diagnostic fields declare their unit where they are computed; a statistic without one is an
  error in a scaled run that writes physical units.
- Components opt in (`supports_scales()`), so an unconverted one refuses `scales` instead of ignoring it.
- The solver tolerances act on the scaled variables. The curl-form double vortex with `rtol: 1e-13, atol:
  1e-30` stops converging, because that target lies below the round-off of the scaled residual ($10^{-15}$); `atol:
  1e-14` is the matching setting.
- The curl form scales its vorticity by the initial rms value. Without any initial vorticity it uses the
  value in the configuration's units, so that the WENO weights are those of the unscaled run.
- The scales are in `run-metadata.yaml`, not in the attributes of `fields.h5`.
- The compiled second-order adjoint of WENO transport crashed with and without scales, a DecLib++ bug
  that its PR 216 fixed.

**What step 2 did differently, and found.**

- The scale of the waters is the key `scales.mixing_ratio`, by default `q0` of the entropy (section B.2).
- The moist double vortex in curl form takes 4 Newton iterations per step instead of 16.
- Two derivatives were wrong with and without scales. The available share of a phase had a derivative of
  $10^{30}$ in a saturated cell without cloud, which spoiled the adjoint. The entropy-conserving buoyancy
  $d\coth d - 1$ lost its second derivative to cancellation where the buoyancy is almost uniform; it now comes from a
  continued fraction and the doubling $f(2d) = f(d) + d^2/(1 + f(d))$, which is smooth and exact for every $d$. The
  logarithmic means of the entropy `ideal-gas-like` use the same $f$, as $\tanh(d)/d = 1/(1 + f(d))$.

**What step 3 did differently, and found.**

- The entropy does not shift: there is no $\eta_0$ (section B.3). Rule 3 of B.1 holds for the bracket, but not for a WENO
  reconstruction of $s$, whose weights are nonlinear, so a shifted run would differ from the unscaled one by its
  truncation error. A constant in $\ln T$ of the scaled equation of state does the same work, and all output stays a
  product with a size. The price is that $\hat s$ is $\ln(p/\rho^\gamma)$ in the units of the configuration, about 11 for air
  in SI units, instead of order one.
- The default temperature scale is $U^2/c_v$ instead of $p_0/(\rho_0c_v)$. They agree for the default velocity; with
  another one it keeps $\hat c_v = 1$ and $\hat s$ of the same size.
- The implicit water shock tube (stiffened gas, `energy-conserving` with Newton, 100 cells, the first 10 steps) takes 3
  iterations per step instead of 11 to 29; with 200 cells it converges to the end only with `scales`.
- Two places are at the mercy of round-off with and without scales. The convex limiter with low-order substeps
  (Toro 3 at `cfl: 0.8`) changes its factor in the shock when the volume of a cell changes by round-off, by 2% of the kinetic energy
  after one step on 32 cells. The secant mobility of `viscous-regularization` is a ratio of jumps, so its second derivatives are
  round-off over round-off between cells of (almost) the same state; the first derivatives are not affected.
- The cross effects of PR 82 are covered: `correlations` have no unit, `coupling` holds two times.
- Clouds form from the small excess of vapour over saturation, so a scaled and an unscaled run agree
  to round-off of the vapour, not of the cloud.

**Result.** All three models can run in scaled variables with their Poisson
brackets unchanged. With the time scale $T = L/U$ every scale factor of the
transport cancels, and one number per model is left, in the Hamiltonian:

| Model | Hamiltonian in scaled variables | Number | In the bracket |
|---|---|---|---|
| Thermal shallow water | $\int \frac{\lvert m\rvert^2}{2h} + \frac{1}{\mathrm{Fr}^2}\big(\frac{hS}{2} + S\,b - \lambda Q_v\big)$ | $\mathrm{Fr} = U/\sqrt{g_0H_0}$ | $f \to f L/U$, that is $1/\mathrm{Ro}$ |
| Compressible Euler | $\int \frac{\lvert m\rvert^2}{2\rho} + \mathrm{Eu}\,\rho\,e(\rho, s/\rho)$ | $\mathrm{Eu} = p_0/(\rho_0U^2)$, $1/(\gamma\,\mathrm{Ma}^2)$ for the ideal gas | $f \to f L/U$ |
| Maxwell | $\frac12\int \frac{\lvert D\rvert^2}{\varepsilon} + \beta^2\frac{\lvert B\rvert^2}{\mu}$ | $\beta = c_0/U$, 1 for $U = c_0$ | nothing |

So the asked scope (Hamiltonian, initial conditions, output, a factor in the
transport) holds, with one addition: rates and coefficients of the
**metric brackets and forcings** (relaxation times, conductivities,
viscosities, currents) are dimensional and must be scaled too (section C).

**Proposed interface.** A new top-level block `scales`. The rest of the
configuration keeps its units, and the run reports in them; only the
solver works in scaled variables:

```yaml
scales: {length: 5.0e6, depth: 750.0, buoyancy: 9.80616}   # velocity defaults to sqrt(buoyancy * depth)
```

Without the block nothing changes, bit for bit.

**What step 4 did differently, and found.**

- `permittivity` and `permeability` default to the Hamiltonian's `epsilon` and `mu`, not to 1, and are required where
  these are profiles; `temperature` defaults to the `reference_temperature`. SI input then needs only `length` and
  `electric_field`.
- No shift of the entropy: the model already has $s = 0$ at the reference temperature.
- The factors of section C were right as derived. They follow from the units of a flux over its force, so the code
  states those units and computes no factor by hand. The initial conditions of the current share its parser and read it
  on the mesh in the configuration's units, so they need no conversion.
- A lossy 10 cm cavity in SI units (`damped-cavity-scaled.yaml`, $16^3$ cells): Newton's method takes 2 iterations per step.
  Without `scales` it stops after 11 steps at the example's `rtol: 1e-13`, and takes 3 per step at `1e-12`.

**What step 5 did, and found** (table in the user guide; script `workflows/gemina_workflows/scales_study.py`).

- The study compares runs at equal relative tolerance and measures the error of each against a tight reference, since iterations alone do not
  compare solvers whose stopping tests weigh the variables differently.
- Newton's method in the energy-conserving step gains a factor of 4 to 7 on the vortices and the water shock tube. The cause is PETSc's increment for the
  difference quotients, not the linear solver's tolerance: with `-mat_mffd_type ds` the counts without scales nearly equal those with
  them (TODO.md, T1). The full water shock tube still needs the scales.
- The Picard iteration does not depend on the scales. `sdirk2` saves about a third of its Krylov iterations.
- With `upwind` Lie–Poisson transport the equations of the implicit step have several solutions, 0.8% of the change apart after ten steps,
  each with a residual of $10^{-12}$; with `centered` transport all solvers agree to $10^{-12}$.
- The scaled Galewsky jet uses the energy-conserving implicit step, not the explicit one of `galewsky-curl-form.yaml`, where scales
  gain nothing.

## A. Why it is worth doing

Measured with today's driver on hand-scaled configurations (the double
vortex and the water shock tube, one rank; section G):

- The curl-form double vortex ($32^2$, `energy-conserving`, dt 450 s) takes
  **3 Newton iterations per step scaled, 9 in SI units**, for the same fields
  (relative difference $2\times10^{-14}$) and the same energy error. Its ten steps took 0.11 s
  against 0.39 s. The Lie–Poisson model with mixing ratios goes from 11 to 3.
  Picard iterations stay at 18 to 19, which points to the linear solves inside Newton. In SI
  units the state holds cell integrals of about $10^{13}$ and $10^{14}$ next to circulations of
  about $10^6$, all in one norm.
- `atol` (default `1e-14`) can act at all: the SI residual ends at $5\times10^{-4}$.
- Discretization is already scale covariant: with scales that are powers of
  two, 20 steps of the Lie–Poisson double vortex with WENO3 give the
  **same bits** in $h$, $S$ and $m$. The WENO epsilons are relative
  (a domain mean of squared jumps), so nothing there needs work.
- $\mathrm{Fr}$, $\mathrm{Ro}$ and $\mathrm{Ma}$ become visible in every run, and learned
  components (PR 39) and optimization (PR 41) get inputs of size one.

## B. The scaling

### B.1 Rule for the Lie–Poisson and curl-form brackets

Write $a = A\,\hat a(x/L)$ for every density $a$, $u = U\hat u$, $m = MU\hat m$ with $M$ the scale of
the carrier density ($H_0$ or $\rho_0$), time over $T$, and
$H = MU^2L^n\hat H$. Then $\delta\hat H/\delta\hat m = \hat u$, and
$\delta H/\delta a = (MU^2/A)\,\delta\hat H/\delta\hat a$. Every term of the momentum equation,
$\nabla\cdot(m\otimes u)$ and $a\nabla(\delta H/\delta a)$, scales as $MU^2/L$, so

$$
\hat x_{\hat t} = \frac{UT}{L}\,\hat J(\hat x)\,\frac{\delta\hat H}{\delta\hat x}
\qquad\text{and}\qquad f \to \frac{fL}{U} .
$$

1. **$T = L/U$ removes the factor.** Any other choice (an inertial or a
   gravity-wave time) puts the Strouhal number in front of the whole bracket;
   the same freedom is available by changing $U$. The plan fixes
   $T = L/U$ and has no key for it.
2. **The scale $A$ of an advected density is free.** $S$, $s$, the waters
   and tracers can each have their own; only $H$ sees them.
3. **Mixing densities is free too.** $s \to s - \eta_0\rho$ with a constant $\eta_0$
   leaves the bracket as it is. Euler needs this (B.3).

The curl form follows with $v$ (a circulation) over $UL$: its
$q = (\zeta + f)/h$ gets the same $fL/U$ and nothing else.

### B.2 Thermal shallow water

Base scales $L$, $H_0$ (depth), $g_0$ (buoyancy), $U$, and $q_0$ for the
waters: $h, b$ over $H_0$; $S$ over $H_0g_0$; $Q$ over $H_0q_0$.

- $P = g_0H_0/U^2 = 1/\mathrm{Fr}^2$ multiplies the potential and latent energy.
  $\lambda = Lq_0/(g_0H_0)$ for the latent energy $L$ per mass: 0.01 for
  the moist double vortex.
- The wave speed is $\lvert u\rvert + \sqrt{P\,S}$, so CFL steps are unchanged.
- **Constants that are energies carry $P$ as well.** The moist brackets read
  $\pi = \delta H/\delta S$, now $P(h/2 + b)$. With latent energy $P\lambda$ and the
  saturation curve's $H_0 \to P H_{0,\text{curve}}/H_0$, the ratio $L/\pi$, $q_{sat}$, the
  entropy and the rate $J$ come out right without touching the bracket code.
  `buoyancy_gradient()` must then return $P(h/2 + b)$, as its documentation (`dH/dS`) says.
- The entropy of moist air is over $g_0H_0L^n$; its curve takes $g/g_0$, $q_0$ over the water scale.

The default $U = \sqrt{g_0H_0}$ gives $\mathrm{Fr} = 1$: no prefactor, and the flow speed is
the local Froude number. Setting $U$ to the flow speed gives velocities of
size one and $\mathrm{Ro} = U/(f_0L)$ its usual meaning. In the tests
$\mathrm{Fr}$ = 1, 0.2 and 0.05 give the same solution and the same iteration
counts, so this choice is about reading the output, not about numerics.

### B.3 Compressible Euler

Base scales $L$, $\rho_0$, $p_0$, $U$ (default $\sqrt{p_0/\rho_0}$, so $\mathrm{Eu} = 1$) and optionally $T_0$.

- Internal energy per mass over $e_0 = p_0/\rho_0$. The entropy scale per mass is
  $p_0/(\rho_0T_0)$; the default $T_0 = p_0/(\rho_0c_v)$ makes it $c_v$ and $\hat c_v = 1$.
- **The entropy also shifts.** The code measures it from $p = \rho = 1$ in the
  configuration's units ($p = \rho^\gamma e^{\eta/c_v}$), so scaling $p$ and $\rho$ moves its zero:
  $s = \rho_0c_v\,\hat s + \eta_0\,\rho$. This is rule 3 of B.1, so the
  dynamics do not change, but output of $s$ and of the total entropy must add $\eta_0\rho$ back,
  with $\eta_0 = \eta(\rho_0, p_0) - c_v\,\hat\eta(1, 1)$ from the two equations of state.
- **Every equation of state maps onto itself.** Only constants change:

| Equation of state | Scaled constants |
|---|---|
| ideal gas | $\gamma$; $R$ over the entropy scale |
| stiffened, Noble–Abel, NASG | $p_\infty/p_0$, $b\rho_0$, $q/e_0$ |
| van der Waals | $a\rho_0^2/p_0$, $b\rho_0$ |
| JWL | $A/p_0$, $B/p_0$, $\rho_{\text{ref}}/\rho_0$, $q/e_0$; $R_1, R_2, \omega$ as they are |
| Mie–Grüneisen | $\rho_{\text{ref}}/\rho_0$, $c_{\text{ref}}/\sqrt{e_0}$; $s, \Gamma_0$, `chi_range` as they are |

- **The prefactor goes inside the constants.** $\mathrm{Eu}\,e$ is again an equation of
  state of the same family: pressures over $\rho_0U^2$ instead of $p_0$, energies over $U^2$, and
  $\eta$ shifted by $c_v\ln\mathrm{Eu}$, a part of $\eta_0$. The viscous regularization, the
  entropy-variable dissipation, the Gibbs–Duhem face means and the bound-preserving
  step all read $p$, $T$, $\mu$ and $c$ from the equation of state and must see the ones that belong to
  $H$. This way they do, with no edits; a separate factor in $H$ would need one in each of them.

### B.4 Maxwell

Base scales $L$, $\varepsilon_0$, $\mu_0$, $E_0$ and $U$ (default $c_0 = 1/\sqrt{\varepsilon_0\mu_0}$):
$D$ over $\varepsilon_0E_0$, $\mathsf H$ and $B$ through $B_0 = E_0/U$, energy over $\varepsilon_0E_0^2L^3$.

- $D_t = d\mathsf H$ and $B_t = -d\mathsf E$ get the same factor $E_0T/(B_0L)$, so the scaled
  bracket stays skew; $B_0 = E_0/U$ makes it 1.
- $U = c_0$ is the natural choice and gives $\beta = 1$. A slower $U$ is for
  conductors, where diffusion sets the time; it costs $\beta^2 \gg 1$ on the magnetic energy.
  $\beta^2$ goes into $\mu$ ($\hat\mu = \mu/(\mu_0\beta^2)$), so $H$ itself needs no new code.
- With `internal_energy`: temperature over $T_0$, entropy density over $\varepsilon_0E_0^2/T_0$, so
  $\delta H/\delta s = T/T_0$. The heat capacity becomes $cT_0/(\varepsilon_0E_0^2)$ and the reference temperature 1.

## C. Everything dimensional in a configuration

The initial conditions need no entries here (section D.2). $T = L/U$.

| Where | Key | Multiply by |
|---|---|---|
| `mesh` | `lengths`, `origin`, annulus `radii` and `center`, `perturbed-line` `position`, segment ranges | $1/L$ |
| `timestepping`, `steady` | `dt`, `final_time`, `time` | $1/T$ |
| `lie-poisson`, `curl-form` | `coriolis` (number, profile or 3D vector) | $T$ |
| transport blocks | `switch_width` (a velocity); not the one of `expanding_faces`, already in sound speeds | $1/U$ |
| `mixing_ratios` | `lower`, `upper` | ratio of the two density scales; Euler's $s/\rho$ also shifts by $\eta_0$ |
| shallow water `hamiltonian` | `topography`; `latent_energy` | $1/H_0$; $q_0/U^2$ (that is $P\lambda$) |
| shallow water `entropy` | `q0`; `H0`; `g` | $1/q_0$; $P/H_0$; $1/g_0$ |
| `phase-change`; `rain-formation` | `tau`; `rate`, `threshold` | $1/T$; $T$, $1/q_0$ |
| `shallow-water-viscosity` (PR 72) | `nu`, `lambda` | $1/(UL)$ |
| `moist-diffusion` (PR 72) | `vapour_diffusivity`; `conductivity` | $1/(UL)$; $1/(g_0UL)$ |
| Euler `hamiltonian` | the constants of B.3, with $\rho_0U^2$ for $p_0$ | B.3 |
| `viscous-regularization` | constant `value`; `heat_flux.value` | $1/(UL)$; $T_0/(p_0UL)$, that is $1/(\rho_0c_vUL)$ for the default $T_0$ |
| Maxwell `hamiltonian` | `epsilon`; `mu` | $1/\varepsilon_0$; $1/(\mu_0\beta^2)$ |
| `dissipative-em`, `hat` | `conductivity` | $T/\varepsilon_0$ |
| | `heat_conduction` | $T_0^2T/(\varepsilon_0E_0^2L^2)$ |
| | `thermoelectric` | $T_0T/(\varepsilon_0E_0L)$ |
| | `magnetization_relaxation`; `polarization_relaxation` | $T/(\varepsilon_0L^2)$; $\varepsilon_0U^2T/L^2$ |
| `dissipative-em`, `ottinger` | as `hat`, over the power of $T$ in its conversion | $T_0^{-3}$ (heat), $T_0^{-2}$ (thermoelectric), $T_0^{-1}$ (others) more |
| `current` | `amplitude`; `frequency`; `center`, `width`, `ramp` of `time` | $T/(\varepsilon_0E_0)$; $T$; $1/T$ |

A key missed here would give a wrong answer without an error. Two guards: the
test of section E runs every example configuration both ways, and a
component that has not declared itself scaled refuses a run with `scales`.
Already without units: CFL numbers, `c_max`, `c_E`, limiter and WENO constants, Prandtl
number, `rtol`. `atol` applies to the scaled residual.

## D. Design

### D.1 `Scales`

A small class (`core/scales.hpp`) built from the block and the type of the
Hamiltonian, held by `DecContext`. It gives the scale of length, time, every variable, every
gradient and energy, and the numbers $\mathrm{Fr}$, $\mathrm{Ro}$, $\mathrm{Bu}$, $\lambda$; $\mathrm{Eu}$, $\mathrm{Ma}$; $\beta$.
Each component converts its own keys where it reads them, one line per key of section C.

| Model | Required | Optional (default) |
|---|---|---|
| shallow water | `length`, `depth`, `buoyancy` | `velocity` ($\sqrt{g_0H_0}$), `water` (1) |
| Euler | `length`, `density`, `pressure` | `velocity` ($\sqrt{p_0/\rho_0}$), `temperature` ($p_0/(\rho_0c_v)$) |
| Maxwell | `length` | `permittivity`, `permeability`, `electric_field`, `temperature` (1), `velocity` ($c_0$) |

Instead of `velocity`, shallow water takes `froude` and Euler takes `mach`
(at $\rho_0, p_0$ with the equation of state's sound speed). A purely non-dimensional setup is
the same mechanism with an input that is already in the user's own
units: $g = 1/\mathrm{Fr}^2$, $f = 1/\mathrm{Ro}$ and lengths of 1.

### D.2 Initial conditions: one wrapper, no edits

`ScaledInitialCondition` wraps the initial condition of the run and those of the
inflow segments. It answers the Hamiltonian's requests by evaluating the
original at $(L\hat x, T\hat t)$ and dividing by the field's scale. The 20 or so
initial conditions keep their formulas, defaults and exact solutions. This
matters because several use one constant in two roles: the double vortex's
`g` sets both $S = gh$ and the geostrophic velocity, which differ by $\mathrm{Fr}^2$ once scaled.

They read box sizes and grid spacings from the context, so a scaled run
keeps a second `DecContext` in the configuration's units (memory for one more grid, no fields). Profiles in models (topography,
$f$, $\varepsilon$, $\mu$, the current) go through one helper that does the same.

### D.3 Output

- `output.units: physical` (default) or `scaled`. In physical units the statistics, times,
  errors and fields are those of the unscaled run, so the Python tools, reference
  solutions and plots work as they are.
- `fields.h5` is written on the second context's mesh: each form is copied, scaled, and
  for Euler's $s$ shifted by $\eta_0\rho$. With `scaled` it is written as the solver holds it.
- Each statistic names its unit when it is added (`row.add("kinetic_energy", E, Unit::Energy)`).
  A statistic without one stops a scaled run at the start instead of being written wrong.
- `run-metadata.yaml` gets the scales and the numbers in either case, `fields.h5` the
  scales as attributes.

### D.4 Not part of this

- `prescribed-advection` and `hodge-laplacian`: `scales` is an error there.
- Scaled perturbations ($h = H_0(1 + \eta\,\mathrm{Fr}^2/\mathrm{Ro})$, or $p = p_0 + \mathrm{Ma}^2p'$ at low Mach number). They change the
  variables, not only their sizes, and could reduce round-off at small $\mathrm{Fr}$ and $\mathrm{Ma}$.
- Asymptotic-preserving time stepping: scaling shows the stiffness $1/\mathrm{Fr}$, $1/\mathrm{Ma}$ but does not remove it.

## E. Steps and tests

One pull request each, on `main` after PR 72.

1. **Frame and dry shallow water.** A `TODO.md` entry, `Scales`, the second context, the wrapper, the
   profile helper, output, and the mesh, time and Coriolis keys; $1/\mathrm{Fr}^2$ in the energy and wave speed.
   Lie–Poisson and curl form.
2. **Moist shallow water.** Latent energy, saturation curve, `phase-change`, `rain-formation`, and PR 72's brackets.
3. **Compressible Euler.** Constants of the seven equations of state, $\eta_0$ in the output, inflow
   states, constant viscosities, `mixing_ratios` bounds.
4. **Maxwell.** $\varepsilon$, $\mu$, internal energy, `dissipative-em`, `current`.
5. **Examples, study, user guide.** Scaled versions of the double vortex, Galewsky jet and
   water shock tube, and a table of solver iterations with and without `scales`.

Tests, from strict to loose:

- **No block, no change:** the recorded tendency fingerprints of all examples stay as they are.
- **Powers of two:** scales $2^k$ give the same bits as the unscaled run, for explicit
  dry shallow water and Maxwell. This catches a missed factor at once. Euler is excluded (the shift $\eta_0$ and the
  logarithms round).
- **Every example configuration, scaled by unequal non-trivial scales against unscaled:** one tendency,
  relative difference below $10^{-11}$, with $\mathrm{Fr}$, $\mathrm{Ma}$, $\beta \ne 1$ so that the prefactors are tested.
- **Structure:** energy conservation, skewness and entropy production in scaled runs, with the existing checks.
- **Equations of state:** $e$, $T$, $p$, $c^2$ and $\eta$ of each one against its scaled version at random states.

## F. Decisions

Decided by Chris, 2026-12-23. No question is open.

1. **Input units.** (a). The options were: (a) The configuration stays in its own units and `scales` is added
   to it. (b) The configuration is itself non-dimensional and takes `froude`, `rossby`, `mach`
   directly. (b) needs no conversions but edits every initial condition with a balance or a sound speed, and
   existing configurations and references would need rewriting.
2. **Output default.** Physical units; `output.units: scaled` writes the scaled fields.
3. **Default velocity.** The wave speed ($\sqrt{g_0H_0}$, $\sqrt{p_0/\rho_0}$, $c_0$), which needs no
   knowledge of the flow. A configuration can still give another velocity in `scales`.

## G. What was checked

- **Symbolically:** a script writes each model as bracket times derivative of its energy, in physical and scaled variables,
  and compares the tendencies at random data to 40 digits: Lie–Poisson and curl-form shallow water with vapour, the phase change,
  Euler with the ideal gas, NASG, van der Waals and JWL, and Maxwell with every dissipative process, internal energy and
  current, for $U = c_0$ and $U \ne c_0$. All agree; changing one factor by 1% makes it fail. Mie–Grüneisen, the constant viscosities
  and heat flux, PR 72's brackets, `ottinger` and the time-dependent current profile were scaled by hand only.
- **With today's driver** on configurations scaled by hand (relative difference of the final fields from the SI run):

| Run | Steps | Difference |
|---|---|---|
| Lie–Poisson double vortex, WENO3, `ssprk3`, $32^2$ | 20 | $4\times10^{-15}$; 0 with powers of two |
| Curl-form double vortex, `energy-conserving`, $32^2$ | 10 | $2\times10^{-14}$ |
| Lie–Poisson with mixing ratios, Newton, $32^2$ | 3 | $5\times10^{-14}$ |
| Moist double vortex with phase changes, $32^2$ | 10 | $5\times10^{-14}$; cloud $2\times10^{-12}$ |
| Water shock tube, stiffened gas, 200 cells ($\rho$, $m$) | 100 | $9\times10^{-12}$ |

- **With the prefactor:** an experimental factor $1/\mathrm{Fr}^2$ in the energy and wave speed (3 changed lines) reproduces the SI curl-form run to
  $3\times10^{-14}$ for $\mathrm{Fr}$ = 1, 0.2 and 0.05. No Maxwell or multi-rank run was made.
