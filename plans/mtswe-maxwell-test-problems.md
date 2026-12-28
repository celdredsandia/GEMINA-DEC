# Plan: moist thermal shallow water and Maxwell test problems

This page records the plan behind the moist thermal shallow water (MTSWE)
problems M1 to M5 and the Maxwell problems X1 to X19: what each problem
sets up, what it stresses, its reference, and the discretization choices
made for it. The initial conditions themselves are documented in
[Models](../docs/user-guide/models.md); the configs are in `configs/maxwell/` and
`configs/shallow-water/`. The last section lists what is not done yet, which
`TODO.md` tracks too.

## MTSWE: shared choices

**Model.** $H = \int |m|^2/(2h) + hS/2 + Sb$ with $S = hs$. At rest or in a
zonal flow $u(y)$ the momentum balance is
$f u = -(h s'/2 + s\,(h + b)')$; the moist densities $Q_v, Q_c, Q_r$ are
passive and `three-way-physics` heats $S$ by $\beta_2 = gL$ per unit of
condensed vapour.

**Planar geometry.** The sphere's mid-latitudes map onto the tangent plane at
45°, with $a = 6.37122\times10^6$ m and $\Omega = 7.292\times10^{-5}$ s⁻¹:

| Quantity | Value | Origin |
|---|---|---|
| $f_0$ | $2\Omega\sin 45° = 1.0313\times10^{-4}$ s⁻¹ | $f$ at 45° |
| $\beta$ | $2\Omega\cos 45°/a = 1.6186\times10^{-11}$ m⁻¹ s⁻¹ | $df/dy$ at 45° |
| $L_x$ | $2\pi a\cos 45° = 2.8306\times10^7$ m | the 45° circle |
| $L_y$, channel | $\pi a/2 = 1.0008\times10^7$ m | equator to pole, slip walls |
| $L_y$, doubly periodic | $2.0016\times10^7$ m | two channels stacked |

The beta plane uses $f = f_0 + \beta(y - y_{ref})$, $y_{ref} = L_y/2$, which
needs walls in $y$; the doubly periodic variants use the f-plane.

**Thermal geostrophic balance.** For a zonal flow $u(\zeta)$ let
$\Phi(\zeta) = \int_0^\zeta f u$. A state is steady when
$(h^2 s)' = -2h\Phi'$. The free surface
$\eta = H_0 - (\Phi - \bar\Phi)/g$ and the buoyancy
$s = g(1 + \delta H_0^2/\eta^2)$ satisfy it exactly for any $\delta$ (the
general solution is $s = g + C/h^2$); $H_0$ is the mean free surface.
$\delta = 0$ is the dry balance, $\delta > 0$ makes thin fluid more
buoyant. Over topography the depth is $h = \eta - b$; then the state is
balanced where $b = 0$ (exactly everywhere only for $\delta = 0$), which is
enough for Williamson case 5, whose flow is not steady anyway. $\Phi$ comes
from a 4096-interval table with 5-point Gauss quadrature per interval and
cubic Hermite interpolation using the exact $\Phi' = fu$.

**Moisture.** $q_v = (1 - \xi)\,q_{sat}(h + b, s)$, $Q_c = Q_r = 0$, with the
forcing's $q_0$, $H_0$ and $g$ (the IC reads them from the forcing's block
through a YAML alias). Discretizing $Q_v$ as the cell integral of $h q_v$
leaves about half the cells supersaturated by $O(\Delta x^2)$, and they
condense at once; `initial_relative_humidity` on the forcing instead sets
$Q_{v,i} = r\,h_i\,q_{sat}(\bar h_i + b_i, S_i/h_i)$ from the discrete cell
means. Physics parameters: $q_0 = 0.007$ (M1, M2), $0.0027$ (M3, the values
of Hartney et al., arXiv 2409.07182), $L = 10$, $\gamma_r = 10^{-3}$,
$q_{precip} = 10^{-4}$, $\tau$ = the physics step.

**Diagnostics.** `total_water`, `equivalent_buoyancy` $\sum(S - \beta_2 Q_v)$
(the physics changes $S$ and $Q_v$ by $\beta_2$ times the same amount cell by
cell, so it is conserved to round-off with the brackets), `total_cloud`,
`total_rain`, and `error_*` against the initial state for the steady
problems.

## MTSWE problems

| ID | Config | Setup | Reference |
|---|---|---|---|
| M1a | `moist-w2-periodic.yaml` | sine jet $U_0\sin(2\pi y/L_y)$, $U_0 = 20$ m/s, doubly periodic f-plane, $H_0 = 3\times10^4/g$, $\delta = 0.05$, saturated | exact steady state |
| M1b | `moist-w2-channel.yaml` | uniform $U_0 = 20$ m/s in the beta-plane channel (f-plane variant: `beta: 0`) | exact steady state |
| M1c | `moist-w2-diagonal.yaml` | M1a as a function of $(x + y)/\sqrt2$ on a square box of side $L_x$ | exact steady state (grid anisotropy) |
| M2 | `moist-w5-mountain.yaml` | uniform westerly, mean free surface 5960 m, cone 2000 m high, radius $\pi a/9$, at $0.75L_x$ and $y = \pi a/6$, beta channel, 15 days | self-convergence, budgets |
| M3a | `moist-galewsky-channel.yaml` | Galewsky jet ($U_{max} = 80$ m/s, $y_0 = \pi a/7$, $y_1 = 5\pi a/14$) in the beta channel, mean depth 10 km, bump $\hat h = 120$ m, $\alpha' = a\cos45°/3$, $\beta' = a/15$, 6 days | none (steady without the bump) |
| M3b | `moist-galewsky-double.yaml` | the jet and its mirror image (westward, at $3L_y/4$) on the doubly periodic f-plane; the bump on the eastward jet | none |
| M3c | `moist-galewsky-diagonal.yaml` | M3b turned 45°, without the bump | exact steady state (grid imprinting) |
| M4a–c | `thermal-lake-at-rest-{a,b,c}.yaml` | rest over a Gaussian mountain ($0.2h_0$, width 500 km): (a) $s = s_0$, $h + b = h_0$; (b) flat, $h^2 s = h_0^2 s_0$; (c) $h = h_0$, $s = s_0 e^{-2b/h_0}$ | $u = 0$ |
| M5 | `geostrophic-adjustment.yaml`, `-moist.yaml` | Gaussian bump $\epsilon H_0$, radius $L_d = \sqrt{gH_0}/f = 858$ km, $f = 10^{-4}$, box $10^7$ m; $\epsilon = 0.01$ dry, $0.2$ moist | exact linear solution (dry) |

The perturbation keeps $s$ and the relative humidity, so $S$ and $Q_v$
follow the perturbed $h$. The perturbed bump is placed with periodic
offsets and flow-aligned widths, so it is the same in the diagonal setup.

Measured (WENO3, split RK4 sub-cycles plus Euler physics):

- M1a: `error_m` after 12 h is 1.56e-3 at $64^2$ and 3.83e-4 at $128^2$ (order
  2.0); a little cloud forms even with the discrete saturation, since the
  balance is not discretely exact.
- M1b: 4.31e-2 at $64\times32$ and 2.23e-2 at $128\times64$ (order 1.0); the
  f-plane variant is no better (6.1e-2 at $64\times32$). The walls cost one
  order: the Coriolis and pressure terms next to slip walls are first order.
- M1c at $64^2$ (cells 1.4 times wider than M1a's): 1.53e-3 after 12 h, as
  for the aligned jet.
- M4 at $32^2$ after 6 h: `error_h` 3.4e-4 (a), 2.0e-5 (b), 3.0e-4 (c). None
  balances exactly with WENO3: variant a would need face values with
  $S_f = s_0 h_f$.
- M5 dry: `error_m` after 12 h is 1.22e-1 at $64^2$ and 3.02e-2 at $128^2$
  (order 2.0).
- Every moist run keeps `total_water` and `equivalent_buoyancy` to 1e-14.

## Maxwell: shared choices

Units $\varepsilon = \mu = 1$, $c_v = 1$, $T_0 = 1$, `hat` coefficients.
Quasi-1D problems run on $N\times4\times4$ periodic meshes (Maxwell is 3D
only). Dissipative problems use the energy-conserving method, the only one
that takes a metric bracket; sourced ones on it use `forcings: midpoint`.

**Discretely exact references.** For a divergence-free single mode the face
fluxes are an eigenvector of the discrete curl curl with
$K_h^2 = \sum_a (2/\Delta x_a)^2\sin^2(k_a\Delta x_a/2)$, and $\mathsf H$ on
the dual edges is the continuum one times
$\prod_{a\ne c}\mathrm{sinc}(k_a\Delta x_a/2)$. `discrete_wavenumber: true`
uses these, so only the time error remains (needs the polarization along a
coordinate axis).

**Modal solutions.** A mode with $\mathrm{curl\,curl} = k^2$ obeys
$\varepsilon e' = k^2\eta - a e - c\,g(t)$, $\mu\eta' = -e - b\eta$ with
$a = \hat C_{jj} + \hat C_{HH}k^2$, $b = \hat C_{EE}k^2$, $E = e\hat E$,
$\mathsf H = \eta\,\mathrm{curl}\hat E$. It is solved exactly: a closed-form
$2\times2$ matrix exponential, and the source by Duhamel's integral with
8-point Gauss–Legendre on panels shorter than every time scale.

**Electrostatic potential.** $E = -d\varphi$ on the primal edges and
$D = \star_\varepsilon E$, so $dE = 0$ exactly; the face flux of a
continuum $\nabla\varphi$ is not curl-free on the grid.

**Varying media.** In a medium with a profile, $D = \star_\varepsilon E_h$ and
$B = \star_\mu \mathsf H_h$ with the intensities as edge integrals (DecLib++'s
material star averages $\varepsilon$ harmonically along the edge and
arithmetically across). The dual-face flux of $\varepsilon E$ samples
$\varepsilon$ at a jump with the middle Gauss point, an $O(1)$ error in one
row of cells, and converged at order 1/2 on the layered cavity.

## Maxwell problems

| ID | Config | Quadrant | Reference | Measured |
|---|---|---|---|---|
| X1 | `electrostatic-equilibrium.yaml` | inviscid, source-free | exact static, discretely exact (potential) | `error_D` 4e-16 at $t = 2$; `flux` 7e-2 |
| X2 | `yee-dispersion.yaml` | inviscid, source-free | semi-discrete plane wave | 5.6e-3 and 1.4e-3 at CFL 0.1 and 0.05: time error only (0.62 against the continuum wave) |
| X3 | `fresnel-slab.yaml` | inviscid, source-free | images of the pulse, $R = -1/3$, $T = 2/3$ | 0.285, 0.080, 0.020 at 256, 512, 1024 cells |
| X4 | `current-sheet.yaml` | inviscid, sourced | Fourier modes of the sheet, modal solution | 2.6e-2, 6.4e-3 at 256, 512 cells |
| X5 | `driven-cavity-resonance.yaml` | inviscid, sourced | forced oscillator | 3.7e-2 at $t = 5$, $16^3$ (the dispersion error, $\Delta\omega\,t$) |
| X6 | `hertzian-dipole.yaml` | inviscid, sourced | none in C++ (point dipole field: Python TODO) | `charge_balance` 1e-19, `energy_balance` 3e-9 |
| X7 | `charge-relaxation.yaml` | dissipative, source-free | exact decay, discretely exact | 6.9e-7 at $t = 0.5$ |
| X8 | `overdamped-plane-wave.yaml` | dissipative, source-free | slow real root | 3.7e-3 (D) at $t = 1$ |
| X9 | `thermoelectric-relaxation.yaml` | dissipative, source-free | linear Fourier solution (Python TODO) | budgets |
| X10 | `damped-cavity.yaml` | dissipative, source-free | exact mode, discretely exact | 7.5e-9 (D), 1.4e-6 (B) at $t = 2$ |
| X11 | `heat-conduction-box.yaml` | dissipative, source-free | final $T$ = mean of $T(x)$ | $T \to 1.044$ everywhere |
| X12 | `uniform-current-conductor.yaml` | dissipative, sourced | exact ODE | 1.0e-8, `energy_balance` 5e-15 |
| X13 | `skin-effect.yaml` | dissipative, sourced | Fourier modes, modal solution | 3.7e-2, 9.0e-3 at 256, 512 cells |
| X14 | `driven-damped-cavity.yaml` | dissipative, sourced | forced damped oscillator, discretely exact | 6e-6 at $t = 10$ |
| X15 | `matched-graded.yaml` | inviscid, varying medium | $\varepsilon = \mu = n(x)$, $n$ from 1 to 100: reflectionless, travel time $\tau = \int n$ | 2.2e-3 at $t = 10$ |
| X16 | `matched-slab.yaml` | inviscid, discontinuous medium | matched slab $n = 4$: no reflection | 2.0e-2 at $t = 1.4$ (512 cells) |
| X17 | `high-contrast-slab.yaml` | inviscid, discontinuous medium | Fresnel images, $\varepsilon = 100$, $R = -9/11$ | 1.2e-2 at $t = 3$, 2048 cells |
| X18 | `layered-cavity.yaml` | inviscid, discontinuous medium | half-filled cavity, transcendental frequency (fundamental evanescent in vacuum) | 1.9e-3, 4.8e-4, 1.2e-4 on $n^2\times4$, $n$ = 16, 32, 64 |
| X19 | `high-contrast-inclusion.yaml` | inviscid, discontinuous medium | none: conservation | energy to the solver tolerance, $dB$ 2e-17 |

What each stresses:

- X1, X7: the gradient null space, charge transport by Ohmic conduction.
- X2: every star and sign, CFL limits, dispersion.
- X3, X15–X18: the material star at jumps and in strong gradients, the order
  at interfaces (interfaces sit on primal planes), energy in inhomogeneous
  media; X15 and X16 isolate the interface error because the continuum
  has no reflection.
- X4, X5, X13, X14: the placement of $J$ in time, the order-4 $J$
  derivatives, forced steady states, dispersion against dissipation.
- X6: 3D radiation, charge with a non-solenoidal current (the Ricker shape
  leaves no charge).
- X8–X12: the quasi-static limit and stiffness, Onsager coupling, adiabatic
  walls, forcing plus metric bracket.

## Verification studies

Nine studies in `workflows/verification/suite.yaml` cover the new problems
(pages in the [verification report](../docs/verification/generated/index.md)):

| Study | Problems | What it checks |
|---|---|---|
| `maxwell-interfaces` | X3, X15–X17 | second order through slabs and graded media (256–1024 cells) |
| `maxwell-layered-cavity` | X18, roots 1 and 2 | second order across the interface |
| `maxwell-sources` | X4, X13 | second order with a current sheet, in vacuum and in a conductor |
| `maxwell-dissipative-temporal` | X7, X8, X10, X12, X14 | fourth order of the energy-conserving method |
| `maxwell-test-problems` | X1, X2, X5, X6, X9, X11, X19 | round-off rest state, dB, charge and energy balances, entropy |
| `tswe-steady-jets` | M1a–c, M3b without the bump | second order (channel first order) |
| `tswe-lake-at-rest` | M4a–c | second order |
| `tswe-geostrophic` | dry M5, WENO3 and centered | second order up to 128 cells |
| `tswe-moist-problems` | M2, M3a–c, moist M5 | water and equivalent-buoyancy budgets to round-off |

The matched slab (X16) now has its interfaces on vertex planes
(0.375 < x < 0.625): at 0.4 < x < 0.6 the error was first order with an
erratic constant. The double Galewsky jet is pre-asymptotic below 64 cells.

## Not done yet

- Python reference evaluators for X6 (point dipole), X9 (thermoelectric
  Fourier solution) and X11 (linearized decay); their verification studies
  check only conservation and balances.
- Done: Fourier's law in `dissipative-em` (`heat_law: fourier`, in place of
  the `temperature_power` option once proposed).
- Slip walls with the beta plane are first order (M1b); M2, M3a inherit it.
- Exact well-balancing of M4a (face values with $S_f = s_0 h_f$).
- A vorticity diagnostic for M3 (the plot is made from the velocity output).
