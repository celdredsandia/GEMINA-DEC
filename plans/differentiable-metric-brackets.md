# Differentiable metric brackets with frozen viscosity

2026-12-16. Follows the differentiability audit of GEMINA
([report](https://claude.ai/artifact/JFaqc17n2UjFTS3fKcDshN)) and Chris's choice of the same day,
"Add all, frozen viscosity": `viscous-regularization` and `entropy-dissipation` become expression
graphs whose derivatives are exact in the state and in $dH$, with their viscosity coefficients held
fixed.

**Finished 2026-12-17.** Step 1 was GEMINA-DEC PR #67, steps 2–4 PR #68, the dense
linearizations PR #69 (with DecLib++ PRs #167 and #169), and step 5 the wrap-up PR. See
[Outcome](#outcome) at the end. Chris's answers in review: questions 1 and 2 yes; question 3 offer
both (`point_jacobians: cached | on-the-fly`).

## Where things stand

Both brackets join the tendency graph through `frozen_linear_metric()` (`src/system/bracket.cpp`):
the node is linear in the argument $dS$ and holds $x$, $dH$ and the Poisson tendency frozen. The
tendency is then `Approximate` for every compressible Euler configuration with a metric bracket,
although the rest of the graph (Lie–Poisson transport, Gibbs–Duhem face values) is exact or
piecewise. The coefficients of $M(x; dH)$ are computed by hand-written host loops (`prepare()`), in
three layers:

1. **Cell values** from $x$ and $dH$: $u$, $T$, $r$ (or $B$) from the gradient; $\rho$, $\rho e$,
   $p$, $E$, $c^2$, $C = \rho c_v$ and $p_T$ from the equation of state (`CellThermodynamics`); the
   inverse entropy Hessian $K^{-1}$ (3 entries for the internal-energy block, or the boosted
   $(n+2)^2$ matrix for `stress: full`).
2. **Face values** by DecLib++ linear maps of cell values: means, jumps, the symmetric face gradient
   of $u$, the geometric mean of $T$.
3. **Per-face algebra**: the secant (BFGS) update of the mean mobility so that $L z = [U]$, the
   kinetic terms $\bar u$ and $K_t$, the stress weight, the heat-flux weight; for
   `entropy-dissipation` the boost $M(\bar u) A_0 M(\bar u)^T$ (or the path mean), the WENO3 jump
   weights and the wall weights.

The viscosity enters as one face field $\nu_f$ (`viscous-regularization`) or as the scale
$c/2\,|f|\,\lambda$ (`entropy-dissipation`).

## What stays frozen

"Viscosity coefficients" are the parts that set how much dissipation a face gets, not its
thermodynamic structure. Recommended list:

- `viscous-regularization`: the face viscosity $\nu_f$ in full: the base $c_{\max} h \lambda$ or the
  constant, the entropy-viscosity residuals, the face mean or max, the limiter factor and its
  compression switch, and the heat coefficients of `heat_flux: scaled` and `prandtl` up to their
  $\bar C$ and $\bar c_p$ factors (which are thermodynamics and get derivatives).
- `entropy-dissipation`: the scale $c/2\,|f|\,(\bar\lambda + \tfrac12|[\lambda]|)$, the WENO3 weights
  of the reconstructed jumps (`al`, `be`), and the wall weights $c\,|f|\,\lambda\rho T$.
- Both: the Guermond–Popov target's flux difference, the convex limiter's factors, the step
  limiter's corrections and the subcycled low-order update. These are limiters of the whole flux,
  and they stay frozen-linear nodes (the linearization is approximate where they are on).

Everything else gets exact first and second derivatives: $u$, $T$, $r$; the thermodynamic cell
values; $K^{-1}$; the face means and jumps; the secant mobility (piecewise: its branch on
$z \cdot d > 0$); $\bar u$, $K_t$; $\bar\rho\bar T$ in the stress weight; $T_g$; the boost.

## Design

**Point nodes.** A GEMINA facility for per-entry maps of several forms of one space to several
forms of one space, written once as a templated kernel `f<S>(const S* in, S* out)` and evaluated with
`S = Real` for values (the same cost as the loops today), with first-order gradient jets for
`derivative()` and its transpose (the per-entry Jacobian, cached at the point), and with nested
duals for `apply_second_derivative()` and its transpose (computed on the fly, nothing stored). The
Gibbs–Duhem face node (`detail::Jet`) becomes its first user. A node holds no data between points
except the cached Jacobian.

**Graph.** Each bracket's `expression()` builds: cell point nodes of $(x, dH)$ → DecLib++ linear
maps (means, jumps, face gradients, `FaceMean`) → face point nodes → products with the linear
images of $dS$ → divergences. The frozen coefficients come from one `frozen_nodes` block that runs
today's `prepare()` logic for $\nu_f$ only (inputs $x$, $dH$, Poisson tendency).

**Thermodynamics.** The cell node needs $c^2$, $C$ and $p_T$ with two derivatives, so four
derivatives of $e(\rho, \eta)$: `GruneisenEquationOfState::Curves` grows `ec4` and `L4` (closed
forms; the Mie–Grüneisen quintic Hermite table gives a piecewise-linear fourth derivative). The
node evaluates the Gruneisen formulas in jets by Taylor composition of the curves.

**Values agree with today's to round-off.** The point kernels are the bodies of today's loops, so
the graph reproduces the hand-written tendency to round-off; the hand-written `apply()` stays only
where something else calls it (the sweeps and step limiters of the energy-conserving solver).

## Steps

1. Point nodes (with the Gibbs–Duhem node ported to them), `ec4`/`L4`, and the thermodynamic cell
   node; tests: Taylor and dot-product tests of the facility, thermodynamics against
   `CellThermodynamics` and finite differences.
2. `viscous-regularization` with `stress: symmetric` and every heat flux as a graph; the default
   configurations become exact (or piecewise) with a metric bracket.
3. `stress: full` (the boosted mobility and its $(n+2)$-dimensional secant update).
4. `entropy-dissipation` (general and ideal-gas weights, `reconstruction: jump` and `weno3`, walls).
5. Docs (user guide, `TODO.md`), the audit re-run, the implicit tests with exact linearizations.

Each step is one PR; each keeps the fingerprints of the graph tests (tendency values unchanged to
round-off) and runs on 1, 2 and 4 ranks.

## Tests

- Taylor tests (first and second order) of each bracket's graph in $x$ and $dH$ with the viscosity
  frozen, every configuration of `metric_variants()` that is not a whole-flux limiter, 1D–3D,
  periodic and walls, ideal gas and two general equations of state.
- Symmetry and degeneracy of $M$ (unchanged tests) on the graph.
- `linearization_quality()` of the Euler examples: exact or piecewise with a metric bracket.
- Sensitivity checks: a perturbed $K^{-1}$ entry or secant term fails the Taylor tests.

## Questions for Chris

1. Is the frozen list above what "frozen viscosity" means? In particular: the heat coefficients'
   $\bar C$, $\bar c_p$ factors differentiated; the entropy-dissipation scale's $\lambda$ frozen
   (it is the viscosity there); the WENO3 jump weights frozen.
2. Whole-flux limiters (Guermond–Popov target, convex and step limiters) stay frozen-linear:
   configurations that use them keep an approximate linearization.
3. Second derivatives on the fly (no storage) and first derivatives cached per point: fine, or
   should first derivatives also be computed on the fly to save memory in 3D?

## Outcome

Audit re-run 2026-12-17 on GEMINA-DEC main (44833d6) and DecLib++ main (1164752), every example
configuration, derivative quality of the tendency graph (first/second order):

| Model | Exact | Piecewise | Approximate | Before (2026-12-16) |
|---|---|---|---|---|
| compressible Euler (80) | 6 | 1 | 73 | 80 approximate |
| shallow water (17) | 0 | 12 | 5 (mixing ratios) | 17 approximate |
| tracer advection (17) | 11 | 1 | 5 | 14 approximate |
| Maxwell (24) | 15 | 9 | 0 | unchanged |
| Hodge Laplacian (8) | 8 | 0 | 0 | unchanged |

- Euler, why approximate: 68 configurations only through the frozen face viscosity; 3 through the
  Guermond–Popov target and convex limiter (frozen-linear by choice); 1 through the
  entropy-dissipation coefficients; 1 (`riemann-toro-2-expanding-faces`) also through the
  Gibbs–Duhem `expanding_faces` blend. With the viscosity made constant (no limiter) all 68
  non-limiter viscous-regularization configurations are piecewise; the test
  `Graph.EulerLinearizationsAreExactUpToTheFrozenViscosity` checks the 40 that build on small meshes.
- Implicit Euler (`lax-liu-1`, $16^2$, CFL 0.5, `sdirk2`): entropy viscosity, Jacobian-free
  Newton–Krylov preconditioned by the frozen-viscosity linearization, 5–6 iterations per step
  (Picard 13–30); constant viscosity, exact Newton, 2 per stage
  (`Implicit.EulerWithConstantViscosityTakesExactNewtonSteps`).
- Implicit shallow water (double vortex, $32^2$): Newton with the exact matrix-free product, 2
  iterations per stage at CFL 0.3 and 3 at CFL 1 (was about 20 with finite differences); Picard 7
  and 10, and about 1.3–1.5 times faster in wall time.
- Left open (`TODO.md`): the frozen viscosity coefficients and whole-flux limiters (by choice);
  the `expanding_faces` blend; mixing ratios and lower-degree forms (0-, 1-forms, vector fields,
  F/rho, adjoint fiber) with the WENO presets' domain-mean epsilon; second derivatives of
  `advected-density-2d`'s order-4 density.
