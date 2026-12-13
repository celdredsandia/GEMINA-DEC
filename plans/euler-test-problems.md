# GEMINA Euler test problems: what to add

Dec 8, 2026 · Chris Eldred · exported from the [Claude Doc](https://claude.ai/artifact/NsJgbfFbjbYmU9tEKTenpm) on 2026-12-11

## Summary

GEMINA's suite today covers classical ideal-gas shock tubes well but has almost nothing that stresses (a) interacting or high-Mach shocks, (b) multi-D symmetry and carbuncle behaviour, (c) kinetic-energy / vorticity preservation, which is where a Lie-Poisson scheme should shine, or (d) any EOS other than the ideal gas. My top picks, in the order I would add them:

1. **1D, no new infrastructure:** Shu-Osher, Woodward-Colella interacting blast waves, planar Noh, a stationary Mach-20 shock, a large-ratio moving contact, vacuum generation, and a Galilean-shifted Sod.
2. **2D/3D, no new infrastructure:** Sedov (2D/3D), Noh (2D/3D, quarter/octant with slip walls), Gresho vortex (with a low-Mach sweep), Liska-Wendroff implosion, Dumbser's steady-shock carbuncle test, Kelvin-Helmholtz (McNally et al. / Lecoanet et al.), and the inviscid 3D Taylor-Green vortex.
3. **Non-ideal EOS, after a general U(rho, s) Hamiltonian lands:** stiffened gas (water shock tube, water expansion/cavitation, stiffened-gas Noh), van der Waals (smooth bump, vdW isentropic vortex, classical and non-classical shock tubes), JWL (Shyue/Kamm shock tube, JWL blast wave), and Mie-Gruneisen. Exact references exist for most of these (ExactPack, Kamm's general-EOS Riemann solver, Quartapelle et al., Burnett et al., Clayton et al.).

One cross-cutting point for the (rho, m, s) formulation: **s = rho c\_v ln(p / rho^gamma) is singular at p = 0 and at rho = 0**, so the textbook cold-gas Noh (p0 = 0), Sedov (p0 = 0) and true-vacuum problems cannot be posed literally. Use small positive ambient pressure (1e-6 for Noh, 1e-5 to 1e-14 for Sedov as a robustness ladder). The ladder of decreasing p0 is itself a good IDP stress test.

## What GEMINA has now

Checked on main (9c62447).

- **1D Riemann (tools/riemann/problems.toml, exact references):** Sod, Lax, modified Sod, Toro 1-5, slow shock, LeBlanc, stationary contact. Plus `wall-reflection` (inflow into a slip wall).
- **2D:** all 19 Lax-Liu configurations (`riemann-2d`), with a reference only for Lax-Liu 3.
- **Smooth:** entropy wave, acoustic wave, isentropic vortex (convergence tests).
- **Boundaries:** periodic, slip-wall (inside the bracket), transmissive and inflow (outside the bracket). Inflow ghosts are fixed at the initial state (time-dependent inflow is on TODO.md). One boundary type per box face.
- **Geometry:** rectilinear boxes. DecLib has mapped/curvilinear geometry (AnalyticGeometry, VertexGeometry) but GEMINA's `mesh:` block does not expose it.
- **EOS:** ideal gas only (`compressible-euler` Hamiltonian, gamma and R). No gravity.

## Additional 1D problems

All of these fit the existing `riemann` IC or a small new IC, with transmissive/inflow/slip-wall boundaries.

| Problem | Setup | What it stresses | Reference solution |
| --- | --- | --- | --- |
| Shu-Osher shock/entropy-wave | Mach 3 shock into rho = 1 + 0.2 sin(5x), x in \[-5, 5\], t = 1.8 | Resolution of fine structure behind a shock; dissipation of the viscosity coefficient; WENO vs centered | Fine-grid run (no exact). Shu & Osher, JCP 83 (1989) 32-78 |
| Titarev-Toro | As above with sin(20 pi x) high-frequency entropy wave | Same, harder; separates high-order schemes | Fine-grid run. Titarev & Toro, JCP 201 (2004) 238-260 |
| Woodward-Colella interacting blast waves | rho = 1, p = 1000 / 0.01 / 100 on \[0, 0.1\] / middle / \[0.9, 1\], slip walls both ends, t = 0.038 | Strong shock-shock and shock-contact collisions, wall reflections, very thin density peaks; the hardest standard 1D test for positivity of a non-IDP scheme | Fine-grid run. Woodward & Colella, JCP 54 (1984) 115-173 |
| Planar Noh | u = +1 left, -1 right (or u = -1 into a slip wall), rho = 1, p = 1e-6, gamma = 5/3 | Infinite-strength shock; **wall heating** (density dip / temperature spike at the wall or centre), a direct measure of how the metric bracket's entropy production behaves at a stagnation point | Exact: rho = 4, shock speed 1/3. Noh, JCP 72 (1987) 78-120 |
| Peak problem | Left (0.1261192, 8.9047, 782.929), right (6.591493, 2.2654, 3.1544), t = 0.0039 | Very narrow, tall density peak between a shock and a contact; overshoot and smearing | Exact Riemann. Liska & Wendroff, SIAM J. Sci. Comput. 25 (2003) 995-1017 (also Kamm et al. SAND2008-7813) |
| Stationary strong shock | Rankine-Hugoniot states for M = 2, 5, 20 with the shock exactly at a face or mid-cell; inflow left, transmissive right | Steady discrete shock profile, post-shock oscillations, and the 1D precursor of the carbuncle. Cheap and exact | Exact (steady). Arora & Roe, JCP 130 (1997) 25-40; Jin & Liu, JCP 126 (1996) 373-389 |
| Large-ratio moving contact | Uniform u, p; rho jumps by 1e2, 1e4; gamma 1.4 | Pressure equilibrium across contacts with large temperature jumps: the same physics where Toro 3/4 and the stationary contact currently fail in the first step | Exact (translation) |
| Vacuum generation | rho = 1, p = 0.4, u = -/+ U with U > 2(c\_L + c\_R)/(gamma - 1) (about 3.75 for these states), e.g. U = 4 | True vacuum forms (Toro 2 only gets near it). Directly probes rho, s bounds in the invariant domain and the singularity of s | Exact Riemann with vacuum. Toro (2009) Sec. 4.6; Einfeldt, Munz, Roe & Sjogreen, JCP 92 (1991) 273-295 |
| Galilean-shifted Sod | Sod with V = 1 or -2 added to both states | Galilean invariance of the LP transport and of the viscosity (a discrete scheme generally is not invariant; the error should be small and converge) | Exact (shifted Sod) |
| Smooth nonlinear simple wave | Riemann-invariant simple wave, run to just before shock formation | Nonlinear convergence order (entropy/acoustic waves only test linear behaviour) | Exact via characteristics |
| ExactPack shock tubes not yet covered | Einfeldt, shock-contact-shock | Variants of the above | Exact (ExactPack) |
| Other gamma | Repeat Sod/Noh at gamma = 5/3, 1.2 (and gamma = 3 for a check of large c) | Catch hard-coded 1.4 assumptions; 1.2 gives very compressive shocks | Exact Riemann |

Recommendation: Shu-Osher, Woodward-Colella, planar Noh, stationary shock, moving contact, vacuum generation, and Galilean Sod. The first three need a fine-grid reference run (the workflow already stores npz references for Lax-Liu 3, so the same mechanism works).

## 2D and 3D initial conditions

### Fit with today's boxes and boundaries

| Problem | Setup | What it stresses | Reference |
| --- | --- | --- | --- |
| **Noh (2D cylindrical, 3D spherical)** | u = -r/ | r | , rho = 1, p = 1e-6, gamma = 5/3; quarter (octant) box with slip walls on the axes, inflow on the outer faces, t = 0.6 |
| **Sedov blast (2D/3D)** | Point energy E = 1 deposited in one cell (or a few) at the corner, rho = 1, p0 small, slip walls on the axes, transmissive elsewhere | Positivity with a huge pressure ratio, near-vacuum interior, radial symmetry, shock position and peak density (6 for gamma 1.4) | Exact self-similar. Sedov (1959); Kamm & Timmes, LA-UR-07-2849 (2007); ExactPack |
| **Gresho vortex** | Stationary, rotating, piecewise-linear velocity with matching pressure; periodic or slip walls; run M = 0.1, 0.01, 0.001 by raising p0 | Exact steady solution; kinetic-energy and angular momentum preservation; **low-Mach dissipation** (upwind schemes kill it as M -> 0; an energy-conserving LP scheme should not) | Exact (steady). Gresho & Chan, IJNMF 11 (1990) 621-659; Liska & Wendroff (2003); Miczek, Ropke & Edelmann, A&A 576 (2015) A50 |
| **Implosion** | Square box \[0, 0.3\]^2, slip walls, diagonal Riemann interface (rho 1, p 1 outside; rho 0.125, p 0.14 inside), t = 2.5 | Exact preservation of diagonal symmetry over long times (the jet along the diagonal only appears if the scheme is exactly symmetric) | Visual/symmetry metric; fine-grid run. Hui, Li & Li, JCP 153 (1999) 596; Liska & Wendroff (2003) |
| **Explosion / cylindrical Sod** | Circle of high (rho, p) in a box, slip walls or transmissive | Radial symmetry and grid alignment of shocks and contacts | 1D radial fine-grid run with geometric source (or ExactPack-style self-check). Liska & Wendroff (2003); Toro (2009) Ch. 17 |
| **Steady-shock carbuncle (Dumbser et al.)** | Planar Mach 6 to 20 shock normal to x, Rankine-Hugoniot states, periodic in y, inflow/transmissive in x, 1e-6 random perturbation (or one perturbed cell) | **Carbuncle / odd-even decoupling**: whether a 2D shock stays planar. Directly tests the ABD/metric bracket's transverse dissipation | Exact (steady planar shock). Dumbser, Moschetta & Gressier, JCP 197 (2004) 647-670 |
| **Oblique Sod / rotated Riemann** | Sod with the interface at 30 or 45 degrees to the grid | Grid-orientation dependence of the DEC operators and the viscosity | Exact 1D (rotated) |
| **Kelvin-Helmholtz (smooth)** | Smoothed shear layer with seeded mode, periodic | Vorticity dynamics and secondary instabilities; with the ABD/Svard viscous terms it becomes a converged Navier-Stokes benchmark | McNally, Lyra & Passy, ApJS 201 (2012) 18 (reference runs); Lecoanet et al., MNRAS 455 (2016) 4274-4288 (converged viscous reference) |
| **Inviscid 3D Taylor-Green vortex** | Standard TGV at M = 0.1, periodic, inviscid | **Long-time robustness of an energy-conserving scheme**: kinetic energy must be conserved semi-discretely until the cascade reaches the grid; split-form DG papers use it as the key EC/robustness test | Kinetic energy and enstrophy histories. Gassner, Winters & Kopriva, JCP 327 (2016) 39-66; DeBonis, AIAA 2013-0382 (viscous Re 1600 version) |
| **3D spherical explosion / Riemann** | Sphere of high pressure in a box | 3D symmetry, cost | Langseth & LeVeque, JCP 165 (2000) 126-166; 1D radial reference |
| **Single-gas shock-bubble** | Mach 1.22 shock hitting a light/heavy circular bubble, same gamma | Shock-contact interaction, vorticity deposition (baroclinic) | Fine-grid run; qualitative vs Haas & Sturtevant, JFM 181 (1987); Quirk & Karni, JFM 318 (1996) |

Recommendation: Noh 2D/3D, Sedov 2D/3D, Gresho with a Mach sweep, implosion, Dumbser's carbuncle test, and inviscid TGV. Noh and Sedov give hard exact references; Gresho and TGV are the problems most likely to show off structure preservation; implosion and carbuncle catch symmetry and transverse-dissipation bugs.

Note on Noh's outer boundary: the exact inflow density is time dependent, rho = (1 + t/r)^(d-1), but GEMINA's inflow ghosts are fixed. Because the inflow gas is (nearly) cold, the boundary error only advects inward at speed 1, so on \[0, 1\] with t = 0.6 it reaches r = 0.4 while the shock is at r = 0.2. Error norms restricted to r < 0.35 are therefore still valid without time-dependent inflow.

### Need infrastructure GEMINA lacks

| Problem | Missing piece | Reference |
| --- | --- | --- |
| Double Mach reflection | Time-dependent top boundary (moving shock) and mixed boundary types along the bottom face | Woodward & Colella (1984) |
| Mach 3 forward-facing step | Non-rectangular domain (step) or masked cells | Woodward & Colella (1984) |
| Shock diffraction at a corner (also the vdW composite-wave test below) | Non-rectangular domain | Zhang & Shu, JCP 229 (2010) 8918-8934 |
| Mach 80 / 2000 jets | Inflow on part of a face only | Zhang & Shu (2010) |
| Quirk's odd-even decoupling duct | A one-cell-perturbed grid line (DecLib VertexGeometry exists, not exposed in GEMINA) | Quirk, IJNMF 18 (1994) 555-574 |
| Bow shock over a cylinder (carbuncle) | Mapped annular geometry | Elling, JCP 228 (2009) |
| Rayleigh-Taylor, hydrostatic balance | Gravity / geopotential in the Hamiltonian (on TODO.md) | Liska & Wendroff (2003) |
| Guderley converging shock, Kidder isentropic compression | Time-dependent inflow, or a moving boundary for Kidder | Ramsey, Kamm & Bolstad, IJCFD 26 (2012); Kidder, Nucl. Fusion 14 (1974); ExactPack |
| True multi-material (air-helium shock-bubble, water-air) | Species / volume fraction | Quirk & Karni (1996); Saurel & Abgrall, JCP 150 (1999) |

Cheapest, most valuable additions: per-segment boundary types plus time-dependent inflow (unlocks DMR, jets, Noh's exact boundary, Guderley), then exposing DecLib's mapped geometry (Quirk duct, cylinder bow shock, a polar grid for Noh/Sedov).

## Non-ideal equations of state

### What GEMINA would need

The Hamiltonian needs the EOS as a fundamental relation U(rho, s) (energy density in terms of density and entropy density), not p(rho, e). Several common EOSs are **incomplete** (they give p(rho, e) but no temperature/entropy), so they must be completed before they fit the LP formulation. The following have closed-form U(rho, s) with constant c\_v:

- **Stiffened gas:** p + p\_inf = K rho^gamma exp(s/(rho c\_v)), U = K rho^gamma exp(.)/(gamma - 1) + p\_inf. Hyperbolic for p > -p\_inf, so the invariant domain is not p > 0.
- **Noble-Abel and Noble-Abel stiffened gas (NASG):** covolume b, so rho < 1/b becomes a new bound. Le Metayer & Saurel, Phys. Fluids 28 (2016) 046102.
- **Van der Waals:** e = c\_v T - a rho, s from c\_v ln T + R ln(1/rho - b). U is non-convex inside the spinodal (loss of hyperbolicity), so tests must stay outside it; with large c\_v/R the fundamental derivative can go negative (BZT regime, non-classical waves).
- **JWL (detonation products):** complete form with constant Gruneisen omega and c\_v. Menikoff, "JWL equation of state", LA-UR-15-29536.
- **Mie-Gruneisen** with rho Gamma = const and a linear U\_s-u\_p Hugoniot reference: complete form in Menikoff, "Complete Mie-Gruneisen equation of state", LA-UR-12-22592.
- **Peng-Robinson** (transcritical real fluids) needs a Newton solve for T(rho, s). Tabulated data (SESAME) needs inversion to (rho, s).

The standard reference for wave structure with real materials is Menikoff & Plohr, Rev. Mod. Phys. 61 (1989) 75-130.

### Exact-solution sources

- **Kamm, "An exact, compressible one-dimensional Riemann solver for general, convex equations of state", LA-UR-15-21616** ([OSTI 1172220](https://www.osti.gov/scitech/servlets/purl/1172220)). Implemented in **ExactPack** (LANL, Python, open source), which also has Noh, Sedov, Guderley, the JWL shock tube, Mader and "escape of HE products" (JWL rarefactions). [ExactPack summary](https://awesome.ecosyste.ms/projects/github.com%2Flanl%2Fexactpack)
- **Quartapelle, Castelletti, Guardone & Quaranta, "Solution of the Riemann problem of classical gasdynamics", JCP 190 (2003) 118-140**: exact solver for van der Waals (convex region).
- **Fossati & Quartapelle (2014), arXiv:1402.5906**: exact Riemann solutions with non-convex flux (two inflection points), for BZT van der Waals gases.
- **Ivings, Causon & Toro, IJNMF 28 (1998) 395-418**: Riemann solvers for stiffened gas / Tait liquids (the ideal-gas exact solver with p -> p + p\_inf).
- **Burnett, Honnell, Ramsey & Singleton, Noh problem with stiffened gas, Noble-Abel and Carnahan-Starling EOS** ([arXiv:1706.04629](https://arxiv.org/pdf/1706.04629)): closed-form planar/cylindrical/spherical Noh solutions.
- **Clayton, Guermond, Maier, Popov & Tovar, JCP 478 (2023) 111926** ([PDF](https://people.tamu.edu/~guermond/PUBLICATIONS/Clayton_guermond_Popov_JCP_2022.pdf)): an IDP scheme for arbitrary EOS with a vdW isentropic vortex (exact, Appendix A) and a smooth density bump valid for any EOS. Its predecessor, Clayton, Guermond & Popov, SIAM J. Sci. Comput. (2022), doi:10.1137/21M1414097, is the IDP theory for tabulated EOS. These are the closest published analogue to GEMINA's IDP goals.

### Recommended problems

| Problem | EOS | What it stresses | Reference |
| --- | --- | --- | --- |
| Smooth density bump at constant p, u | Any (ideal, vdW, JWL, MG) | Convergence order and pressure equilibrium for each EOS; first test of a new U(rho, s) | Exact translation. Clayton et al. (2023) Sec. 5.3.1 |
| vdW isentropic vortex | vdW, b = 0, gamma = 3/2, a = 1 | 2D smooth convergence with a non-ideal EOS | Exact. Clayton et al. (2023) App. A |
| Water shock tube | Stiffened gas, gamma = 4.4, p\_inf = 6e8 Pa; p\_L = 1e9, p\_R = 1e5 Pa | Very stiff sound speed, large pressure ratio at nearly constant density | Exact (stiffened-gas Riemann). Ivings et al. (1998); Saurel & Abgrall (1999) |
| Water expansion tube (cavitation) | Stiffened gas; u = -/+ 100 m/s in water at 1 bar | Pressure goes negative but stays above -p\_inf: the invariant domain is not p > 0; tests an IDP limiter written for a general EOS | Exact Riemann (single-phase); Saurel, Petitpas & Berry, JCP 228 (2009) 1678-1712 for the cavitating version |
| Noh with stiffened gas / Noble-Abel | As in Burnett et al. | Wall heating and shock jump with a non-ideal EOS; Noble-Abel's covolume bound | Closed form. Burnett et al. |
| vdW shock tube, classical | vdW in the convex region (Quartapelle et al. cases) | Real-gas wave curves; exact | Quartapelle et al. (2003) |
| vdW shock tube, non-classical (BZT) | vdW with large c\_v/R near the critical point | **Rarefaction shocks and composite waves**: whether the scheme's entropy production picks the admissible weak solution. Very relevant to the entropy-correctness work in the weak-solutions theory page | Fossati & Quartapelle (2014); Argrow, Shock Waves 6 (1996) 241-248 |
| JWL shock tube (Shyue) | JWL products | High-pressure detonation-product EOS, exact solution | Shyue, JCP 171 (2001) 678-707; exact via Kamm (2015) / ExactPack |
| JWL Woodward-Colella blast | JWL (two parameter sets) | Hard interacting blasts with a non-ideal EOS | Clayton et al. (2023) Sec. 5.4.1 (published comparison) |
| Mie-Gruneisen shock tube (copper or aluminum) | Linear U\_s-u\_p MG | Solid-like EOS under strong compression | Shyue (2001); Miller & Puckett, JCP 128 (1996) 134-164; exact via Kamm (2015) |
| Transcritical contact | Peng-Robinson (nitrogen) | Spurious pressure oscillations at contacts with a strongly nonlinear EOS; interesting because the LP (rho, s) formulation may behave differently from conservative (rho, m, E) schemes here | Ma, Lv & Ihme, JCP 340 (2017) 330-357 |

Recommended order: (1) a general-EOS Hamiltonian interface with stiffened gas and vdW implementations, verified on the smooth bump and the vdW vortex; (2) water shock tube, water expansion tube, stiffened-gas Noh, classical vdW shock tube; (3) JWL via ExactPack; (4) BZT vdW once the classical cases work. Problems in multi-D with obstacles (Clayton et al.'s triangle and corner diffraction) wait on the geometry work above.

## Suggested next steps

1. Add the seven 1D problems from the recommendation to problems.toml / workflow references (exact ones need only generate\_reference.jl; Shu-Osher, Woodward-Colella need fine-grid npz references).
2. Add Noh, Sedov, Gresho, implosion, Dumbser and TGV ICs (all radial or analytic, no new boundaries).
3. Infrastructure, in order of payoff: time-dependent and per-segment inflow; general U(rho, s) Hamiltonian; exposing DecLib mapped geometry; gravity.
