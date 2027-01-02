# Reference solutions

## 1D Riemann problems for the Euler equations

`workflows/gemina_workflows/data/riemann_1d/` holds the exact solutions of the
one-dimensional Riemann problems used to verify compressible Euler runs. They
come from the exact solver in `third_party/ExactRiemannProblemSolver` (a fork
of [ExactRiemannProblemSolver](https://github.com/ryarazi/ExactRiemannProblemSolver)
by Roy Arazi, MIT license, implementing Toro's algorithm), run by
`tools/riemann/generate_reference.jl` on the problems in
`tools/riemann/problems.toml`.

| Name | Problem | $\gamma$ | Domain, $x_0$ | $t$ | Waves (left, right) |
|---|---|---|---|---|---|
| `sod` | Sod shock tube | 1.4 | $[0, 1]$, 0.5 | 0.2 | rarefaction, shock |
| `lax` | Lax shock tube | 1.4 | $[0, 1]$, 0.5 | 0.14 | rarefaction, shock |
| `modified-sod` | Sod with a sonic rarefaction (Toro Table 6.2, test 1) | 1.4 | $[0, 1]$, 0.3 | 0.2 | rarefaction, shock |
| `toro-1` | Toro Table 4.1, test 1 | 1.4 | $[0, 1]$, 0.5 | 0.25 | rarefaction, shock |
| `toro-2` | 123 problem, near-vacuum star region | 1.4 | $[0, 1]$, 0.5 | 0.15 | rarefaction, rarefaction |
| `toro-3` | left half of the blast wave | 1.4 | $[0, 1]$, 0.5 | 0.012 | rarefaction, shock |
| `toro-4` | right half of the blast wave | 1.4 | $[0, 1]$, 0.5 | 0.035 | shock, rarefaction |
| `toro-5` | collision of two strong shocks | 1.4 | $[0, 1]$, 0.5 | 0.035 | shock, shock |
| `leblanc` | LeBlanc tube, energy ratio $10^6$ | 5/3 | $[0, 9]$, 3 | 6 | rarefaction, shock |
| `slow-shock` | slowly moving shock | 1.4 | $[0, 1]$, 0.5 | 2 | (negligible), shock |
| `stationary-contact` | stationary contact (Toro Table 6.2, test 5) | 1.4 | $[0, 1]$, 0.8 | 0.012 | rarefaction, shock |

Sources: Sod (1978); Lax (1954); Toro, *Riemann Solvers and Numerical Methods
for Fluid Dynamics*, 3rd ed. (2009); Kamm et al., SAND2008-7813 (LeBlanc and
the slow shock). Every wave of non-negligible strength stays inside the domain
up to $t$, so runs with transmissive boundaries can be compared over the whole
domain. In `slow-shock` the left state is the post-shock state rounded to
seven digits, which launches left-moving waves with relative jumps below
$10^{-5}$.

Each file starts with `# key = value` lines (the problem, the star state
`p_star`, `u_star`, `rho_star_left`, `rho_star_right`, the wave types and the
head and tail speed of each wave), followed by columns `x, rho, u, p, e`
($e = p / ((\gamma - 1)\rho)$, the specific internal energy) at the centres of
1000 equal cells.

### Comparing a run

`gemina_workflows.riemann` evaluates the exact solution from the stored
wave structure, so it serves any grid and any time, not only the stored
samples:

```python
from gemina_workflows import riemann

sod = riemann.load("sod")
edges = sod.uniform_edges(400)
exact = sod.cell_averages(edges)              # rho, u, p, e and conserved m, E
err = sod.l1_error("rho", rho_run, edges)     # sum |rho_run - exact| dx
point = sod.sample([0.5, 0.75], t=0.1)        # point values at another time
```

Cell averages split each cell at the wave fronts and integrate each piece with
5-point Gauss quadrature, so they are exact to round-off for $\gamma = 1.4$
and $5/3$ (the fan profiles are polynomials in $x$). From the command line:

```bash
cd workflows
python -m gemina_workflows.riemann list
python -m gemina_workflows.riemann show toro-3
python -m gemina_workflows.riemann sample sod --cells 400 --average -o sod-400.csv
```

Runs of the `compressible-euler` model are compared by
`gemina_workflows.euler` (needs numpy and h5py), which reads a run directory
and matches its initial conditions and final time to a problem:

```bash
python -m gemina_workflows.euler configs -o ../configs/compressible-euler   # riemann-<name>.yaml, lax-liu-<n>.yaml
gemina-run ../configs/compressible-euler/riemann-sod.yaml --output-dir runs/sod
python -m gemina_workflows.euler error runs/sod --max rho=6e-3
```

### Regenerating the data

```bash
julia tools/riemann/generate_reference.jl                      # all problems, into the package data
julia tools/riemann/generate_reference.jl --out DIR --cells 4000 sod lax
python tools/riemann/compare_reference.py DIR                  # against the committed files
```

The driver needs only Julia's standard library (CI uses Julia 1.11). To add a
problem, add a table to `problems.toml`, regenerate, and commit the new file.
The CI job `riemann-reference` regenerates every file and fails if any number
differs from the committed data by more than a relative $10^{-12}$; it also
uploads the generated files as the artifact `riemann-1d-reference`.

The workflow tests (`workflows/tests/test_riemann.py`) check the data without
Julia: the files match `problems.toml`; the star pressure solves Toro's
pressure equation to $10^{-13}$; the Rankine–Hugoniot conditions hold across
each shock, and entropy and the Riemann invariant across each fan; mass,
momentum and energy change only by the boundary fluxes, to $10^{-12}$; the
Python evaluator reproduces the stored samples to $10^{-13}$; and the star
states of Toro's tests 1–5 match his Table 4.2.

## 1D problems with general equations of state

`tools/riemann/problems-general.toml` lists 28 more 1D problems, with the
ideal gas or another [equation of state](models.md#equations-of-state).
`tools/riemann/generate_general.py` (Python, numpy) writes their references
to `workflows/gemina_workflows/data/riemann_1d_general/`:

- `kind = "exact"`: two-state Riemann problems solved by
  `gemina_workflows.riemann_exact`, an exact solver for any convex equation of
  state. Shocks follow from the Rankine–Hugoniot energy condition solved for
  the post-shock density, rarefactions from the Riemann invariant
  $\int c\,d\ln\rho$ along the isentrope (composite Gauss–Legendre
  quadrature), and the star pressure from a bracketed root of the pressure
  function; vacuum is handled. The fundamental derivative is checked on each
  wave, so a problem crossing a non-convex region is rejected. The stored
  profile has point values at 1000 cell centres, and
  `gemina_workflows.riemann.load` re-solves the problem to evaluate it at any
  point, time or grid.
- `kind = "numerical"`: problems without an exact solution, run by
  `gemina_workflows.reference_fv` (MUSCL with the MC limiter, HLLC fluxes,
  SSPRK3, cfl 0.4) on 12800 cells and stored as averages over 3200 cells,
  at the final time only.

| Name | Problem | Equation of state | Kind |
|---|---|---|---|
| `noh-planar`, `noh-planar-gamma-7-5` | planar Noh (colliding cold streams, wall heating), $\gamma$ = 5/3 and 1.4 | ideal | exact |
| `peak` | narrow density peak between a shock and a contact (Liska–Wendroff) | ideal | exact |
| `stationary-shock-m2`, `-m5`, `-m20` | stationary shocks of Mach 2, 5 and 20 (inflow at the left) | ideal | exact |
| `contact-100`, `contact-10000` | moving contact, density ratio $10^2$ and $10^4$ | ideal | exact |
| `vacuum-generation` | two rarefactions leaving a vacuum (Toro §4.6) | ideal | exact |
| `sod-galilean` | Sod's problem in a frame moving at $-1$ | ideal | exact |
| `shock-contact-shock` | colliding streams (Kamm et al.) | ideal | exact |
| `sod-gamma-6-5`, `-5-3`, `-3` | Sod's states with $\gamma$ = 1.2, 5/3, 3 | ideal | exact |
| `shu-osher` | Mach 3 shock into a density wave | ideal | numerical |
| `titarev-toro` | shock into a high-frequency density wave | ideal | numerical |
| `woodward-colella` | interacting blast waves between walls | ideal | numerical |
| `water-shock-tube`, `water-expansion` | water, stiffened gas (SI); the expansion has negative star pressure | stiffened gas | exact |
| `nasg-water-shock-tube` | liquid water, Noble–Abel stiffened gas (SI) | NASG | exact |
| `noh-stiffened`, `noh-noble-abel` | planar Noh with finite shock strength (Burnett et al.) | stiffened gas, Noble–Abel | exact |
| `vdw-shock-tube` | shock tube with classical waves | van der Waals | exact |
| `jwl-shock-tube` | detonation products (Shyue) | JWL | exact |
| `mie-gruneisen-shock-tube` | aluminium, linear $U_s$–$u_p$ Hugoniot (SI) | Mie–Grüneisen | exact |
| `vdw-bzt` | expansion through the BZT region: rarefaction shock, contact, shock (Fossati–Quartapelle) | van der Waals, $c_v/R = 80$ | numerical |
| `jwl-blast` | Woodward–Colella blast waves in JWL products (Clayton et al.) | JWL | numerical |

The table keys and the sources of each problem are in the file's comments.
The cold streams of the Noh problems have the pressure $10^{-6}$ instead of
zero, since the entropy is singular at $p = 0$.
`python -m gemina_workflows.euler configs` writes `riemann-<name>.yaml` for
every problem (its equation of state, initial condition, boundaries and
time), and `python -m gemina_workflows.euler error` compares a run with any
of them. The verification studies
[euler-riemann-extended](../verification/generated/euler-riemann-extended.md)
and [euler-riemann-eos](../verification/generated/euler-riemann-eos.md) run
them all.

```bash
python tools/riemann/generate_general.py                      # the exact problems (seconds)
python tools/riemann/generate_general.py --numerical          # also the numerical ones (minutes each)
python tools/riemann/generate_general.py --out DIR water-shock-tube
python tools/riemann/compare_reference.py DIR --subset --rtol 1e-9 \
       --reference workflows/gemina_workflows/data/riemann_1d_general
```

The CI job `riemann-reference` regenerates the exact problems and compares
them with the committed files to a relative $10^{-9}$. The workflow tests
(`workflows/tests/test_riemann_general.py`) check every equation of state for
thermodynamic consistency by finite differences, the general solver against
the ideal-gas data of `problems.toml`, the stiffened gas against the shifted
ideal gas, conservation of the exact solutions, and the convergence of the
fine-grid solver to an exact solution.

## 2D Riemann problems (Lax–Liu)

The 19 configurations of Lax and Liu (SIAM J. Sci. Comput. 19, 1998) are
`configs/compressible-euler/lax-liu-<n>.yaml`, with the quadrant states and
times of Kurganov and Tadmor (Numer. Methods PDEs 18, 2002) on the unit
square, quadrants meeting at its centre, transmissive boundaries. They have no
exact solution, so a fine run serves as the reference:

```bash
gemina-run ../configs/compressible-euler/lax-liu-3.yaml --set mesh.cells=[256,256] --output-dir runs/ll3-256
python -m gemina_workflows.euler reference runs/ll3-256 --cells 64 -o ll3-64.npz
python -m gemina_workflows.euler compare runs/ll3-64 --reference ll3-64.npz --max rho=0.02
```

`reference` averages density, momentum and pressure over blocks of fine
cells (velocity is averaged momentum over averaged density) and stores them
with the time and mesh in a compressed `.npz` file.
`workflows/gemina_workflows/data/lax_liu/config-3-64.npz` is configuration 3
from a $256^2$ run of `lax-liu-3.yaml`, used by the CTest gate. It measures
the coarse run's distance from the same scheme at four times the resolution,
so it guards against regressions rather than measuring the error against the
true solution.

## Maxwell problems

Most exact solutions of Maxwell's equations are part of the initial conditions, which write `error_D` and `error_B`.
`gemina_workflows.maxwell` (needs numpy and h5py) has those that are not, and compares the last output of a run with
them:

```bash
cd workflows
gemina-run ../configs/maxwell/hertzian-dipole.yaml --output-dir runs/dipole
python -m gemina_workflows.maxwell error runs/dipole --max B=0.2
```

| Problem | Solution | Needs |
|---|---|---|
| `current` with a Gaussian profile along one axis | the retarded potential of the blob, one integral over the time of emission, and its images in conducting walls | `gaussian-pulse` or `ricker` in time, a uniform medium at rest at the start, periodic axes or conducting walls |
| a sine wave of the temperature with `heat_conduction`, `conductivity`, `thermoelectric` | the linearized equations, two amplitudes per wave | periodic box, `hat` coefficients |
| a Gaussian hot spot with `heat_conduction` | the linearized equation, a cosine series per axis | adiabatic walls, `hat` coefficients |

The potential of a blob $J = J_0 e^{-r^2/w^2} g(t)$ is

$$
A(r, t) = \frac{\mu c\,w^2 J_0}{4r}\int_0^t g(s)\,\big[e^{-(r - c(t-s))^2/w^2} - e^{-(r + c(t-s))^2/w^2}\big]\,ds ,
$$

then $B = \nabla\times A$, and $D = \int_0^t (\nabla\times B/\mu - J)\,ds$ contains the static dipole that the current leaves
behind. $D$ and $B$ are integrals over the dual faces and faces, as in the run, and $T$ is the value at the vertices. The errors are relative L2
errors: of `D` and `B` for a current, of `T` (relative to the change of the temperature) and `D` for a temperature. The
two linearized solutions are exact up to the relative size of the change, so keep it small. The `yee` method stores one
field half a step late, which the comparison takes into account.

The report has both as convergence studies:
[maxwell-dipole](../verification/generated/maxwell-dipole.md) and
[maxwell-heat](../verification/generated/maxwell-heat.md). A suite file asks for these errors with the values
`exact:D`, `exact:B` and `exact:T`.
