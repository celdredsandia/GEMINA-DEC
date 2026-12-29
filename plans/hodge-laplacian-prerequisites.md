# Plan: what the Hodge Laplacian study needs first

2026-12-24. A plan, not documentation. Started 2026-12-25: pull requests 1 and 2 are
[DecLib++ PR 232](https://github.com/celdredsandia/DecLib/pull/232), and the grids of pull request 5 are done (see "What
was built" in sections 1, 2 and 5). Read against GEMINA-DEC `ff9c760` and
DecLib++ `c5ce544`.

**What Chris asked for.** Add to the `TODO.md` files of GEMINA-DEC and DecLib++ the items that the study in
[hodge-laplacian-study.md](hodge-laplacian-study.md) needs and that neither list had, and plan the work on all the items it
needs. That plan says what to compare; this one replaces the short descriptions of its steps 1 to 5 by a
work plan.

## Result

1. **Eight pull requests, two in DecLib++ and six in GEMINA-DEC.** The first GEMINA-DEC one, a choice of
   Hodge star in the `hodge-laplacian` model, unlocks most of the rest.
2. **Wall data were the least certain part, and a test settled them.** Essential data work with every star as DecLib++ is.
   Natural data do not: through today's route the largest error of $u$ stays at 20 to 56% for the high-order
   stars and does not fall with the grid. With the wall term built from the star's own mass matrix on
   each wall, natural data reach the orders of essential data (section B).
3. **The DecLib++ item "collocation natural data on box edges and corners" is no longer needed for the
   study.** The new wall term does not use those data. The study needs a different, smaller DecLib++
   item: the mass matrix of one wall at a time.
4. **The eigensolver's refusal is a false alarm, now understood.** PETSc's symmetry check rejects entries at round-off size
   that have no stored partner. The matrix is symmetric to 3e-16.

## A. The items

| Item | What | Status | Pull request |
|---|---|---|---|
| DecLib++, section 9 | `EigenSolver` refuses symmetric matrices with one-sided round-off entries | done, DecLib++ PR 232 | 1 |
| DecLib++, section 4 | Wall term of natural data for every Hodge star | done, DecLib++ PR 232 | 2 |
| A9 | Choice of Hodge star in `hodge-laplacian` | done | 3 |
| [A10](../TODO.md#a10) | Wall data and harmonic forms for every star | done except `pam` and `full` | 4 |
| G5 | New grids: `stretched`, `wavy`, `sheared`, `rough`, and `mesh.layout` | done | 5 |
| A6 | Mapped meshes, exact layered spectrum, self-convergence check | done | 5 and 8 |
| A12 | One error norm for all stars, wall layer, eigenvalue labels, cost | done | 6 |
| A8 | Targets inside the spectrum, figures of modes and spectra | done | 7 |
| A11 | Full tensor coefficients | done | 8 |

**Not needed for the study**, and left where they are: A7 (matrix-free solves only help the largest 3D
runs), the DecLib++ items on collocation edge and corner data and on `Sbp` wall data, high-order stars with
materials, and natural conditions on dual-hosted forms.

**Shared with the advection study** ([PR 88](https://github.com/celdredsandia/GEMINA-DEC/pull/88)): the grids of G5.
This plan builds them and that study waits for them. Error norms of `prescribed-advection` on mapped meshes
stay with that study.

## B. The test of wall data

2D 1-forms on the unit square, uniform grid, all four walls of one kind, $u = d\phi + \delta(g\,dx \wedge dy)$
with $\phi$ and $g$ products of sines that vanish at no wall. Mixed form, error of $u$ relative in the
norm of the order-6 mimetic Galerkin difference (MGD) star. In brackets the largest relative error. The program is
`/mnt/project-files/hodge-study/wall-data/wall_data.cpp` in the project's files.

| Star | Cells | Essential | Natural, today's DecLib++ terms | Natural, star's own wall term |
|---|---|---|---|---|
| diagonal | 32 | 6.0e-4 (9.5e-4) | 1.8e-3 (1.3e-2) | 1.0e-3 (1.3e-3) |
| Whitney | 32 | 6.0e-4 (9.5e-4) | 6.0e-4 (6.3e-3) | 3.5e-4 (3.8e-4) |
| collocation 4 | 32 | 5.6e-5 (1.3e-4) | 1.0e-2 (**0.21**) | 5.7e-5 (1.3e-4) |
| collocation 6 | 32 | 3.2e-5 (9.7e-5) | 3.0e-2 (**0.30**) | 3.3e-5 (9.8e-5) |
| MGD 4 | 32 | 8.8e-6 (1.9e-5) | 2.4e-2 (**0.47**) | 9.0e-6 (2.1e-5) |
| MGD 6 | 32 | 4.8e-8 (6.9e-8) | 2.4e-2 (**0.55**) | 4.9e-8 (7.0e-8) |
| order of $u$, 16 to 32 | | 2.0, 2.0, 2.6, 3.8, 3.6, 5.7 | 1.9, 1.9, 1.0, 1.0, 1.0, 1.0 | 2.0, 2.0, 2.6, 3.8, 3.6, 5.7 |

At 48 cells the last column goes on: 7.4e-6 for collocation 6 (order 3.7) and 5.0e-9 for MGD 6 (order 5.6).
On the wavy grid essential data work too: MGD 6 gives 2.9e-4 and 7.6e-6 at 16 and 32 cells.

**Why.** Integration by parts gives the wall terms

$$\langle d\tau, u\rangle = \langle\tau, \delta_w u\rangle + \int_{\partial} \tau \wedge \star_w u, \qquad
\langle dv, du\rangle = \langle v, \delta_w du\rangle + \int_{\partial} v \wedge \star_w du .$$

Discretely $\int_F W_i \wedge \omega$ involves the basis function $W_i$ of the star. DecLib++'s
`hodge_laplacian_terms` puts the integral of $\omega$ over a dual boundary cell there, which is the same to second order for the
diagonal star and an $O(1)$ error in the wall rows for a wide basis. The right load is
$M_F\, R_F(\star_F^{-1}\omega)$ with $M_F$ the star's mass matrix on wall $F$.

**Two consequences.**

- The load must be built wall by wall. The data jump where two walls meet, so the matrix summed over all
  walls, which is what `BoundaryHodgeStar` gives, cannot be used.
- The weight $w$ is inside $\omega$, which is known. The wall matrix needs no coefficient, so
  the DecLib++ item "materials on boundary Hodge stars" is not needed either.

**Not tested:** natural data on mapped grids and in 3D, where the surface metric and the edges enter. That is
the gate of pull requests 2 and 4.

## C. The pull requests

Every one has tests, documentation and its `TODO.md` row removed or narrowed.

### 1. DecLib++: the symmetry check

`is_symmetric` in `src/solvers/eigen_solver.cpp` calls `MatIsSymmetric`, which also requires that
$a_{ij}$ and $a_{ji}$ are either both stored or both absent. The order-6 collocation star with the `Split` stencil stores 14,020 entries of
at most 4e-16 without a partner on a 24 × 24 grid (row sums up to 7.7).

- Replace it by $\|A - A^T\|_F \le 10^{-10} \|A\|_F$, from `MatTranspose` and `MatAXPY` with
  `DIFFERENT_NONZERO_PATTERN`. `MatAXPY` works in parallel on every matrix type that the solver builds.
- **Done when** a test with that star, on the uniform-dual layout with walls and on a stretched grid, solves
  with `check_symmetry` on, and a matrix with one entry changed by 1e-6 is still refused.
- **What was built.** As above. The test takes that star on a uniform-dual grid and refuses a row scaled by $1 + 10^{-6}$.

### 2. DecLib++: the wall term of natural data

A new function next to `BoundaryHodgeStar`:

```cpp
// The load int_F W_i ^ omega of the basis of `scheme` on every face F of `region`; a form on `space`
// (primal-hosted (j)-forms), zero away from the walls. omega is an (n-1-j)-form given as in NaturalCondition.
Form natural_load(const SpacePtr& space, const BoundaryRegion& region, const FormFunction& omega,
                  FieldKind kind, const HodgeOptions& scheme);
```

- `detail::boundary_mass` in `src/stag/boundary_star.cpp` already assembles face by face. It gets a filter
  that keeps one face. The function loops over the faces of the region, evaluates
  $\star_F^{-1}\omega$ with the surface metric, applies $M_F$ and adds.
- Schemes: all of `BoundaryHodgeStar`'s. `Pam` and `Full` stay refused. In 1D the wall is a point and the
  load is the value.
- **Done when** the load tested against a smooth form equals the exact wall integral to the star's order
  (constants exactly), in 1D to 3D, on uniform, stretched and wavy grids, and the last
  column of section B is a test in 2D and, at two small grids, in 3D.

The existing `hodge_laplacian_terms` stays as it is: it is written for pointwise operators, and other code uses it.
Its documentation gets a sentence that points to the new function.

**What was built.** `natural_load(space, region, omega, kind, options, quad)`, in Python too. Tests: `test_natural_load.cpp`, for eight
stars. The largest error has the rates of essential data in 1D and 2D on uniform, stretched, wavy and curved grids, and
in 3D up to order 4. One exception was found: 3D 1-forms with the second-order stars are first order in the largest error, next to the
edges of the box.

### 3. GEMINA-DEC: choice of the Hodge star (A9)

The block of the study plan, absent by default:

```yaml
hodge_star: {scheme: collocation, order: 4, metric_stencil: averaged}
```

| Part | Change |
|---|---|
| Reader | `read_hodge_options(Config)` in a new `include/gemina/discrete/hodge_options.hpp`, so that other models can use it. Schemes `diagonal`, `metric-averaged`, `discrete-geometric`, `galerkin`, `high-order`, `collocation`. Keys that do not apply are a `ConfigError`, and DecLib++'s own refusals (few cells, narrow `mesh.stencil_width`) are passed on with the key's path |
| Mass matrices | `HodgeProblem` keeps operators $M_{k-1}, M_k, M_{k+1}$ beside the weight vectors. The report's program has the recipe that works for every star (`mass_matrix` in `reports/hodge-laplacian/code/hodge_study.cpp`). For the diagonal star they are the present diagonals, so nothing changes |
| Uses of the weights | `weighted_dot(w, a, b)` becomes $a^T M b$; `mixed_operator`, `mixed_mass`, the right-hand side $M_k f$ and the statistics take the operators. The check that weights are positive becomes a check of the diagonal of $M_j$ |
| Formulation | 0-forms need no inverse and keep the primal form: $D^T M_1 D$. For $k \ge 1$ a star that is not diagonal needs `formulation: mixed`; `primal` is a `ConfigError` that says so |
| Source solver | $\sigma$ block: CG with Jacobi on $M_{k-1}$. Schur complement preconditioned by multigrid on $M_k D\, \mathrm{diag}(M_{k-1})^{-1} D^T M_k + D^T M_{k+1} D$. Not tried yet; direct LU with MUMPS is the fallback and what the report used (with `mat_mumps_icntl_14` raised) |
| Refused for now | `timestepping` with a star that is not diagonal; dual-hosted forms with it (study G decides) |

- **Done when** results without the block are unchanged to round-off, the uniform-grid eigenvalues of the
  report are reproduced for each star family to the solver's tolerance, on 1, 2 and 4 ranks, and the
  iteration counts of the Schur complement stay within a factor of two from 16 to 64 cells. If that last
  one fails, LU becomes the default for these stars in 1D and 2D.

**What was built.** The block and the refusals as planned; `tests/test_hodge_star.cpp` compares 93 spectra with
the report's on four grids and runs source problems. What came out differently:

- Multigrid on the lumped Schur complement misses the last criterion: 1-forms with walls take 20 to 22 iterations per solve
  at 16 cells and 75 to 80 at 64 (Whitney), so LU with MUMPS is the default in 1D and 2D (at most 18 iterations
  up to 128 cells). 3D keeps multigrid. Smoothed aggregation breaks down there ("indefinite preconditioner")
  for some stars; plain aggregation works.
- With harmonic forms the lumped complement is singular or nearly so. It is shifted by a small multiple of $M_k$.
- The correction of the harmonic forms, planned for A10, is in: the source problem needs the true kernel.
- Natural data other than zero are refused until A10 (now done, below).

### 4. GEMINA-DEC: wall data and harmonic forms (A10)

- **Essential data**: no new mechanism. The conditions on $u$ and $\sigma$ already carry the values.
- **Natural data**: `mixed_affine_operator` and the primal operator of 0-forms take their constant part from
  `natural_load` with $\omega = \star_w u$ and $\star_w du$ of `WeightedForm`, instead of from
  `hodge_laplacian_terms`.
- **Harmonic forms**: `make_weighted_harmonic` runs whenever $M_k$ is not diagonal, with $M_k$ in place of the
  weight. For $k = n$ the pointwise division becomes a CG solve with $M_n$. Its starting forms stay the constant forms;
  pull request 5 adds those of the annulus.
- **Done when** section B is reproduced through the model for $k = 0..n$ in 1D and 2D, with mixed walls and
  with smooth coefficients, and two levels in 3D; and solutions with a kernel have a harmonic part at round-off.

The diagonal star gains as well: with natural data on all walls its largest error falls from 1.3e-2 to 1.3e-3 at 32
cells. That changes existing results, so it is choice 1 below.

**What was built.** The loads are forms of `HodgeProblem` (`low_load()`, `load()`), added to every operator, to the
heat flow and to the residuals, for all stars including the diagonal one (choice 1, its default). DecLib++'s own terms no
longer carry natural data. `NaturalDataKeepTheOrder` in `tests/test_hodge_star.cpp` measures the largest error too. Findings:

- 1-forms in 2D, natural data on all walls, error in the star's norm (largest error): MGD 4 falls from 2.6e-3 (3.6e-3) at 16
  cells to 2.2e-4 (5.2e-4) at 32, MGD 6 from 5.8e-5 (5.4e-5) at 24 to 6.1e-6 (7.3e-6) at 36.
- The diagonal star loses its first-order largest error at corners: it is second order for every degree now.
- `high-order` stars: `sbp` works (order 3.1, largest error 2.6). `pam` and `full` are refused with natural data other than zero,
  because DecLib++ has no boundary star for them; `TODO.md` keeps that.
- Natural data on mapped grids are not measured here: the manufactured solution needed a rectilinear mesh until section 5.
- With the diagonal star a dual-hosted form with essential faces was the exact star of a primal-hosted one with natural
  faces. The operators still are; data other than zero now agree to the discretization error, since only the primal-hosted
  side uses the new integrals.
- The discrete geometric star has a first-order one: for 1-forms with natural data on all walls, the largest error is 4.6e-2, 2.5e-2
  and 1.3e-2 at 16, 32 and 64 cells, on the wall edges at the corner. In its norm it is second order, and so it is with
  essential or zero natural data.
- With constants in the kernel (0-forms, natural or periodic on all faces) the discrete source and data have a small
  part in the kernel. The solver removes it, and `residual` shows it; it falls with the order of the star.

### 5. GEMINA-DEC: grids (G5) and mapped meshes (A6)

**Grids**, in `parse_geometry` and `build` of `src/discrete/dec_context.cpp`:

| `mesh.geometry` | Map | Notes |
|---|---|---|
| `stretched` | $\xi + a \sin 2\pi\xi$ per axis | orthogonal; $\|a\| < 1/2\pi$ |
| `wavy`, `shape: product` | $\xi + a \prod_b \sin 2\pi\xi_b\,(1,..,1)$ | keeps the box |
| `wavy`, `shape: transverse` | $x = \xi + a \sin 2\pi\eta$, $y = \eta + a \sin 2\pi\xi$ | curved walls; what the advection study uses |
| `sheared` | $x = \xi + s\eta$ | periodic only. DecLib++ must accept a map whose periodic copies are shifted along another axis; to be checked first |
| `rough` | every vertex moved by a random vector up to a fraction of $h$, at most 1/4 | multilinear cells; the shift depends on `seed` and the global vertex number only, so it is the same on any number of ranks; walls stay flat |

Lengths of the formulas are relative to the box. A map that folds is refused at `--validate` from its bound on
$a$, and at build time from the sign of the Jacobian.

**`mesh.layout`**: `uniform-primal` (today), `uniform-dual`, `shifted-dual`, `shifted-both`, per axis. DecLib++ has them.
`DecContext` fills cell volumes and the smallest spacing assuming equal cells, so both get computed, and models that rely on equal
cells refuse the key. It starts with `hodge-laplacian` and `prescribed-advection`.

**What was built.** The grids and `mesh.layout` as above, tested in `tests/test_mesh_geometry.cpp` and described in
`docs/user-guide/models.md`, "Mapped meshes". What differs from the text above:

- A `rough` grid cannot fold in any random draw when the shift is at most $h/(2n)$, because the Jacobian is then diagonally dominant:
  1/4 in 2D as planned, 1/6 in 3D.
- `wavy` with `shape: product` folds in 3D from $\sqrt 3/4\pi \approx 0.138$, not from $1/2\pi$.
- DecLib++ accepts `sheared` for any shear. A whole number for the shear leaves the periodic box unchanged.
- The time step on these grids uses the smallest ratio of a cell's volume to its largest face.
- Not taken yet: `inflow` faces on the new maps, and `sheared` in the viscous regularization.

**Mapped meshes in the model**:

- `hodge-manufactured` drops its refusal of maps: its fields are functions of $x$, and the two traces
  are taken at physical points. The essential data of section B on the wavy grid worked this way.
- `DecContext::keeps_box()` is true for `stretched`, `wavy` with `shape: product` and `rough`. There the
  exact spectrum and the constant harmonic forms stay those of the box.
- Annulus: exact spectra from Bessel cross-products, found by bracketing between interlacing roots so that none is missed;
  harmonic forms start from $d\theta$ (natural walls) and $dr/r$ (essential walls).
- `sheared`: Fourier modes of the lattice.
- **Done when** the wavy and annulus results of the report are reproduced, on 1 and 4 ranks, for sources with
  nonzero data and for spectra, and `rough` gives the same grid on 1 and 4 ranks bit for bit.

**What was built** (mapped meshes). As above, tested in `tests/test_hodge_maps.cpp`. What came out differently:

- The harmonic forms of every map start from $d\xi^A$ of the logical coordinates, which is closed and has the right zero
  traces on any walls; the existing correction does the rest. The annulus needs nothing of its own.
- The radial roots come from the Prüfer angle of the radial equation, which counts the zeros of the solution, not from Bessel
  functions between interlacing roots. They agree with SciPy's Bessel roots to 1e-8.
- **Rough grids**: Whitney 1- and 2-forms stop converging, at 1.1 % and 1.3 % from 64 cells on (0.3 % at half the amplitude), as do
  metric-averaged stars (0-forms 0.9 %, 1-forms 7 %). The discrete geometric star is of first order for 1- and 2-forms (1.6e-3 and 1.1e-3 at 128
  cells) and second for 0-forms. This is the loss that Arnold, Boffi and Falk (2005) prove for mixed elements on cells that do
  not tend to parallelograms, and belongs in the study. MGD 4 stops at 0.2, 4 and 2 % for 0-, 1- and 2-forms. Collocation refuses these
  grids with the averaged metric, and is 20 to 30 % wrong with the split one.
- With natural data on curved walls the largest error of second-order stars has order 1.3 to 1.7 from 16 to 32 cells; the
  error in the star's norm keeps order 2.

This is the largest one. If it grows too big, the grids go first, because the advection study waits for them.

### 6. GEMINA-DEC: measures (A12)

A block `measures` in the model, off by default:

| Output | Meaning |
|---|---|
| `error_common_u`, `_du`, `_delta_u` | error in the norm of the MGD 6 star with weight 1, the same for all stars |
| `error_wall_*`, `error_interior_*` | the same, split at a distance `wall_layer` from the walls, by restricting the error vector; the two do not add up exactly because the norm couples neighbours, and the documentation says so |
| `/spectrum/kind` | harmonic, exact or coexact, from $\|\sigma\|^2_{M_{k-1}}$ and $\|Du\|^2_{M_{k+1}}$, whose sum is $\lambda \|u\|^2$. Copies that mix both families are separated by diagonalizing $D^T M_{k+1} D$ inside each eigenspace |
| `/spectrum/angle` | largest angle between a discrete eigenspace and the projected exact one |
| `nonzeros`, `setup_seconds`, `solve_seconds`, block iterations | cost |
| `eigen.count: all` | the whole spectrum, by a dense solve, refused above 5,000 unknowns |

- **Done when** each has a test with a known answer: a polynomial whose norm is exact, a box spectrum whose labels are
  known, an eigenspace rotated by a given angle.

**What was built**. As above, tested in `tests/test_hodge_measures.cpp`. What came out differently:

- `common_norm` can be any star, with MGD 6 as the default. A grid too small for it needs another one.
- The label comes from $\|Du\|^2$ alone, whose share of $\lambda\|u\|^2$ is written as `coexact_share`, and the harmonic modes are found by
  their overlap with the discrete harmonic forms, not by a threshold on $\lambda$.
- `count: all` needs no dense solver of its own. SLEPc's Krylov-Schur with a basis as large as the space gives the whole spectrum with
  $M$-orthonormal modes. Its LAPACK solver returns the same eigenvalues, but in the mixed form its copies of a repeated eigenvalue are
  not orthogonal, so they cannot be labelled.
- The costs are a key of the runs, `steady.cost` and `eigen.cost`, not of the model's block, and off by default because times would make
  two equal runs differ.
- On a square the Whitney modes are the exact ones at the nodes (to round-off, with essential walls or none), so only their eigenvalues
  have an error. With walls, MGD 4 and 6 have small angles.

### 7. GEMINA-DEC: eigen runs (A8)

- **Targets inside the spectrum**: `exact_eigenvalues(count)` becomes `exact_eigenvalues(count, target)`, which lists enough
  modes to cover both sides of the target and returns the nearest ones. Then `max_eigenvalue_error` exists
  for every target.
- **Figures** in `workflows/gemina_workflows/figures.py`: a spectrum plot (computed against exact, coloured by the label) and a mode plot (component
  or arrows), both for the verification report and for the study's LaTeX report.
- **Done when** a target between the 5th and 6th box eigenvalue gives an error at the size of the discretization error, and the
  existing `hodge-eigen-*` pages show both figures.

**What was built**. As above, tested in `tests/test_hodge_measures.cpp` and `workflows/tests/test_report.py`. What came out differently:

- `exact_eigenvalues(count, target)` returns the spectrum from the lowest eigenvalue on until `count` of them lie above the target, not
  the nearest ones. The nearest exact and the nearest computed ones can be different sets, because an error can change which side
  of the target is nearer. So the run pairs them by counting outwards from the target on each side (`pair_eigenvalues`).
- The spectrum figure has the relative errors below the eigenvalues, which on a fine grid cannot be told from the exact ones.
- Modes are drawn in 2D only, on any mesh, for forms hosted on the primal complex.

### 8. GEMINA-DEC: coefficients (A11 and the rest of A6)

- **Full tensors**: a list of $n(n+1)/2$ entries, the upper triangle by rows, as in DecLib++'s `Material`. The lengths
  $n$ and $n(n+1)/2$ differ for $n \ge 2$, so the syntax stays clear. `HodgeWeights::factor(j, mask, x)` gives one factor per component today; it becomes a
  small matrix with derivatives, and a reciprocal the matrix inverse. The diagonal star refuses tensors with
  off-diagonal entries, as in DecLib++.
- **Exact layered spectrum**: 1D layers by the 2 × 2 transfer matrix, in 2D and 3D one 1D problem per transverse wavenumber, with roots counted by the number of
  zeros of the solution so that none is missed. Coexact and exact families reduce to scalar problems.
- **Self-convergence**: an analysis kind in the report that takes the finest run as reference for eigenvalues without an exact value, and
  requires two stars to agree on it.
- **Done when** the wavy grid with unit weights and the uniform grid with the tensor $\det J\,J^{-1}J^{-T}$ both reproduce the box spectrum, and a two-layer 1D
  spectrum converges to its reference.

**What was built**. As above, tested in `tests/test_hodge_tensors.cpp`, with two new pages of the verification report, `hodge-eigen-layers-2d`
and `hodge-eigen-tensor-2d`. What came out differently:

- Constant tensors have an exact spectrum too when every axis is periodic: each wave vector gives a small matrix problem. So the
  tensors are checked against exact numbers in every degree, not only through the wavy map. Order 4 Galerkin
  reaches 1e-6 for 1-forms at 24 cells.
- On a periodic axis the condition $\mathrm{tr}\,T = 2$ has double roots where two eigenvalues coincide. The angle by which one period can turn a
  vector gives simple ones.
- In 3D 1- and 2-forms separate only if the tensor is the same along both axes of the layers. Otherwise there is no exact spectrum.
- The high-order (finite-difference) stars and the diagonal one refuse off-diagonal entries. The collocation star takes them.
- Two stars have to agree on the finest grid (`agree` in the analysis). In `hodge-eigen-tensor-2d` they do to 1.3e-6 at 64 cells.

This was the last of the eight pull requests: everything in `plans/hodge-laplacian-study.md` can now run.

## D. Order

| Pull request | Needs | Then possible in the study |
|---|---|---|
| 1 DecLib++ symmetry check | | the `Split` star |
| 2 DecLib++ wall term | | |
| 3 star option | 1 | A checked in C++; B with homogeneous data |
| 4 wall data, harmonic forms | 2, 3 | all of B except the common norm |
| 5 grids, mapped meshes | 4 for its nonzero data; the grids alone need nothing | C |
| 6 measures | 3 | B, C with final tables |
| 7 eigen runs | 6 for the colours | figures |
| 8 coefficients | 3, 5 | D, E |

1, 2 and the grids of 5 can start together. GEMINA-DEC's CI builds DecLib++ `main`, so 1 and 2 must be merged
before the pull requests that need them. The report and slides in `reports/hodge-laplacian/` gain section B's result with pull request 4.

## E. Risks

- **The iterative solver of the mixed form** is untested for these stars. The fallback, LU, is enough for the 2D
  studies but limits 3D to about 12 cells per axis for the collocation stars.
- **Natural data on curved walls and 3D edges** are untested. Pull request 2 meets them first, in DecLib++, where they are easy to isolate.
- **CI time.** New kernels for every star and grid could make the first test runs long. Tests use one small grid per star
  family; convergence studies stay in the study workflow.
- **DecLib++ is changing** the code of the high-order stars ([225](https://github.com/celdredsandia/DecLib/pull/225),
  [226](https://github.com/celdredsandia/DecLib/pull/226)). Pull request 2 starts from `main` after them if they are merged by then.

## F. Choices for Chris

The work goes on with the first option of each unless told otherwise.

1. **Use the new wall term for the diagonal star too** (recommended). Its largest error with natural data falls tenfold at 32 cells,
   but the numbers of existing `hodge-*` studies with natural walls change and their references are updated once. The
   alternative keeps the old term when `hodge_star` is absent.
2. **`mixed` required for $k \ge 1$ with the other stars** (recommended), as in the study plan, or also a primal form with
   inner solves.
3. **One pull request at a time on Chris's go** (recommended), or all eight in sequence without stopping.
