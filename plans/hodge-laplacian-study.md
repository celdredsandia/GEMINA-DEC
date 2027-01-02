# Plan: a detailed study of the Hodge Laplacian model

2026-12-24. A plan, not documentation. Status on 2026-12-31: **finished**, all ten steps are done; the results are in `reports/hodge-laplacian/`, the recommendations in
`docs/user-guide/hodge-stars.md`. Steps 1 to 5 were done by 2026-12-27
([hodge-laplacian-prerequisites.md](hodge-laplacian-prerequisites.md)), studies B and C (steps 6 and 7) too, on 2026-12-29 studies D and E (step 8), on 2026-12-30 studies F and G (step 9), see below them.
The probe of section 2 has become the first edition of a report. Read against GEMINA-DEC `da75903` and DecLib++ `ee7c734`.

**What Chris asked for.** A detailed study of the `hodge-laplacian` model that
compares low- and high-order Hodge stars for arbitrary $k$-forms, on
rectilinear and mapped grids, with and without boundaries, with constant and
variable coefficients, for the source problem and the eigenvalue problem.

## Result

1. **The study is feasible now for every star DecLib++ has.** GEMINA-DEC's
   model uses the diagonal star only, and only on boxes. DecLib++ already has
   five families of stars at orders 2, 4 and 6, on mapped grids and with
   coefficients. What is missing is mostly in GEMINA-DEC: a star option in the model,
   smooth mapped grids, and references on them (section 5).
2. **One formulation compares all stars fairly.** On primal-hosted forms the
   mixed system needs only the sparse symmetric mass matrices
   $M_{k-1}, M_k, M_{k+1}$ of a star, and never the inverse of one. Changing
   the star changes three matrices and nothing else.
3. **A probe of that formulation worked for every supported combination tried**
   (section 2). In 2D, for 0-, 1- and 2-forms, the
   lowest eigenvalues converge at order 2 for the low-order stars, about 4 and 6
   for the collocation stars, and about **6 and 10** for the mimetic Galerkin
   difference (MGD) stars "of order 4 and 6".
4. **The eigenproblem needs only some degrees.** The nonzero spectrum of
   $k$-forms is the union of two families shared with degrees $k-1$ and $k+1$,
   exactly, also after discretization. In 2D, 1-forms contain everything; in
   3D, 1- and 2-forms do. The other degrees are run once, as a check.

The work is ten steps (section 6): five that extend the model, four that run
studies, one that writes up. Choices for Chris are in section 8.

## 1. The problem and the formulation

With positive weights $w_{k-1}, w_k, w_{k+1}$ (all 1 for constant
coefficients) and $\sigma = \delta_w u$, the discrete problem on
primal-hosted $k$-forms is

$$
\begin{pmatrix} -M_{k-1} & D^T M_k \\ M_k D & D^T M_{k+1} D \end{pmatrix}
\begin{pmatrix} \sigma \\ u \end{pmatrix}
= \begin{pmatrix} 0 \\ M_k f \end{pmatrix}
\quad\text{or}\quad
= \lambda \begin{pmatrix} 0 & 0 \\ 0 & M_k \end{pmatrix}
\begin{pmatrix} \sigma \\ u \end{pmatrix} ,
$$

with $D$ the exact incidence matrix and $M_j$ the mass matrix of the star on
$j$-forms with weight $w_j$. For $k = 0$ the first row is absent. The model
has this form already (`formulation: mixed`), with diagonal $M_j$.

Why this form and not the primal one: eliminating $\sigma$ needs
$M_{k-1}^{-1}$, which is dense for every star but the diagonal one (and the
stars that are diagonal on 0-forms). DecLib++'s `EigenSolver` takes the mixed
pencil as it is.

**Mass and cross-paired stars are one method here.** The cross-paired variants
(MGD, collocation) return integrals over dual cells, the mass variants return
weighted values. On primal-hosted problems both give the same system above, by
the identity in DecLib++'s `docs/theory/hodge-star-constructions.md` ("Using
the stars"). So the primal study runs the mass form once, and the variants
differ only in the dual-hosted study (section 4, study G).

**The spectrum splits.** With $H = $ harmonic forms, the nonzero eigenvalues of
$k$-forms are

- the *coexact* family $C_k$: $D^T M_{k+1} D\, v = \lambda M_k v$;
- the *exact* family, which is $C_{k-1}$ carried over by $D$.

$C_k$ sees only the pair $(M_k, M_{k+1})$. A star's quality for eigenvalues is
therefore a property of $n$ pairs, not of $n+1$ degrees. The probe shows the
shared eigenvalues equal to all printed digits, on the annulus and with variable weights.
This is also a strong correctness test of any new star, grid or coefficient.

## 2. What was measured for this plan

A stand-alone probe (DecLib++ only; its successor is
`reports/hodge-laplacian/code/`) builds the pencil above for each star. It uses homogeneous
conditions and compares the first eight eigenvalues, zeros and copies included,
with the exact spectrum. Largest relative error on the finer grid, and rate, for **2D 1-forms with
essential walls**:

| Star | Uniform, 40² | Stretched, 40² | Non-orthogonal, 24² |
|---|---|---|---|
| diagonal | 2.1e-3, 2.0 | 3.3e-3, 2.0 | refused |
| metric-averaged | same as diagonal | same as diagonal | 7.1e-3, 2.0 |
| discrete geometric | 3.0e-3, 2.0 | 4.4e-3, 2.0 | 9.1e-3, 2.0 |
| Galerkin order 2 (Whitney) | 2.1e-3, 2.0 | 3.6e-3, 2.0 | 6.4e-3, 2.0 |
| high-order `Pam` 4 / 6 | 1.0e-3, 2.0 / same | refused | refused |
| high-order `Full` 4 / 6 | 1.1e-4, 3.0 / 8.8e-5, 3.0 | refused | refused |
| `Sbp` 4 / 6 | 1.4e-5, 4.6 / 2.1e-7, 6.6 | equals collocation | refused |
| collocation 4 / 6 | 1.4e-5, 4.6 / 2.1e-7, 6.6 | 1.6e-4, 4.4 / 2.5e-5, 6.8 | 3.5e-4, 4.5 / 1.1e-4, 5.8 |
| MGD 4 / 6 | 4.2e-8, 6.0 / 1.2e-12, 10.6 | 1.4e-6, 6.4 / 3.9e-9, 9.9 | 5.5e-6, 6.1 / 5.1e-8, 9.0 |

Rates are between 20 and 40 cells on the first two grids and between 16 and 24
on the third, so those are pre-asymptotic. MGD 6 on the uniform
grid is at the eigensolver's tolerance ($10^{-11}$). The stretched map is
$x = \xi + 0.1 \sin 2\pi\xi$ per axis; the non-orthogonal one is
$x = \xi + 0.06 \sin(2\pi\xi)\sin(2\pi\eta)\,(1,1)$, which keeps the unit
square and so its exact spectrum.

What the probe adds to the design of the study:

- **MGD eigenvalues converge at $2p$** ($p = 3, 5$ the degree of the basis).
  That is the finite element exterior calculus result $O(h^{2r})$, double the
  rate of the source problem ([Arnold, Falk and Winther 2010][afw]). The
  collocation stars are quadratures and stay near orders 4 and 6. A star's
  nominal order therefore does not rank eigenvalue accuracy.
- **`Full` drops from 4 and 6 (periodic) to 3 at walls**; at walls its order-6
  version gains nothing over order 4.
- **`Pam` is second order** used this way, periodic grids included: with every
  sparse direction primal, the degrees where it is only second order enter.
- **The uniform-dual layout slows the diagonal star**: rate 1.3 with essential
  walls between 20 and 40 cells in 2D, rising to 1.7 at 64, against 2.0 for
  Whitney on the same grid.
- **The quarter annulus agrees with the Bessel roots**: the lowest nonzero 1-form
  eigenvalue is 1.79721411; with natural walls at 24² the diagonal star
  gives 1.794864, collocation 4 gives 1.797223, MGD 4 gives 1.7972141.
- **Smooth variable weights and constant weights work** for diagonal, Whitney,
  collocation and MGD stars, on the grids tried. `Pam`, `Full` and `Sbp` refuse
  any coefficient; collocation `Mass` is `Sbp` with coefficients, so nothing
  is lost.
- **3D works for 1-forms but the direct factorization is the limit.** Two
  solves of a level pair take about 1 s for the low-order stars at 6³ and 8³,
  6 to 11 s for MGD 4 there, and 10 to 36 s for collocation 4 at 10³ and 12³.
- **One false alarm to fix in DecLib++.** `EigenSolver` refuses the
  collocation star of order 6 with the `Split` metric stencil on some grids
  as "not symmetric", although its $M_1$ is symmetric to 3e-16. The check uses
  PETSc's `MatIsSymmetric`, which rejects round-off entries (up to 4e-16) that
  have no stored partner (confirmed 2026-12-24). `check_symmetry = false` avoids it.

**Since then (2026-12-24)** the probe has grown into the first edition of the
study's report and slides, in `reports/hodge-laplacian/`, with its program and
data. It adds more levels, the source problem with homogeneous data and the
checkerboard of study E3. Its main new result: **walls lower the order of the
source solution even with homogeneous data**. On the wavy grid with essential
walls $du$ falls from 3.9 to 2.7 for collocation 4 and from 5.8 to 3.8 for collocation 6. MGD 4 and 6
stay at 3.6 and 5.5.

Still not run in the report: nonzero boundary data, layered or tensor coefficients,
dual-hosted forms, several ranks.

## 3. Questions the study answers

| | Question | Study |
|---|---|---|
| Q1 | What order does each star reach for $u$, $du$, $\delta u$ and $\lambda$, per degree, without walls? | A, B |
| Q2 | How much do walls cost, per kind of condition, and is it the data or the operator? | B |
| Q3 | Do the orders survive stretching, curvature, non-orthogonality and rough grids? When does a star fail? | C |
| Q4 | Are harmonic forms found with the right dimension and accuracy on a domain with a hole? | C |
| Q5 | Do smooth coefficients keep the orders? What do jumps, singularities and anisotropy leave of them? | D, E |
| Q6 | Which star is cheapest for a given error (time, memory, iterations)? | F |
| Q7 | Do dual-hosted problems reach the same orders? | G |
| Q8 | What does the whole spectrum look like: spurious modes, highest eigenvalue, dispersion? | A, B |

Two hypotheses worth trying to refute:

- **H1.** With homogeneous data, walls do not lower the eigenvalue rates of
  MGD and collocation, whereas with nonzero wall data the 1-form source
  problem of the collocation and `Sbp` stars falls to order 2 and 3 in the
  largest error. DecLib++ measures the second half (its `TODO.md`, "the `Sbp`
  1-form Hodge Laplacian with wall data"). Study B runs both data sets on the
  same grids, which separates the operator from its data. The first report
  supports the eigenvalue half and shows that part of the source loss is there
  with homogeneous data too, so it is not only the data.
- **H2.** At a fixed error in the lowest eigenvalues, MGD 4 beats collocation 6
  even counting its denser matrices. The probe supports the accuracy half.

## 4. The studies

### What is compared

**Stars.** The *core set*:

| Name | DecLib++ options | Grids | Coefficients |
|---|---|---|---|
| `diagonal` | `Diagonal` | orthogonal | scalar, diagonal tensor |
| `metric-averaged` | `MetricAveraged` | all; equals `diagonal` on orthogonal grids, so run on the others only | all |
| `discrete-geometric` | `DiscreteGeometric` | all | all |
| `whitney` | `Galerkin`, order 2 | all | all |
| `collocation-4`, `-6` | `Collocation` `Mass`, `Averaged` | all smooth | all |
| `mgd-4`, `-6` | `Galerkin`, order 4, 6, `Mass` | all | all |

`Full` and `Pam` 4 and 6 join on uniform grids without coefficients. `Full` also runs on
the shifted layouts, where its closures are a higher order. `Sbp` is checked equal to
`collocation` once and not run again. The `Split` metric stencil joins in the
skewness sweep, where positivity matters.

**Grids.**

| Name | Map | Why | Exact spectrum |
|---|---|---|---|
| `uniform` | none | baseline | box |
| `uniform-dual` | `AxisLayout::UniformDual` | the other wall layout | box |
| `stretched` | $\xi + a \sin 2\pi\xi$ per axis | orthogonal, varying metric | box |
| `wavy` | $\xi + a \prod_b \sin 2\pi\xi_b\,(1,..,1)$ | non-orthogonal, also at walls | box |
| `annulus`, quarter and full | polar | curved walls; the full one has a hole | Bessel roots |
| `sheared` | constant shear, periodic | constant non-orthogonal metric | Fourier modes of the lattice |
| `rough` | random vertex shifts of a fixed fraction of $h$, degree 1 | no smooth map as $h \to 0$ | box |

Maps that keep the box are the backbone: the exact solutions, the spectrum
and the constant harmonic forms stay those of the box, so any difference is
the star's.

**Boundaries.** Periodic; all essential; all natural; mixed (the set of
`hodge-source-2d`). On the full annulus: periodic angle, essential or natural
radius. Data: homogeneous and nonzero.

**Degrees.** Every $k$ for source problems. For eigenproblems $k = 1$ in 1D
and 2D, $k = 1, 2$ in 3D, plus one level of every degree as the check of
section 1. Straight and twisted forms on the primal complex give the same
matrices, so only straight ones run; the existing `hodge-*-2d` studies keep
the twisted ones.

### What is measured

- **Errors in one norm for every star.** Each star's own norm $M_k$ differs,
  so a table of own-norm errors would compare rulers as well as stars. The
  cochain errors $e = u_h - R u$, $De$ and $\sigma_h - R \delta_w u$ are
  measured with one fixed reference mass matrix, that of MGD 6 with unit
  weights, for all of them, and as the largest cell average. The own-norm
  errors stay for continuity.
- **Wall layer.** The same errors split into the cells within a fixed distance
  of a wall and the rest.
- **Eigenvalues.** Relative error per eigenvalue, with a label exact, coexact
  or harmonic from $\|\sigma\|$ and $\|Du\|$; number of zero eigenvalues
  against the Betti number; gap between the zeros and the first nonzero one.
- **Eigenspaces**, not eigenvectors: the angle between the discrete
  eigenspace and the projected exact one, since copies mix freely.
- **Whole spectrum** at one small grid: every eigenvalue against the exact
  list, and $\lambda_{\max} h^2$ (the explicit step limit of the heat flow).
- **Cost.** Unknowns, nonzeros per row, setup and solve time, iterations of
  each block, memory.

### The list

**A. Periodic uniform grids, by formula.** There every star is a tensor
product of circulant matrices, so the discrete eigenvalues are closed
formulas. A short Python script gives dispersion curves, the whole spectrum,
$\lambda_{\max}h^2$ and the leading error constants of every star and every
pair $C_k$, in 1D to 3D, with no solver error. It is the reference that the
C++ runs are first checked against.

**B. Constant coefficients, rectilinear grids.**

| Study | Dim | Stars | Grids | Boundaries | Cells per axis |
|---|---|---|---|---|---|
| B1 source | 1, 2 | core, `Full`, `Pam` | uniform, uniform-dual, stretched | 4 sets, both kinds of data | 16 to 128 |
| B2 eigen | 1, 2 | same | same | 4 sets | 16 to 96 |
| B3 whole spectrum | 1, 2 | same | uniform, stretched | periodic, essential, natural | 24 |
| B4 source, eigen | 3 | core | uniform, stretched | periodic, essential, natural | 8 to 24 (order 2), 10 to 16 |

**C. Constant coefficients, mapped grids.**

| Study | Dim | Stars | Grids | Boundaries | Cells per axis |
|---|---|---|---|---|---|
| C1 source | 2 | core | wavy, quarter annulus, sheared | those the grid allows, nonzero data | 16 to 128 |
| C2 eigen | 2 | core | same | same | 16 to 96 |
| C3 harmonic forms | 2 | core | full annulus | essential, natural | 16 to 96 |
| C4 skewness | 2 | non-diagonal core, `Split` | wavy, amplitude raised until each star is refused or the map folds | periodic, essential | 24, 48 |
| C5 rough grids | 2 | non-diagonal core | rough | periodic, essential | 16 to 128 |
| C6 source, eigen | 3 | core | wavy, cylindrical shell | periodic, essential, natural | 8 to 16 |

In C3 the exact harmonic 1-forms are $d\theta$ (natural) and $dr/r$
(essential); both the count and the error of the form are measured. In C5 no
high order is expected: the question is which stars stay at 2, which fall to 1
and which stop converging. The collocation stars need smooth coordinates of
degree 2 or more, so they are the control case there.

**D. Smooth coefficients.**

- **D1 constant weights**, eigen: the exact split $\lambda w_k/w_{k-1}$,
  $\lambda w_{k+1}/w_k$ (as `hodge-eigen-weights-2d`), core stars, uniform and
  wavy grids.
- **D2 smooth weights**, source: a different sine profile in each slot, as
  `hodge-coefficients-2d`, on uniform, stretched, wavy and quarter annulus grids.
- **D3 smooth weights**, eigen: no exact spectrum. The reference is MGD 6 on
  a grid at least 1.5 times finer than the finest run. It is accepted when
  collocation 6 on that grid agrees to a tenth of the smallest error reported.
- **D4 contrast**: one smooth profile with the ratio of largest to smallest
  value 10, 10³ and 10⁵: errors and solver iterations.
- **D5 tensors.** (a) *Equivalence*, in 2D: a constant-coefficient problem on the wavy
  grid is, in reference coordinates, a problem on the uniform grid with the
  tensor $\det J\, J^{-1}J^{-T}$ on 1-forms and $\det J$ and its reciprocal on
  the scalar slots. Both are solved; they share the box spectrum, so this tests
  full tensors against an exact answer. (b) *Anisotropy*: constant tensors with
  ratio 1 to 10³ at angles 0°, 15° and 45° to the grid. The diagonal star
  takes angle 0° only.

**E. Discontinuous coefficients.** Eigenproblems and source problems with
`source` given and no manufactured data. High order is not expected across an
interface unless it lies on grid planes.

- **E1 layers on grid planes**, 1D and 2D: the exact spectrum is the roots of a
  scalar matching condition per transverse wavenumber, to be added as a
  reference. DecLib++'s `layered` average is exact for this case with the
  diagonal star. Higher-order bases that reach across the interface have a kink
  in the solution to resolve: do they beat the diagonal star at all?
- **E2 the same layers off grid planes**: all averages of the diagonal star,
  and the quadrature of the others. Expected first order.
- **E3 checkerboard**: the square $[-1,1]^2$ with $\varepsilon$ in opposite
  quarters, essential 1-forms, [Dauge's benchmark][dauge]. For
  $\varepsilon_1 = 0.5$ the first eigenvalues are 3.317548763415,
  3.366324157260 and 6.186389562488; for $\varepsilon_1 = 0.1$,
  4.533851871670, 6.250332186603 and 7.037074196012. The corner singularity
  exponents are $\nu = 0.784$ and $0.390$, so the affected eigenvalues should
  converge at $2\nu \approx 1.57$ and $0.78$ for every star. The benchmark
  has Maxwell eigenvalues only, so the coexact label above is needed.

**F. Cost.** From the runs of B to D: error against time, memory and unknowns.
Then solver runs on the source problem:

- the Schur complement preconditioned by multigrid on
  $M_k D\,\mathrm{diag}(M_{k-1})^{-1} D^T M_k + D^T M_{k+1} D$: iterations
  against $h$, star, contrast and skewness;
- a low-order preconditioner for the high-order operator (the same matrix from
  the metric-averaged star);
- assembled against matrix-free MGD (`HodgeOptions::matrix_free`).

**G. Dual-hosted forms.** The current model reaches order 3/2 in $L^2$ and 1
in the largest error with essential data on dual-hosted forms. Three routes on
the same problems, degrees 0 to 2 in 2D: the direct one (today's, diagonal
star), the cross-paired one ($\tilde u = S u$, $b = P^T \tilde f$, with MGD and
collocation), and the metric on the dual side (`sparse_from`). The expected
result is that the cross-paired route brings the orders of the primal problem.
This decides which route the model should use by default.

### Size

The probe averaged of the order of one second per 2D eigensolve up to 40 cells per axis,
on one core. B1, B2, C1 and C2 have a few thousand solves together, most of
them small, so they fit in a few hours on a four-core CI machine; the
largest grids must be timed first. 3D is the exception and is sized by its
direct factorization: B4 and C6 use the listed grids and two or three levels.
If larger ones are needed, the eigensolver has to run with an iterative inner
solve, which is part of F.

## 5. What is missing in the code

| | Gap | Where |
|---|---|---|
| M1 | The model builds the diagonal star everywhere (`inner_product_weights` in `src/models/hodge_problem.cpp` keeps $M_j$ as a vector) | GEMINA-DEC |
| M2 | Natural data and projected harmonic forms are correct for the diagonal star only | GEMINA-DEC |
| M3 | `mesh.geometry` has `annulus` and `perturbed-line` only; no smooth box map, no axis layouts | GEMINA-DEC |
| M4 | Manufactured traces, harmonic forms and exact spectra assume a box | GEMINA-DEC |
| M5 | No common error norm, eigenvalue labels, eigenspace angles or cost statistics | GEMINA-DEC |
| M6 | Coefficients: no full tensors; no layered or checkerboard reference | GEMINA-DEC |
| D1 | `EigenSolver` symmetry false alarm (section 2) | DecLib++ |
| D2 | Boundary Hodge stars take no coefficient. Not needed here: with known data the weight goes into the data ($w_{k+1}\,du$ evaluated at the wall) | DecLib++, not blocking |
| D3 | `Pam`, `Full`, `Sbp` take no coefficient. Not needed: collocation covers `Sbp` | DecLib++, not blocking |

**The option.** A block in the model, the same names in every study:

```yaml
model:
  type: hodge-laplacian
  variables: {u: {degree: 1, orientation: straight}}
  formulation: mixed          # required for k >= 1 unless the star is diagonal
  hodge_star:                 # absent: diagonal, today's results unchanged
    scheme: collocation       # diagonal | metric-averaged | discrete-geometric | galerkin | high-order | collocation
    order: 4
    metric_stencil: averaged  # collocation: averaged | split | collocated
```

Keys that do not apply to the scheme are configuration errors, and so are the
combinations DecLib++ refuses, at `--validate`. The reader of the block goes
in a shared header, so that other models can take it later.

**Natural data (M2).** The load of a natural face is
$\int_F W_i \wedge \star_w du$. With $M_\partial$ the boundary star of the
same scheme it is $M_\partial R_\partial(\cdot)$ applied to the trace of the
exact field. DecLib++ has $M_\partial$ for all the core schemes, on mapped
grids too. A test on the uniform grid (2026-12-24) confirms it: natural data
then reach the orders of essential data for every star, while DecLib++'s present
terms leave an error of 20 to 56% at the walls for the high-order stars. $M_\partial$ must be taken one wall at a
time, which DecLib++ does not offer yet. Mapped grids and 3D are not tested.

**Harmonic forms (M2, M4).** The constant forms are not discretely harmonic
with a non-diagonal star. The model already corrects them for a variable
weight (`make_weighted_harmonic`); the same solve with $M_k$ in place of the
diagonal weight covers every star, and starts from $d\theta$ or $dr/r$ on the
annulus.

## 6. Steps

Steps 1 to 5 are planned in detail in
[hodge-laplacian-prerequisites.md](hodge-laplacian-prerequisites.md).

Each step is one pull request with tests and documentation.

| | Step | Done when |
|---|---|---|
| 1 | **`hodge_star` option** (M1): mass matrices as operators, mixed source and eigen, homogeneous data; D1 in DecLib++ | default results unchanged to round-off; the uniform-grid column of section 2 reproduced as tests, 1, 2 and 4 ranks |
| 2 | **Boundary data and harmonic forms** for every star (M2) | nonzero essential and natural data converge at least at the orders DecLib++ documents, $k = 0..n$, 1D and 2D; harmonic parts removed to round-off |
| 3 | **Grids and references** (M3, M4): `stretched`, `wavy`, `sheared`, `rough`, `mesh.layout`; traces on mapped walls; Bessel and lattice spectra | wavy and annulus columns reproduced; spectra of neighbouring degrees agree to solver tolerance |
| 4 | **Measures** (M5): common norm, wall layer, labels, angles, whole spectrum, cost | each has a test with a known answer |
| 5 | **Coefficients** (M6): full tensors, layered and checkerboard references | D5(a) reproduces the box spectrum on both sides |
| 6 | **Studies A and B** | tables and figures; C++ equal to the formulas of A on periodic grids |
| 7 | **Study C** | same; the limits of C4 stated per star |
| 8 | **Studies D and E** | same |
| 9 | **Studies F and G**, with the dual-hosted route they recommend | default route for dual-hosted forms chosen from data |
| 10 | **Write-up**: final edition of the LaTeX report and the Beamer slides, a documentation page with the recommendations, a decision table (grid, walls, coefficient → star), `TODO.md` updated | report and slides built from the committed data; page published with the docs |

**Step 6, what was done (2026-12-27).** Study B ran with the model, and the second edition of
`reports/hodge-laplacian/` has its results. The lowest eigenvalues equal those of the first edition's
program, and whole periodic spectra in 1D equal the formulas of A, both to about 3e-10; the formulas in 2D and 3D,
and their expansions, are still to be compared. Answer to Q2: walls cost the
order, not the data on them. Solutions that are odd or even across a wall, such as fitting sines and cosines, hide it,
so studies C and D should use solutions without that symmetry. B1 stops at 64 cells per axis in 2D. B4 has 8 and 12 cells only
(MGD 6: 8), because of the memory of the direct solver.

**Step 7, what was done (2026-12-27).** Study C ran with the model. C1 stops at 64 cells per axis, C2 has the wavy, sheared and quarter
annulus grids, C4 also has the source problem. The harmonic forms of C3 were measured with the separate program (`harmonic`),
since the model compares eigenvalues only there. C6 has the wavy cube with 8 and 12 cells, without MGD 6 and without the
cylindrical shell. No star fails at a sharp limit of skewness; the default collocation metric is refused
at amplitude 0.15 on coarse grids with walls. The exact spectra of annuli were right to 1e-9 only and are now computed with
four times as many steps.

**Step 8, what was done (2026-12-29).** Study D ran with the model, in 2D with up to 64 cells per axis. D3's reference is MGD 6 on
96² cells: the uniform and the wavy grid give the same ten digits, a stronger check than the planned agreement of collocation 6, which
is 1e-8 to 2e-7. D4 has the uniform grid with essential walls only, and no iteration counts, since the model solves 2D problems with a factorization;
they belong to F. At contrast 10⁵ the reference itself is not resolved. D5(a) holds to round-off for the collocation stars and up to quadrature for
the Galerkin ones. The runs showed two faults in the model's solver for the diagonal star (block options that were
never used, and a preconditioner that was wrong at essential walls), fixed in the same pull request. For F: `declib::schur_complement()` keeps the
essential values of the first component, which the solver eliminates, so it is not exact there.

Study E ran the same day, with a new `checkerboard` profile and the key `coefficients.sampling`. Answer to E1's question: no, the
higher-order Galerkin stars do not beat the diagonal star across an interface in general. MGD falls to first order there, collocation to second on
uniform grids. In E2 the model's default, one value per cell, moves the interface to a grid plane, so all stars
have the same error; with `sampling: points` the averages differ and `layered` is best. E3 has the expected orders
for the singular eigenvalues, except that MGD stays at 1 for ε = 0.5. Eigenvalues
carry most of E. The source problems are those of 0-forms with a constant source only, because the model has no other source
with coefficients that jump. Stars whose rows stop at an interface, as at a wall, would restore high order; they are not planned.

**Step 9, study F (2026-12-30).** Answer to Q6: MGD is the cheapest star for smooth problems, in time and in memory, below errors of about
1 % for the source problem and 0.1 % for eigenvalues. The low-order preconditioner works: iterations that do not grow with the grid, and runs 8 to
26 times faster on 128² cells. It fails with contrasts of 100, tensors at an angle and nearly folded grids, where
the factored matrix of the star itself always needs about 40 iterations. So it is an option of the model (`preconditioner_star`), not the default. Multigrid on the high-order matrix does not scale.
The errors, times and memory come from new runs, not from those of B to D, which had no times. Matrix-free MGD was
timed in the separate program only: the matrix pays off after 20 to 90 products. No runs on several processes.

**Step 9, study G (2026-12-30).** Answer to Q7: yes, dual-hosted forms reach the same orders with the high-order stars. The expected result
of section 4 was wrong in one point: not only the cross-paired route brings the orders. The metric on the dual side (`sparse_from`), with the values of
$u$, $du$, $\delta u$, $d\delta u$ and $f$ at the walls in the right-hand side, brings them too, is mostly more accurate, above all in $du$, and needs no conversion. So it is the
model's route for essential and periodic faces, with every star but `pam`, `full` and `sbp`; a natural face still leads to the solve for $\star u$ on the
primal complex. MGD is 1.1 to 20 times more accurate on the dual complex than on the primal one; second-order stars lose half an order. Not run: jumps and large tensors on dual-hosted forms, and 3D.

**Step 10, the write-up (2026-12-31).** The final edition of the report and the slides has a table of which star to use and answers to Q1 to Q8;
the documentation has the same table with the model's keys. The last part of study A is done too: the formulas agree with the model's periodic runs in 2D and
3D to 4e-10. The discrete geometric star is no tensor product, against what study A assumed, and has a formula of its own in 2D. Both hypotheses of section 3 hold: eigenvalues keep
their orders at walls, and what the source problem loses comes from the operator there, not from the data; and MGD 4 beats collocation 6 at a fixed error in the
eigenvalues. The verification report has the new study `hodge-stars-2d`. The runs are driven by `reports/hodge-laplacian/code/model_runs.py` instead of specs in
`workflows/studies/hodge/`. What the study left open was A10, A20 and A21 in `TODO.md`.
A20 is done (2027-01-01): `preconditioner: auxiliary-space`, report section 5.12.

Steps 1 to 3 are in order. Step 4 can run beside 3, and 5 beside 6. Study A
needs nothing and can start at once.

## 7. Where it runs and what it leaves

- **Specs** go in `workflows/studies/hodge/`, run with the existing sweep tools and a CI
  job started by hand. They stay out of the CI verification report, which
  already takes about two hours.
- **The verification report gets one new small study**: core stars, 2D
  1-forms, uniform and wavy grids, three levels, with minimum orders, so that a
  regression in a star shows.
- **Results** are committed as CSV with the commits and options that
  produced them, and the figures are made from the CSV by a script. Four
  figure types: error against $h$, one panel per grid; error against time;
  dispersion and whole spectrum; a heat map of measured order by star and grid.
- **A measured order is reported only** from the last two levels, when it agrees
  with the pair before to 0.3, and above ten times the solver tolerance.
  Otherwise the table says "not asymptotic" or "round-off". Eigensolver
  tolerance $10^{-12}$, linear solver $10^{-13}$ for MGD 6.
- **Report and slides** (asked for by Chris, 2026-12-24) are in
  `reports/hodge-laplacian/`: `report.tex` has the scheme and the results,
  `slides.tex` summarizes both. The first edition exists. Each of steps 6 to 9
  adds its results to both in the same pull request.
- **Refusals are results**: a combination that DecLib++ refuses appears in the
  tables with its reason.

## 8. Choices for Chris

The plan goes on with the first option of each unless told otherwise.

1. **Mixed form for all stars** (recommended), or also a primal form with
   inner solves for $M_{k-1}^{-1}$. The two give the same discrete solution, so a
   second form would measure solvers only.
2. **Dual-hosted forms as their own study, G** (recommended), or in every
   study. Every study would about double, for results that the identity of
   section 1 predicts.
3. **3D at small grids, two or three levels** (recommended), or a larger 3D
   part after an iterative eigensolver exists.
4. **`rough` grids included** (recommended), or smooth maps only.

Left out on purpose: unstructured meshes (no backend), L-shaped and cracked
domains (one structured block cannot hold them without a singular map), the
heat flow (its spatial operator is the one studied here), and bundle-valued
forms.

## 9. Literature used

- [Arnold, Falk and Winther (2010)][afw]: stability, and $O(h^{2r})$ for
  eigenvalues against the source rates, for finite element forms of degree $r$.
- [A framework for DEC approximations to Hodge–Laplacian problems (2025)][dec]:
  proves $O(h)$ in discrete energy norms for the diagonal star and all
  $k$-forms on well-centered simplicial meshes with natural conditions, and
  $O(h^2)$ under a symmetry condition. Rectangular grids, mapped grids
  and the other stars are not covered, so the study's second-order rows have no
  complete theory behind them.
- [Arnold, Falk and Gopalakrishnan (2012)][afg]: full Dirichlet conditions on
  the vector Laplacian lose up to 3/2 orders in $\sigma$. The essential and
  natural conditions of this model are the ones without that loss, so a loss
  seen at walls comes from the star or the data.
- [Dauge, benchmark computations for Maxwell equations][dauge]: study E3.

[afw]: https://www-users.cse.umn.edu/~arnold/papers/bulletin.pdf
[dec]: https://arxiv.org/abs/2505.08934
[afg]: https://arxiv.org/abs/1109.3668
[dauge]: https://perso.univ-rennes1.fr/monique.dauge/benchmax.html
