# Choosing a Hodge star

The `hodge_star` block of the [`hodge-laplacian` model](models.md) sets how the
inner products of forms are discretized. Everything else in the scheme is exact
or topological, so the star alone decides the order of the solution. This page
says which star to take. It sums up a study with every star of
DecLib++ and about 14 000 runs of the model, whose report, slides and data are in
[`reports/hodge-laplacian`](https://github.com/celdredsandia/GEMINA-DEC/tree/main/reports/hodge-laplacian).
How the stars and the scheme work is in {doc}`../theory/hodge-laplacian`.

## In short

- **Smooth problem:** `{scheme: galerkin, order: 4}`. It is the most accurate
  star at a given cost for errors below about 1 % (0.1 % for eigenvalues), with and without
  walls, on every smooth grid. Take `order: 6` for errors below about $10^{-5}$.
- **Coefficients that jump:** a second-order star, with the jumps on grid
  planes. The high-order Galerkin stars fall to first order there.
- **A quick answer of a few percent, or a time-dependent run:** the default, `diagonal`, on
  orthogonal grids. It is the only star that runs `timestepping`.

`galerkin` of order 4 and 6 is called MGD (mimetic Galerkin difference) in the
report, and of order 2 Whitney.

## Which star for which problem

| Grid | Coefficients | Walls | Star | Why |
|---|---|---|---|---|
| uniform, stretched, annulus | constant or smooth | any | `galerkin` 4 | 1-forms: 15 to 100 times more accurate than `diagonal` on $32^2$ to $64^2$ cells |
| not orthogonal, smooth (`wavy`, `sheared`) | constant or smooth | any | `galerkin` 4 | the same orders; `diagonal` is refused |
| uniform, sheared | constant | none | `galerkin` 4 or `collocation` 4, 6 | `collocation` has its full order and fewer matrix entries |
| `rough` (vertices moved at random) | constant | any | 1- and 2-forms: `discrete-geometric`; 0-forms: `galerkin` 2 | the other stars stop converging |
| any smooth grid | tensor at an angle to the grid, ratio above 10 | any | `galerkin` 6, or 4 | second-order stars: 1-forms are wrong by 70 to 190 % at ratio 1000 on $64^2$ cells |
| any smooth grid | smooth, contrast above 100 | any | `galerkin` 4 on a grid that resolves the weight | without resolution no star helps 1-forms; 0-forms are not affected |
| uniform, stretched | jumps on grid planes | any | `diagonal`, or on uniform grids `collocation` 4 | order 2, against 1 for `galerkin` 4 and 6 |
| not orthogonal | jumps on grid planes | any | `metric-averaged` | the same |
| uniform, stretched | jumps between grid planes | any | `diagonal` with `average: layered`, `sampling: points` | 1.6 % on $32^2$ cells and 0.4 % on $64^2$; one value per cell, the default, moves the interface: 6 % and 1 % |
| any | singular solution (corners of a checkerboard) | any | any | the singularity sets the order; use smaller cells there |

`pam` and `full` lose their order at walls and are not recommended there.

## What order to expect

Walls cost the solution an order or more, and eigenvalues little. The loss is in
the rows of the star next to the wall, not in the treatment of data. A test
with sines or cosines that fit the walls hides it: use a solution that is
neither odd nor even across them. In the $L^2$ norm, for general solutions with
walls on smooth grids:

| Star | $u$, 0-forms | $u$, 1-forms | eigenvalues | $u$, without walls |
|---|---|---|---|---|
| `diagonal`, `metric-averaged`, `discrete-geometric`, `galerkin` 2 | 2 | 2 | 2 | 2 |
| `collocation` 4 | 3.7 | 2.5 | 4 | 4 |
| `collocation` 6 | 4 to 5 | 3 to 4 | about 7 | 6 |
| `galerkin` 4 | 4 | 3 to 4 | 6 | 4; 6 with constant coefficients on uniform grids |
| `galerkin` 6 | 6 to 6.5 | 4.5 to 6 | 10 | 6; 10 with constant coefficients on uniform grids |

## Forms on the dual complex

Nothing has to be chosen: the star puts its metric on the complex that hosts the
form, and with a `natural` face the model solves for $\star u$ on the primal one.
With `essential` walls and a form on the dual complex, second-order stars have
order 1.5 instead of 2 for 1-forms. The high-order stars keep their orders, and
`galerkin` 4 and 6 are even more accurate there. So if `mesh.grid_mapping` is
free, host the form on the primal complex for a second-order star, and on
either for the others.

## Solvers

- 1D and 2D: the default factors a matrix built from the star itself. It needs
  at most 52 inner iterations in every case of the study.
- Smooth problem on more than about $64^2$ cells:
  `preconditioner_star: {scheme: metric-averaged}` is 8 to 26 times faster on
  $128^2$ cells. Leave it out with a contrast above about 10, with tensors at an
  angle, or on grids that are close to folding: it then needs thousands of iterations.
- 3D: a factorization is too large. The default for $k \ge 1$ is
  `preconditioner: auxiliary-space`, where PETSc has hypre. It needs 10 to 60 iterations on every grid
  tried ($8^3$ to $24^3$ cells), with a contrast up to $10^4$ and with a tensor
  of ratio 100 at 45 degrees. In 2D the same key helps on fine grids
  with a large contrast or a tensor at an angle, where `preconditioner_star`
  alone fails.

```yaml
model:
  type: hodge-laplacian
  formulation: mixed
  hodge_star: {scheme: galerkin, order: 4}
  preconditioner: auxiliary-space
  variables: {u: {degree: 1}}
steady: {rtol: 1.0e-12}   # with a large contrast
```

`auxiliary-space` stops where the residual has fallen by `steady.rtol`, while the
factorization usually overshoots. With a contrast of 1000, in one test, the error
of the solution still changed in the fourth digit at the default of $10^{-10}$,
and no longer at $10^{-12}$.

- 3D with constant or smooth coefficients: the low-order Schur complement with
  BoomerAMG is faster, on $24^3$ cells 3 instead of 31 seconds for
  `collocation` 4 and 35 instead of 51 for `galerkin` 4. It fails with a large
  contrast.

```yaml
model:
  hodge_star: {scheme: collocation, order: 4}
  preconditioner: schur-complement
  preconditioner_star: {scheme: metric-averaged}
petsc: {options: "-steady_fieldsplit_u_pc_type hypre"}
```

## How sure this is

Most runs were in 2D with up to $64^2$ cells (some $128^2$), on one process. The 3D runs have at
most $12^3$ cells ($24^3$ for the solvers), too few for the asymptotic orders. There
the high order helps eigenvalues much more than solutions: `galerkin` 4 was 350
times more accurate than `diagonal` for eigenvalues, and 2 to 11 times
for solutions with walls.
