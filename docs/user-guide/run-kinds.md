# Run kinds

A configuration has exactly one run block, and it decides what `gemina-run`
does with the model:

| Block | Run | Needs from the model |
|---|---|---|
| `timestepping` | the time run of [Time integration](time-integration.md): many steps of an integrator | a `System` (implicit methods: a linearization) |
| `steady` | the steady state $f(t_0, x) = 0$, one solve | its own steady problem, or a linearization |
| `eigen` | the eigenpairs of the linearization, one solve | a symmetric form, or a linearization; DecLib++ built with SLEPc |

The other sections (`mesh`, `model`, `initial-conditions`, `output`,
`petsc`) mean the same in every run kind. A steady or eigen run writes one
statistics row, so `output.stats_every` and `output.fields_every` do not
matter there.

## Steady runs

```yaml
steady: {rtol: 1e-10, atol: 1e-12, max_iterations: 50, time: 0, cost: false}
```

All keys are optional (the values above are the defaults). The run starts
from the initial condition and solves for the state at which the tendency
vanishes at time `time`:

- a model with its own steady problem solves it with one DecLib++
  `LinearSolver` (the `hodge-laplacian` model: the symmetric system
  $W L u = W f$, with the boundary data in the operator's constant part);
- any other model needs a linearization: the run solves the DecLib++
  `NonlinearProblem` $f(t_0, x) = 0$ by Newton's method with the
  linearization as Jacobian, and with the model's null space (for example
  the constants of a Neumann Laplacian).

Its PETSc options prefix is `steady_` (`-steady_ksp_type cg`,
`-steady_pc_type gamg`, `-steady_snes_monitor`). A run that does not
converge fails with the solver's reason.

The statistics row has `time`, the model's statistics, the errors against
the exact solution when there is one (as in a time run), and
`nonlinear_iterations`, `linear_iterations`, `residual` ($\|f(t_0, x)\|_2$
at the solution) and `converged` (1 or 0). `fields.h5` holds the solution.

With `cost: true` (for a model with its own steady problem) the row also has
`setup_seconds` (assembly and factorizations), `solve_seconds`, `nonzeros` (of
the assembled matrix over all ranks) and, for a block solver, the total
iterations of each block's inner solver, `block_0_iterations` and
`block_1_iterations`. The times differ from run to run.

## Eigen runs

```yaml
eigen: {count: 6, target: -1, tol: 1e-11, max_iterations: 1000,
        complete_eigenspaces: true, check_multiplicity: true, time: 0,
        write_modes: true, cost: false}
```

All keys are optional (the values above are the defaults). The run finds
the `count` eigenvalues nearest `target` of the linearization at the initial
state, through DecLib++'s `EigenSolver` (SLEPc, shift-and-invert about
`target`):

- a model with a symmetric form $-f_x = W^{-1} K$ ($K$ symmetric, $W$
  symmetric positive definite; the `hodge-laplacian` model) gives the
  generalized Hermitian problem $K v = \lambda W v$, with real eigenvalues
  and $W$-orthonormal modes;
- any other model needs a linearization and gives the non-Hermitian problem
  $-f_x v = \lambda v$, whose eigenvalues can come in complex pairs.

The default `target` lies below the spectrum of a positive operator, so the
run finds the lowest eigenvalues. A target inside the spectrum finds those on
both sides of it, nearest first; it should not be an eigenvalue itself, where
the shifted matrix is singular. With `complete_eigenspaces` the run also
returns every further copy of the last wanted eigenvalue, and with
`check_multiplicity` it checks that no copy is missing. Essential boundary
conditions are homogeneous in the eigenproblem: the solver works on the
values they leave free. Its PETSc options prefix is `eigen_` (the
shift-and-invert solve: `eigen_st_`). Without SLEPc an `eigen` block is a
configuration error.

`count: all` finds the whole spectrum of a model with a symmetric form, one
eigenvalue for each free value of the form (with a Krylov basis as large as the
space). Its work grows with the cube of the size: 1,200 eigenvalues of a 24 × 24
grid took 8 seconds, and more than 5,000 unknowns are refused. It writes no
modes unless `write_modes: true` asks for them.

`which: fastest-growing` finds the `count` modes of $x_t = f_x x$ that grow fastest instead, for a model without a symmetric form:

```yaml
eigen: {which: fastest-growing, count: 4, dense_size: 1500}
```

The statistics row then has `growth_rate`, the largest real part of an eigenvalue of $f_x$, and the spectrum holds the eigenvalues of $-f_x$ as before,
the fastest growing first. Up to `dense_size` unknowns LAPACK finds all eigenvalues ($16^2$ cells of `curl-form`: a few seconds). Larger problems
take an iteration that converges only if the wanted modes grow clearly faster than the others. The linearization has to be the derivative of the
tendency, so a model whose linearization is approximate is refused. The base state need not be steady: the rates are then those with
a constant force that holds it.

`write_matrix: true` also writes the assembled $f_x$ to `matrix.petsc` in PETSc's binary format, and with `count: 0` the run
does nothing else. For a flow that does not change along an axis a Fourier transform splits this matrix into small ones, which takes the
growth rates to larger grids (`reports/thermal-shallow-water/code/growth.py`).

The statistics row has `time`, the model's statistics, `eigenpairs` (the
number found), `converged`, `iterations`, `size` (of the eigenproblem),
`max_eigenvalue_error` (when the model knows the exact eigenvalues) and
`max_residual`, and with `cost: true` also `setup_seconds` (assembly),
`solve_seconds` and `nonzeros` (of the assembled $K$ and $W$). The group `/spectrum` of `statistics.h5` holds one entry
per eigenpair in the datasets `index`, `eigenvalue`, `imaginary`, `residual`
($\|K v - \lambda W v\| / (\max_j |\lambda_j|\, \|W v\|)$ on the free values:
relative to the spectrum's scale, so a zero eigenvalue has a residual too)
and, when the model knows them, `exact` and `error`
($|\lambda - \lambda_{exact}| / \max(1, |\lambda_{exact}|)$). The exact eigenvalues are
paired with the computed ones by counting outwards from `target`: the first above
it with the first above it, and so on, likewise below. So a target needs to be
further from the next eigenvalue than the error of that one. An eigenvalue without
a partner has NaN in both. A model can add
columns of its own (`kind`, `coexact_share` and `angle` of `hodge-laplacian` with
[`measures`](models.md)). `fields.h5`
holds the modes as `<var>_mode_<i>` (and `<var>_mode_<i>_imaginary` for a
complex pair).

```python
from gemina_workflows.statistics import read_statistics
spectrum = read_statistics("runs/eigen-2d", group="spectrum")
```

The solution figures `spectrum` and `modes` of the verification report draw them
({py:mod}`gemina_workflows.figures`).
