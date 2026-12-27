# Output and provenance

Each run writes into `output.directory` (or `--output-dir`):

`statistics.h5`
: Written by rank 0 every `stats_every` steps and at the last step. The group
  `/statistics` holds one double-precision dataset per column, with one entry
  per recorded step, and the attribute `columns` lists the columns in order:
  `step`, `time`, `dt`, the model's statistics, the integrator's statistics
  (such as `shadow_energy` and `shadow_energy_change` of the staggered
  methods), and the errors when an exact solution exists: `error_<var>`
  (the relative coefficient 2-norm) and
  `error_l1_<var>`, `error_l2_<var>` and `error_linf_<var>`, the continuous
  $L^1$, $L^2$ and maximum norms of the components approximated with the
  cell measures of the diagonal Hodge star ($\sum |e_\sigma|\,|\sigma^*|$,
  $(\sum e_\sigma^2\, |\sigma^*|/|\sigma|)^{1/2}$, $\max |e_\sigma|/|\sigma|$),
  with `error_l1_<var>_<c>` and so on per fiber component $c$ of a bundle of
  rank above 1. On a mapped mesh these are the lengths, areas and volumes of
  the mapped cells and no Hodge star enters; where the grid lines are not
  orthogonal, the $L^1$ and $L^2$ norms of forms of degree $0 < k < n$ are
  equivalent to the continuous ones, not equal to them in the limit. With
  `output.wall_layer`, `error_l1_interior_<var>` and so on leave out the cells
  near the walls, so they show the error of the scheme without that of its
  closure at the boundary. `maxwell` adds the errors of $E$ and $B$ in one norm for
  every Hodge star (`error_fields` and others, see [Models](models.md#maxwells-equations)). Where the exact solution is known at some times only (a flow
  that returns every point after a period) the errors are NaN at the other
  rows. Any other non-finite statistic stops the run. The file is flushed after every row and is not
  locked, so it can be read while the run goes on, and a run that fails or is
  killed leaves the rows it wrote (a row cut short by a kill leaves some
  columns one entry longer; readers keep the rows every column has). Read it
  with `gemina_workflows.statistics.read_statistics(run_dir)`, or with h5py:

  ```python
  import h5py
  with h5py.File("runs/quickstart/statistics.h5", "r") as f:
      mass = f["statistics/mass_q"][()]
  ```

  Steady and eigen runs write one row with their own columns, and eigen runs
  also the group `/spectrum`, one entry per eigenpair; see
  [Run kinds](run-kinds.md).

`fields.h5`, `fields.xmf`
: Every variable at the first step, every `fields_every` steps and at the
  last step, through DecLib++'s `CheckpointFile`. A steady run writes its
  solution, and an eigen run its modes (`<var>_mode_<i>`). A `hodge-laplacian` run
  with `model.coefficients` also writes each coefficient once, as `coefficient_<name>`:
  its values at the primal cell centres as a dual-hosted 0-form (one component per
  axis for a diagonal tensor), not inverted, which `{checkpoint: fields.h5, dataset:
  coefficient_<name>}` reads back. The XDMF file opens in
  ParaView. In 2D shallow water runs the `curl-form` and `lie-poisson` brackets add the
  fields `potential_vorticity` and `relative_vorticity`. GEMINA-DEC needs DecLib++ built with HDF5; its configure step
  checks that.

`exact.h5`, `exact.xmf`
: With `output.exact_fields: true`, the exact solution at the same steps as
  `fields.h5`, in the same layout. The run stops at startup if the initial
  condition has no exact solution.

`run.yaml`
: The resolved configuration, including `--set` overrides.

`run-metadata.yaml`
: GEMINA-DEC version and git hash, DecLib++ version and git hash, host, MPI
  ranks, start and end times, wall time, steps, final time and status
  (`completed` or `failed: <reason>`). It is written on failure too. Under
  `defaults` it lists every option the configuration left out, by dotted path
  (list entries as `[i]`), with the value the run used, for example
  `model.poisson_brackets[0].transport.velocity_order: 2`. A run with `scales` lists its
  scales, the time scale and the Froude, Euler, Mach and Rossby numbers or `beta` (those of the model) under `scales`, and
  `output_units`.

All files are in the units of the configuration, also when the run has
`scales` (see {ref}`scaled-variables`). With `output.units: scaled` the fields, their mesh, the
statistics and the times are those of the scaled variables; the sizes to
multiply them by are in `run-metadata.yaml`.

`tools/check_stats.py runs/quickstart --conserved mass_q --rtol 1e-13 --max error_q=0.1`
checks the statistics of a run (its directory or its `statistics.h5`) from the
shell or from CTest.
