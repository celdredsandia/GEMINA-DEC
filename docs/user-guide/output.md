# Output and provenance

Each run writes into `output.directory` (or `--output-dir`):

`statistics.csv`
: Written by rank 0 every `stats_every` steps and at the last step, with 17
  significant digits. Columns: `step`, `time`, `dt`, the model's statistics,
  the integrator's statistics (such as `shadow_energy` and
  `shadow_energy_change` of the staggered methods), and `error_<var>` when an
  exact solution exists. A non-finite statistic
  stops the run.

`fields.h5`, `fields.xmf`
: Every variable at the first step, every `fields_every` steps and at the
  last step, through DecLib++'s `CheckpointFile` (when DecLib++ was built with
  HDF5). The XDMF file opens in ParaView.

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
  `model.poisson_brackets[0].transport.velocity_order: 2`.

`tools/check_stats.py statistics.csv --conserved mass_q --rtol 1e-13 --max error_q=0.1`
checks a statistics file from the shell or from CTest.
