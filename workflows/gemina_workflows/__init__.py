"""Python workflow tooling for GEMINA-DEC.

The tools write YAML and launch ``gemina-run``; they never import PETSc.

* :mod:`gemina_workflows.generate_cfgs` expands a sweep spec into configs and a manifest.
* :mod:`gemina_workflows.run_batch` runs a manifest (or a list of configs).
* :mod:`gemina_workflows.statistics` reads a run's ``statistics.h5``.
* :mod:`gemina_workflows.collect` gathers the final statistics of a sweep into ``summary.h5`` (and CSV).
* :mod:`gemina_workflows.riemann` evaluates exact 1D Riemann solutions for comparison with runs.
* :mod:`gemina_workflows.euler` reads compressible Euler runs, writes Riemann and Lax-Liu configs and measures errors.
* :mod:`gemina_workflows.report` runs the verification studies and writes the report pages.
* :mod:`gemina_workflows.figures` draws the solution figures of the report.
"""

__version__ = "0.1.0"
