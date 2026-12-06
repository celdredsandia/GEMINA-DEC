"""Python workflow tooling for GEMINA-DEC.

The tools write YAML and launch ``gemina-run``; they never import PETSc.

* :mod:`gemina_workflows.generate_cfgs` expands a sweep spec into configs and a manifest.
* :mod:`gemina_workflows.run_batch` runs a manifest (or a list of configs).
* :mod:`gemina_workflows.collect` gathers final statistics into one CSV table.
* :mod:`gemina_workflows.riemann` evaluates exact 1D Riemann solutions for comparison with runs.
"""

__version__ = "0.1.0"
