# GEMINA-DEC

Structure-preserving models of fluids and plasmas built from metriplectic
brackets and discretized with discrete exterior calculus on
[DecLib++](https://github.com/celdredsandia/DecLib) (PETSc `DMStag` + Kokkos).
Models are assembled from YAML and run with one driver, `gemina-run`.

## Status

- YAML configuration with dotted-path errors, strict keys and `--set` overrides
- Registries for models, initial conditions and integrators (`gemina-run --list-components`)
- `MultiForm` state built from typed state variables
- Explicit Runge–Kutta integrators: SSPRK(2,2), SSPRK(3,3), SSPRK(4,3), SSPRK(10,4), RK4 and the
  Kinnmark–Gray low-storage family with maximal imaginary-axis stability
- `prescribed-advection`: tracers carried by a uniform or solid-body velocity through DecLib++'s
  Lie derivative (centered, upwind, WENO3, WENO5); densities conserve mass to round-off
- Output: statistics CSV, HDF5/XDMF fields, resolved config and run provenance
- Python workflows: sweep generation with validation, local batch runs, result collection

Remaining work is in [TODO.md](TODO.md).

## Quick start

```bash
# DecLib++ installed in /opt/declib, PETSc in /opt/petsc
export PKG_CONFIG_PATH=/opt/petsc/lib/pkgconfig Kokkos_DIR=/opt/petsc/lib/cmake/Kokkos
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_PREFIX_PATH=/opt/declib
cmake --build build -j
ctest --test-dir build --output-on-failure

mpiexec -n 4 build/gemina-run configs/tracer-advection/tracer-2d.yaml --output-dir runs/tracer-2d
```

See `docs/` (Sphinx, `sphinx-build -W docs docs/_build/html`) for installation, configuration,
the integrators, output files and the workflow tools.

## Layout

| Path | Contents |
|---|---|
| `include/gemina/`, `src/` | the library: `core`, `discrete`, `variables`, `ic`, `system`, `models`, `time`, `io` |
| `apps/gemina_run.cpp` | the driver |
| `configs/` | example configs |
| `tests/` | GoogleTest suite and CTest driver checks, on 1, 2 and 4 ranks |
| `workflows/` | Python package `gemina_workflows` and its pytest suite |
| `tools/` | `check_stats.py`, `kinnmark_gray.py`, `riemann/` (exact 1D Riemann reference data generator) |
| `third_party/` | `ExactRiemannProblemSolver`, a fork of Roy Arazi's exact Riemann solver (MIT) |
| `docs/` | Sphinx + MyST documentation |
