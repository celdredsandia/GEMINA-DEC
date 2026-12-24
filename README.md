# GEMINA-DEC

GEMINA-DEC solves fluid and electromagnetic models with methods that keep their physical structure, such as
conserved energy, mass and charge and an entropy that never decreases. Each model is built from Poisson and
metric brackets, discretized with discrete exterior calculus on
[DecLib++](https://github.com/celdredsandia/DecLib) (PETSc and Kokkos), described in a YAML file, and run in
parallel by one program, `gemina-run`.

**[Documentation](https://celdredsandia.github.io/GEMINA-DEC/)** ·
[Verification report](https://celdredsandia.github.io/GEMINA-DEC/verification/index.html) ·
[To-do list](TODO.md)

## Models

| Model | What it covers | Examples |
|---|---|---|
| Prescribed advection | Forms of any degree carried by a given velocity, in 1D to 3D | [`tracer-advection`](configs/tracer-advection) |
| Hodge Laplacian | Poisson, eigenvalue and heat problems for forms of any degree, in 1D to 3D | [`hodge-laplacian`](configs/hodge-laplacian) |
| Maxwell | Linear media in 3D, optionally with conduction, heating and relaxation | [`maxwell`](configs/maxwell) |
| Thermal shallow water | Dry or moist, in Lie–Poisson or curl form, with phase changes, viscosity and diffusion | [`shallow-water`](configs/shallow-water) |
| Compressible Euler | Lie–Poisson form with shocks, general equations of state, and walls, inflow and outflow | [`compressible-euler`](configs/compressible-euler) |

The [model guide](https://celdredsandia.github.io/GEMINA-DEC/user-guide/models.html) lists every option and what
each model conserves. The
[time integrators](https://celdredsandia.github.io/GEMINA-DEC/user-guide/time-integration.html) are explicit and
implicit Runge–Kutta, staggered, split and energy-conserving methods. Models can also be solved for
[steady states and eigenvalues](https://celdredsandia.github.io/GEMINA-DEC/user-guide/run-kinds.html).

## Quick start

With DecLib++ in `/opt/declib` and PETSc in `/opt/petsc`
([installation guide](https://celdredsandia.github.io/GEMINA-DEC/getting-started/installation.html)):

```bash
export PKG_CONFIG_PATH=/opt/petsc/lib/pkgconfig Kokkos_DIR=/opt/petsc/lib/cmake/Kokkos
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_PREFIX_PATH=/opt/declib
cmake --build build -j

mpiexec -n 4 build/gemina-run configs/tracer-advection/tracer-2d.yaml --output-dir runs/tracer-2d
```

The run writes its statistics and fields as HDF5 (ParaView opens `fields.xmf`), next to the full configuration
it used. From there:

- `build/gemina-run --list-components` lists the models, brackets, initial conditions and integrators.
- `--set mesh.cells=[64,64]` changes any value of the YAML file from the command line.
- `ctest --test-dir build -j 4 --output-on-failure` runs the tests.
- The Python package in `workflows/` runs
  [parameter sweeps](https://celdredsandia.github.io/GEMINA-DEC/user-guide/workflows.html) and makes the
  verification report.

## Where things are

| Path | Contents |
|---|---|
| `include/gemina/`, `src/`, `apps/` | the C++ library and the `gemina-run` driver |
| `configs/` | example configurations, one folder per model |
| `workflows/` | the Python package `gemina_workflows` |
| `tests/`, `tools/` | tests and helper scripts |
| `docs/` | source of the documentation |
| `plans/` | design documents and plans |
| `third_party/` | exact Riemann solver used for reference data |

To contribute, start with the
[architecture page](https://celdredsandia.github.io/GEMINA-DEC/developer/architecture.html) and
[AGENTS.md](AGENTS.md).

## License

BSD 3-Clause, see [LICENSE](LICENSE). `third_party/ExactRiemannProblemSolver`, a fork of Roy Arazi's solver, keeps
its own MIT license.
