# AGENTS.md

Guidance for coding agents working on GEMINA-DEC. Read `README.md` for what
the code does and `docs/developer/architecture.md` for how it fits together.
Conventions follow DecLib++'s `AGENTS.md` unless this file says otherwise.

## Project at a glance

- C++20 library plus one driver (`gemina-run`), built on DecLib++
  (`find_package(DecLib)` brings PETSc, Kokkos and MPI), with yaml-cpp for
  configuration and a Python workflow layer that only writes YAML and runs
  the driver.
- Operators come from DecLib++. If a model needs an operator DecLib++ lacks,
  record it in `TODO.md` rather than writing DEC kernels here.
- `TODO.md` lists the remaining work. Update it in the same pull request when
  you finish, start or discover an item: a row in its category's table (kind, urgency) and the
  evidence in the details, as the end of the file describes.

## Build and test

```bash
export PKG_CONFIG_PATH=$PETSC_PREFIX/lib/pkgconfig
export Kokkos_DIR=$PETSC_PREFIX/lib/cmake/Kokkos
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=mpicxx -DCMAKE_PREFIX_PATH=$DECLIB_PREFIX \
      -DGEMINA_MPIEXEC_PREFLAGS="--oversubscribe --bind-to none"
cmake --build build -j
ctest --test-dir build -j 4 --output-on-failure # GoogleTest suites on 1, 2, 4 ranks, driver checks, pytest
sphinx-build -W --keep-going docs docs/_build/html
```

- In a fresh Ubuntu 24.04 container: run DecLib++'s `tools/cloud-setup.sh`
  (prebuilt PETSc in `/opt/petsc`), install `libyaml-cpp-dev`, then build and
  install DecLib++ with `-DDECLIB_BUILD_TESTS=OFF -DDECLIB_BUILD_EXAMPLES=OFF
  -DDECLIB_ENABLE_HDF5=ON -DCMAKE_INSTALL_PREFIX=/opt/declib`.
- Set `OMP_NUM_THREADS=1` when running several ranks. As root, OpenMPI needs
  `OMPI_ALLOW_RUN_AS_ROOT=1 OMPI_ALLOW_RUN_AS_ROOT_CONFIRM=1`.
- One C++ test: `./build/tests/gemina-tests --gtest_filter='Gate*'`.
  Python: `python -m pytest workflows/tests`.
- CI (`.github/workflows/ci.yml`) builds DecLib++ `main` (`DECLIB_REF` there), at the commit of the
  moment, and runs every night as well, so a DecLib++ change can turn CI red without a GEMINA-DEC
  commit: compare the DecLib++ commits of the last green and the first red run (job summary). To
  build a DecLib++ branch that is not merged, start CI by hand with the input `declib_ref`.

## Conventions

- **Configuration errors name the key.** Every component checks its block
  with `Config::expect_keys` and throws `ConfigError(path, message)` with the
  dotted path. A bad config must fail at construction (and so under
  `gemina-run --validate`), never mid-run.
- **Registration is explicit**, in `src/system/components.cpp`, with a
  one-line description for `--list-components`. No static initializers.
- **Models see `Form`s, integrators see vectors.** The state is a
  `declib::MultiForm`; integrators use only whole-state vector operations so
  they work for every model.
- **Documentation is part of the change.** Public headers get Doxygen
  comments; a new component gets a section in the user guide (keys, defaults,
  accuracy with measured rates where known) and an example in `configs/`.
- Describe what the code does now. Do not refer to development phases in the
  README, docs or code comments; remaining work belongs in `TODO.md`.
- Plans and design memos go in `plans/` (Markdown, listed in
  `plans/README.md`), never in `docs/`. The docs build and CI ignore that
  folder, so plans may refer to phases and PRs.
- Style: 4-space indent, braces on the next line for functions, `snake_case`
  functions, `PascalCase` types; Python follows PEP 8 with 120 columns.

## Tests

- Every change comes with tests. Prefer exact discrete properties (mass
  conserved to round-off, order conditions) over comparing numbers.
- C++ tests run on 1, 2 and 4 ranks: use grids with at least 4 cells per
  axis per rank.
- Never weaken, skip or delete a test to make CI pass.

## Git

- Work on a new branch per pull request (for example `claude/maxwell-yee`),
  created from the current `main`; never reuse a branch name.
- Long runs (convergence studies, full sweeps) go to GitHub CI from a pushed
  branch, not to an interactive session. A push starts CI only through the
  branch's pull request. Without one, start it by hand:
  `gh api -X POST repos/celdredsandia/GEMINA-DEC/actions/workflows/ci.yml/dispatches -f ref=<branch> -f 'inputs[report_level]=none'`
  (`none`: only the tests).
