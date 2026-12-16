# Installation

GEMINA-DEC needs a C++20 compiler, MPI, CMake 3.24 or later, yaml-cpp 0.7 or
later, GoogleTest (for the tests) and an installed DecLib++, which brings PETSc
(with Kokkos) through its CMake package.

## DecLib++

Build and install DecLib++ as its README describes. In a fresh Ubuntu 24.04
container, DecLib++'s `tools/cloud-setup.sh` installs the system packages and a
prebuilt PETSc + Kokkos into `/opt/petsc`. Then:

```bash
export PKG_CONFIG_PATH=/opt/petsc/lib/pkgconfig
export Kokkos_DIR=/opt/petsc/lib/cmake/Kokkos
cmake -S DecLib -B DecLib/build -G Ninja -DCMAKE_CXX_COMPILER=mpicxx \
      -DDECLIB_BUILD_TESTS=OFF -DDECLIB_BUILD_EXAMPLES=OFF -DDECLIB_ENABLE_HDF5=ON \
      -DDECLIB_ENABLE_SLEPC=ON -DCMAKE_INSTALL_PREFIX=/opt/declib
cmake --build DecLib/build -j && cmake --install DecLib/build
```

HDF5 is required. SLEPc (in the prebuilt PETSc; otherwise configure PETSc
with `--download-slepc`) is needed for eigen runs only: without it an `eigen`
block is a configuration error and the eigen tests skip.

## GEMINA-DEC

```bash
sudo apt-get install libyaml-cpp-dev libgtest-dev   # if not already present
cmake -S . -B build -G Ninja -DCMAKE_CXX_COMPILER=mpicxx \
      -DCMAKE_PREFIX_PATH=/opt/declib \
      -DGEMINA_MPIEXEC_PREFLAGS="--oversubscribe --bind-to none"
cmake --build build -j
ctest --test-dir build -j 4 --output-on-failure
```

`-DGEMINA_DECLIB_GIT_HASH=<commit>` records the DecLib++ commit in every
run's `run-metadata.yaml` (DecLib++ does not install it).

The Python workflow tools need Python 3.9 or later, PyYAML, numpy and h5py
(which also reads statistics for `tools/check_stats.py` and the driver checks
of CTest):

```bash
pip install -e "workflows[test]"
```
