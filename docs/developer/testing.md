# Testing

`ctest --test-dir build --output-on-failure` runs everything:

| CTest name | What it runs |
|---|---|
| `unit-np1`, `unit-np2`, `unit-np4` | the GoogleTest suite (`tests/gemina-tests`) on 1, 2 and 4 ranks |
| `gemina-run-tracer-2d-npN`, `check-tracer-2d-npN` | the 2D tracer example through the driver, then `tools/check_stats.py` on its statistics (mass drift below 1e-13, final error below 0.08) |
| `validate-*` | `gemina-run --validate` on every file in `configs/` |
| `workflows-pytest` | the Python workflow tests, including a real refinement sweep through `gemina-run` and the checks of the Riemann reference data |

GoogleTest files:

| File | Checks |
|---|---|
| `test_config.cpp` | YAML access, error paths, strict keys, `set`, `clone`, registries |
| `test_tableaux.cpp` | every tableau: explicitness, row sums, order conditions up to 4 (and that the next order fails), linear order of the stability polynomial, the imaginary-axis bound and its sharpness, SSPRK(10,4) against Ketcheson's Butcher form, Shu–Osher/Butcher consistency |
| `test_integrators.cpp` | observed temporal order of every integrator on $y' = -y$ (linear order) and $y' = -y^3$ (nonlinear order) |
| `test_scalar_fields.cpp` | profiles, periodic images, n-form discretization integrates exactly |
| `test_gate.cpp` | tracer mass conserved to round-off for every reconstruction, uniform and rotating flows, in 1, 2 and 3 dimensions; fifth-order WENO convergence; configuration mistakes are `ConfigError`s |

Run one test with `./build/tests/gemina-tests --gtest_filter='Gate*'`, and
the Python tests with `python -m pytest workflows/tests` (the end-to-end test
uses `$GEMINA_RUN` or `build/gemina-run`, and is skipped when neither exists).

Tests must pass on 1, 2 and 4 ranks; use grids with at least 4 cells per
axis per rank.

CI also runs the job `riemann-reference`, which regenerates the 1D Riemann
reference data with Julia and compares it with the committed files (see
{doc}`../user-guide/reference-solutions`).
