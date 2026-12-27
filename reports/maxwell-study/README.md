# Maxwell study: report and slides

- `report.tex`: the numerical scheme and the results so far. `slides.tex`: a summary. `common.tex` and `refs.tex` are shared.
- `programs/`: the test programs behind the results marked (P), the inputs of the `gemina-run` cases marked (G), and `make_figures.py`.
  Stages 1 and 2 of the plan: `cases.py` (stars and grids), `star_spectrum.cpp` with `run_operators.py`, `run_orders.py`, and `make_stage_results.py`.
  Stage 3: `run_integrators.py` and `make_integrator_results.py`. Stage 4: `run_hard_cases.py` and `make_hard_results.py`.
- `data/`: raw output. `figures/` and `tables/` are generated from it by `python3 programs/make_figures.py` and
  `python3 programs/make_stage_results.py`, `python3 programs/make_integrator_results.py` and
  `python3 programs/make_hard_results.py` (need numpy, matplotlib and h5py).
- Build: `latexmk -pdf report.tex slides.tex`. The PDFs are not committed.

The plan of the study is `plans/maxwell-study.md`.
