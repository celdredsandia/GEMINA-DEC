# Maxwell study: report and slides

- `report.tex`: the numerical scheme and the results so far. `slides.tex`: a summary. `common.tex` and `refs.tex` are shared.
- `programs/`: the test programs behind the results marked (P), the inputs of the `gemina-run` cases marked (G), and `make_figures.py`.
- `data/`: raw output. `figures/` and `tables/` are generated from it by `python3 programs/make_figures.py` (needs numpy and matplotlib).
- Build: `latexmk -pdf report.tex slides.tex`. The PDFs are not committed.

The plan of the study is `plans/maxwell-study.md`.
