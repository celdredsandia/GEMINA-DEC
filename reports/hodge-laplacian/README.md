# Hodge Laplacian study: report and slides

Final edition, 2026-12-31. The plan of the whole study is
[plans/hodge-laplacian-study.md](../../plans/hodge-laplacian-study.md).

| Path | What |
|---|---|
| [report.pdf](report.pdf), `report.tex` | The numerical scheme, the Hodge stars and the results, and which star to use |
| [slides.pdf](slides.pdf), `slides.tex` | A summary of both |
| `code/hodge_study.cpp`, `code/run.sh` | The runs, of the first edition, on DecLib++ alone |
| `code/model_runs.py` | The runs with GEMINA-DEC's `hodge-laplacian` model, by stage; can be stopped and started again |
| `code/analyze.py`, `code/symbols.py` | Figures and tables from the data of the first edition; Fourier symbols of the stars |
| `code/analyze_model.py`, `code/model_data.py` | Figures and tables from the runs with the model |
| `code/analyze_weights.py` | Figures and tables from the runs with smooth coefficients and tensors |
| `code/analyze_jumps.py` | Figures and tables from the runs with coefficients that jump |
| `code/analyze_cost.py` | Figures and tables of cost, iterations and preconditioners |
| `code/analyze_formulas.py` | Periodic runs in 2D and 3D against the Fourier symbols |
| `code/analyze_dual.py` | Figures and tables for forms on the dual grid |
| `data/` | Every measured value |
| `figures/`, `tables/` | Written by the `analyze` scripts |

To rebuild, see the last page of the report. It needs DecLib++ with SLEPc and
MUMPS, Python with numpy, scipy and matplotlib, and a LaTeX installation with
beamer.
