# Hodge Laplacian study: report and slides

Second edition, 2026-12-27. The plan of the whole study is
[plans/hodge-laplacian-study.md](../../plans/hodge-laplacian-study.md).

| Path | What |
|---|---|
| [report.pdf](report.pdf), `report.tex` | The numerical scheme, the Hodge stars and the results so far |
| [slides.pdf](slides.pdf), `slides.tex` | A summary of both |
| `code/hodge_study.cpp`, `code/run.sh` | The runs, of the first edition, on DecLib++ alone |
| `code/model_runs.py` | The runs with GEMINA-DEC's `hodge-laplacian` model, by stage; can be stopped and started again |
| `code/analyze.py`, `code/symbols.py` | Figures and tables from the data of the first edition; Fourier symbols of the stars |
| `code/analyze_model.py`, `code/model_data.py` | Figures and tables from the runs with the model |
| `data/` | Every measured value |
| `figures/`, `tables/` | Written by the two `analyze` scripts |

To rebuild, see the last page of the report. It needs DecLib++ with SLEPc and
MUMPS, Python with numpy, scipy and matplotlib, and a LaTeX installation with
beamer.
