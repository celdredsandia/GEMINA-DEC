# Hodge Laplacian study: report and slides

First edition, 2026-12-24. The plan of the whole study is
[plans/hodge-laplacian-study.md](../../plans/hodge-laplacian-study.md).

| Path | What |
|---|---|
| [report.pdf](report.pdf), `report.tex` | The numerical scheme, the Hodge stars and the results so far |
| [slides.pdf](slides.pdf), `slides.tex` | A summary of both |
| `code/hodge_study.cpp`, `code/run.sh` | The runs, on DecLib++ alone (GEMINA-DEC's model has the diagonal star only) |
| `code/analyze.py`, `code/symbols.py` | Figures and tables from the data; Fourier symbols of the stars |
| `data/` | Every measured value |
| `figures/`, `tables/` | Written by `code/analyze.py` |

To rebuild, see the last page of the report. It needs DecLib++ with SLEPc and
MUMPS, Python with numpy, scipy and matplotlib, and a LaTeX installation with
beamer.
