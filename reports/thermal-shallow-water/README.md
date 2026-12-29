# Report and slides of the thermal shallow water study

- `report.tex`: the two schemes and the results. `slides.tex`: a summary for talks.
- `data/`: one line per run. `generated/`: the tables, figures and numbers made from it.
- `code/`: the programs that run GEMINA-DEC, check the report's formulas against it, and make the results.

The study is planned in `plans/thermal-shallow-water-study.md`. This is the sixth edition, with stages 1 to 5, the Hodge stars and open sides: the
properties that hold exactly, the growth of small disturbances, the accuracy, the finalists on other grids and in thin layers, and their cost.

Build the documents:

```bash
latexmk -pdf report.tex slides.tex
```

Remake the tables and figures from the stored data (needs numpy and matplotlib):

```bash
python code/make_results.py data generated
```

Repeat the runs with a built `gemina-run` (needs h5py and PyYAML). Runs that are in the data already are skipped. It takes about an hour on four
cores, most of it the compilation of the kernels of each scheme:

```bash
python code/runs.py <build>/gemina-run data
python code/runs.py <build>/gemina-run data --stage ranks
python code/runs.py <build>/gemina-run data --stage ranks --ranks 4 --jobs 1
```

The growth rates take about twenty minutes more, half of them for the runs with a viscosity (`growth.py --stage viscosity`):

```bash
python code/growth.py <build>/gemina-run data
python code/coriolis.py <build>/gemina-run data
```

The accuracy runs of stage 3 take about an hour on four cores:

```bash
python code/accuracy.py <build>/gemina-run data --jobs 4
```

The runs of stage 4 take about three hours on four cores, most of it the fine reference runs and the few schemes without compiled kernels next to walls:

```bash
python code/grids.py <build>/gemina-run data --stage reference exact nonlinear steps thin --jobs 4
```

The cost runs of stage 5 take about 40 minutes. The last three stages time one run at a time, so nothing else may run meanwhile:

```bash
python code/cost.py <build>/gemina-run data --stage limits errors --jobs 4
python code/cost.py <build>/gemina-run data --stage times ranks compile
```

The flows with open sides, 108 runs and an hour and a half on one core:

```bash
python code/openings.py <build>/gemina-run data
```

The Hodge stars and the bent grids, about 750 runs and two hours on 4 cores:

```bash
python code/stars.py <build>/gemina-run data --jobs 4
```

Compare the formulas of the report with GEMINA-DEC's tendency:

```bash
python code/check_formulas.py <build>/gemina-run generated/check.tex
```
