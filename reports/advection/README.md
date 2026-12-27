# Report and slides of the advection study

- `report.tex`: the numerical scheme and the results. `slides.tex`: a summary for talks.
- `data/`: the output of all runs. `generated/`: the tables and figures made from it.
- `code/`: the program that ran them, the list of runs, and the script that makes the tables and figures.

The study is planned in `plans/advection-study.md`. This is the seventh and last planned edition. The first one
had DecLib++'s operators in 2D, driven directly (bounds, costs and the inflow tests with DecLib++ `c5ce544`, everything else with
`ee7c734`). The second one adds runs of GEMINA-DEC's own model on periodic boxes (`model-*`), stages 1 to 3 of the plan. The third one adds
the same stages with walls, inflow and outflow (`model-walls_*`), the fourth one on stretched, wavy and rough periodic grids (`model-grids_*`), the fifth one stage 4, the finalists in long runs
and harder flows (`model-finalists_*`, with DecLib++'s pull request 239), the sixth one stage 5, three dimensions (`model-solids_*`), and the seventh one
stage 6, error against time (`model-cost_*`).

Build the documents:

```bash
latexmk -pdf report.tex slides.tex
```

Remake the tables and figures from the stored data (needs numpy and matplotlib):

```bash
mkdir fields && tar -xzf data/fields.tar.gz -C fields
python code/make_results.py data fields generated
python code/make_model_results.py data generated
```

Repeat the runs, with DecLib++ installed and its checkout at hand (its test headers provide the grids):

```bash
cmake -S code -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<DecLib install> -DDECLIB_SOURCE=<DecLib checkout>
cmake --build build
code/run_all.sh build/kform_study runs
```

and those of GEMINA-DEC, with a built `gemina-run` (needs h5py; about an hour on four cores). Runs that are in the data already are skipped;
`--stage` takes some of them:

```bash
python code/model_runs.py <build>/gemina-run runs --stage properties orders jumps limiters courant ranks
python code/model_runs.py <build>/gemina-run runs --stage ranks --ranks 4 --jobs 1
python code/model_runs.py <build>/gemina-run runs --stage timing --jobs 1
python code/model_runs.py <build>/gemina-run runs --stage walls_properties walls_limiters walls_jumps walls_orders   # another two hours
python code/model_runs.py <build>/gemina-run runs --stage grids_properties grids_limiters grids_jumps grids_drift grids_orders   # another four hours
python code/model_runs.py <build>/gemina-run runs --stage finalists_swirl finalists_long finalists_fine finalists_compressible finalists_walls finalists_bundles finalists_growth   # another six hours
python code/model_runs.py <build>/gemina-run runs --stage solids_properties solids_orders solids_jumps solids_swirl solids_growth   # another eight hours
python code/model_runs.py <build>/gemina-run runs --stage cost_error cost_options --jobs 3   # another hour, with nothing else running
```
