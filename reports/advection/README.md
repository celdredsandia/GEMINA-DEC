# Report and slides of the advection study

- `report.tex`: the numerical scheme and the results. `slides.tex`: a summary for talks.
- `data/`: the output of all runs. `generated/`: the tables and figures made from it.
- `code/`: the program that ran them, the list of runs, and the script that makes the tables and figures.

The study is planned in `plans/advection-study.md`. This is the first edition: DecLib++'s operators in 2D
driven directly. Bounds, costs and the inflow tests used DecLib++ `c5ce544`, everything else `ee7c734`.

Build the documents:

```bash
latexmk -pdf report.tex slides.tex
```

Remake the tables and figures from the stored data (needs numpy and matplotlib):

```bash
mkdir fields && tar -xzf data/fields.tar.gz -C fields
python code/make_results.py data fields generated
```

Repeat the runs, with DecLib++ installed and its checkout at hand (its test headers provide the grids):

```bash
cmake -S code -B build -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH=<DecLib install> -DDECLIB_SOURCE=<DecLib checkout>
cmake --build build
code/run_all.sh build/kform_study runs
```
