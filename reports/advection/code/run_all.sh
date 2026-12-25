#!/usr/bin/env bash
# All runs of the advection report: run_all.sh <kform_study> <output directory> [parallel jobs, default 4].
# About an hour on four cores, most of it DecLib++ compiling kernels; the timings run alone at the end
# (the report has the best of four such timings).
set -euo pipefail
study=$(realpath "$1"); mkdir -p "$2/fields"; cd "$2"; jobs=${3:-4}
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false KFORM_FIELDS=$PWD/fields/x

list() { # file prefix, mode, scheme, grids, cells
  echo "$1-${3//[:\/]/_} $2 $3 $4 $5"
}
{
  for s in upwind centered centered4/u6 weno3 weno5/u6 weno:5:z:auto/u6 weno:7:z:auto/u6 teno:6:auto/u6 \
           limited:mc limited:superbee mp5/u6 ppm/u6; do
    for g in box box-open wavy wavy-open quarter jitter; do list op-$g operator $s $g 16,32,64,128; done
  done
  list op operator weno5/geo wavy,quarter,jitter 16,32,64,128
  for s in weno5 weno:7:z:auto teno:6:auto; do list op operator $s/u6/vec wavy 16,32,64,128; done
  for s in upwind centered weno3 weno5 weno:5:z:auto weno:7:z:auto teno:6:auto limited:mc limited:superbee mp5 ppm \
           weno:5:z:auto:bvd; do
    for g in box wavy jitter; do list tr-$g transport $s $g 32,64,128; list sw-$g swirl $s/u4 $g 32,64; done
    for g in box-open wavy-open; do list th-$g through $s $g 32,64; done
    list an annulus $s annulus 16,32
    list line line $s line 100,200
  done
  for s in weno5/pos weno5/pos/global weno5/pos/local weno5/pos/star weno5/pos/wide weno5/pos/relaxed \
           weno:5:z:auto:bvd/pos/star mp5/pos/star limited:superbee/pos/star; do
    list lim-tr transport $s box,wavy,jitter 64
    list lim-sw swirl $s box,wavy,jitter 32,64
  done
  for s in weno5 mp5 weno:5:z:auto:bvd; do list lim-flux transport $s/geo/fct box,wavy,jitter 64; done
  for s in weno5 weno:7:z:auto mp5 limited:superbee weno:5:z:auto:bvd; do list lim-zero transport $s/mono box,wavy,jitter 64; done
  list lim-zero transport weno5/monosmooth box,wavy,jitter 64
  for s in weno5 weno:5:z:auto:bvd; do for b in mono monosmooth; do list line line $s/$b line 200; done; done
  for s in weno5/u4 weno5/u4/ownwall; do list wave-space wave $s box-open 16,32,64; done
  list geo transport weno5/geo box,wavy,jitter 32,64,128
  for s in weno5/block limited:barth_jespersen/block; do
    list tr-box transport $s box 32,64
    list tr-wavy transport $s wavy 64
  done
  list wall wall upwind,weno5,upwind/ownwall,weno5/ownwall wall 32,64
} | sed 's/^wall-[^ ]*/wall/' > jobs.txt
xargs -a jobs.txt -P "$jobs" -L 1 bash -c '"$0" "${@:2}" > "$1.csv" 2> "$1.err" || echo "$1" >> failed.txt' "$study"

# At a fixed Courant number: the inflow data at the stages, and the flux limiter at a smaller step.
for s in weno5/u4 weno5/u4/ownwall weno5/u4/stage weno5/u4/ownwall/stage; do
  KFORM_COURANT=0.8 "$study" wave $s box-open 32,64,128 > wave-step-${s//\//_}.csv
done
KFORM_COURANT=0.5 "$study" transport weno5,weno5/pos/star,weno5/geo/fct,mp5/geo/fct,weno:5:z:auto:bvd/geo/fct box 64 > courant05.csv

"$study" cost upwind,weno5,weno5/vec,weno5/geo box,box-open,wavy,wavy-open,jitter 64 > paths.csv
"$study" cost upwind,centered,centered4,weno3,weno5,weno:5:z:auto,weno:7:z:auto,teno:6:auto,limited:mc,limited:superbee,mp5,ppm,weno:5:z:auto:bvd,weno5/u4,weno5/u6,weno5/pos/star,weno5/geo/fct,weno5/mono,weno5/block \
  box,wavy 128 > cost.csv
[ ! -s failed.txt ]
