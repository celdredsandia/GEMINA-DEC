#!/bin/sh
# Runs every case of the report and writes ../data/results.csv (about 20 minutes on four cores).
# Refused combinations of star and grid or weight leave no rows.
# Usage: run.sh <path of hodge_study> [processes]
set -eu
exe=$1; jobs=${2:-4}
here=$(cd "$(dirname "$0")" && pwd)
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OMP_PROC_BIND=false
{
    for star in diagonal metric-averaged discrete-geometric whitney pam-4 pam-6 full-4 full-6 sbp-4 sbp-6 \
                collocation-4 collocation-6 split-4 split-6 mgd-4 mgd-6; do
        case $star in # the widest matrices stop earlier
            split-6) cells=16,20,24,32 ;;
            mgd-6 | split-4) cells=16,20,24,32,40 ;;
            *) cells=16,24,32,48,64 ;;
        esac
        for grid in uniform stretched wavy; do
            for boundary in periodic essential natural; do
                echo "eigen 2 $grid $boundary 1 $star $cells"
            done
            echo "source 2 $grid periodic 1 $star $cells"
            echo "source 2 $grid essential 0 $star $cells"
            echo "source 2 $grid essential 1 $star $cells"
            echo "source 2 $grid natural 1 $star $cells"
            echo "source 2 $grid natural 2 $star $cells"
        done
        echo "asymmetric 2 uniform essential 0 $star $cells"
        echo "asymmetric 2 uniform essential 1 $star $cells"
        for boundary in essential natural; do
            echo "eigen 2 uniform-dual $boundary 1 $star $cells"
            echo "eigen 2 annulus $boundary 1 $star $cells"
        done
        for boundary in essential natural; do
            echo "harmonic 2 ring $boundary 1 $star $(echo $cells | sed 's/^16,/8,12,16,/;s/,40.*//;s/,64//')"
        done
        echo "smooth 2 wavy essential 1 $star $cells"
        echo "map-tensor 2 uniform periodic 1 $star $cells" # the wavy grid as a tensor on the uniform one
        echo "checkerboard 2 uniform essential 2 $star $(echo $cells | sed s/20,24,//)"
    done
    for star in metric-averaged discrete-geometric whitney mgd-4; do
        echo "eigen 3 wavy periodic 1 $star 6,8,10"
        echo "eigen 3 wavy essential 1 $star 6,8,10"
    done
    for star in collocation-4; do
        echo "eigen 3 wavy periodic 1 $star 6,8,10"
        echo "eigen 3 wavy essential 1 $star 10,12"
    done
} | awk '{print NR, $0}' |
    EPS1=${EPS1:-0.1} xargs -P "$jobs" -L 1 sh -c \
        'n=$1; shift; "$0" "$@" > '"$out"'/$(printf %04d $n).csv 2> '"$out"'/$(printf %04d $n).err || true' "$exe"
mkdir -p "$here/../data"
{ echo problem,dim,grid,boundary,degree,star,cells,quantity,value; cat "$out"/*.csv; } > "$here/../data/results.csv"
rm -r "$out"
# Timings: one run at a time
{ echo problem,dim,grid,boundary,degree,star,cells,quantity,value
  "$exe" eigen 2 wavy essential 1 whitney,discrete-geometric,metric-averaged,collocation-4,mgd-4 16,24,32,48 2>/dev/null
  "$exe" eigen 2 wavy essential 1 collocation-6,mgd-6 16,20,24,32 2>/dev/null; } > "$here/../data/timing.csv"
{ echo problem,dim,grid,boundary,degree,star,cells,quantity,value
  "$exe" apply 2 wavy essential 1 whitney,mgd-4,mgd-6 32,64,128,256
  "$exe" apply 3 uniform essential 1 whitney,mgd-4,mgd-6 12,16,24; } > "$here/../data/apply.csv"
# Forms on the dual complex: the metric on the dual side, and the problem of *u solved on the primal complex
{ echo problem,dim,grid,boundary,degree,star,cells,quantity,value
  for grid in uniform wavy; do
      case $grid in uniform) low=diagonal ;; *) low=metric-averaged ;; esac
      for degree in 0 1; do
          for problem in dual-side dual-star; do
              "$exe" $problem 2 $grid essential $degree $low,whitney,collocation-4,collocation-6,mgd-4,mgd-6 16,24,32,48,64
          done
      done
  done; } > "$here/../data/dual.csv"
