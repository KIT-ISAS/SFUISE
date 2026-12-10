#!/bin/bash
# Baseline: ESKF shipped with the UTIL toolbox (scripts/estimation/main.py, default parameters,
# UWB downsampled by 8 as in the script), run on the csv version of each UTIL sequence.
export MPLBACKEND=Agg
FD=/util/dataset/flight-dataset
cd /opt/util-toolbox/scripts/estimation
for s in "$@"; do
  c=${s%%-*}
  t0=$(date +%s)
  r=$(python3 main.py -i $FD/survey-results/anchor_$c.npz $FD/csv-data/$c/$s.csv 2>&1 | grep "overall RMS" | grep -oE "[0-9.]+ \[m\]")
  echo "[eskf] $s: overall position RMSE = ${r:-NA} (wall $(( $(date +%s)-t0 ))s; load: $(cut -d' ' -f1-3 /proc/loadavg))"
done
