#!/bin/bash
# clean sequential R1 then R2 with CPU-frequency sampling (all cores' MHz, 1 Hz)
PY=${PY:-python}
OUT=research/results/exp-001/logs/cpufreq_r1r2_clean.csv
( while true; do echo "$(date +%s),$(grep MHz /proc/cpuinfo | awk '{s+=$4; if($4>m)m=$4} END{printf "%.0f,%.0f", s/NR, m}')"; sleep 1; done ) > $OUT &
SP=$!
for m in R1 R2; do
  $PY experiments/exp-001/rdkit_baselines.py --mode $m --data sub100k --repeats 6 --tag clean --save-hits data/chembl36/gt/${m}_clean.npz
done
kill $SP
