#!/bin/bash
# exp-005 CPU window (quiet machine, unpinned): E&R R1 + cpu-c2/cpu-d2 (E3), S2 dedup-vs-precompute on CPU (cpu-a, cpu-b2, cpu-b2-nodedup, 22 threads, interleaved)
PY=${PY:-python}; P=experiments/exp-004/cpu_pipeline.py; O=research/results/exp-005/cpu; mkdir -p $O; uptime >> $O/env_load.txt
$PY experiments/exp-005/er_baseline.py --mode R1 --procs 1 --reps 1+1 --tag cpu_window
$PY $P --er --packed data/er/packed256 --label er --reps 1+5 --procs 22 --arms cpu-c2:22,cpu-d2:22 --catalog data/er/catalog_v2_er.npz --out $O --tag E3_er
$PY $P --packed data/chembl36/packed256_100k --sub100k --label seed0_100k --reps 1+5 --procs 22 --arms cpu-a:22,cpu-b2:22,cpu-b2-nodedup:22 --no-compare --out $O --tag S2_100k
$PY $P --packed data/chembl36/packed256 --label full --reps 1+3 --procs 22 --arms cpu-a:22,cpu-b2:22,cpu-b2-nodedup:22 --no-compare --out $O --tag S2_full
