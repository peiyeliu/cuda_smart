#!/bin/bash
# F2 H5 timing (CPU arms, interleaved, quiet machine). threads 22 unless stated. Fallback pool size = threads of the run.
PY=${PY:-python}; S=experiments/exp-004/cpu_pipeline.py; O=research/results/exp-004/cpu_F2
mkdir -p $O; uptime >> $O/env_load.txt; lscpu | grep -E "Model name|MHz|^CPU\(s\)|Thread" >> $O/env_load.txt
# 100k, 5 timed repeats, arms interleaved
$PY $S --packed data/chembl36/packed256_100k --sub100k --label seed0_100k --reps 1+5 --procs 22 --arms cpu-d2:22,cpu-c2:22,cpu-b2:22,cpu-d2-nofilter:22,cpu-a:22 --out $O --tag F2_100k
# thread scaling of cpu-d2 / cpu-c2 on 100k
for T in 1 4 16; do $PY $S --packed data/chembl36/packed256_100k --sub100k --label seed0_100k --reps 1+3 --procs $T --arms cpu-d2:$T,cpu-c2:$T --no-compare --out $O --tag F2_scaling; done
# full ChEMBL, 3 timed repeats
$PY $S --packed data/chembl36/packed256 --label full --reps 1+3 --procs 22 --arms cpu-d2:22,cpu-c2:22,cpu-b2:22,cpu-d2-nofilter:22 --no-compare --out $O --tag F2_full
# cpu-a on full: 1 warmup + 1 timed only (about 25 min per repetition)
$PY $S --packed data/chembl36/packed256 --label full --reps 1+1 --procs 22 --arms cpu-a:22 --no-compare --out $O --tag F2_full_cpua
