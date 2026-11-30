#!/bin/bash
# E3 N1-N4 x batchSize sweep on the 100k subsample (1 warmup + 5 repeats each)
export CUDA_SMART_ROOT=${CUDA_SMART_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
PY=${PY:-python}
S=$CUDA_SMART_ROOT/experiments/exp-001/nv_bench.py
for mode in raw lib; do for algo in dfs gsi; do for b in ${BATCHES:-1024 16384 131072 1048576}; do
  $PY $S --mode $mode --algo $algo --data sub100k --batch $b --tag E3sweep_${mode}_${algo}_b${b} --repeats 5 --warmup 1 || echo FAILED $mode $algo $b
done; done; done
