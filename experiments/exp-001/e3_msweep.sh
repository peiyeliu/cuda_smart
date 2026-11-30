#!/bin/bash
# N-sweep: M in {10,30,100,300,1000,full}, 5 draws (nested within a draw), 1 warmup + 3 repeats, 100k subsample
export CUDA_SMART_ROOT=${CUDA_SMART_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
PY=${PY:-python}
S=$CUDA_SMART_ROOT/experiments/exp-001/nv_bench.py
for cfg in "lib dfs 2048" "raw dfs 4096"; do set -- $cfg
 for seed in 0 1 2 3 4; do for m in 10 30 100 300 1000 0; do
  $PY $S --mode $1 --algo $2 --data sub100k --batch $3 --m $m --seed $seed --repeats 3 --warmup 1 --tag E3msweep_$1_$2_b$3_m${m}_s${seed} || echo FAILED $cfg $m $seed
 done; done; done
