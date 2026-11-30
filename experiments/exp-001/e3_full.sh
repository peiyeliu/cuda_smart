#!/bin/bash
# E3 full ChEMBL, best batch per config (1 warmup + 3 repeats); hits saved on last repeat
export CUDA_SMART_ROOT=${CUDA_SMART_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
PY=${PY:-python}
S=$CUDA_SMART_ROOT/experiments/exp-001/nv_bench.py
run() { $PY $S --data full --repeats 3 --warmup 1 --save-hits "$@" || echo FAILED "$@"; }
run --mode lib --algo dfs --batch 2048 --tag E3full_lib_dfs_b2048
run --mode lib --algo gsi --batch 1024 --tag E3full_lib_gsi_b1024
run --mode raw --algo dfs --batch 4096 --tag E3full_raw_dfs_b4096
run --mode raw --algo gsi --batch 4096 --tag E3full_raw_gsi_b4096
