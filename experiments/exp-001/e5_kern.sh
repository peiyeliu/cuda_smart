#!/bin/bash
PY=${PY:-python}; export CUDA_SMART_ROOT=${CUDA_SMART_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
for cfg in "lib dfs 2048" "raw dfs 4096"; do set -- $cfg; $PY $CUDA_SMART_ROOT/experiments/exp-001/kern_prof.py $1 $2 $3 100000 ; done
