#!/bin/bash
# E5: nsys profile of best configs on 100k (no warmup; trace includes one-time init)
export CUDA_SMART_ROOT=${CUDA_SMART_ROOT:-$(cd "$(dirname "$0")/../.." && pwd)}
PY=${PY:-python}
S=$CUDA_SMART_ROOT/experiments/exp-001/nv_bench.py
O=$CUDA_SMART_ROOT/data/chembl36/nsys; mkdir -p $O $CUDA_SMART_ROOT/research/results/exp-001/nsys
for cfg in "lib dfs 2048" "raw dfs 4096"; do set -- $cfg
  tag=E5_$1_$2_b$3
  nsys profile --trace=cuda,nvtx,osrt --sample=none --force-overwrite true -o $O/$tag $PY $S --mode $1 --algo $2 --data sub100k --batch $3 --repeats 1 --warmup 1 --tag $tag
  for r in cuda_gpu_kern_sum cuda_gpu_mem_time_sum cuda_gpu_mem_size_sum nvtx_sum cuda_api_sum; do
    nsys stats -r $r -f csv $O/$tag.nsys-rep > $CUDA_SMART_ROOT/research/results/exp-001/nsys/${tag}_$r.csv
  done
done
