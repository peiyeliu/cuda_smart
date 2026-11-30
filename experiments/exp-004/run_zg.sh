#!/bin/bash
# Zg: ZINC-10M GPU: c2, d2, a0' (strongest reference config family) x union and x PAINS (streamed packed chunks, H0 pipeline, exactness vs <worker-1>'s RDKit GT), then nvMolKit lib DFS x PAINS and x 1127.
# Pinned to cores 0-15 (<worker-1>'s R1-PAINS single-core baseline runs on core 21).
PY=${PY:-python}; OUT=research/results/exp-004/Zg; mkdir -p $OUT
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
T=experiments/exp-003/t_pipeline.py; C=experiments/exp-003/catalog; GT=data/zinc/gt/R3_union.npz
COMMON="--packed data/zinc/packed256 --lazy --coo --blobs data/zinc/blobs --perm cost --procs 16 --gt $GT --reps 1+3 --out $OUT"
taskset -c 0-15 $PY $T $COMMON --label ZINC_union --t4 c2:300:8,d2:1000:8,a0:1000:4 2>&1 | grep -c '^{'
taskset -c 0-15 $PY $T $COMMON --label ZINC_pains --catalog $C/catalog_v2_pains.npz --pat-mask $C/pains_ids.npy --t4 c2:300:8,d2:1000:8,a0:1000:4 2>&1 | grep -c '^{'
NZ="taskset -c 0-15 $PY experiments/exp-004/nv_zinc.py"
$NZ $C/pains_ids.npy $OUT/nv_pains -- --mode lib --algo dfs --data full --batch 4096 --repeats 3 --warmup 1 --tag zinc_lib_dfs_pains --save-hits 2>&1 | tail -1
$NZ all $OUT/nv_1127 -- --mode lib --algo dfs --data full --batch 4096 --repeats 2 --warmup 1 --tag zinc_lib_dfs_1127 --save-hits 2>&1 | tail -1
kill $LOG
