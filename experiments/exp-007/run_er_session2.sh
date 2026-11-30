#!/bin/bash
# exp-005 correction re-run (E&R, "ER_session2"): one session on a quiet machine, after the match_coo buffer fix (see research/results/exp-007/coo_audit.md). Phases run back to back in this job (no overlap):
# 1) GPU arms a0' (a0 1000:4), a0'' (a0p 1000000:4 as in T2), b2 (300:8), c2 (300:8), d2 (1000:8), interleaved, 1 warm-up + 10 repeats, exactness vs R3_er in repetition 0 (checked first);
# 2) nvMolKit 0.7.0 library DFS and raw DFS (b4096), 1+10; 3) CPU engines cpu-c2, cpu-d2 (22 threads), 1+10; 4) RDKit R3 pool (22 procs), 1+10. Clocks/power 1 Hz.
PY=${PY:-python}; OUT=${JOB_OUT:-research/results/exp-005/ER_session2}; mkdir -p $OUT; export NVCC=${NVCC:-$(command -v nvcc)}
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!; uptime > $OUT/env_load.txt
echo PHASE1 gpu; $PY experiments/exp-007/t_pipeline.py --packed data/er/packed256 --catalog data/er/catalog_v2_er.npz --queries data/er/query.smarts --pat-mask data/er/supported_ids.npy --gt data/er/gt/R3_er.npz \
  --blobs data/er/blobs --coo --label ER_s2 --reps 1+10 --perm cost --t4 a0:1000:4,a0p:1000000:4,b2:300:8,c2:300:8,d2:1000:8 --out $OUT 2>&1 | grep -E '^\{|Error' | cut -c1-260
echo PHASE2 nvmolkit; NV="$PY experiments/exp-005/nv_er.py $OUT/nv_er"
$NV -- --mode lib --algo dfs --data 200000 --batch 4096 --repeats 10 --warmup 1 --tag er_lib_dfs --save-hits 2>&1 | tail -1
$NV -- --mode raw --algo dfs --data 200000 --batch 4096 --chunk 50000 --repeats 10 --warmup 1 --tag er_raw_dfs --save-hits 2>&1 | tail -1
echo PHASE3 cpu; $PY experiments/exp-004/cpu_pipeline.py --er --packed data/er/packed256 --label er_s2 --reps 1+10 --procs 22 --arms cpu-c2:22,cpu-d2:22 --catalog data/er/catalog_v2_er.npz --out $OUT --tag ER_session2 2>&1 | tail -2 | cut -c1-300
echo PHASE4 r3; $PY experiments/exp-005/er_baseline.py --mode R3 --procs 22 --reps 1+10 --tag er_session2 --out $OUT 2>&1 | tail -1 | cut -c1-300
echo PHASE5 r1; $PY experiments/exp-005/er_baseline.py --mode R1 --procs 1 --reps 1+2 --tag er_session2 --out $OUT 2>&1 | tail -1 | cut -c1-300
kill $LOG
