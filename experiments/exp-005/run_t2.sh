#!/bin/bash
# T2: one interleaved session (H1 protocol), quiet machine, clocks/power 1 Hz. Picks = T1 (seed-1, extended grid) for the ChEMBL arms; E&R runs use the ChEMBL seed-0 picks (no tuning on E&R).
PY=${PY:-python}; OUT=research/results/exp-005/T2; mkdir -p $OUT
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
T=experiments/exp-003/t_pipeline.py; H0="--coo --blobs data/chembl36/blobs"
# T1 picks (seed-1 100k, extended grid): see research/results/exp-005/tuning_seed1/T1_picks.txt
ARMS="a0@128:1000000:4,a0:300:4,a0p:1000000:4,b2:1000000:8,b2g:1000000:16,b2nd:100000:16,c2:100000:8,d2:1000000:8"
$PY $T --packed data/chembl36/packed256_100k --packed128 data/chembl36/packed_100k --sub100k --label T2_100k --reps 1+7 --perm cost $H0 --merge 100000 --t4 $ARMS --out $OUT 2>&1 | grep -c '^{'
$PY $T --packed data/chembl36/packed256 --packed128 data/chembl36/packed --label T2_full --reps 1+5 --perm cost $H0 --t4 $ARMS --out $OUT 2>&1 | grep -c '^{'
# E&R: GPU arms (exactness on the warm-up repetition vs RDKit GT on the compiler-supported queries) with the ChEMBL seed-0 picks
$PY $T --packed data/er/packed256 --catalog data/er/catalog_v2_er.npz --pat-mask data/er/supported_ids.npy --gt data/er/gt/R3_er.npz --blobs data/er/blobs --coo --label ER --reps 1+5 --perm cost --t4 a0:1000:4,c2:300:8,d2:1000:8,b2:300:8 --out $OUT 2>&1 | grep -c '^{'
NV="$PY experiments/exp-005/nv_er.py $OUT/nv_er"
$NV -- --mode lib --algo dfs --data 200000 --batch 4096 --repeats 5 --warmup 1 --tag er_lib_dfs --save-hits 2>&1 | tail -1
$NV -- --mode raw --algo dfs --data 200000 --batch 4096 --chunk 50000 --repeats 5 --warmup 1 --tag er_raw_dfs --save-hits 2>&1 | tail -1
# same-session RDKit R3 on E&R (22 procs, 1+3; CPU-only, after the GPU parts)
$PY experiments/exp-005/er_baseline.py --mode R3 --procs 22 --reps 1+3 --tag t2_session 2>&1 | tail -1
kill $LOG
