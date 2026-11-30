#!/bin/bash
# Zg add-on: ours c2,d2 on ZINC-10M x the 1127 nvMolKit patterns (same settings as run_zg.sh; cores 0-15, R1-PAINS on core 21)
PY=${PY:-python}; OUT=research/results/exp-004/Zg; C=experiments/exp-003/catalog
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks_1127.csv 2>/dev/null &
LOG=$!
taskset -c 0-15 $PY experiments/exp-003/t_pipeline.py --packed data/zinc/packed256 --lazy --coo --blobs data/zinc/blobs --perm cost --procs 16 --gt data/zinc/gt/R3_union.npz --reps 1+3 --out $OUT --label ZINC_1127 --catalog $C/catalog_v2_1127.npz --pat-mask data/chembl36/gt/supported_ids.npy --t4 c2:300:8,d2:1000:8 2>&1 | grep -c '^{'
kill $LOG
