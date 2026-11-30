#!/bin/bash
# exp-007 audit follow-up: E&R GPU arms with the old behaviour (COO buffer 16 pairs/mol: kernel re-launched when too small; CUDA_SMARTS_NO_COO_HINT=1 reproduces it) vs the fixed buffer,
# same session, order old,new,new,old (processes), 1 warm-up + 5 repeats, same arms/settings as exp-005 T2 E&R (a0 1000:4, c2 300:8, d2 1000:8, b2 300:8). Exactness vs R3_er in repetition 0.
PY=${PY:-python}; OUT=${JOB_OUT:-research/results/exp-007/ER_coo}; mkdir -p $OUT; export NVCC=${NVCC:-$(command -v nvcc)}
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
run() { env $2 $PY experiments/exp-007/t_pipeline.py --packed data/er/packed256 --catalog data/er/catalog_v2_er.npz --queries data/er/query.smarts --pat-mask data/er/supported_ids.npy --gt data/er/gt/R3_er.npz --blobs data/er/blobs --coo --label $1 --reps 1+5 --perm cost --t4 a0:1000:4,c2:300:8,d2:1000:8,b2:300:8 --out $OUT 2>&1 | grep -E '^\{|Error' | cut -c1-260; }
run ER_oldbuf_r1 CUDA_SMARTS_NO_COO_HINT=1; run ER_newbuf_r1 X=1; run ER_newbuf_r2 X=1; run ER_oldbuf_r2 CUDA_SMARTS_NO_COO_HINT=1
kill $LOG
