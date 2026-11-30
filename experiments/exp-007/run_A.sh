#!/bin/bash
# exp-007 A: b2-global (dedup, merged P, shared leaves) vs b2-nodedup-sl (per-occurrence, shared leaf scans, mode 12) vs b2-nodedup (per-occurrence, per-occurrence leaves).
# All three: global-memory P matrix (mode 11/12), 16 warps, budget 1e5 (exp-005 T2 b2nd setting). Interleaved, 1 warm-up + 5 repeats (100k) / 1+3 (full). Exactness vs R3_full in repetition 0.
# post-hoc extension (exp-007); GPU clocks logged at 1 Hz.
PY=${PY:-python}; OUT=${JOB_OUT:-research/results/exp-007/A}; mkdir -p $OUT
export NVCC=${NVCC:-$(command -v nvcc)}
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
T=experiments/exp-007/t_pipeline.py; ARMS="b2g:100000:16,b2ndsl:100000:16,b2nd:100000:16"
H0="--coo --merge 100000 --blobs data/chembl36/blobs"; H0F="--coo --blobs data/chembl36/blobs"
if [ "${SKIP100K:-0}" != 1 ]; then
$PY $T --packed data/chembl36/packed256_100k --packed128 data/chembl36/packed_100k --sub100k --label A_100k --reps 1+5 --perm cost $H0 --t4 $ARMS --out $OUT 2>&1 | grep '^{' | cut -c1-400
fi
$PY $T --packed data/chembl36/packed256 --packed128 data/chembl36/packed --label A_full --reps 1+3 --perm cost $H0F --t4 $ARMS --out $OUT 2>&1 | grep '^{' | cut -c1-400
kill $LOG
