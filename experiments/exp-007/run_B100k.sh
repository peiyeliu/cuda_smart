#!/bin/bash
# exp-007 B (100k): nested catalogs K in {1155,2000,3000,5000,7605}; arms d2 (1000:8), b2 (300:8), a0' (a0p 300:8) on the grouped split; d2 and b2 also on the naive split (two rounds, order swapped).
# Exactness gate vs RDKit GT (research/results ... gt_100k.npz, pool columns) on every K and policy, repetition 0. 1 warm-up + 3 repeats, interleaved arms per invocation. post-hoc extension.
PY=${PY:-python}; OUT=${JOB_OUT:-research/results/exp-007/B100k}; mkdir -p $OUT
export NVCC=${NVCC:-$(command -v nvcc)}
GT=${GT100K:-data/exp007/gt/gt_100k.npz}; T=experiments/exp-007/t_pipeline.py; P100=data/chembl36/packed256_100k
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
mkdir -p $OUT/masks; $PY experiments/exp-007/mk_masks.py $GT $OUT/masks > $OUT/masks.txt
H0="--coo --merge 100000 --blobs data/chembl36/blobs"
run() { # K policy arms label
  $PY $T --packed $P100 --sub100k --label $4 --reps ${REPS:-1+3} --perm cost $H0 --queries research/results/exp-007/catalogs/catalog_K$1.smarts --gt $GT --pat-mask $OUT/masks/mask_K$1.npy \
     --split-dir data/exp007/cat/K$1_$2 --t4 $3 --out $OUT 2>&1 | grep '^{' | cut -c1-300
}
for K in ${KS:-1155 2000 3000 5000 7605}; do
  S=grouped; [ $K = 1155 ] && S=whole
  run $K $S d2:1000:8,b2:300:8,a0p:300:8 B100k_K${K}_${S}_r1
  if [ $K != 1155 ]; then
    run $K naive d2:1000:8,b2:300:8 B100k_K${K}_naive_r1
    run $K naive d2:1000:8,b2:300:8 B100k_K${K}_naive_r2
    run $K grouped d2:1000:8,b2:300:8 B100k_K${K}_grouped_r2
  fi
done
kill $LOG
