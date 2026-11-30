#!/bin/bash
# exp-007 B session (interleaved policies): SCOPE=100k|full; K list in KS. Arms d2 (1000:8), b2 (300:8) on grouped and naive splits (written d2+grouped ...), a0' (a0p 300:8) on grouped.
# For K=1155 the single-pass catalog ('whole') is used for both policies. Exactness vs GT (repetition 0) with the GPU-scope mask. post-hoc extension.
PY=${PY:-python}; OUT=${JOB_OUT:-research/results/exp-007/B}; mkdir -p $OUT
export NVCC=${NVCC:-$(command -v nvcc)}; SCOPE=${SCOPE:-100k}; T=experiments/exp-007/t_pipeline.py
nvidia-smi --query-gpu=timestamp,clocks.sm,clocks.mem,temperature.gpu,power.draw,clocks_throttle_reasons.active,utilization.gpu --format=csv -l 1 > $OUT/gpu_clocks.csv 2>/dev/null &
LOG=$!
mkdir -p $OUT/masks
if [ $SCOPE = 100k ]; then
  P=data/chembl36/packed256_100k; X="--sub100k --merge 100000"; REPS=${REPS:-1+5}; GT100=data/exp007/gt/gt_100k.npz; $PY experiments/exp-007/mk_masks.py $GT100 $OUT/masks ${KS:-1155 2000 3000 5000 7605} > $OUT/masks.txt
else
  P=data/chembl36/packed256; X=""; REPS=${REPS:-1+3}; $PY experiments/exp-007/mk_masks.py data/exp007/gt/gt_100k.npz $OUT/masks ${KS:-1155 3000 7605} > $OUT/masks.txt
fi
for K in ${KS:-1155 2000 3000 5000 7605}; do
  GT=data/exp007/gt/gt_100k.npz; [ $SCOPE = full ] && GT=data/exp007/gt/gt_full_K$K.npz
  if [ $K = 1155 ]; then SD="grouped=data/exp007/cat/K${K}_whole,naive=data/exp007/cat/K${K}_whole"; else SD="grouped=data/exp007/cat/K${K}_grouped,naive=data/exp007/cat/K${K}_naive"; fi
  $PY $T --packed $P $X --label B${SCOPE}_K$K --reps $REPS --perm cost --coo --blobs data/chembl36/blobs --queries research/results/exp-007/catalogs/catalog_K$K.smarts --gt $GT \
     --pat-mask $OUT/masks/mask_K$K.npy --split-dir $SD --stream --t4 d2+grouped:1000:8,d2+naive:1000:8,b2+grouped:300:8,b2+naive:300:8,a0p+grouped:300:8 --out $OUT 2>&1 | grep -E '^\{|Error|error|CUDA' | cut -c1-300
done
kill $LOG
