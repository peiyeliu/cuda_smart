#!/bin/bash
# E4 step 2: c2 and d2 on the 4 variant sets of 1M random ChEMBL molecules x union (1155), hits saved per variant/arm.
PY=${PY:-python}; R=data/chembl36/e4
for v in 0 1 2 3; do
  $PY experiments/exp-003/t_pipeline.py --packed $R/v$v/packed --blobs $R/v$v/blobs --label e4_v$v --reps 0+1 --no-compare --perm cost --t4 c2:300:8,d2:1000:8 --save-hits $R/hits_v$v --out research/results/exp-004/metamorphic 2>&1 | grep -c '^{'
done
