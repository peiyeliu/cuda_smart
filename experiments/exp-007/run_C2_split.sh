#!/bin/bash
# exp-007 C2 exploratory (post-hoc): same e2e, but each 250k-molecule chunk is packed as 8 tasks (C2_SPLIT=8) so that >12 pack workers can work; d2 and a0' (H1 settings), pack workers 16/22, 1+3 reps
PY=${PY:-python}; OUT=$JOB_OUT; export C2_SPLIT=8
$PY experiments/exp-007/c2_pipeline.py --packed data/chembl36/packed256 --label C2_full_split8 --reps 1+3 --lazy --e2e data/chembl36/chunks --coo --blobs data/chembl36/blobs --perm cost \
  --pack-procs 16 --procs 16 --t4 a0~16:1000:4,d2~16:1000:8,d2~22:1000:8 --out $OUT 2>&1 | grep -c '^{'
