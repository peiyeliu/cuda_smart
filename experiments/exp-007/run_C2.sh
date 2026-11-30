#!/bin/bash
# exp-007 C2 (post-hoc): full ChEMBL end to end (SMILES blobs in host memory -> hits), pack/match overlap, H1 settings (d2 1000/8, a0' reference 1000/4), fallback pool 16.
# arms interleaved rep-major, 1 warm-up (exactness vs R3_full on the warm-up) + 3 repeats; pack workers {8,16,22}; d2 without/with the C1 >256-atom GPU path (d2big).
PY=${PY:-python}; OUT=$JOB_OUT; mkdir -p $OUT
nvidia-smi --query-gpu=clocks.sm,power.draw,temperature.gpu --format=csv -l 5 > $OUT/gpu_clocks.csv & LOG=$!
uptime > $OUT/env_load.txt
$PY experiments/exp-007/c2_pipeline.py --packed data/chembl36/packed256 --label C2_full --reps 1+3 --lazy --e2e data/chembl36/chunks --coo --blobs data/chembl36/blobs --perm cost \
  --pack-procs 16 --procs 16 --t4 a0~16:1000:4,d2~8:1000:8,d2~16:1000:8,d2~22:1000:8,d2big~8:1000:8,d2big~16:1000:8,d2big~22:1000:8 --out $OUT 2>&1 | grep -c '^{'
kill $LOG
