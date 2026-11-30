#!/bin/bash
# E&R GPU exactness re-run after the fallback-queries fix (the T2 E&R rows used the ChEMBL union SMARTS list in the RDKit fallback workers; 6 escaped pairs were answered with wrong patterns)
PY=${PY:-python}; OUT=research/results/exp-005/ER_rerun; mkdir -p $OUT
$PY experiments/exp-003/t_pipeline.py --packed data/er/packed256 --catalog data/er/catalog_v2_er.npz --queries data/er/query.smarts --pat-mask data/er/supported_ids.npy --gt data/er/gt/R3_er.npz --blobs data/er/blobs --coo --label ER_rerun --reps 1+5 --perm cost --t4 a0:1000:4,c2:300:8,d2:1000:8,b2:300:8 --out $OUT 2>&1 | grep -c '^{'
