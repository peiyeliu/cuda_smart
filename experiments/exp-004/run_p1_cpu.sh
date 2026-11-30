#!/bin/bash
# P1 CPU rows: cpu-c2/cpu-d2 at 16 and 22 threads, interleaved, 1 warm-up + 3 timed; catalogs PAINS (480) and union (1155); data ZINC-10M (W1, 250k-mol chunks, 14 GB host-resident) and ChEMBL full.
# Unpinned (mixed P/E cores), quiet machine, no exactness compare here (exactness: F1 / Zg / E2). Wall = engine + decode + (empty) fallback tail; chunk load reported separately.
PY=${PY:-python}; S=experiments/exp-004/cpu_pipeline.py; O=research/results/exp-004/cpu_P1; mkdir -p $O; uptime >> $O/env_load.txt
ARMS=cpu-c2:16,cpu-d2:16,cpu-c2:22,cpu-d2:22
for cat in pains union; do
  C=experiments/exp-003/catalog/catalog_v2.npz; [ $cat = pains ] && C=experiments/exp-003/catalog/catalog_v2_pains.npz
  $PY $S --packed data/zinc/packed256 --label zinc10m_$cat --reps 1+3 --procs 22 --arms $ARMS --no-compare --catalog $C --out $O --tag P1_zinc_$cat
  $PY $S --packed data/chembl36/packed256 --label chembl_full_$cat --reps 1+3 --procs 22 --arms $ARMS --no-compare --catalog $C --out $O --tag P1_chembl_$cat
done
