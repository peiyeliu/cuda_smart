#!/bin/bash
# T7 M-sweep: arms a0' (1e3,w4) and d2 (1e3,w8) at fixed tuned configs on seed-0 100k, nested sub-catalogs M x draws (+ M=1155 once). Logs kept short.
PY=${PY:-python}
OUT=research/results/exp-003/T7; mkdir -p $OUT
run() { $PY experiments/exp-003/t_pipeline.py --packed data/chembl36/packed256_100k --sub100k --reps 1+3 --no-compare --perm cost --t4 a0:1000:4,d2:1000:8 --catalog $1 --label $2 --out $OUT 2>&1 | grep -c '^{' ; }
run experiments/exp-003/catalog/catalog_v2.npz M1155_d0
for M in 10 30 100 300 1000; do for d in 0 1 2 3 4; do run experiments/exp-003/catalog/msweep/catalog_v2_M${M}_d${d}.npz M${M}_d${d}; done; done
