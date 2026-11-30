#!/bin/bash
# F3 CPU M-sweep: cpu-c2 and cpu-d2, 16 threads, seed-0 100k, 1+3, same nested sub-catalogs as T7 (P=1155 ids kept). No exactness compare (done in F1/E3).
PY=${PY:-python}; S=experiments/exp-004/cpu_pipeline.py; O=research/results/exp-004/cpu_F3; mkdir -p $O
run() { $PY $S --packed data/chembl36/packed256_100k --sub100k --reps 1+3 --procs 16 --arms cpu-c2:16,cpu-d2:16 --no-compare --catalog $1 --label $2 --out $O --tag F3 | grep -c arm; }
run experiments/exp-003/catalog/catalog_v2.npz M1155_d0
for M in 10 30 100 300 1000; do for d in 0 1 2 3 4; do run experiments/exp-003/catalog/msweep/catalog_v2_M${M}_d${d}.npz M${M}_d${d}; done; done
