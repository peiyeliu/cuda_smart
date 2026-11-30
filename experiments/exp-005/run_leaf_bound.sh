#!/bin/bash
PY=${PY:-python}; P=experiments/exp-004/cpu_pipeline.py; O=research/results/exp-005/cpu_leaf; mkdir -p $O
ARMS=cpu-b2:22,cpu-b2-nodedup:22,cpu-b2-nodedup-leaf:22
$PY $P --packed data/chembl36/packed256_100k --sub100k --label seed0_100k --reps 1+5 --procs 22 --arms $ARMS --no-compare --out $O --tag LEAF_100k
$PY $P --packed data/chembl36/packed256 --label full --reps 1+2 --procs 22 --arms $ARMS --no-compare --out $O --tag LEAF_full
