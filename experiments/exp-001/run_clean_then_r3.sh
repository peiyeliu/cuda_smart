#!/bin/bash
# sequential: clean R1/R2 (1 proc) then R3 supported-subset (22 procs); machine must be quiet
set -e
bash experiments/exp-001/run_r1r2_clean.sh
${PY:-python} experiments/exp-001/rdkit_baselines.py --mode R3 --data sub100k --repeats 6 --procs 22 --tag supported_subset --subset-file data/chembl36/gt/supported_ids.npy --save-hits data/chembl36/gt/R3_supported.npz
