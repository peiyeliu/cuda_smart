#!/bin/bash
# exp-011: peak memory of our native-packer arms at the sessions' settings on full ChEMBL (250k chunks), one run per workload x arm
# (harness_session.py, process-tree peak RSS / PSS in runs_mem rows of runs.jsonl; digests against the X0 references). Not a timing:
# wall values of this job are not cited. One job: --gpus 1 --cpus 22.
set -e
PY=${PY:-python}; D=experiments/exp-011
export NVCC=${NVCC:-nvcc}
$PY $D/quiet_start.py
$PY $D/harness_session.py --session X1a --config $D/step0_config.json --out $JOB_OUT --workloads w1b,w1b_default,w1a,nc,w2 --arms G_new,CE_new \
    --files "data/exp010/corpus/chembl_*.smi" --ref research/results/exp-010/exp-010-20261126-174739-7l3v/gate/ref_chembl.json --reps 0 --warmup 1 --no-extra-reps --tag _mem
