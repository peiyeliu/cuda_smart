#!/bin/bash
# exp-010 C4 exactness gate of arm P-ee (early-exit rd_filters pool): untimed; per-chunk output digests vs the library's (X0 job ...174739-7l3v references), edge100k and full ChEMBL 36.
set -e
PY=${PY:-python}; G=research/results/exp-010/exp-010-20261126-174739-7l3v/gate; C=data/exp010/corpus; rc=0
S="$PY experiments/exp-010/harness_session.py --session gatePee --config experiments/exp-010/step0_config.json --workloads w1b --arms P-ee --no-quiet-check --warmup 0 --reps 1 --no-extra-reps --out $JOB_OUT"
$S --files "$C/edge.smi" --ref $G/ref_edge.json --tag _edge || rc=1
$S --files "$C/chembl_*.smi" --ref $G/ref_chembl.json --tag _chembl || rc=1
exit $rc
