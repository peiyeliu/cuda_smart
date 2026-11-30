#!/bin/bash
# exp-016 (one jobrunner job): run.sh [--smoke]
# job: jobrunner job run --exp exp-016 --owner <name> --gpus 1 --cpus 22 --mem 24 -- timeout 21600 bash experiments/exp-016/run.sh
set -e
PY=${PY:-python}
export NVCC=${NVCC:-nvcc}
$PY experiments/exp-011/quiet_start.py
$PY experiments/exp-016/session.py "$@"
