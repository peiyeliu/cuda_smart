#!/bin/bash
# exp-015 check 5 (one jobrunner job, quiet machine: --gpus 1 --cpus 22): run_smoke.sh <pre-cleanup git rev>
set -e
PY=${PY:-python}; export NVCC=${NVCC:-nvcc}
$PY experiments/exp-011/quiet_start.py
$PY experiments/exp-015/smoke_timing.py $1 $JOB_OUT
