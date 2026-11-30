#!/bin/bash
# exp-011 task-size rule (one jobrunner job, quiet machine): tune.py on perm1_100k
PY=${PY:-python}
export NVCC=${NVCC:-nvcc}
$PY experiments/exp-011/quiet_start.py || exit 1
uptime; jobrunner jobs
$PY experiments/exp-011/tune.py; rc=$?
uptime; jobrunner jobs; exit $rc
