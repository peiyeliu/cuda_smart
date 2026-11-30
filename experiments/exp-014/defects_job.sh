#!/usr/bin/env bash
# exp-014 (a)-(c) in both environments, fresh processes. usage: defects_job.sh [extra defects.py args]
set -euo pipefail
cd "$(dirname "$0")/../.."
export CUDA_SMART_ROOT=$PWD
out=${JOB_OUT:?}
for env in cuda_smart cs_nvmain; do
  mkdir -p "$out/$env"; echo "=== $env"; date -u +%FT%TZ
  timeout -k 30 3600 "$HOME/anaconda3/envs/$env/bin/python" experiments/exp-014/defects.py "$out/$env" "$@"
done
date -u +%FT%TZ
