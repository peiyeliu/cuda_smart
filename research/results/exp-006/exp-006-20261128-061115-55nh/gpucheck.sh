#!/bin/bash
# fresh-clone check, GPU part (rules 1 and 3): GPU tests against the installed package, then the adapter smoke test; run through jobrunner job run
S=$1; cd $S/fresh || exit 1; set -o pipefail; rc=0; export PYTHONNOUSERSITE=1
git log --oneline -1
echo "=== GPU/slow tests, installed package"
$S/env_cuda/bin/python -m pytest -o pythonpath= -m "gpu or slow" tests -q -rs -p no:warnings 2>&1 | tail -25 || rc=1
echo "=== adapters_smoke.py (env_exp010; native libraries built from the clone into an empty cache)"
export XDG_CACHE_HOME=$S/cache NVCC=$S/env_cuda/bin/nvcc PATH=$S/env_cuda/bin:$PATH
$S/env_exp010b/bin/python experiments/exp-010/adapters_smoke.py 1000 2>&1 | grep -E "^(w|nc|SMOKE)|Error|error" | cut -c1-230 || rc=1
echo "built:"; find $S/cache -name '*.so' | sed "s#$S/##"
echo "GPUCHECK rc=$rc"; exit $rc
