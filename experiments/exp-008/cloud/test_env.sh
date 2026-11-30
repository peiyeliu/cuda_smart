#!/usr/bin/env bash
# static check of run_validation.sh (no GPU, no run): the build / run environment must be exported before the first step and written to the
# manifest. Guards against the fault of cloud run 2, attempt 1 (the export line had been cut: the JIT library was built for sm_120 on an H100).
# usage: test_env.sh [run_validation.sh]   exit 1 on any failure.
f=${1:-$(cd "$(dirname "$0")" && pwd)/run_validation.sh}; [ -f "$f" ] || f=$(cd "$(dirname "$0")/../../.." && pwd)/run_validation.sh
fail=0; first=$(grep -nE '^(must|step) ' "$f" | head -1 | cut -d: -f1)
ok() { echo "ok   $1"; }; bad() { echo "FAIL $1"; fail=1; }
for v in 'CUDA_SMARTS_CUDA_ARCH=sm_$ARCH' 'CUDA_SMARTS_NATIVE=1' 'XDG_CACHE_HOME=$ROOT/cache' 'PYTHONWARNINGS=ignore'; do
  n=$(grep -nE '^export ' "$f" | grep -F -- "$v" | head -1 | cut -d: -f1)
  if [ -n "$n" ] && [ -n "$first" ] && [ "$n" -lt "$first" ]; then ok "exported before the first step: $v"; else bad "not exported before the first step: $v"; fi
  name=${v%%=*}
  if grep -q "env_$name=" "$f"; then ok "written to manifest.txt: $name"; else bad "not written to manifest.txt: $name"; fi
done
exit $fail
