#!/bin/bash
# exp-011: partial gate G0 re-run after the fix of the Python-extras scheduling (stream_native._side_extras), untimed, one job
# (--gpus 1 --cpus 22): item 5 for the workloads that use the Python extras (W1b, W1b-default) at the sessions' task size (4 per chunk),
# full ChEMBL + edge100k, and pytest with both packers. memory.log: free -m every 2 s (peak memory use of the run).
PY=${PY:-python}; D=experiments/exp-011; OUT=$JOB_OUT; mkdir -p $OUT/gate; rc=0
export NVCC=${NVCC:-nvcc}
( while true; do echo "$(date '+%F %T') $(free -m | awk '/^Mem/{u=$3; a=$7} /^Swap/{s=$3} END{print "used_MB", u, "available_MB", a, "swap_used_MB", s}')"; sleep 2; done ) > $OUT/memory.log & MON=$!
trap "kill $MON 2>/dev/null" EXIT
echo "== digests $(date '+%F %T')"; $PY $D/gate.py digests --workloads w1b,w1b_default --tasks 4 || rc=1
echo "== tests $(date '+%F %T')"; bash $D/run_gate.sh tests || rc=1
echo "== done $(date '+%F %T') rc=$rc"; exit $rc
