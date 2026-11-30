#!/bin/bash
# exp-010: run in the background after submitting a session; returns as soon as a run fails, a digest differs (talus T expected to differ) or the job ends.
# usage: watch_session.sh <job-id> [number of problem lines already seen]
J=$1; SEEN=${2:-0}; L=research/results/exp-010/logs/$J.log
while :; do
  P=$(grep -E " exit -?[1-9][0-9]* wall|digest_ok False|not quiet|Traceback|^session .* done" "$L" 2>/dev/null | grep -vE " T +exit 0 |failed/mismatch 0, quiet True")
  n=$(printf '%s' "$P" | grep -c .)
  if [ "$n" -gt "$SEEN" ]; then echo "$n problem/end lines:"; echo "$P" | tail -8; exit 0; fi
  if grep -q "^\[jobrunner\] job $J exit code" "$L" 2>/dev/null; then echo "job ended"; tail -5 "$L"; exit 0; fi
  sleep 60
done
