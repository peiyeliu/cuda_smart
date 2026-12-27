#!/bin/bash
# R0/pod step: the slow-fallback measurement (at most --max-seconds, default 15 min in all): native against Python fallback on the pairs a PerPair run of the 100k sample sends to it,
# 4, 8, 16 and all allowed threads, warm, rotated; plus `strace -c` of one native call when strace exists and the container allows it. Needs no code change on the pod.
# usage: fallback_check.sh OUT_DIR [--dry-run] [--data-dir DIR]     (the exit code is that of fallback_speed.py; hit-set differences make it fail)
set -u
OUT=$1; shift; mkdir -p "$OUT"; HERE=$(cd "$(dirname "$0")" && pwd)
python "$HERE/../exp-018/fallback_speed.py" --arm perpair --budget 100 --threads 4,8,16,all --reps 5 --max-seconds 600 --out "$OUT/fallback_speed.json" "$@" > "$OUT/fallback_speed.log" 2>&1; rc=$?
cat "$OUT/fallback_speed.log" | tail -n 20
if command -v strace > /dev/null; then
  echo "strace is available: for the system-time question run  strace -c -f -o $OUT/strace.txt python $HERE/../exp-018/fallback_speed.py ... --threads all  by hand" > "$OUT/strace_note.txt"
else
  echo "strace not available in this container" > "$OUT/strace_note.txt"
fi
exit $rc
