#!/usr/bin/env bash
# withlogs.sh <dir> <command...>: run the command with a 1 s GPU clock / power log and a 10 s load / per-CPU log in <dir>
d=$1; shift; mkdir -p "$d"; here=$(dirname "$0")
nvidia-smi -i 0 --query-gpu=timestamp,clocks.sm,clocks.mem,power.draw,power.limit,temperature.gpu,utilization.gpu,memory.used --format=csv -l 1 >> "$d/gpu_clocks_1s.csv" & G=$!
"$PY" "$here/monitor.py" "$d/load_cpu_10s.jsonl" & M=$!
"$@"; rc=$?
kill $G $M 2>/dev/null; wait $G $M 2>/dev/null
exit $rc
