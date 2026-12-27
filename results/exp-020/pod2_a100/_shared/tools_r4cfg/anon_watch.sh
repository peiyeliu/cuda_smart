#!/bin/bash
# usage: anon_watch.sh OUTDIR LIMIT_GIB STAGE_PID_PATTERN_FILE ; reads cgroup anon every 5 s, logs running max per minute, stops the stage cleanly at the limit
O=$1; LIM=$2; PIDF=$3; mx=0; n=0
while true; do
  v=$(grep '^total_rss ' /sys/fs/cgroup/memory/memory.stat | cut -d' ' -f2); g=$(( v / 1073741824 )); gf=$(awk -v v=$v 'BEGIN{printf "%.2f", v/1073741824}')
  if [ $v -gt $mx ]; then mx=$v; fi
  n=$((n+1)); if [ $((n % 12)) -eq 0 ]; then echo "$(date -u +%FT%TZ) max_anon_gib=$(awk -v v=$mx 'BEGIN{printf "%.2f", v/1073741824}') now=$gf" >> $O/anon_max.log; mx=0; fi
  if [ $v -ge $(( LIM * 1073741824 )) ]; then echo "$(date -u +%FT%TZ) STOP anon_gib=$gf limit=$LIM" >> $O/anon_watch_STOP.txt; kill -TERM $(cat $PIDF) 2>/dev/null; sleep 5; pkill -TERM -f "$(cat $O/.stagepat)" ; exit 0; fi
  sleep 5
done
