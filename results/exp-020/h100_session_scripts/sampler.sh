#!/bin/bash
# sampler.sh OUTDIR LIMIT_BYTES : 1 Hz memory sampler of the run_stage process; kills it above LIMIT anon (cgroup v2; v1 falls back to memory.stat total_rss)
O=$1; LIM=$2; T=$O/memory.tsv; echo -e 'time\tanon\tfile\toom_kill\tmax_events\tmain_pid\tVmRSS_kB\tVmHWM_kB\tworkers' > $T
while true; do
 a=$(awk '/^anon /{print $2}' /sys/fs/cgroup/memory.stat 2>/dev/null); [ -z "$a" ] && a=$(awk '/^total_rss /{print $2}' /sys/fs/cgroup/memory/memory.stat)
 f=$(awk '/^file /{print $2}' /sys/fs/cgroup/memory.stat 2>/dev/null); ok=$(awk '/oom_kill /{print $2}' /sys/fs/cgroup/memory.events 2>/dev/null); mx=$(awk '/^max /{print $2}' /sys/fs/cgroup/memory.events 2>/dev/null)
 pid=$(pgrep -f '^python experiments/runpod_suite/run_stage.py' | head -1); rss=NA; hwm=NA; w=0
 if [ -n "$pid" ]; then rss=$(awk '/VmRSS/{print $2}' /proc/$pid/status); hwm=$(awk '/VmHWM/{print $2}' /proc/$pid/status); w=$(pgrep -P $pid | wc -l); fi
 echo -e "$(date -u +%T)\t$a\t$f\t$ok\t$mx\t$pid\t$rss\t$hwm\t$w" >> $T
 if [ -n "$a" ] && [ "$a" -gt "$LIM" ] && [ -n "$pid" ]; then echo "LIMIT $a $(date -u +%T)" >> $T; kill -9 $pid; fi
 sleep 1
done
