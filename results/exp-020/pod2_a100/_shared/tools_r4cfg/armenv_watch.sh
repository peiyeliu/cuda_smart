#!/bin/bash
# every 5 s: for each running harness_arm.py process, once per pid, log arm name, workload, size, whether LD_PRELOAD holds the cs libstdc++ and whether that library is mapped
O=$1; : > $O/arm_env_check.log; seen=" "
while true; do
 for p in $(pgrep -f 'harness_ar[m].py'); do
  case "$seen" in *" $p "*) continue;; esac
  c=$(tr '\0' ' ' < /proc/$p/cmdline 2>/dev/null) || continue
  case "$c" in *harness_arm.py*) ;; *) continue;; esac
  pre=$(tr '\0' '\n' < /proc/$p/environ 2>/dev/null | grep -c '^LD_PRELOAD=.*env/cs/lib/libstdc++.so.6'); mp=$(grep -c 'env/cs/lib/libstdc++.so.6' /proc/$p/maps 2>/dev/null)
  echo "$(date -u +%T) pid=$p exe=$(readlink /proc/$p/exe) preload=$pre libstdcxx_mapped=$mp $(echo "$c" | grep -o -- '--workload [a-z0-9_]* --arm [A-Za-z0-9_-]*\|--first [0-9]*' | tr '\n' ' ')" >> $O/arm_env_check.log
  seen="$seen$p "
 done; sleep 5
done
