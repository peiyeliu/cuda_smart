#!/bin/bash
# Run a stage in the background with a log, a status file and a time limit. Every call returns well within 25 s (the limit for commands on the pod).
#   detach.sh start  <name> <seconds> -- <command...>   start (refuses when <name> is already running)
#   detach.sh status <name>                              prints status: running | finished <exit> | timeout | failed-to-start | unknown
#   detach.sh tail   <name> [lines]                      last lines of the log
#   detach.sh stop   <name>                              SIGTERM, then SIGKILL after 10 s
# State directory: $CS_RUN_DIR (default ./run_state). status file: <dir>/<name>.status (JSON: state, pid, start, end, exit, limit_s).
D=${CS_RUN_DIR:-run_state}; mkdir -p "$D"; cmd=$1; name=$2
st="$D/$name.status"; log="$D/$name.log"; pidf="$D/$name.pid"
state() { [ -f "$st" ] && sed -n 's/.*"state": "\([a-z-]*\)".*/\1/p' "$st" || echo unknown; }
alive() { [ -f "$pidf" ] && kill -0 "$(cat "$pidf")" 2>/dev/null; }
case "$cmd" in
start)
  limit=$3; shift 4
  if alive; then echo "already running (pid $(cat "$pidf"))"; exit 2; fi
  printf '{"state": "running", "start": %s, "limit_s": %s}\n' "$(date +%s)" "$limit" > "$st"
  setsid bash -c '
    st="$1"; limit="$2"; shift 2
    timeout --signal=TERM --kill-after=10 "$limit" "$@"; rc=$?
    s=finished; [ $rc -eq 124 ] || [ $rc -eq 137 ] && s=timeout
    printf "{\"state\": \"%s\", \"exit\": %s, \"end\": %s}\n" "$s" "$rc" "$(date +%s)" > "$st"
  ' _ "$st" "$limit" "$@" > "$log" 2>&1 < /dev/null &
  echo $! > "$pidf"; disown; echo "started $name pid $(cat "$pidf")";;
status) if alive; then echo "running"; else state; fi; [ -f "$st" ] && cat "$st";;
tail) tail -n "${3:-30}" "$log";;
stop) if alive; then p=$(cat "$pidf"); kill -TERM -- -"$p" 2>/dev/null || kill -TERM "$p"; sleep 1; echo "stop sent"; else echo "not running"; fi;;
*) echo "usage: detach.sh start|status|tail|stop <name> ..." >&2; exit 64;;
esac
