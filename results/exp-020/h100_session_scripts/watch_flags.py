#!/usr/bin/env python3
"""watch_flags.py results.jsonl: standing stop rule (<coordinator> 2026-12-21). Stops the stage (SIGTERM to run_stage.py main process) and writes STOP_FLAGS.txt next to the results when
3 or more consecutive rows are flagged, or more than 10% of a cell's rows are flagged after round 1. Run beside every timed cell (cell.sh starts it)."""
import os, sys, time, json, signal
path = sys.argv[1]; seen = 0; rows = []; consec = 0
def stage_pids():
    out = []
    for p in os.listdir("/proc"):
        if p.isdigit() and int(p) != os.getpid():
            try:
                cl = open(f"/proc/{p}/cmdline", "rb").read().split(b"\0")
                st = open(f"/proc/{p}/stat").read().split(")")[1].split()
                if len(cl) > 2 and cl[0].endswith(b"python") and any(c.endswith(b"run_stage.py") for c in cl[:3]) and st[1] != "1":
                    out.append((int(p), int(st[1])))
            except Exception: pass
    return out
while True:
    time.sleep(5)
    try: lines = [json.loads(l) for l in open(path) if l.strip()]
    except Exception: continue
    runs = [r for r in lines if r.get("arm") and r.get("rep") is not None and not r.get("superseded")]
    if len(runs) == seen: continue
    seen = len(runs); fl = [bool(r.get("flagged")) for r in runs]
    consec = 0; best = 0
    for f in fl: consec = consec + 1 if f else 0; best = max(best, consec)
    arms = len({r["arm"] for r in runs}); after_round1 = len(runs) > arms * 1
    frac = sum(fl) / len(fl)
    if best >= 3 or (after_round1 and frac > 0.10):
        pids = stage_pids(); main = [p for p, pp in pids if not any(q == pp for q, _ in pids)]
        msg = f"STOP {time.strftime('%FT%TZ', time.gmtime())}: rows={len(runs)} flagged={sum(fl)} ({frac:.0%}) max_consecutive={best}; stage pids {main}"
        open(os.path.join(os.path.dirname(path), "STOP_FLAGS.txt"), "w").write(msg + "\n"); print(msg, flush=True)
        for p in main:
            try: os.kill(p, signal.SIGTERM)
            except Exception: pass
        break
