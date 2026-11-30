#!/usr/bin/env python
"""exp-010: run at the start of a queued session. Waits up to 10 min for leftover processes of the exp-010 environment (interpreter under envs/cs_exp010, e.g.
orphaned pool workers of a failed session) other than this process and its parents; exit 1 if they remain. (Other running jobrunner jobs are refused by the driver.)"""
import sys, time, psutil
def stray():
    me = psutil.Process(); mine = {me.pid} | {p.pid for p in me.parents()}; out = []
    for p in psutil.process_iter():
        try:
            if p.pid not in mine and "envs/cs_exp010/" in p.exe(): out.append(p.pid)
        except (psutil.Error, OSError): pass
    return out
for i in range(61):
    s = stray()
    if not s: print("quiet start: no leftover processes; load %.2f %.2f %.2f" % psutil.getloadavg()); sys.exit(0)
    print("waiting: leftover processes", s[:10], flush=True); time.sleep(10)
sys.exit("not quiet: leftover processes %s" % s[:10])
