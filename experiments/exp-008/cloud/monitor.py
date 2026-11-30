#!/usr/bin/env python
"""every 10 s: time, load average, utilisation of each CPU (percent, /proc/stat) as one JSON line. usage: monitor.py out.jsonl (runs until killed)"""
import json, os, sys, time


def read():
    d = {}
    for l in open("/proc/stat"):
        if l.startswith("cpu") and l[3].isdigit():
            f = l.split(); v = list(map(int, f[1:9])); d[int(f[0][3:])] = (sum(v), v[3] + v[4])
    return d


last = read()
while True:
    time.sleep(10); now = read()
    util = [round(100 * (1 - (now[i][1] - last[i][1]) / max(1, now[i][0] - last[i][0]))) for i in sorted(now)]
    with open(sys.argv[1], "a") as f:
        f.write(json.dumps(dict(ts=time.time(), loadavg=os.getloadavg(), cpu_util_percent=util)) + "\n")
    last = now
