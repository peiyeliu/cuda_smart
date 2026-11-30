#!/usr/bin/env python
"""exp-015 Step 0: every (kernel arm, requested warps) recorded in research/results, checked against launch_match's accepted values.
usage (repo root): python experiments/exp-015/audit_fallback.py"""
import collections, glob, json, re
MODE = dict(a1=1, a0=0, a0p=10, b=2, c=3, d=4, d_nofilter=5, d2=6, d2_nofilter=7, b2=8, c2=9, b2g=11, b2nd=12, b2ndsl=12, d2big=6, b2big=13)
def accepted(m): return {1, 2, 4, 8} if m == 1 else {4, 8, 16}
seen = collections.Counter(); where = collections.defaultdict(set)
def walk(o, f):
    if isinstance(o, dict):
        if isinstance(o.get("warps"), (int, str)) and str(o["warps"]).isdigit():
            arm = next((str(o[k]) for k in ("kmode", "arm", "mode") if isinstance(o.get(k), str) and re.split(r"[+@~ ]", o[k].replace("pipeline_", ""))[0] in MODE), None)
            if arm is None: arm = "?" + ",".join(str(o.get(k)) for k in ("kmode", "arm", "mode"))
            else: arm = re.split(r"[+@~ ]", arm.replace("pipeline_", ""))[0]
            seen[(arm, int(o["warps"]))] += 1; where[(arm, int(o["warps"]))].add(f)
        for v in o.values(): walk(v, f)
    elif isinstance(o, list):
        for v in o: walk(v, f)
files = glob.glob("research/results/**/*.json", recursive=True) + glob.glob("research/results/**/*.jsonl", recursive=True) + glob.glob("research/results/**/*.log", recursive=True)
for f in files:
    for line in ([open(f, errors="replace").read()] if f.endswith(".json") else open(f, errors="replace")):
        if '"warps"' not in line: continue
        try: walk(json.loads(line), f)
        except json.JSONDecodeError: pass
for (arm, w), n in sorted(seen.items()):
    m = MODE.get(arm)
    flag = "UNKNOWN ARM" if m is None else ("ok" if w in accepted(m) else "FALLBACK")
    fs = sorted(where[(arm, w)])
    print("%-34s warps %2d rows %5d files %3d %s%s" % (arm, w, n, len(fs), flag, "" if flag == "ok" else "  e.g. " + " ".join(fs[:3])))
