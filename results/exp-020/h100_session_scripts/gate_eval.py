#!/usr/bin/env python3
"""gate_eval.py gpu_smi.csv results.jsonl: pass rule of <coordinator> (2026-12-21) for the two-minute load gate.
PASS needs all of: in the last 90 s of the load no sample with any of the bits 0x4 0x8 0x20 0x40 0x80; max temperature <= 80 C;
SM clock within 5% of its median (all load samples of the last 90 s); the result rows exact and none flagged. Prints a verdict and the numbers."""
import sys, json, statistics
rows = []
for l in open(sys.argv[1]):
    p = l.strip().split(", ")
    if len(p) >= 7 and p[0][:1].isdigit():
        rows.append(dict(t=p[0], sm=float(p[1].split()[0]), temp=float(p[3]), util=float(p[5].split()[0]), reasons=int(p[6], 16)))
busy = [i for i, r in enumerate(rows) if r["util"] > 50]
if not busy: print("FAIL: no load samples"); sys.exit(1)
load = rows[busy[0]:busy[-1] + 1]; last = load[-90:]
BITS = 0x4 | 0x8 | 0x20 | 0x40 | 0x80
bad = [r for r in last if r["reasons"] & BITS]
tmax = max(r["temp"] for r in load); tlast = max(r["temp"] for r in last)
med = statistics.median(r["sm"] for r in last); dev = max(abs(r["sm"] - med) / med for r in last)
res = [json.loads(x) for x in open(sys.argv[2])] if len(sys.argv) > 2 else []
run = [x for x in res if x.get("arm")]
exact = all(x.get("ok") for x in run) and run != []; flagged = sum(1 for x in run if x.get("flagged"))
ok = [not bad, tmax <= 80, dev <= 0.05, exact, flagged == 0]
print(f"load_samples={len(load)} last90={len(last)} bad_bit_samples={len(bad)} tmax={tmax:.0f}C (last90 {tlast:.0f}C) sm_median={med:.0f}MHz max_dev={dev*100:.1f}% rows={len(run)} exact={exact} flagged={flagged}")
print("VERDICT:", "PASS" if all(ok) else "FAIL", dict(zip(["no_bits", "tmax<=80", "clock<=5%", "exact", "0_flagged"], ok)))
