#!/usr/bin/env python3
"""smi_summary.py gpu_smi.csv -> one line: samples, reason counts, max temperature, SM clock range, power range (columns of cell.sh's nvidia-smi log)."""
import sys, collections
rows = [l.strip().split(", ") for l in open(sys.argv[1]) if l[:1].isdigit()]
if not rows: print("no samples"); sys.exit(0)
c = collections.Counter(r[6] for r in rows)
t = [float(r[3]) for r in rows]; sm = [float(r[1].split()[0]) for r in rows]; pw = [float(r[4].split()[0]) for r in rows if r[4][:1].isdigit()]
busy = [float(r[1].split()[0]) for r in rows if float(r[5].split()[0]) > 50]
thermal = sum(n for k, n in c.items() if int(k, 16) & 0x68)
print(f"n={len(rows)} reasons={dict(c)} thermal_samples(0x20|0x40|0x08)={thermal} tmax={max(t):.0f}C sm_all={min(sm):.0f}-{max(sm):.0f}MHz sm_busy_min={min(busy) if busy else 'na'} power={min(pw):.0f}-{max(pw):.0f}W")
