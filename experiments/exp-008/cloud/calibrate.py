#!/usr/bin/env python
"""exp-008 v3 calibration (about 30 s): is U the number of cores we really get? U busy processes must reach >= 0.9 U CPU-seconds per wall
second, and 2 U busy processes must not reach more than 1.15 U. usage: calibrate.py U out.json ; exit 0 pass, 3 fail."""
import json, multiprocessing as mp, os, sys, time

SECONDS = 12.0


def busy(args):
    start, end = args
    while time.monotonic() < start:
        time.sleep(0.01)
    c = time.process_time()
    while time.monotonic() < end:
        sum(range(2000))
    return time.process_time() - c


def rate(n):
    with mp.get_context("fork").Pool(n) as pool:
        start = time.monotonic() + 2.0
        used = pool.map(busy, [(start, start + SECONDS)] * n, chunksize=1)
    return sum(used) / SECONDS


U, out = int(sys.argv[1]), sys.argv[2]
r1, r2 = rate(U), rate(2 * U)
res = dict(U=U, sched_getaffinity=len(os.sched_getaffinity(0)), cores_used_with_U=r1, cores_used_with_2U=r2, need_U_at_least=0.9 * U, need_2U_at_most=1.15 * U,
           passed=bool(r1 >= 0.9 * U and r2 <= 1.15 * U), seconds_per_phase=SECONDS, loadavg=os.getloadavg())
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res))
sys.exit(0 if res["passed"] else 3)
