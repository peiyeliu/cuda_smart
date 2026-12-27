#!/usr/bin/env python
"""Peak memory of the exactness comparison of a stage (common.pairs_sha256 of an arm's pairs and of the truth) as a function of the number of pairs, measured on synthetic sorted-random pair lists
of increasing size and extrapolated linearly to the 929 million pairs of full ChEMBL x 7,605 patterns (no full dataset is needed). Method: a fresh process builds rows and columns as int64 (what run_stage holds
for an arm's result), then calls pairs_sha256; the peak resident set (ru_maxrss) minus the resident set before the call is the call's own peak. The old definition (stack + lexsort) is measured the same way for comparison.
  mem_probe.py --n 5e6,1e7,2e7,4e7 [--json OUT]   prints bytes per pair and the projection for 929e6 pairs"""
import argparse, hashlib, json, os, resource, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)


def old_sha(rows, cols):
    a = np.stack([np.asarray(rows, np.int64), np.asarray(cols, np.int64)], 1); a = a[np.lexsort((a[:, 1], a[:, 0]))]; return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def child(n, which):
    import common as C
    rng = np.random.default_rng(0); rows = np.sort(rng.integers(0, 2_850_000, n)).astype(np.int64); cols = rng.integers(0, 7605, n).astype(np.int64)
    base = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    h = (C.pairs_sha256 if which == "new" else old_sha)(rows, cols)
    peak = resource.getrusage(resource.RUSAGE_SELF).ru_maxrss * 1024
    print(json.dumps(dict(n=n, which=which, base=base, peak=peak, extra=peak - base, extra_per_pair=(peak - base) / n, sha=h)))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--n", default="5e6,1e7,2e7,4e7"); ap.add_argument("--json"); ap.add_argument("--child", nargs=2); a = ap.parse_args()
    if a.child: child(int(float(a.child[0])), a.child[1]); return
    out = []
    for n in a.n.split(","):
        for which in ("new", "old"):
            r = subprocess.run([sys.executable, __file__, "--child", n, which], capture_output=True, text=True, check=True); out.append(json.loads(r.stdout.strip().splitlines()[-1]))
    for n in sorted({x["n"] for x in out}):
        d = {x["which"]: x for x in out if x["n"] == n}; assert d["new"]["sha"] == d["old"]["sha"]      # same checksum by both definitions
    big = 929e6
    for which in ("new", "old"):
        m = max(x["extra_per_pair"] for x in out if x["which"] == which); print("%s: peak extra %.1f bytes per pair -> %.1f GB extra for 929e6 pairs, plus %.1f GB for the arrays themselves (rows + cols int64)" % (which, m, m * big / 1e9, 16 * big / 1e9))
    if a.json: json.dump(out, open(a.json, "w"), indent=1)


if __name__ == "__main__":
    main()
