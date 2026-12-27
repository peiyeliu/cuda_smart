#!/usr/bin/env python
"""Writes fingerprint.json into a stored truth folder, once (on the CPU pod, or on a GPU pod's own copy): the order-free fingerprint (common.pairs_fingerprint) of the stored pairs, after
verifying their sorted SHA-256 against counts.json (a mismatch writes nothing and exits 1). run_stage.py uses it so that a cell that IS the stored truth does not hold the truth in memory.
usage: truth_fingerprint.py --truth-dir DIR [--folder NAME ...]      (default: every folder of DIR with pairs.npz and counts.json)"""
import argparse, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import common as C  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--truth-dir", required=True); ap.add_argument("--folder", action="append", default=[]); a = ap.parse_args(); rc = 0
    names = a.folder or sorted(d for d in os.listdir(a.truth_dir) if os.path.exists(os.path.join(a.truth_dir, d, "pairs.npz")) and os.path.exists(os.path.join(a.truth_dir, d, "counts.json")))
    for n in names:
        p = os.path.join(a.truth_dir, n); cnt = json.load(open(os.path.join(p, "counts.json"))); z = np.load(os.path.join(p, "pairs.npz")); r, c = C.narrow(z["rows"]), C.narrow(z["cols"]); del z
        sha = C.pairs_sha256(r, c)
        if sha != cnt["sha256"] or len(r) != int(cnt["n_pairs"]): print("MISMATCH %s: pairs.npz sha256 %s != counts.json %s" % (n, sha, cnt["sha256"])); rc = 1; continue
        fp = C.pairs_fingerprint(r, c); tmp = os.path.join(p, "fingerprint.json.tmp")
        json.dump(dict(sha256=sha, n_pairs=int(len(r)), fingerprint=list(fp), definition="common.pairs_fingerprint: (n, sum of mix1, sum of mix2) mod 2**64 over the (row << 32 | column) keys"), open(tmp, "w"), indent=1); os.replace(tmp, os.path.join(p, "fingerprint.json"))
        print("%s: fingerprint written (%d pairs, sha256 verified)" % (n, len(r)))
    return rc


if __name__ == "__main__":
    sys.exit(main())
