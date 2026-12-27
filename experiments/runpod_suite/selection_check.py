#!/usr/bin/env python
"""Checks the vectorised truth selection and its cache against the numbers rc2 recorded (before they are used by a stage): for each cell the selection is made with the cache off, then as a cache miss
(written), then as a cache hit; the pair count and the sorted SHA-256 of each must equal --expect (from the rc2 R1 records). Any difference: exit 1 (keep rc2's loader).
usage: selection_check.py --truth-dir DIR --data-dir DIR --cache-dir DIR --expect chembl_full:union1155=18301565:4c8321f8... [--expect chembl_100k_seed0:union1155=N:SHA ...] --out check.json
(the SHA may be abbreviated: it is compared as a prefix)"""
import argparse, json, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import common as C, truth_store as T  # noqa: E402
from run_stage import load_inputs  # noqa: E402


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--truth-dir", required=True); ap.add_argument("--data-dir", default=C.DATA); ap.add_argument("--cache-dir", required=True)
    ap.add_argument("--expect", action="append", required=True); ap.add_argument("--out", required=True); ap.add_argument("--datasets-config", default=os.path.join(HERE, "configs", "datasets.json")); a = ap.parse_args()
    dcfg = json.load(open(a.datasets_config)); res, bad = [], 0
    for e in a.expect:
        name, want = e.split("="); ds, ps = name.split(":"); n_want, sha_want = want.split(":"); smi, pats, _, _ = load_inputs(dict(dataset=ds, patterns=ps), dcfg, False, a.data_dir)
        for mode, cache in (("off", False), ("miss", True), ("hit", True)):
            t0 = time.perf_counter(); r, c, info = T.find_truth(a.truth_dir, smi, pats, lazy=False, cache=cache, cache_dir=a.cache_dir); dt = time.perf_counter() - t0
            sha = C.pairs_sha256(r, c); ok = len(r) == int(n_want) and sha.startswith(sha_want) and (cache is False or info.get("cache") == mode)
            bad += not ok; res.append(dict(cell=name, mode=mode, pairs=int(len(r)), sha256=sha, expected_pairs=int(n_want), expected_sha_prefix=sha_want, seconds=round(dt, 1), cache=info.get("cache"), ok=bool(ok)))
            print(res[-1], flush=True); del r, c
    json.dump(dict(results=res, all_ok=not bad), open(a.out, "w"), indent=1); return 1 if bad else 0


if __name__ == "__main__":
    sys.exit(main())
