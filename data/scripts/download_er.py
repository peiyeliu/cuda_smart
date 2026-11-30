#!/usr/bin/env python
"""E&R reduced benchmark set (substructure benchmark of Ehrlich & Rarey 2012, as distributed by SIGMo, De Caro et al. 2025).

  python data/scripts/download_er.py --out data/er

Source:  https://github.com/antonio-decaro/SIGMo at the pinned commit b470d3c0c79c8f5f6e9f88284ea5cbdfba435643 (files data/query.smarts, data/data.smarts)
Terms:   SIGMo repository: Apache-2.0 (https://github.com/antonio-decaro/SIGMo/blob/b470d3c0c79c8f5f6e9f88284ea5cbdfba435643/LICENSE). Only these two data files are used;
         the data derive from Ehrlich & Rarey (2012): cite both. This is the *reduced* set (no single-atom queries), not comparable with the E&R paper's timings.
Expected SHA-256: query.smarts 80e009e666f5a8963bf817d011b3e9bf7d2c2531f220f03d9d7edbd4d014ed74 (619 lines); data.smarts 04371f727968fa6785965ecd829e5e2e819c23e20b7e9f92e8db380c65622c32 (114,901 lines)."""
import argparse, hashlib, os, sys, urllib.request

COMMIT = "b470d3c0c79c8f5f6e9f88284ea5cbdfba435643"
FILES = {"query.smarts": "80e009e666f5a8963bf817d011b3e9bf7d2c2531f220f03d9d7edbd4d014ed74", "data.smarts": "04371f727968fa6785965ecd829e5e2e819c23e20b7e9f92e8db380c65622c32"}

def fetch(out="data/er", quiet=False):
    os.makedirs(out, exist_ok=True)
    for name, sha in FILES.items():
        p = os.path.join(out, name)
        if not os.path.exists(p):
            url = "https://raw.githubusercontent.com/antonio-decaro/SIGMo/%s/data/%s" % (COMMIT, name)
            if not quiet: print("downloading", url)
            urllib.request.urlretrieve(url, p)
        got = hashlib.sha256(open(p, "rb").read()).hexdigest()
        if got != sha: sys.exit("%s: checksum mismatch (got %s, expected %s)" % (p, got, sha))
    return out

if __name__ == "__main__":
    ap = argparse.ArgumentParser(); ap.add_argument("--out", default="data/er"); a = ap.parse_args()
    print("E&R data: SIGMo repo (Apache-2.0) at", COMMIT, "; derived from Ehrlich & Rarey 2012 - cite both"); fetch(a.out); print("ok: checksums match")
