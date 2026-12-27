#!/usr/bin/env python
"""The ZINC20 audit sample of the RunPod suite (R8): 1,000,000 rows of zinc10m.smi drawn with seed 42, not the first million rows (the file is sorted by assembly).
  rows = np.sort(np.random.default_rng(42).choice(10_000_000, 1_000_000, replace=False))      (0-based lines of zinc10m.smi, comment lines excluded)
  make_sample.py --zinc DATA/zinc/zinc10m.smi --out DATA/zinc/zinc_audit_1m.smi [--write-manifest]
Without --write-manifest the result is checked against manifest.json in this folder (seed, count, SHA-256 of the indices and of the selected lines) and the script stops on a difference.
The same rows are used by every arm; the ground truth is the row selection (by SMILES text) of the full ZINC20 x 1,155 ground truth."""
import argparse, hashlib, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); MAN = os.path.join(HERE, "manifest.json"); SEED, N, K = 42, 10_000_000, 1_000_000


def indices():
    return np.sort(np.random.default_rng(SEED).choice(N, K, replace=False))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--zinc", required=True); ap.add_argument("--out", required=True); ap.add_argument("--write-manifest", action="store_true"); a = ap.parse_args()
    idx = indices(); sha_idx = hashlib.sha256(idx.astype("<i8").tobytes()).hexdigest()
    lines = [l for l in open(a.zinc) if l.strip() and not l.startswith("#")]
    if len(lines) != N: sys.exit("%s has %d molecules, expected %d" % (a.zinc, len(lines), N))
    sel = [lines[i] for i in idx]; sha_lines = hashlib.sha256("".join(sel).encode()).hexdigest()
    got = dict(seed=SEED, n_source=N, count=K, indices_sha256=sha_idx, selected_lines_sha256=sha_lines)
    if a.write_manifest: json.dump(got, open(MAN, "w"), indent=1)
    else:
        want = json.load(open(MAN))
        if want != got: sys.exit("zinc audit sample differs from manifest.json: %s vs %s" % (got, want))
    os.makedirs(os.path.dirname(os.path.abspath(a.out)), exist_ok=True); open(a.out, "w").write("".join(sel)); print("zinc audit sample: %d rows, sha256 of the lines %s" % (K, sha_lines))


if __name__ == "__main__":
    main()
