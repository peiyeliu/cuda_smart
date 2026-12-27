"""R8 audit_fuzz: the truth of the subset cell, as the run will use it, recorded once (review 2026-12-21, point 4).

usage: truth_info.py --suite-dir BUNDLE/experiments/runpod_suite --overlay OUT(from make_overlay.py) --data-dir DATA --truth-dir TRUTH --out OUT/truth_info.json
Reads the edge molecules and the subset pattern list, takes find_truth's column selection of the stored edge_100k x fuzz_100k truth (nothing is computed), and writes: find_truth's info,
the selected pairs' n_pairs, SHA-256 and fingerprint, the pair counts split by row_flags.csv (uniform rows, targeted-only rows) and the check that they add up to n_pairs.
Run it on the pod while no timed cell runs (it loads the stored pairs once)."""
import argparse, csv, json, os, sys
import numpy as np


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--suite-dir", required=True); ap.add_argument("--overlay", required=True); ap.add_argument("--data-dir", required=True)
    ap.add_argument("--truth-dir", required=True); ap.add_argument("--out", required=True); a = ap.parse_args()
    sys.path.insert(0, a.suite_dir)
    import common as C, truth_store as T
    dcfg = json.load(open(os.path.join(a.overlay, "datasets.json")))
    smi = C.read_smiles(os.path.join(a.data_dir, dcfg["datasets"]["edge_100k"]["smi"])); pats = C.resolve_patterns(dcfg["pattern_sets"]["fuzz_audit_subset"], a.data_dir)
    rows, cols, info = T.find_truth(a.truth_dir, smi, pats, lazy=False, cache=False)
    flags = list(csv.DictReader(open(os.path.join(a.overlay, "row_flags.csv")))); assert len(flags) == len(pats)
    uni = np.array([int(f["in_uniform"]) for f in flags], bool); tgt = np.array([int(f["in_targeted"]) for f in flags], bool)
    per_col = np.bincount(np.asarray(cols, np.int64), minlength=len(pats)); n = int(len(rows))
    parts = dict(uniform=int(per_col[uni].sum()), targeted_only=int(per_col[~uni].sum()), targeted_all=int(per_col[tgt].sum()), in_both=int(per_col[uni & tgt].sum()))
    out = dict(info=info, n_molecules=len(smi), n_patterns=len(pats), n_pairs=n, sha256=C.pairs_sha256(rows, cols), fingerprint=list(C.pairs_fingerprint(rows, cols)),
               patterns_with_hits=int((per_col > 0).sum()), pairs_by_set=parts, sums_to_n_pairs=(parts["uniform"] + parts["targeted_only"] == n))
    assert out["sums_to_n_pairs"], "uniform + targeted-only pair counts do not add up to n_pairs"
    json.dump(out, open(a.out, "w"), indent=1); print(json.dumps(out, indent=1))


if __name__ == "__main__":
    main()
