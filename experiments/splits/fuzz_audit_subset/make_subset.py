"""R8 audit_fuzz subset: a uniform random subset of the 99,983 fuzz patterns plus every pattern exp-004 found nvMolKit 0.7.0 disagreeing on.

Needs no pattern file: the fuzz set is exp-004 ids 0..99,999 minus the 17 in experiments/splits/fuzz_excluded/ids.txt (row order = id order).
usage: python make_subset.py [--n 10000] [--seed 42] [--disagree-glob 'research/results/exp-004/fuzz_gpu_raw/batch_*.json'] [--out DIR]
writes in DIR: ids.txt (exp-004 ids of the subset, sorted ascending = row order of fuzz_patterns.csv), uniform_ids.txt (the uniform draw only: the estimator's sample), disagreeing_ids.txt, manifest.json (counts, seed, SHA-256 of the files)."""
import argparse, glob, hashlib, json, os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
REPO = os.path.abspath(os.path.join(HERE, "..", "..", ".."))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=10000); ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--disagree-glob", default=os.path.join(REPO, "research/results/exp-004/fuzz_gpu_raw/batch_*.json")); ap.add_argument("--out", default=HERE)
    a = ap.parse_args()
    ex = os.path.join(REPO, "experiments/splits/fuzz_excluded/ids.txt")
    excluded = {int(l) for l in open(ex).read().split("\n") if l.strip() and not l.startswith("#")}
    allids = [i for i in range(100000) if i not in excluded]
    if len(allids) != 99983: sys.exit("expected 99,983 fuzz ids, got %d" % len(allids))
    dis = set()
    files = sorted(glob.glob(a.disagree_glob))
    if not files: sys.exit("no exp-004 batch files under %s" % a.disagree_glob)
    for f in files: dis |= {int(k) for k in json.load(open(f))["arms"].get("nv", {}).get("per_pattern", {})}
    dis &= set(allids)   # the 17 excluded ids have no ground truth
    pick = np.random.default_rng(a.seed).choice(len(allids), a.n, replace=False)
    uni = {allids[i] for i in pick}
    ids = sorted(uni | dis)
    os.makedirs(a.out, exist_ok=True)
    def w(name, xs):
        p = os.path.join(a.out, name); open(p, "w").write("".join("%d\n" % x for x in xs)); return hashlib.sha256(open(p, "rb").read()).hexdigest()
    man = dict(seed=a.seed, uniform_n=a.n, universe=len(allids), disagreeing_in_universe=len(dis), disagreeing_inside_uniform=len(dis & uni), union_n=len(ids),
               rule="numpy default_rng(seed).choice(len(universe), n, replace=False) over the ascending exp-004 ids without the 17 excluded; union with the exp-004 nvMolKit-disagreeing ids; sorted ascending",
               disagree_source="exp-004 fuzz_gpu_raw batch_*.json arms.nv.per_pattern keys (%d files)" % len(files), sha256=dict(ids=w("ids.txt", ids), uniform_ids=w("uniform_ids.txt", sorted(uni)), disagreeing_ids=w("disagreeing_ids.txt", sorted(dis))))
    json.dump(man, open(os.path.join(a.out, "manifest.json"), "w"), indent=1); print(json.dumps(man, indent=1))


if __name__ == "__main__":
    main()
