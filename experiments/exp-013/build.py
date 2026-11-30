"""exp-013 step 0: the two new catalog sizes (300, 600), their sub-catalog, per-size ground truth and GPU-scope masks.
usage (repo root, env cuda_smart): python experiments/exp-013/build.py <report_dir>
Inputs: exp-007 pool lists, compiled sub-catalogs and ground truths. Outputs: data/exp013/ (gitignored) and <report_dir>/step0.md.
K = 300 / 600: the first K ids of numpy default_rng(0).permutation(1155) over the C1k ids (nested); file order = that order."""
import csv, glob, hashlib, json, os, shutil, sys
import numpy as np
from rdkit import RDLogger
RDLogger.DisableLog("rdApp.*")
sys.path.insert(0, "python")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.split import KMAX, NMAX, BMAX

D = "data/exp013"; E7 = "research/results/exp-007/catalogs"; report = sys.argv[1]
os.makedirs(D, exist_ok=True); os.makedirs(report, exist_ok=True)
lines = lambda f: [l for l in open(f).read().split("\n") if l.strip()]
sha = lambda f: hashlib.sha256(open(f, "rb").read()).hexdigest()
c1k = lines(E7 + "/catalog_K1155.smarts"); assert len(c1k) == 1155
assert c1k == [r["smarts"] for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))], "C1k ids are not the R3 ground-truth columns"
for K in (1155, 3000, 5000):   # nesting of the existing prefixes
    assert lines(E7 + "/catalog_K%d.smarts" % K) == lines(E7 + "/catalog_K7605.smarts")[:K], K
perm = np.random.default_rng(0).permutation(1155)
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-003/seed1_stats/e7_predicates.csv"))}
r3 = np.load("data/chembl36/gt/R3_full.npz"); r3r, r3c = r3["row"].astype(np.int64), r3["col"].astype(np.int64); n_mols = int(r3["n_mols"])
r3_flag = r3["flagged"] if "flagged" in r3.files else np.zeros(0, np.int64)
rows = []; info = {}
for K in (300, 600, 1155, 3000, 5000, 7605):
    if K < 1155:
        ids = perm[:K]; cat = D + "/catalog_K%d.smarts" % K
        open(cat, "w").write("".join(c1k[i] + "\n" for i in ids)); np.save(D + "/ids_K%d.npy" % K, ids)
        Z = compile_v2([c1k[i] for i in ids], freq)[3]; nsup = int(Z["supported"].sum()); kb, rb = int(Z["n_pred"]), int(Z["n_env"])
        assert kb <= KMAX and nsup <= NMAX and kb + rb <= BMAX, ("does not fit one pass", K, kb, nsup, rb)
        sd = D + "/cat/K%d_whole" % K; shutil.rmtree(sd, ignore_errors=True); os.makedirs(sd); np.savez(sd + "/part_00.npz", **Z)
        new = np.full(1155, -1); new[ids] = np.arange(K); k = new[r3c] >= 0
        flagged = new[r3_flag.astype(np.int64)] if len(r3_flag) else r3_flag; flagged = flagged[flagged >= 0]
        gt_full = gt_100k = D + "/gt_K%d.npz" % K
        np.savez(gt_full, row=r3r[k], col=new[r3c[k]].astype(np.int32), n_mols=n_mols, flagged=flagged.astype(np.int32))
    else:
        cat = E7 + "/catalog_K%d.smarts" % K; sd = "data/exp007/cat/K%d_%s" % (K, "whole" if K == 1155 else "grouped")
        gt_100k = "data/exp007/gt/gt_100k.npz"; gt_full = "data/exp007/gt/gt_full_K%d.npz" % K
        if K == 5000:
            gt_full = D + "/gt_full_K5000.npz"
            b = np.load("data/exp007/gt/gt_full.npz"); br, bc = b["row"].astype(np.int64), b["col"].astype(np.int32)
            assert bc.min() >= 1155
            k = bc < K
            np.savez(gt_full, row=np.concatenate([r3r, br[k]]), col=np.concatenate([r3c.astype(np.int32), bc[k]]), n_mols=n_mols, flagged=np.zeros(0, np.int32))
    parts = sorted(glob.glob(sd + "/part_*.npz")); assert parts, sd
    sup = np.zeros(K, bool)
    for f in parts:
        sup |= np.asarray(np.load(f)["supported"]).astype(bool)[:K]
    for name, gt in (("100k", gt_100k), ("full", gt_full)):
        fl = set()   # flagged (incomplete ground truth): this size's file and, for the pool sizes, both exp-007 pool files
        for src in [gt] + (["data/exp007/gt/gt_100k.npz", "data/exp007/gt/gt_full.npz"] if K >= 1155 else []):
            g = np.load(src); fl |= set(g["flagged"].tolist()) if "flagged" in g.files else set()
        mask = np.array([i for i in range(K) if sup[i] and i not in fl], np.int32); np.save(D + "/mask_%s_K%d.npy" % (name, K), mask)
    info[K] = dict(catalog=cat, split_dir=sd, gt_100k=gt_100k, gt_full=gt_full, sha256=sha(cat), n_sub=len(parts), supported=int(sup.sum()), gpu_mask=len(np.load(D + "/mask_full_K%d.npy" % K)))
    rows.append("| %d | %d | %d | %d | `%s` |" % (K, len(parts), int(sup.sum()), K - len(np.load(D + "/mask_full_K%d.npy" % K)), info[K]["sha256"]))
    print(K, info[K], flush=True)
assert set(perm[:300]) <= set(perm[:600])
json.dump(info, open(D + "/sizes.json", "w"), indent=1)
open(report + "/step0.md", "w").write("# exp-013 step 0: catalogs\n\nWritten by `experiments/exp-013/build.py`. 300 and 600: first ids of `default_rng(0).permutation(1155)` over C1k "
    "(nested), one pass (`whole`). 1155 (whole), 3000, 5000, 7605 (grouped split): exp-007 lists and compiled sub-catalogs, unchanged. "
    "GPU-unsupported patterns are further removed at load time by the driver (see its log).\n\n| K | sub-catalogs | compiler-supported | outside the checked GPU mask (compiler-unsupported or flagged) | SHA-256 of the list |\n|---|---|---|---|---|\n" + "\n".join(rows) + "\n")
