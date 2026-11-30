"""E7: GPU-free catalog statistics. Writes research/results/exp-001/e7_stats.json + catalog_stats.md"""
import csv, json, pickle, glob, re, collections, time, multiprocessing as mp, numpy as np, sys
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
OUT = "research/results/exp-003/seed1_stats"; NPROC = int(sys.argv[1]) if len(sys.argv) > 1 else 22
pats = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv")))
Q = [Chem.MolFromSmarts(p["smarts"]) for p in pats]

def atom_key(q, i): return Chem.MolFragmentToSmarts(q, atomsToUse=[i])
def bond_key(b): return re.sub(r"\s+", "", b.DescribeQuery())
def recursives(s):
    out, i = [], 0
    while True:
        j = s.find("$(", i)
        if j < 0: break
        d, k = 0, j + 1
        while k < len(s):
            d += s[k] == "("; d -= s[k] == ")"
            if d == 0: break
            k += 1
        out.append(s[j:k+1]); i = j + 2     # nested ones are found too (i advances by 2 only)
    return out

# ---- static stats
akeys, bkeys, per_pat_atoms, rec_all = [], [], [], []
for q, p in zip(Q, pats):
    ak = [atom_key(q, a.GetIdx()) for a in q.GetAtoms()]; per_pat_atoms.append(ak); akeys += ak
    bkeys += [bond_key(b) for b in q.GetBonds()]
    rec_all += recursives(p["smarts"])
ua, ub = sorted(set(akeys)), sorted(set(bkeys))
rec_atoms_top = [r for r in rec_all]       # all, incl. nested
static = dict(patterns=len(pats), atom_T=len(akeys), atom_K=len(ua), atom_ratio=len(ua)/len(akeys),
              bond_T=len(bkeys), bond_K=len(ub), bond_ratio=len(ub)/len(bkeys),
              rec_T=len(rec_all), rec_K=len(set(rec_all)), rec_ratio=len(set(rec_all))/max(1, len(rec_all)),
              patterns_with_recursive=sum(1 for p in pats if "$(" in p["smarts"]), atoms_per_pattern_mean=float(np.mean([len(x) for x in per_pat_atoms])))
print(static, flush=True)
uid = {k: i for i, k in enumerate(ua)}
PQ = [Chem.MolFromSmarts(k) for k in ua]
assert all(x is not None for x in PQ)

def work(blobs):
    cnt = np.zeros((len(blobs), len(PQ)), np.uint16); nat = np.zeros(len(blobs), np.int32); hit = np.zeros((len(blobs), len(Q)), bool)
    for r, b in enumerate(blobs):
        m = Chem.Mol(b); nat[r] = m.GetNumAtoms()
        for k, q in enumerate(PQ): cnt[r, k] = len(m.GetSubstructMatches(q, maxMatches=100000, uniquify=False))
    return cnt, nat

def work_hit(blobs):
    hit = np.zeros((len(blobs), len(Q)), bool)
    for r, b in enumerate(blobs):
        m = Chem.Mol(b)
        for k, q in enumerate(Q): hit[r, k] = m.HasSubstructMatch(q)
    return hit

if __name__ == "__main__":
    ids, blobs, off = [], [], 0
    sel = np.load("data/chembl36/chunks/subsample100k_seed1_idx.npy"); selset = set(sel.tolist())
    for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
        i, b = pickle.load(open(c, "rb"))
        blobs += [b[j] for j in range(len(i)) if off + j in selset]; off += len(i)
    print("mols", len(blobs), flush=True)
    ch = [blobs[i:i+500] for i in range(0, len(blobs), 500)]
    t = time.time()
    with mp.get_context("fork").Pool(NPROC) as pool:
        res = pool.map(work, ch); print("counts done", time.time()-t, flush=True)
        cnt = np.concatenate([r[0] for r in res]); nat = np.concatenate([r[1] for r in res])
        n10 = 10000; hit = np.concatenate(pool.map(work_hit, [blobs[i:i+250] for i in range(0, n10, 250)])); print("hits done", time.time()-t, flush=True)
    # predicate frequencies
    tot_atoms = nat.sum(); frac_atoms = cnt.sum(0, dtype=np.int64) / tot_atoms; frac_mols = (cnt > 0).mean(0)
    # count filter: pattern needs >= c_k atoms matching predicate k (per unique predicate within the pattern)
    rejected = np.zeros((n10, len(Q)), bool)
    for pi, ak in enumerate(per_pat_atoms):
        for k, c in collections.Counter(uid[x] for x in ak).items():
            rejected[:, pi] |= cnt[:n10, k] < c
    neg = ~hit; prune_all = rejected.mean(); prune_neg = (rejected & neg).sum() / neg.sum(); false_rej = int((rejected & hit).sum())
    # also variant: ignore recursive-predicate atoms (cheaper filter using only plain atom predicates)
    plain = np.array(["$(" not in k for k in ua]); rej_plain = np.zeros_like(rejected)
    for pi, ak in enumerate(per_pat_atoms):
        for k, c in collections.Counter(uid[x] for x in ak).items():
            if plain[k]: rej_plain[:, pi] |= cnt[:n10, k] < c
    stats = dict(static, mols_freq=len(blobs), pairs_10k=int(n10*len(Q)), hit_rate_10k=float(hit.mean()), count_filter_prune_all=float(prune_all),
                 count_filter_prune_of_negatives=float(prune_neg), count_filter_false_rejections=false_rej,
                 plain_only_prune_all=float(rej_plain.mean()), plain_only_prune_of_negatives=float((rej_plain & neg).sum()/neg.sum()), plain_only_false_rejections=int((rej_plain & hit).sum()),
                 pred_freq_atom_quantiles={str(q): float(np.quantile(frac_atoms, q)) for q in (0.1, 0.5, 0.9)},
                 pred_mol_freq_quantiles={str(q): float(np.quantile(frac_mols, q)) for q in (0.1, 0.5, 0.9)},
                 D5_low_sharing_flag=bool(static["atom_ratio"] > 0.8 and prune_all < 0.5))
    json.dump(stats, open(f"{OUT}/e7_stats.json", "w"), indent=1)
    uses = collections.Counter(akeys)
    with open(f"{OUT}/e7_predicates.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["predicate", "uses_in_catalog", "frac_atoms_100k", "frac_mols_100k"])
        for k in sorted(ua, key=lambda x: -uses[x]): w.writerow([k, uses[k], f"{frac_atoms[uid[k]]:.6g}", f"{frac_mols[uid[k]]:.6g}"])
    print(json.dumps(stats, indent=1))
