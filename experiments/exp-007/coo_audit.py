"""exp-007: audit of the match_coo buffer bug. cap = max(65536, n_mols_of_chunk*16) pairs per launch; if the true pair count of a chunk exceeds it, the kernel was launched a second time.
Pair counts per chunk are taken from the archived ground-truth hit lists (hit sets identical to the tools' by the exactness gates), per run configuration (chunk partition as in the run script).
usage: coo_audit.py > research/results/exp-007/coo_audit_table.json"""
import glob, json, sys, numpy as np
sys.path.insert(0, "python")
from cuda_smarts.pack import read_cspk
def meta(files):
    out = []
    for f in files:
        p = read_cspk(f); out.append(dict(W=int(p["W"]) if "W" in p else int(f.split("_W")[1].split(".")[0]), n=int(p["n_mols"]), gid=np.asarray(p["mol_gid"]).astype(np.int64)))
    return out
def merge(ch, target):
    acc, out = {}, []
    def flush(W):
        g = acc.pop(W, [])
        if g: out.append(dict(W=W, n=sum(x["n"] for x in g), gid=np.concatenate([x["gid"] for x in g])))
    for p in ch:
        acc.setdefault(p["W"], []).append(p)
        if sum(q["n"] for q in acc[p["W"]]) >= target: flush(p["W"])
    for W in list(acc): flush(W)
    return out
def audit(name, chunks, rows, cols=None, mask=None):
    rows = np.asarray(rows, np.int64)
    if mask is not None: rows = rows[mask[np.asarray(cols)]]
    srt = np.sort(rows); res = []
    for c in chunks:
        g = np.sort(c["gid"]); lo = np.searchsorted(srt, g[0]); hi = np.searchsorted(srt, g[-1], "right")
        pairs = int(np.isin(srt[lo:hi], g).sum()); cap = max(1 << 16, c["n"] * 16); res.append((pairs, cap, c["n"]))
    need = [p > c for p, c, n in res]
    r = dict(config=name, chunks=len(res), mols=sum(n for _, _, n in res), pairs=sum(p for p, _, _ in res), pairs_per_mol=sum(p for p, _, _ in res) / sum(n for _, _, n in res),
             max_pairs_over_cap=max(p / c for p, c, _ in res), chunks_relaunched=int(sum(need)), pairs_in_relaunched_chunks=int(sum(p for (p, c, n), x in zip(res, need) if x)))
    print(json.dumps(r), flush=True); return r
R = []
gt = np.load("data/chembl36/gt/R3_full.npz"); gr = gt["row"]
sub = np.load("data/chembl36/chunks/subsample100k_idx.npy"); ins = np.zeros(2854800, bool); ins[sub] = True; g100 = gr[ins[gr]]
R.append(audit("ChEMBL 100k x1155, packed256_100k --merge 100000 (H1/T2/A/rule7)", merge(meta(sorted(glob.glob("data/chembl36/packed256_100k/chunk_*.cspk"))), 100000), g100))
R.append(audit("ChEMBL 100k x1155, packed_100k (<=128-atom path) --merge 100000", merge(meta(sorted(glob.glob("data/chembl36/packed_100k/chunk_*.cspk"))), 100000), g100))
R.append(audit("ChEMBL full x1155, packed256 chunks (H1/T2/A)", meta(sorted(glob.glob("data/chembl36/packed256/chunk_*.cspk"))), gr))
R.append(audit("ChEMBL full x1155, packed (<=128 path)", meta(sorted(glob.glob("data/chembl36/packed/chunk_*.cspk"))), gr))
for nm, f, mk in (("ZINC-10M x1155 union", "data/zinc/gt/R3_union.npz", None), ("ZINC-10M x PAINS", "data/zinc/gt/R3_pains.npz", None)):
    z = np.load(f); R.append(audit(nm + ", packed256 chunks (Zg)", meta(sorted(glob.glob("data/zinc/packed256/chunk_*.cspk"))), z["row"]))
e = np.load("data/er/gt/R3_er.npz"); R.append(audit("E&R x619, one chunk (T2, ER_rerun)", meta(sorted(glob.glob("data/er/packed256/chunk_*.cspk"))), e["row"]))
json.dump(R, open("research/results/exp-007/coo_audit_table.json", "w"), indent=1)
