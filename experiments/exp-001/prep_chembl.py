"""E1: parse ChEMBL chemreps -> RDKit binary mol chunks (250k) in data/chembl36/chunks/, stats, 100k subsample ID list."""
import gzip, json, sys, numpy as np, pickle, os
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
SRC = "data/chembl36/chembl_36_chemreps.txt.gz"; OUT = "data/chembl36/chunks"; os.makedirs(OUT, exist_ok=True)
CH = 250_000
ids, blobs, nat, fails, chunk, total = [], [], [], [], 0, 0
def flush():
    global ids, blobs, chunk
    if ids:
        with open(f"{OUT}/chunk_{chunk:03d}.pkl", "wb") as f: pickle.dump((ids, blobs), f, protocol=4)
        chunk += 1; ids, blobs = [], []
with gzip.open(SRC, "rt") as f:
    hdr = f.readline().split("\t"); ci = hdr.index("chembl_id"); si = hdr.index("canonical_smiles")
    for line in f:
        p = line.rstrip("\n").split("\t"); total += 1
        m = Chem.MolFromSmiles(p[si])
        if m is None: fails.append(p[ci]); continue
        ids.append(p[ci]); blobs.append(m.ToBinary()); nat.append(m.GetNumHeavyAtoms())
        if len(ids) == CH: flush()
flush()
nat = np.array(nat)
allids = []
for c in range(chunk): allids += pickle.load(open(f"{OUT}/chunk_{c:03d}.pkl", "rb"))[0]
rng = np.random.default_rng(0); sel = np.sort(rng.choice(len(allids), 100_000, replace=False))
np.save(f"{OUT}/subsample100k_idx.npy", sel)
with open("experiments/exp-001/subsample_100k_seed0_ids.txt", "w") as f: f.write("\n".join(allids[i] for i in sel) + "\n")
st = dict(total=total, parsed=len(nat), failed=len(fails), parse_rate=len(nat)/total, chunks=chunk,
          heavy_mean=float(nat.mean()), heavy_pcts={str(q): float(np.percentile(nat, q)) for q in (1,25,50,75,99,99.9)},
          heavy_max=int(nat.max()), frac_gt64=float((nat > 64).mean()), frac_gt128=float((nat > 128).mean()),
          n_gt64=int((nat > 64).sum()), n_gt128=int((nat > 128).sum()))
os.makedirs("research/results/exp-001", exist_ok=True)
json.dump(st, open("research/results/exp-001/data_stats.json", "w"), indent=1); open("research/results/exp-001/parse_failures.txt", "w").write("\n".join(fails))
print(st)
