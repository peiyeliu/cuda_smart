"""E3 edge-case molecule set (100k): ChEBI 3-star random (<=50k; DrugBank-open not available without registration -> substituted, documented) + ChEMBL extremes
(seed 2, disjoint from the seed-0 evaluation 100k): >128 atoms, isotopes, charges, explicit-H heavy, large rings (>=9), >=6 ring bonds systems, fill random.
Output data/edge/edge100k.pkl = dict(src=[tag], blobs=[Mol binary]) (index = edge molecule id), data/edge/edge_stats.json."""
import gzip, glob, io, json, os, pickle, sys, urllib.request, collections, multiprocessing as mp, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
OUT = "data/edge"; os.makedirs(OUT, exist_ok=True); rng = np.random.default_rng(2)
SDF = f"{OUT}/chebi_3_stars.sdf.gz"
if not os.path.exists(SDF): urllib.request.urlretrieve("https://ftp.ebi.ac.uk/pub/databases/chebi/SDF/chebi_3_stars.sdf.gz", SDF)
chebi = []; bad = 0
for m in Chem.ForwardSDMolSupplier(gzip.open(SDF), sanitize=True, removeHs=False):
    if m is None or m.GetNumAtoms() == 0 or m.GetNumAtoms() > 600: bad += 1; continue
    chebi.append(m.ToBinary())
print("chebi parsed", len(chebi), "bad", bad, flush=True)
sel = rng.permutation(len(chebi))[:50000]; chebi = [chebi[i] for i in sel]
def feats(b):
    m = Chem.Mol(b); ri = m.GetRingInfo(); n = m.GetNumAtoms()
    iso = any(a.GetIsotope() for a in m.GetAtoms()); ch = sum(abs(a.GetFormalCharge()) for a in m.GetAtoms())
    hh = sum(a.GetTotalNumHs() for a in m.GetAtoms()); big = any(len(r) >= 9 for r in ri.AtomRings())
    return n, iso, ch, hh, big, ri.NumRings()
if __name__ == "__main__":
    s0 = set(np.load("data/chembl36/chunks/subsample100k_idx.npy").tolist()); blobs, gids = [], []; off = 0
    for c in sorted(glob.glob("data/chembl36/chunks/chunk_*.pkl")):
        ids, bl = pickle.load(open(c, "rb"))
        for j, b in enumerate(bl):
            if off + j not in s0: blobs.append(b); gids.append(off + j)
        off += len(bl)
    print("chembl candidates", len(blobs), flush=True)
    with mp.get_context("fork").Pool(6) as pool: F = pool.map(feats, blobs, chunksize=5000)
    cat = {"gt128": [], "isotope": [], "charged": [], "highH": [], "bigring": [], "manyrings": []}
    for i, (n, iso, ch, hh, big, nr) in enumerate(F):
        if n > 128: cat["gt128"].append(i)
        if iso: cat["isotope"].append(i)
        if ch >= 2: cat["charged"].append(i)
        if hh >= 45: cat["highH"].append(i)
        if big: cat["bigring"].append(i)
        if nr >= 6: cat["manyrings"].append(i)
    quota = {"gt128": 8000, "isotope": 6000, "charged": 6000, "highH": 6000, "bigring": 6000, "manyrings": 6000}; chosen = {}; stats = {"chebi": len(chebi)}
    for k, lst in cat.items():
        pick = rng.permutation(len(lst))[:quota[k]]; stats[k + "_available"] = len(lst)
        for p in pick: chosen.setdefault(lst[p], k)
    want = 100000 - len(chebi) - len(chosen); rest = [i for i in rng.permutation(len(blobs))[:want * 2] if i not in chosen][:want]
    for i in rest: chosen[i] = "random_chembl_seed2"
    src = ["chebi"] * len(chebi) + [chosen[i] for i in sorted(chosen)]; bl_out = chebi + [blobs[i] for i in sorted(chosen)]
    stats.update(total=len(bl_out), by_source=dict(collections.Counter(src)), chembl_gids=[int(gids[i]) for i in sorted(chosen)][:5])
    pickle.dump(dict(src=src, blobs=bl_out), open(f"{OUT}/edge100k.pkl", "wb")); json.dump(stats, open(f"{OUT}/edge_stats.json", "w"), indent=1); print(json.dumps(stats))
