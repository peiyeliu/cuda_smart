"""Validate the nvMolKit E&R disagreements (fresh process): for each disagreeing pattern, take up to 3 disagreeing molecules + 400 random ones; compare RDKit, nvMolKit raw API and nvMolKit SubstructLibrary on (a) the stored molecule objects and (b) molecules re-parsed from the original data.smarts line (same parse path as the data). Also checks pattern-id/row mapping (query.smarts line order, molecule = line index)."""
import sys, json, pickle, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
import rdkit, nvmolkit
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
from nvmolkit.substruct_library import SubstructLibrary
ids, blobs = pickle.load(open("data/er/chunks/chunk_000.pkl", "rb")); lines = [l.rstrip("\n") for l in open("data/er/data.smarts") if l.strip()]; Q = [l.rstrip("\n") for l in open("data/er/query.smarts") if l.strip()]
assert ids == list(range(len(ids))) == list(range(len(lines))), "molecule id must equal data.smarts line index"
gt = np.load("data/er/gt/R3_er.npz"); X = json.load(open("research/results/exp-005/T2/nv_er_exactness.json"))["er_raw_dfs"]; d = np.load("data/er/nv_hits/er_raw_dfs.npz")
gk = set((gt["row"].astype(np.int64) * 2048 + gt["col"].astype(np.int64)).tolist()); nk = set((d["mol"].astype(np.int64) * 2048 + d["pat"].astype(np.int64)).tolist())
raw = lambda ms, q: np.asarray(hasSubstructMatch(ms, [q], SubstructSearchConfig()))[:, 0].astype(bool)
def lib(ms, q):
    L = SubstructLibrary(SubstructSearchConfig(batchSize=4096, algorithm="dfs"), True); L.addMols(ms); L.finalize(); r = np.zeros(len(ms), bool); i = np.asarray(L.getMatches(q).result(), np.int64); r[i] = True; return r
print("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?")); res = []; rng = np.random.default_rng(0)
for pid, r in X["per_pattern"].items():
    p = int(pid); q = Chem.MolFromSmarts(Q[p]); assert Q[p] == r["smarts"], "pattern id mapping"
    bad = [m for m in range(len(ids)) if ((m * 2048 + p) in gk) != ((m * 2048 + p) in nk)][:3]; idx = sorted(set(bad + rng.choice(len(ids), 400, replace=False).tolist()))
    stored = [Chem.Mol(blobs[i]) for i in idx]; reparsed = [Chem.MolFromSmiles(lines[i]) for i in idx]; rd = np.array([m.HasSubstructMatch(q) for m in stored]); rd2 = np.array([m.HasSubstructMatch(q) for m in reparsed])
    a, b, c, e = raw(stored, q), raw(reparsed, q), lib(stored, q), lib(reparsed, q)
    gtv = np.array([((i * 2048 + p) in gk) for i in idx]); campaign = np.array([((i * 2048 + p) in nk) for i in idx])
    res.append(dict(pattern=p, smarts=Q[p], example_molecules=bad, n_checked=len(idx), rdkit_equals_gt=bool((rd == gtv).all()), rdkit_stored_vs_reparsed_differ=int((rd != rd2).sum()), raw_stored_equals_campaign=bool((a == campaign).all()),
                    raw_stored_vs_rdkit_disagree=int((a != rd).sum()), raw_reparsed_vs_rdkit_disagree=int((b != rd2).sum()), lib_stored_vs_rdkit_disagree=int((c != rd).sum()), lib_reparsed_vs_rdkit_disagree=int((e != rd2).sum())))
    print({k: v for k, v in res[-1].items() if k != "smarts"}, flush=True)
json.dump(res, open("research/results/exp-005/upstream/er_direct_validation.json", "w"), indent=1)
