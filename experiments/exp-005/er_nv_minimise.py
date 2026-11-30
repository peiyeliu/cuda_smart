"""E&R: minimal (molecule, SMARTS) reproducers for the patterns where nvMolKit 0.7.0 (raw API) disagrees with RDKit on the E&R set; each written to research/results/exp-005/upstream/er_repro_*.py and verified in a fresh process. DRAFT material only."""
import sys, json, pickle, os, subprocess, numpy as np
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
from cspk.exactness import minimise
ids, blobs = pickle.load(open("data/er/chunks/chunk_000.pkl", "rb")); gt = np.load("data/er/gt/R3_er.npz"); X = json.load(open("research/results/exp-005/T2/nv_er_exactness.json"))["er_raw_dfs"]
d = np.load("data/er/nv_hits/er_raw_dfs.npz"); nvk = set((d["mol"].astype(np.int64) * 2048 + d["pat"].astype(np.int64)).tolist()); gk = set((gt["row"].astype(np.int64) * 2048 + gt["col"].astype(np.int64)).tolist())
def nv(m, q): return bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0])
os.makedirs("research/results/exp-005/upstream", exist_ok=True); out = []
for pid, r in X["per_pattern"].items():
    p = int(pid); q = Chem.MolFromSmarts(r["smarts"]); bad = [m for m in (range(len(blobs)) if False else [])]
    # first disagreeing molecule
    mols = np.unique(np.concatenate([gt["row"][gt["col"] == p], d["mol"][d["pat"] == p]]).astype(np.int64)); first = None
    for m in mols:
        k = int(m) * 2048 + p
        if (k in nvk) != (k in gk): first = int(m); break
    if first is None: continue
    m0 = Chem.Mol(blobs[first])
    if nv(m0, q) == m0.HasSubstructMatch(q): out.append(dict(pattern=p, smarts=r["smarts"], status="not reproduced on the single pair")); continue
    mm, calls = minimise(m0, lambda mol: nv(mol, q) != mol.HasSubstructMatch(q), max_calls=500)
    smi = Chem.MolToSmiles(mm); m2 = Chem.MolFromSmiles(smi); rep = nv(m2, q) != m2.HasSubstructMatch(q) if m2 is not None else False
    out.append(dict(pattern=p, smarts=r["smarts"], FP=r["FP"], FN=r["FN"], example_molecule=first, minimal_smiles=smi, nv=nv(mm, q), rdkit=mm.HasSubstructMatch(q), reproduces_from_smiles=bool(rep)))
    if rep:
        code = f'import rdkit, nvmolkit\nfrom rdkit import Chem\nfrom nvmolkit.substructure import hasSubstructMatch, SearchCfg\n'.replace("SearchCfg", "SubstructSearchConfig") + f'm = Chem.MolFromSmiles({smi!r}); q = Chem.MolFromSmarts({r["smarts"]!r})\nprint("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))\nprint("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))\nprint("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))\n'
        f = f"research/results/exp-005/upstream/er_repro_{p:03d}.py"; open(f, "w").write(code)
        o = subprocess.run([sys.executable, "-I", f], capture_output=True, text=True).stdout.strip().splitlines()[-2:]; out[-1]["fresh_process_output"] = o
    print(p, r["smarts"][:50], "->", out[-1].get("minimal_smiles"), out[-1].get("reproduces_from_smiles"), flush=True)
json.dump(out, open("research/results/exp-005/upstream/er_minimal_cases.json", "w"), indent=1)
