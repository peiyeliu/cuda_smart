"""Validate and characterise nvMolKit 0.7.0 disagreements found in the fuzz campaign (harness-artefact check + minimal reproducers).
Step 1 (direct check): for a stratified sample of disagreeing patterns, call nvMolKit's raw hasSubstructMatch on 300 edge molecules (incl. the disagreeing example) with that single pattern and compare with RDKit HasSubstructMatch on the same molecules.
Step 2 (minimise): reduce (molecule, SMARTS) with delta debugging (molecule atoms) and query-atom deletion while the single-pair nvMolKit/RDKit disagreement persists.
Step 3: write standalone reproducers (research/results/exp-004/upstream/fuzz/repro_NN.py) and run each in a fresh process.
usage: nv_fuzz_validate.py [n_patterns=24]"""
import sys, json, glob, os, pickle, re, subprocess, collections, numpy as np
sys.path.insert(0, "src")
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
from cspk.exactness import minimise, submol
E = pickle.load(open("data/edge/edge100k.pkl", "rb")); BL = E["blobs"]
def nv(mols, q, algo="dfs"): return np.asarray(hasSubstructMatch(mols, [q], SubstructSearchConfig(algorithm=algo)))[:, 0].astype(bool)
def pair_bad(m, q):
    try: return bool(nv([m], q)[0]) != m.HasSubstructMatch(q)
    except Exception: return False
def prim_tokens(sma): return sorted(set(re.findall(r"(?<![A-Za-z])(?:[DXxvhHRrz]|[+-]\d*|\^\d|@@?|#\d+|\$\()", sma)))
rep = []
for f in sorted(glob.glob("research/results/exp-004/fuzz_gpu_raw/batch_*.json")):
    d = json.load(open(f)); pp = d["arms"].get("nv", {}).get("per_pattern", {})
    for pid, r in pp.items(): rep.append(dict(batch=d["batch"], pid=int(pid), **r))
print("disagreeing patterns total:", len(rep), flush=True)
rng = np.random.default_rng(0); n = int(sys.argv[1]) if len(sys.argv) > 1 else 24
pick = [rep[i] for i in rng.choice(len(rep), min(n, len(rep)), replace=False)] if rep else []
out = []
for r in pick:
    q = Chem.MolFromSmarts(r["smarts"]); first = r["first_mol"]; rs = np.random.default_rng(r["pid"]); idx = sorted(set([first] + rs.choice(len(BL), 299, replace=False).tolist()))
    mols = [Chem.Mol(BL[i]) for i in idx]
    try: got = nv(mols, q)
    except Exception as e: out.append(dict(r, direct="nvMolKit raised: " + str(e)[:80])); continue
    ref = np.array([m.HasSubstructMatch(q) for m in mols]); dis = [idx[i] for i in np.nonzero(got != ref)[0]]
    out.append(dict(r, direct_disagreeing_molecules=len(dis), example_present=first in dis, nv_on_example=bool(got[idx.index(first)]), rdkit_on_example=bool(ref[idx.index(first)])))
    print(r["batch"], r["pid"], r["smarts"][:70], "| direct: disagree on", len(dis), "of", len(idx), "example reproduced:", first in dis, flush=True)
os.makedirs("research/results/exp-004/upstream/fuzz", exist_ok=True); json.dump(out, open("research/results/exp-004/upstream/fuzz/direct_validation.json", "w"), indent=1)

# ---- step 2/3: minimise (molecule ddmin, then drop bracket-atom conjuncts/disjuncts while the disagreement persists) and verify in a fresh process
def split_top(s, seps):
    parts, cur, depth = [], "", 0
    for ch in s:
        if ch in "([": depth += 1
        if ch in ")]": depth -= 1
        if ch in seps and depth == 1: parts.append((cur, ch)); cur = ""
        else: cur += ch
    parts.append((cur, "")); return parts
def simplify_smarts(m, sma):
    """single bracket atom only: drop one top-level operand at a time (keeping validity) while nvMolKit vs RDKit still disagree on m."""
    if not (sma.startswith("[") and sma.endswith("]") and sma.count("[") == 1): return sma
    body = sma[1:-1]; changed = True
    while changed:
        changed = False; parts = []; cur = ""; depth = 0
        for ch in body:
            if ch == "(": depth += 1
            if ch == ")": depth -= 1
            if ch in "&;," and depth == 0: parts.append(cur); parts.append(ch); cur = ""
            else: cur += ch
        parts.append(cur)
        ops = parts[0::2]; seps = parts[1::2]
        if len(ops) < 2: break
        for i in range(len(ops)):
            o2 = ops[:i] + ops[i + 1:]; s2 = seps[:i] + seps[i + 1:] if i < len(seps) else seps[:-1]
            if i == 0 and seps: s2 = seps[1:]
            cand = o2[0] + "".join(s2[k] + o2[k + 1] for k in range(len(o2) - 1)); q = Chem.MolFromSmarts("[" + cand + "]")
            if q is not None and pair_bad(m, q): body = cand; changed = True; break
    return "[" + body + "]"
os.makedirs("research/results/exp-004/upstream/fuzz", exist_ok=True)
top = sorted(rep, key=lambda r: -(r["FP"] + r["FN"]))[:20]; chosen = {r["pid"]: r for r in top + pick}.values(); cases = []
for r in chosen:
    q = Chem.MolFromSmarts(r["smarts"]); m0 = Chem.Mol(BL[r["first_mol"]])
    if not pair_bad(m0, q): cases.append(dict(r, status="not reproduced on the single pair (raw API)")); continue
    mm, calls = minimise(m0, lambda mol: pair_bad(mol, q), max_calls=400); sm = simplify_smarts(mm, r["smarts"])
    cases.append(dict(r, status="reproduced", minimal_smiles=Chem.MolToSmiles(mm), minimal_smarts=sm, nv=bool(nv([mm], Chem.MolFromSmarts(sm))[0]), rdkit=mm.HasSubstructMatch(Chem.MolFromSmarts(sm)), ddmin_calls=calls))
    print("minimal:", cases[-1]["minimal_smiles"], cases[-1]["minimal_smarts"], "nv", cases[-1]["nv"], "rdkit", cases[-1]["rdkit"], flush=True)
json.dump(cases, open("research/results/exp-004/upstream/fuzz/minimal_cases.json", "w"), indent=1)
groups = collections.OrderedDict()
for c in cases:
    if c["status"] == "reproduced": groups.setdefault((c["minimal_smarts"], c["minimal_smiles"]), c)
ver = []
for k, (key, c) in enumerate(groups.items()):
    code = f'''import rdkit, nvmolkit\\nfrom rdkit import Chem\\nfrom nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig\\nm = Chem.MolFromSmiles({key[1]!r}); q = Chem.MolFromSmarts({key[0]!r})\\nprint("rdkit", rdkit.__version__, "nvmolkit", getattr(nvmolkit, "__version__", "?"))\\nprint("molecule", {key[1]!r}, "SMARTS", {key[0]!r})\\nprint("RDKit HasSubstructMatch:", m.HasSubstructMatch(q))\\nprint("nvMolKit hasSubstructMatch (raw API):", bool(hasSubstructMatch([m], [q], SubstructSearchConfig())[0, 0]))\\n'''.replace("\\n", "\n")
    p = f"research/results/exp-004/upstream/fuzz/repro_{k:02d}.py"; open(p, "w").write(code)
    o = subprocess.run([sys.executable, p], capture_output=True, text=True).stdout.strip().splitlines()[-2:]; ver.append(dict(file=p, smarts=key[0], smiles=key[1], fresh_process_output=o))
json.dump(ver, open("research/results/exp-004/upstream/fuzz/fresh_process_verification.json", "w"), indent=1); print(len(ver), "reproducer files verified in fresh processes")
