"""Exactness harness (claim E / C3): compare any tool's hit set with RDKit ground truth; per-pattern / per-family tables; delta-debugging minimiser.
Hit sets are COO arrays (row = global molecule index, col = pattern id). GT: data/chembl36/gt/R3_full.npz.
CLI: python -m cspk.exactness compare --hits tool.npz [--gt ...] [--mask supported_ids.npy] [--rows-limit N] --out DIR [--minimise K --tool rdkit-ref]"""
import argparse, csv, json, math, os, sys, collections, numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

def load_coo(path):
    d = np.load(path); return d["row"].astype(np.int64), d["col"].astype(np.int64)

def to_keys(r, c, P=16384): return r * P + c

def compare(tool_rc, gt_rc, n_mols, n_pat, pattern_mask=None, row_mask=None):
    """FP: tool hit, GT not. FN: GT hit, tool not. pattern_mask: bool[P] (patterns the tool supports). row_mask: bool[n_mols] (molecules it handled)."""
    tr, tc = tool_rc; gr, gc = gt_rc
    if pattern_mask is not None:
        k = pattern_mask[gc]; gr, gc = gr[k], gc[k]; k = pattern_mask[tc]; tr, tc = tr[k], tc[k]
    if row_mask is not None:
        k = row_mask[gr]; gr, gc = gr[k], gc[k]; k = row_mask[tr]; tr, tc = tr[k], tc[k]
    tk, gk = to_keys(tr, tc), to_keys(gr, gc)
    fp = np.setdiff1d(tk, gk, assume_unique=False); fn = np.setdiff1d(gk, tk, assume_unique=False)
    npairs = (int(pattern_mask.sum()) if pattern_mask is not None else n_pat) * (int(row_mask.sum()) if row_mask is not None else n_mols)
    res = dict(n_pairs=npairs, gt_hits=int(len(np.unique(gk))), tool_hits=int(len(np.unique(tk))), FP=int(len(fp)), FN=int(len(fn)))
    res["disagreement_rate"] = (res["FP"] + res["FN"]) / max(1, npairs)
    res["rule_of_three_upper_95"] = 3.0 / npairs if res["FP"] + res["FN"] == 0 else None
    pp = collections.defaultdict(lambda: [0, 0])
    for x in fp: pp[int(x % 16384)][0] += 1
    for x in fn: pp[int(x % 16384)][1] += 1
    return res, {p: tuple(v) for p, v in pp.items()}, fp, fn

def family_table(per_pat, union_csv="experiments/exp-001/catalogs/union.csv"):
    fam = collections.defaultdict(lambda: [0, 0]); rows = list(csv.DictReader(open(union_csv)))
    for p, (fp, fn) in per_pat.items():
        for f in rows[p]["families"].split("|"): fam[f][0] += fp; fam[f][1] += fn
    return {k: tuple(v) for k, v in fam.items()}

# ---- minimiser (delta debugging over atoms; RDKit-valid sub-molecules only)
def submol(mol, keep):
    rw = Chem.RWMol(mol)
    for i in sorted(set(range(mol.GetNumAtoms())) - set(keep), reverse=True): rw.RemoveAtom(i)
    m = rw.GetMol()
    try: Chem.SanitizeMol(m)
    except Exception: return None
    return m

def minimise(mol, still_bad, max_calls=2000):
    """still_bad(mol)->True while the tool/RDKit disagreement persists. Returns a 1-minimal (atom-removal) molecule. ddmin."""
    keep = list(range(mol.GetNumAtoms())); n = 2; calls = 0
    while len(keep) >= 2 and calls < max_calls:
        size = math.ceil(len(keep) / n); chunks = [keep[i:i + size] for i in range(0, len(keep), size)]; reduced = False
        for ch in chunks:
            cand = [a for a in keep if a not in set(ch)]
            if not cand: continue
            m = submol(mol, cand); calls += 1
            if m is not None and m.GetNumAtoms() > 0 and still_bad(m): keep = cand; n = max(n - 1, 2); reduced = True; break
        if not reduced:
            if n >= len(keep): break
            n = min(len(keep), n * 2)
    m = submol(mol, keep); return (m if m is not None else mol), calls

def label(smarts, mol, tool_hit):
    """provisional taxonomy label from pattern features + minimal molecule (heuristic; refine manually)."""
    s = smarts; tags = []
    if "$(" in s: tags.append("recursive-smarts")
    if "H" in s.replace("Hg", "").replace("He", "").replace("Hf", "").replace("Ho", ""): tags.append("hydrogen-count (explicit vs implicit)")
    if any(a.GetIsAromatic() for a in mol.GetAtoms()) and ("a" in s or "c" in s or ":" in s): tags.append("aromaticity")
    if any(a.GetFormalCharge() for a in mol.GetAtoms()) and ("+" in s or "-" in s): tags.append("charge")
    if "R" in s or "r" in s or "x" in s or "@" in s: tags.append("ring-membership")
    if "D" in s or "X" in s or "v" in s: tags.append("degree/valence")
    return tags or ["unclassified"]

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("cmd"); ap.add_argument("--hits"); ap.add_argument("--gt", default="data/chembl36/gt/R3_full.npz")
    ap.add_argument("--mask"); ap.add_argument("--rowmask"); ap.add_argument("--out", required=True); ap.add_argument("--name", default="tool"); a = ap.parse_args()
    gt = np.load(a.gt); n_mols, n_pat = int(gt["n_mols"]), int(gt["n_pat"])
    pm = None
    if a.mask: pm = np.zeros(n_pat, bool); pm[np.load(a.mask)] = True
    rm = None
    if a.rowmask: rm = np.zeros(n_mols, bool); rm[np.load(a.rowmask)] = True
    res, pp, fp, fn = compare(load_coo(a.hits), (gt["row"].astype(np.int64), gt["col"].astype(np.int64)), n_mols, n_pat, pm, rm)
    os.makedirs(a.out, exist_ok=True); fam = family_table(pp)
    json.dump(dict(name=a.name, **res, per_family={k: dict(FP=v[0], FN=v[1]) for k, v in fam.items()}), open(f"{a.out}/{a.name}_summary.json", "w"), indent=1)
    with open(f"{a.out}/{a.name}_per_pattern.csv", "w", newline="") as f:
        w = csv.writer(f); w.writerow(["pattern_id", "FP", "FN"]); [w.writerow([p, v[0], v[1]]) for p, v in sorted(pp.items(), key=lambda x: -(x[1][0] + x[1][1]))]
    np.savez_compressed(f"{a.out}/{a.name}_disagreements.npz", fp_row=fp // 16384, fp_col=fp % 16384, fn_row=fn // 16384, fn_col=fn % 16384)
    print(json.dumps(res))
if __name__ == "__main__": main()
