"""Exact compiler data for one example pattern (paper example figure). Run from the repository root:
python research/results/exp-020/example_figure/example_figure.py [OUT_JSON]
Catalog: experiments/exp-001/catalogs/union.csv (1,155 patterns), compiled with compile_v2 and an empty predicate-frequency table
(as tests/cpu/conftest.py). Pattern = id 619 (BRENK/BMS family rows of the union), second pattern sharing a predicate = id 672.
Molecule: CHEMBL1989735 from ChEMBL 36 (SMILES below)."""
import sys, csv, json, os, subprocess
sys.path.insert(0, "python")
import numpy as np
from rdkit import Chem
from cuda_smarts.compile import PRIM, OP_END, OP_PRIM, OP_AND, OP_OR, OP_NOT, OP_TRUE, OP_REC
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class
from cuda_smarts.refmatch import Catalog, MolView, eval_pred
from cuda_smarts import api

PID, OTHER = 619, 672
MOL_ID, MOL = "CHEMBL1989735", "CCOC(=O)COS(=O)(=O)C(F)(F)F"
OPN = {OP_END: "END", OP_PRIM: "PRIM", OP_AND: "AND", OP_OR: "OR", OP_NOT: "NOT", OP_TRUE: "TRUE", OP_REC: "REC"}
PN = {v: k for k, v in PRIM.items()}
BOND_CLASS = ["single", "double", "triple", "aromatic", "other"]   # bit c of a bond mask = (bond type c%5, ring bond if c>=5); a SMARTS bond without symbol = single or aromatic

def decode_mask(m):
    return [f"{BOND_CLASS[c % 5]}{'/ring' if c >= 5 else '/chain'}" for c in range(10) if m >> c & 1]
def decode_code(code):
    out = []
    for (op, prim, lo, hi, _) in code.tolist():
        d = {"op": OPN[op]}
        if op == OP_PRIM: d.update(prim=PN[prim], lo=lo, hi=hi)
        if op == OP_REC: d.update(env=lo)
        out.append(d)
    return out
def steps_json(steps, back):
    out = []
    for (pred, par, nb, bm, bo) in steps:
        out.append(dict(pred=pred, parent_step=par, bond_to_parent=decode_mask(bm) if par >= 0 else None, bond_mask=bm,
                        back_edges=[dict(other_step=o, bond=decode_mask(b), bond_mask=b) for (o, _, b) in back[bo:bo + nb]]))
    return out

rows = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv")))
sm = [r["smarts"] for r in rows]
C, pats, reasons, Z = compile_v2(sm, {})
cat = Catalog(Z)
p0, p1 = cat.pat_range[PID]; steps = cat.steps[p0:p1]
pat_preds = sorted({s[0] for s in steps})
use = {}
for p in range(len(sm)):
    if cat.supported[p]:
        for s in cat.steps[cat.pat_range[p][0]:cat.pat_range[p][1]]: use.setdefault(s[0], set()).add(p)
envs = sorted({e for k in pat_preds for e in [i[2] for i in C.preds[k].tolist() if i[0] == OP_REC]})
env_use = {}
for k, c in enumerate(C.preds):
    for i in c.tolist():
        if i[0] == OP_REC: env_use.setdefault(i[2], set()).add(k)   # tuple (op, prim, lo, hi, pad)
def pred_json(k):
    return dict(id=k, atom_smarts=C.pred_key[k], code=decode_code(C.preds[k]), used_by_patterns=len(use.get(k, [])), also_used_by_pattern_ids=sorted(use.get(k, set()) - {PID})[:12])
def env_json(r):
    s0, s1 = cat.rec_range[r]
    return dict(id=r, smarts=[s for s, v in C.rec_ids.items() if v == r][0], steps=steps_json(cat.rsteps[s0:s1], cat.rback), step_preds=[pred_json(s[0]) for s in cat.rsteps[s0:s1]],
                predicates_that_reference_it=sorted(env_use.get(r, [])))
sched = [("env" if e & 0x8000 else "pred", int(e & 0x7FFF)) for e in Z["sched"].tolist()]
needed = set(pat_preds) | {s[0] for e in envs for s in cat.rsteps[cat.rec_range[e][0]:cat.rec_range[e][1]]}
sched_pat = [x for x in sched if (x[0] == "pred" and x[1] in needed) or (x[0] == "env" and x[1] in envs)]
cf0, cf1 = int(Z["cf_off"][PID]), int(Z["cf_off"][PID + 1]) if "cf_off" in Z else (None, None)

# molecule: pack, reference matcher over the compiled steps (all embeddings), RDKit, engine
mol = Chem.MolFromSmiles(MOL); W = size_class(mol); pk = pack_mols([mol], W); mv = MolView(pk["atoms"], pk["adj"])
rec = [0] * mv.n
def embeddings(steps_, back_, s0, s1, ok):
    outs, img = [], [0] * (s1 - s0)
    def go(k, used):
        if k == s1 - s0: outs.append(tuple(img)); return
        (pred, par, nb, bm, bo) = steps_[s0 + k]
        cand = mv.full & ~used if par < 0 else mv.bondrow(img[par], bm) & ~used
        for (oth, _, bmask) in back_[bo:bo + nb]: cand &= mv.bondrow(img[oth], bmask)
        while cand:
            low = cand & -cand; a = low.bit_length() - 1; cand ^= low
            if ok[k][a]: img[k] = a; go(k + 1, used | low)
    go(0, 0); return outs
for r in range(cat.R):
    s0, s1 = cat.rec_range[r]
    ok = [[eval_pred(cat.pred[cat.rsteps[s][0]], mv, a, rec) for a in range(mv.n)] for s in range(s0, s1)]
    for a in range(mv.n):
        if ok[0][a] and any(e[0] == a for e in embeddings(cat.rsteps, cat.rback, s0, s1, ok)): rec[a] |= 1 << r
ok = [[eval_pred(cat.pred[cat.steps[s][0]], mv, a, rec) for a in range(mv.n)] for s in range(p0, p1)]
emb_steps = embeddings(cat.steps, cat.back, p0, p1, ok)
# step order -> pattern atom order: step k is the pattern atom whose predicate key we recorded; map through RDKit's own match of the same query
q = Chem.MolFromSmarts(sm[PID]); rd = [tuple(x) for x in mol.GetSubstructMatches(q, uniquify=False)]
from cuda_smarts.compile import Compiler
order_keys = [C.pred_key[s[0]] for s in steps]
atom_keys = [Chem.MolFragmentToSmarts(q, atomsToUse=[a.GetIdx()]) for a in q.GetAtoms()]
engine = {PID: bool(api.match([MOL], [sm[PID]], backend="cpu")[0, 0]), OTHER: bool(api.match([MOL], [sm[OTHER]], backend="cpu")[0, 0])}
res = dict(
    commit=subprocess.run(["git", "rev-parse", "HEAD"], capture_output=True, text=True).stdout.strip(),
    pattern=dict(id=PID, smarts=sm[PID], families=rows[PID]["families"], n_atoms=int(rows[PID]["natoms"]),
                 atoms=[dict(index=a.GetIdx(), smarts=atom_keys[a.GetIdx()]) for a in q.GetAtoms()],
                 bonds=[dict(a=b.GetBeginAtomIdx(), b=b.GetEndAtomIdx(), query=b.DescribeQuery().strip().replace("\n", " ")) for b in q.GetBonds()]),
    second_pattern=dict(id=OTHER, smarts=sm[OTHER], families=rows[OTHER]["families"], shared_predicate_ids=sorted(set(s[0] for s in cat.steps[cat.pat_range[OTHER][0]:cat.pat_range[OTHER][1]]) & set(pat_preds))),
    catalog=dict(patterns=len(sm), distinct_atom_predicates=int(Z["n_pred"]), distinct_environments=int(Z["n_env"])),
    pattern_predicate_ids=pat_preds, predicates=[pred_json(k) for k in pat_preds], environments=[env_json(r) for r in envs],
    schedule_for_this_pattern=sched_pat,
    pattern_rows=dict(note="one row per step in match order; pred = atom predicate id; parent_step = earlier step the bond is checked against; back_edges close rings",
                      steps=steps_json(steps, cat.back), step_predicate_ids=[s[0] for s in steps], step_atom_smarts=order_keys),
    molecule=dict(chembl_id=MOL_ID, smiles=MOL, atoms=[a.GetSymbol() for a in mol.GetAtoms()], size_class_W=W,
                  environment_hits_per_atom={str(a): [r for r in envs if rec[a] >> r & 1] for a in range(mv.n) if any(rec[a] >> r & 1 for r in envs)}),
    matches=dict(rdkit_GetSubstructMatches_uniquify_false=rd, reference_matcher_in_step_order=emb_steps,
                 note="rdkit tuple i = molecule atom of pattern atom i (SMARTS order); the reference matcher lists molecule atoms per match step (step order of pattern_rows)",
                 engine_cpu_HasSubstructMatch_bool=engine, rdkit_HasSubstructMatch=dict((str(p), mol.HasSubstructMatch(Chem.MolFromSmarts(sm[p]))) for p in (PID, OTHER))))
json.dump(res, open(sys.argv[1] if len(sys.argv) > 1 else "research/results/exp-020/example_figure/example_figure.json", "w"), indent=1)
print(json.dumps({k: res[k] for k in ("pattern_predicate_ids", "schedule_for_this_pattern", "matches")}, indent=1)[:1800])
