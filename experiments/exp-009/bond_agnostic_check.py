"""Sanity check for G3 over-counts: RDKit hit counts of the PEB queries with every bond replaced by '~'.

Run from the repo root with an environment holding RDKit 2026.03.6 (single-threaded, about a minute):
    python experiments/exp-009/bond_agnostic_check.py
"""
import json
import pickle

from rdkit import Chem

ids, blobs = pickle.load(open("data/er/chunks/chunk_000.pkl", "rb"))
queries = [l for l in open("data/er/query.smarts").read().split("\n") if l.strip()]
rows = {r["q"]: r for r in json.load(open("research/results/exp-009/exp-009-20261129-020946-6kxy/g3_rows.json"))}
mols = [Chem.Mol(b) for b in blobs]
any_bond = Chem.MolFromSmarts("C~C").GetBondWithIdx(0)
for q in (102, 352, 354, 421, 508):
    m = Chem.RWMol(Chem.MolFromSmarts(queries[q]))
    for i in range(m.GetNumBonds()):
        m.ReplaceBond(i, any_bond)
    n = sum(x.HasSubstructMatch(m) for x in mols)
    print(q, "rdkit_gt", rows[q]["n_gt"], "sigmo_full", rows[q]["hits_full"], "rdkit_bonds_ignored", n)
