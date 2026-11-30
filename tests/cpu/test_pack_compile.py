"""Unit tests for the packer, compiler and python reference matcher (run: pytest tests/cspk -q with the cuda_smart env)."""
import sys, os

import numpy as np, pytest
from rdkit import Chem
from cuda_smarts.pack import pack_mols, write_cspk, read_cspk, atom_fields
from cuda_smarts.compile import compile_catalog, serialize
from cuda_smarts.refmatch import Catalog, MolView, match_mol

SMILES = ["c1ccccc1O", "CC(=O)[O-]", "C[NH3+]", "[2H]C(Cl)(Cl)Cl", "C1CC1N", "OC(=O)c1ccc(N)cc1", "[nH]1cccc1", "O=S(=O)(N)c1ccccc1", "C#CC=C", "[Na+].[Cl-]"]
SMARTS = ["c1ccccc1", "[OX2H]", "[$([NX3;H2])]", "C(=O)[O-,OH]", "[#6;R1]~[#7]", "[nH]", "[2H]", "[Cl;D1]", "[!#6;!#1]", "[c;!$(c-O)]", "[CH3,CH2;!R]", "C=,#C", "[N;+0;H2]", "S(=O)(=O)N"]

def run(smiles, smarts):
    mols = [Chem.MolFromSmiles(s) for s in smiles]
    C, cp, reasons = compile_catalog(smarts); Z = serialize(C, cp, reasons, len(smarts)); cat = Catalog(Z)
    assert not reasons, reasons
    p = pack_mols(mols, 1); out = []
    for k, m in enumerate(mols):
        o, o2 = int(p["atom_off"][k]), int(p["atom_off"][k + 1]); mv = MolView(p["atoms"][o:o2], p["adj"][o:o2]); out.append(set(match_mol(cat, mv)))
    return mols, out

def test_matches_rdkit():
    mols, hits = run(SMILES, SMARTS)
    for m, h in zip(mols, hits):
        exp = {i for i, s in enumerate(SMARTS) if m.HasSubstructMatch(Chem.MolFromSmarts(s))}
        assert h == exp, (Chem.MolToSmiles(m), h ^ exp)

def test_roundtrip_file(tmp_path):
    mols = [Chem.MolFromSmiles(s) for s in SMILES]; p = pack_mols(mols, 1); f = tmp_path / "a.cspk"; write_cspk(str(f), 1, list(range(len(mols))), p)
    r = read_cspk(str(f)); assert r["n_mols"] == len(mols) and np.array_equal(r["atoms"], p["atoms"]) and np.array_equal(r["adj"], p["adj"])

def test_h_counts_match_rdkit():
    m = Chem.MolFromSmiles("[nH]1cccc1C[NH3+]"); f = atom_fields(m)
    for a, t in zip(m.GetAtoms(), f): assert t[3] == a.GetTotalNumHs(True) and t[4] == a.GetNumImplicitHs() and t[5] == a.GetTotalNumHs(False)
