"""RDKit-only reproducer (no GPU, no nvMolKit): RDKit's HasSubstructMatch differs between the original molecule object (ChEMBL SMILES parsed by RDKit) and the object obtained by parsing a different random SMILES of the same molecule.
Part 1 uses the stored RDKit binary mol blobs (exact objects); part 2 re-parses atom-order SMILES of the same objects (shows the representation dependence without pickles).
Usage: python reproduce_reparse.py   (reads reparse_cases.json next to it)"""
import json, os, rdkit
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "reparse_cases.json"))); print("rdkit", rdkit.__version__, "(file recorded with", d["rdkit_version"] + ")")
n = d1 = d2 = 0
for m in d["molecules"]:
    o = Chem.Mol(bytes.fromhex(m["original_blob_hex"])); o2 = Chem.MolFromSmiles(m["original_smiles_atom_order"])
    for p in m["pairs"]:
        v = str(p["variant"]); vb = Chem.Mol(bytes.fromhex(m["variant_blob_hex"][v])); v2 = Chem.MolFromSmiles(m["variant_smiles_atom_order"][v]); q = Chem.MolFromSmarts(p["smarts"]); n += 1
        a, b = o.HasSubstructMatch(q), vb.HasSubstructMatch(q); c, e = o2.HasSubstructMatch(q), v2.HasSubstructMatch(q); d1 += (a != b); d2 += (c != e)
        print(f"sample mol {m['chembl_sample_index']:7d} pattern {p['pattern_id']:4d} variant {v}: blobs original={a!s:5} reparsed={b!s:5} | atom-order-SMILES original={c!s:5} reparsed={e!s:5}")
print(f"{n} (molecule, pattern, variant) pairs; {d1} differ with the stored objects, {d2} differ when re-parsing atom-order SMILES")
