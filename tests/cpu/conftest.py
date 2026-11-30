import csv, os
import numpy as np, pytest
from rdkit import Chem

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
CATALOG_CSV = os.path.join(ROOT, "experiments", "exp-001", "catalogs", "union.csv")   # the 1155-pattern catalog of the paper (RDKit FilterCatalog union)
MOLS = os.path.join(ROOT, "tests", "data", "chembl36_sample1000.smi")

@pytest.fixture(scope="session")
def smarts_1155(): return [r["smarts"] for r in csv.DictReader(open(CATALOG_CSV))]

@pytest.fixture(scope="session")
def mols_1k():
    out = []
    for l in open(MOLS):
        if l.startswith("#"): continue
        m = Chem.MolFromSmiles(l.split("\t")[0]); assert m is not None; out.append(m)
    return out

@pytest.fixture(scope="session")
def gt_1k(mols_1k, smarts_1155):
    """RDKit ground truth (HasSubstructMatch, default params): dict mol -> set(pattern ids); patterns RDKit cannot parse are skipped."""
    pats = [Chem.MolFromSmarts(s) for s in smarts_1155]
    assert all(p is not None for p in pats)
    return [{j for j, p in enumerate(pats) if m.HasSubstructMatch(p)} for m in mols_1k]

@pytest.fixture(scope="session")
def catalog_v2(smarts_1155):
    from cuda_smarts.compile2 import compile_v2
    return compile_v2(smarts_1155, {})   # (C, pats, reasons, Z); empty predicate-frequency table = default 0.5 ordering
