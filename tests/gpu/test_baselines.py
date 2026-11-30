"""Baseline wrappers agree with each other (and with RDKit R1) on 200 ChEMBL molecules x 40 catalog patterns. nvMolKit parts skipped when not installed.
Run: pytest -m baseline tests/gpu/test_baselines.py"""
import csv, os, numpy as np, pytest
from rdkit import Chem
bl = pytest.importorskip("cuda_smarts.baselines")
pytestmark = pytest.mark.baseline
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")

@pytest.fixture(scope="module")
def data():
    mols = [Chem.MolFromSmiles(l.split()[0]) for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")][:200]
    rows = list(csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv"))))
    smarts = [r["smarts"] for r in rows][::29][:40]
    ref = bl.r1_loop(mols, smarts); assert len(ref[0]) > 0
    return mols, smarts, ref

def same(a, b): return np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])

def test_r3_r5(data):
    mols, smarts, ref = data
    assert same(bl.r3_pool(mols, smarts, procs=2, chunk=50), ref)
    assert same(bl.r5_substructlibrary(mols, smarts, threads=2), ref)

@pytest.mark.parametrize("algo", ["dfs", "gsi"])
def test_nvmolkit(data, algo):
    if not bl.nvmolkit_available(): pytest.skip("nvMolKit not installed")
    mols, smarts, ref = data
    qs = [Chem.MolFromSmarts(s) for s in smarts]; ok = bl.nvmolkit_supported(mols[:50], qs)
    keep = np.isin(ref[1], ok); remap = {p: i for i, p in enumerate(ok)}
    exp = (ref[0][keep], np.array([remap[p] for p in ref[1][keep]], np.int64))
    qok = [qs[i] for i in ok]
    assert same(bl.nvmolkit_raw(mols, qok, algo), exp)
    assert same(bl.nvmolkit_lib(mols, qok, algo), exp)

def test_filtercatalog_baselines():
    """R2/R4 (RDKit FilterCatalog, 13 families): R4 == R2, and every R2 hit is a hit of R1 over the 1,155-pattern union catalog. (R2 is not required to
    equal R1: patterns shared by several entries/families are reported through the entries the catalog keeps; see research/results/exp-001.)"""
    mols = [Chem.MolFromSmiles(l.split()[0]) for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")][:60]
    rows = list(csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv"))))
    e2p = np.array([int(r["pattern_id"]) for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/family_map.csv")))])
    ref = bl.r1_loop(mols, [r["smarts"] for r in rows]); r2 = bl.r2_filtercatalog(mols, e2p)
    assert same(bl.r4_filtercatalog_pool(mols, e2p, procs=2, chunk=20), r2)
    assert len(r2[0]) > 0 and set(zip(*map(np.ndarray.tolist, r2))) <= set(zip(*map(np.ndarray.tolist, ref)))
