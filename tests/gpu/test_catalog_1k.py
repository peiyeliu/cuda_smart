"""Full-catalog exactness: 1,000 ChEMBL molecules (tests/data/chembl36_sample1000.smi, CC BY-SA 3.0) x the 1,155-pattern union catalog
(experiments/exp-001/catalogs/union.csv) for GPU modes a1 (pair kernel, mode 1), a0p (10), b2 (8), c2 (9), d2 (6) and d2 without the count filter (7) against RDKit HasSubstructMatch: 0 false positives, 0 false negatives
(patterns the compiler marks unsupported are skipped). Slow (RDKit ground truth ~1 min). Run: pytest -m "gpu and slow" tests/gpu"""
import csv, os, numpy as np, pytest
from rdkit import Chem
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class

pytestmark = [pytest.mark.gpu, pytest.mark.slow]
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")

@pytest.fixture(scope="module")
def setup():
    smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))]
    mols = []
    for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")):
        if l.startswith("#") or not l.strip(): continue
        m = Chem.MolFromSmiles(l.split()[0])
        if m is not None: mols.append(m)
    C, pats, reasons, Z = compile_v2(smarts, {})
    sup = np.asarray(Z["supported"]).astype(bool); qs = [Chem.MolFromSmarts(s) for s in smarts]
    truth = np.array([[bool(sup[j]) and m.HasSubstructMatch(q) for j, q in enumerate(qs)] for m in mols])
    assert truth.sum() > 100 and sup.sum() > 1000   # not vacuous
    return mols, truth, sup, Z

@pytest.mark.parametrize("mode", [10, 8, 9, 6, 1, 7])
def test_union_catalog_exact(setup, mode):
    mols, truth, sup, Z = setup
    G = gpu.GpuCatalog(Z, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z)
    got = np.zeros_like(truth); nesc = 0
    for W in (1, 2, 4):
        idx = [i for i, m in enumerate(mols) if size_class(m) == W]
        if not idx: continue
        p = pack_mols([mols[i] for i in idx], W); p["n_mols"] = len(idx); p["W"] = W; p["n_atoms"] = int(p["atom_off"][-1])
        hits, esc, _, k = gpu.match(G, gpu.GpuChunk(p), budget=10**8, mode=mode, warps=8); nesc += len(esc)
        got[idx] = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :G.M].astype(bool)
    ok = [i for i, m in enumerate(mols) if size_class(m) != 0]
    assert nesc == 0
    assert (got[ok] & ~truth[ok]).sum() == 0, "false positives"
    assert (truth[ok] & ~got[ok]).sum() == 0, "false negatives"
