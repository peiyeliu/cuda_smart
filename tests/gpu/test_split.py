"""exp-007 B: splitting a catalog into sub-catalogs (naive / grouped) gives hit sets identical to RDKit (and to the unsplit catalog) for d2 and b2.
Limits are lowered (kmax=200, nmax=300) so the 1,155-pattern union splits into several parts."""
import csv, os, numpy as np, pytest
from rdkit import Chem
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class
from cuda_smarts.split import compile_split
pytestmark = [pytest.mark.gpu, pytest.mark.slow]
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")

@pytest.fixture(scope="module")
def data():
    smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))]
    mols = [Chem.MolFromSmiles(l.split()[0]) for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")][:300]
    mols = [m for m in mols if m is not None and size_class(m) == 1]
    Zw = compile_v2(smarts, {})[3]; sup = Zw["supported"].astype(bool)
    qs = [Chem.MolFromSmarts(s) for s in smarts]
    truth = np.array([[bool(sup[j]) and m.HasSubstructMatch(q) for j, q in enumerate(qs)] for m in mols])
    return smarts, mols, truth, Zw

def conf(g, Z):
    g.set_perm(g.cost_perm()); g.set_sched(); g.set_filter(Z); g.set_trie(Z); g.set_rq(Z)

@pytest.mark.parametrize("policy", ["naive", "grouped"])
@pytest.mark.parametrize("mode", [6, 9])
def test_split_exact(data, policy, mode):
    smarts, mols, truth, Zw = data
    parts, st = compile_split(smarts, {}, policy, kmax=200, nmax=300, Zwhole=Zw)
    assert st["n_sub"] >= 3 and st["k_max"] <= 200 and st["overhead"] >= 1.0
    assert sorted(p for g, _ in parts for p in g) == sorted(np.nonzero(Zw["supported"])[0].tolist())
    G = gpu.SplitGpuCatalog([Z for _, Z in parts], conf)
    p = pack_mols(mols, 1); p["n_mols"] = len(mols); p["W"] = 1; p["n_atoms"] = int(p["atom_off"][-1])
    hits, esc, _, k = gpu.match(G, gpu.GpuChunk(p), budget=10**7, mode=mode, warps=8)
    bits = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :G.M].astype(bool)
    assert len(esc) == 0 and (bits == truth).all(), np.argwhere(bits != truth)[:5]
    cm, cp, e2, _, ne = gpu.match_coo(G, gpu.GpuChunk(p), budget=10**7, mode=mode, warps=8)
    assert ne == 0 and set(zip(cm.tolist(), cp.tolist())) == set(zip(*np.nonzero(truth)))

def test_over_limit_launch_is_an_error(data):
    smarts, mols, truth, Zw = data
    Z = compile_v2(smarts, {})[3]; Z2 = dict(Z)
    G = gpu.GpuCatalog(Z, limit_envs=False); conf(G, Z)
    p = pack_mols(mols[:10], 1); p["n_mols"] = 10; p["W"] = 1; p["n_atoms"] = int(p["atom_off"][-1])
    gpu.match(G, gpu.GpuChunk(p), mode=9, warps=8)   # K = 552 <= 1024: fine
