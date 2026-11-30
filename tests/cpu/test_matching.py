"""Reference matcher (python) and the CPU engine (C++) vs RDKit on the 1k x 1155 sample (ChEMBL 36)."""
import numpy as np, pytest
from cuda_smarts import cpu
from cuda_smarts.pack import pack_mols, size_class
from cuda_smarts.refmatch import MolView
from cuda_smarts.refmatch2 import Catalog2, match_b, match_c, match_d

def _pack(mols, W):
    p = pack_mols(mols, W); p["W"] = W; p["n_mols"] = len(mols); return p   # same fields read_cspk() returns

def test_reference_matcher_vs_rdkit(mols_1k, catalog_v2, gt_1k):
    cat = Catalog2(catalog_v2[3]); bad = 0
    for i in range(0, 1000, 20):                      # every 20th molecule (50 mols x 1155); the full set is covered by the CPU-engine test
        m = mols_1k[i]; W = size_class(m)
        if W == 0: continue
        p = pack_mols([m], W); mv = MolView(p["atoms"], p["adj"])
        for fn in (match_b, match_d):
            bad += len(set(fn(cat, mv)) ^ gt_1k[i])
    assert bad == 0

@pytest.mark.parametrize("mode", ["cpu-a", "cpu-b2", "cpu-c2", "cpu-d2"])
def test_cpu_engine_exact_on_1k(mode, mols_1k, catalog_v2, gt_1k):
    """0 FP / 0 FN vs RDKit on 1,000 molecules x 1,155 patterns. Step-budget escapes are answered by RDKit (as in the pipeline) and counted."""
    from rdkit import Chem
    Z = catalog_v2[3]; cat = cpu.CpuCatalog(Z); fp = fn = n_esc = 0
    by_w = {}
    for i, m in enumerate(mols_1k): by_w.setdefault(size_class(m), []).append(i)
    by_w.pop(0, None)                                  # >256 atoms: RDKit path
    for W, idx in by_w.items():
        p = _pack([mols_1k[i] for i in idx], W)
        hits, esc, st = cpu.match(cat, p, mode, budget=100000, threads=4)
        n_esc += len(esc); escs = {(int(a), int(b)) for a, b in esc}
        for k, i in enumerate(idx):
            got = {j for j in range(cat.P) if (int(hits[k, j >> 6]) >> (j & 63)) & 1}
            got = {j for j in got if (k, j) not in escs} | {j for (kk, j) in escs if kk == k and j in gt_1k[i]}   # escapes: RDKit answer
            fp += len(got - gt_1k[i]); fn += len(gt_1k[i] - got)
    assert (fp, fn) == (0, 0), (mode, fp, fn, n_esc)

def test_cpu_engine_nodedup_catalog(mols_1k, smarts_1155, gt_1k):
    from cuda_smarts.compile2 import compile_v2
    Z = compile_v2(smarts_1155, {}, dedup=False)[3]; cat = cpu.CpuCatalog(Z); idx = [i for i, m in enumerate(mols_1k) if size_class(m) == 1][:300]
    p = _pack([mols_1k[i] for i in idx], 1); hits, esc, st = cpu.match(cat, p, "cpu-b2", threads=4); escs = {(int(a), int(b)) for a, b in esc}
    for k, i in enumerate(idx):
        got = {j for j in range(cat.P) if (int(hits[k, j >> 6]) >> (j & 63)) & 1 and (k, j) not in escs}
        assert got == gt_1k[i] - {j for (kk, j) in escs if kk == k}
