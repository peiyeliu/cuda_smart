"""CPU engine at small step budgets: every RDKit match must be reported or escaped (exp-018 step F, check 1; no GPU needed)."""
import numpy as np, pytest
from cuda_smarts import cpu
from cuda_smarts.pack import pack_mols, size_class


@pytest.mark.parametrize("budget", [1, 5, 20, 100])
@pytest.mark.parametrize("mode", ["cpu-a", "cpu-b2", "cpu-c2", "cpu-d2", "cpu-d2-nofilter"])
def test_cpu_low_budget_no_silent_miss(mode, budget, mols_1k, catalog_v2, gt_1k):
    Z = catalog_v2[3]; cat = cpu.CpuCatalog(Z); sup = np.asarray(Z["supported"]).astype(bool); silent = fp = 0
    sel = [i for i in range(0, 1000, 5)]
    by_w = {}
    for i in sel: by_w.setdefault(size_class(mols_1k[i]), []).append(i)
    by_w.pop(0, None)
    for W, idx in by_w.items():
        p = pack_mols([mols_1k[i] for i in idx], W); p["W"] = W; p["n_mols"] = len(idx)
        hits, esc, st = cpu.match(cat, p, mode, budget=budget, threads=4)
        escs = {(int(a), int(b)) for a, b in esc}; mol_esc = {int(a) for a, b in esc if int(b) < 0}
        for k, i in enumerate(idx):
            got = {j for j in range(cat.P) if (int(hits[k, j >> 6]) >> (j & 63)) & 1}
            truth = {j for j in gt_1k[i] if sup[j]}
            silent += len({j for j in truth - got if (k, j) not in escs and k not in mol_esc}); fp += len(got - truth)
    assert (silent, fp) == (0, 0), (mode, budget, silent, fp)
