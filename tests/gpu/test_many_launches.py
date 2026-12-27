"""Many launches over several chunks in one process (normal build): modes, warps, both output paths, repeated (exp-018 step A/M).
The old library crashed in this pattern under the special launch-log build; this test shows whether the normal build survives and keeps answering the same."""
import csv, os, numpy as np, pytest
from rdkit import Chem

pytestmark = [pytest.mark.gpu, pytest.mark.slow]
from cuda_smarts import gpu
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class

ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
# (mode, warps, variant): exp-019 adds modes 12 (no-dedup catalog) and 13, and the kept T3 versions (variant 1) of modes 0 and 10
MODES = [(1, 4, 0), (0, 8, 0), (10, 8, 0), (0, 8, 1), (10, 8, 1), (2, 8, 0), (3, 8, 0), (4, 8, 0), (5, 8, 0), (6, 8, 0), (6, 16, 0), (7, 8, 0), (8, 4, 0), (9, 8, 0), (11, 8, 0), (12, 8, 0), (13, 8, 0)]


def test_many_launches_stay_correct():
    smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))][:300]
    mols = [Chem.MolFromSmiles(l.split()[0]) for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#") and l.strip()]
    Z = compile_v2(smarts, {})[3]
    G = gpu.GpuCatalog(Z, limit_envs=False); G.set_perm(G.cost_perm()); G.set_sched(); G.set_filter(Z); G.set_trie(Z); G.set_rq(Z)
    ZN = compile_v2(smarts, {}, dedup=False)[3]      # mode 12: shared leaf bit sets on the no-dedup catalog
    GN = gpu.GpuCatalog(ZN, limit_envs=False, leaf=True); GN.set_perm(GN.cost_perm()); GN.set_sched(); GN.set_rq(ZN)
    chunks = []
    for W in (1, 2, 4):
        idx = [i for i, m in enumerate(mols) if size_class(m) == W]
        for part in np.array_split(idx, 3 if W == 1 else 1):
            if len(part) == 0: continue
            p = pack_mols([mols[i] for i in part], W); p.update(n_mols=len(part), W=W, n_atoms=int(p["atom_off"][-1])); chunks.append(gpu.GpuChunk(p))
    assert len(chunks) >= 4
    ref = {}; launches = 0
    import random; rnd = random.Random(42)
    for rep in range(8):                      # reps 0-3 in mode order, reps 4-7 shuffled
        for ci, ch in enumerate(chunks):
            order = list(MODES)
            if rep >= 4: rnd.shuffle(order)
            for mode, warps, variant in order:
                Gm = GN if mode == 12 else G; Gm.set_variant(variant if mode in (0, 10) else 0)
                hits, esc, _, k = gpu.match(Gm, ch, budget=100000, mode=mode, warps=warps); launches += 1
                assert k == 0
                key = (ci, "dense")
                if key not in ref: ref[key] = hits.copy()
                assert np.array_equal(hits, ref[key]), (rep, ci, mode, warps, variant)
                mol, pat, esc2, _, ne = gpu.match_coo(Gm, ch, budget=100000, mode=mode, warps=warps); launches += 1
                dense = np.zeros((ch.n, G.M), bool); dense[mol, pat] = True
                bits = np.unpackbits(ref[key].view(np.uint8), axis=1, bitorder="little")[:, :G.M].astype(bool)
                assert ne == 0 and np.array_equal(dense, bits), (rep, ci, mode, warps, variant)
    assert launches >= 1000
