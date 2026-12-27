"""Step-budget escapes: a pair whose search runs out of steps must be escaped, never silently lost (exp-018 step F, check 1).

For every kernel mode and a range of budgets, the hits of the kernel plus its escaped pairs must contain every RDKit match
("silent miss" = a match that is neither reported nor escaped), and no hit may be wrong (false positive).
Modes 3 and 9 (count filter) lost matches silently when an environment search overflowed (modes 3/9 at budget <= 20 on v0.1.0).
Quick version: 150 molecules, budgets 1 and 20. Slow version: 1,000 molecules, ten budgets, all modes (RDKit truth ~1 min).
Mode 12 needs the no-dedup catalog and is covered by test_nodedup_low_budget."""
import csv, os, numpy as np, pytest
from rdkit import Chem
gpu = pytest.importorskip("cuda_smarts.gpu")
from cuda_smarts.compile2 import compile_v2
from cuda_smarts.pack import pack_mols, size_class

pytestmark = pytest.mark.gpu
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
MODES = [0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 13]
BUDGETS = [1, 2, 3, 5, 10, 20, 50, 100, 300, 1000]


def _load():
    smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))]
    mols = []
    for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")):
        if l.startswith("#") or not l.strip(): continue
        m = Chem.MolFromSmiles(l.split()[0])
        if m is not None: mols.append(m)
    return smarts, mols


def _truth(smarts, mols, sup):
    qs = [Chem.MolFromSmarts(s) for s in smarts]
    return np.array([[bool(sup[j]) and m.HasSubstructMatch(q) for j, q in enumerate(qs)] for m in mols])


@pytest.fixture(scope="module")
def full():
    smarts, mols = _load(); Z = compile_v2(smarts, {})[3]; sup = np.asarray(Z["supported"]).astype(bool)
    return mols, _truth(smarts, mols, sup), sup, Z


VARIANT = int(os.environ.get("CS_VARIANT", "0"))      # exp-019: run the same tests with a kernel variant (modes without that variant are skipped)


def _catalog(Z, dedup=True):
    G = gpu.GpuCatalog(Z, limit_envs=False, leaf=not dedup); G.set_perm(G.cost_perm()); G.set_sched(); G.set_rq(Z)
    if dedup: G.set_filter(Z); G.set_trie(Z)
    if VARIANT: G.set_variant(VARIANT)
    return G


def _run(G, mols, mode, budget, warps=8):
    if VARIANT and mode not in (0, 10): pytest.skip("variant %d has no mode %d" % (VARIANT, mode))
    """(hits bool[n, M], escaped bool[n, M]) for the molecules of up to 256 atoms (others are skipped, RDKit path)."""
    n = len(mols); got = np.zeros((n, G.M), bool); esc = np.zeros((n, G.M), bool); ok = np.zeros(n, bool)
    for W in (1, 2, 4):
        idx = [i for i, m in enumerate(mols) if size_class(m) == W]
        if not idx: continue
        p = pack_mols([mols[i] for i in idx], W); p["n_mols"] = len(idx); p["W"] = W; p["n_atoms"] = int(p["atom_off"][-1])
        hits, e, _, k = gpu.match(G, gpu.GpuChunk(p), budget=budget, mode=mode, warps=warps, esc_cap=1 << 22)
        assert len(e) == k, "escape list truncated: %d stored of %d" % (len(e), k)   # k = escapes counted on the device; gpu.match relaunches or raises if the list is too small
        got[idx] = np.unpackbits(hits.view(np.uint8), axis=1, bitorder="little")[:, :G.M].astype(bool)
        for a, b in e: esc[idx[int(a)], int(b)] = True
        ok[idx] = True
    return got, esc, ok


def _check(G, mols, truth, sup, mode, budget):
    got, esc, ok = _run(G, mols, mode, budget)
    t = truth & sup[None, :]
    silent = (t & ~got & ~esc)[ok].sum(); fp = (got & ~t)[ok].sum()
    assert silent == 0, "mode %d budget %d: %d matches neither reported nor escaped" % (mode, budget, silent)
    assert fp == 0, "mode %d budget %d: %d false positives" % (mode, budget, fp)


@pytest.mark.parametrize("budget", [1, 20])
@pytest.mark.parametrize("mode", [3, 9, 6, 8])
def test_low_budget_quick(full, mode, budget):
    mols, truth, sup, Z = full; sel = list(range(0, 1000, 7))
    _check(_catalog(Z), [mols[i] for i in sel], truth[sel], sup, mode, budget)


@pytest.mark.slow
@pytest.mark.parametrize("budget", BUDGETS)
@pytest.mark.parametrize("mode", MODES)
def test_low_budget_all_modes(full, mode, budget):
    mols, truth, sup, Z = full
    _check(_catalog(Z), mols, truth, sup, mode, budget)


@pytest.fixture(scope="module")
def nodedup(full):
    smarts, mols = _load(); return compile_v2(smarts, {}, dedup=False)[3]


@pytest.mark.parametrize("budget", [1, 20])
@pytest.mark.parametrize("mode", [11, 12])
def test_nodedup_low_budget_quick(full, nodedup, mode, budget):
    mols, truth, sup, Z = full; sel = list(range(0, 1000, 7))
    _check(_catalog(nodedup, dedup=False), [mols[i] for i in sel], truth[sel], np.asarray(nodedup["supported"]).astype(bool), mode, budget)


@pytest.mark.slow
@pytest.mark.parametrize("budget", BUDGETS)
@pytest.mark.parametrize("mode", [11, 12])
def test_nodedup_low_budget(full, nodedup, mode, budget):
    """no-dedup catalog (modes 11 and 12), 1,000 molecules x 1,155 patterns"""
    mols, truth, sup, Z = full
    _check(_catalog(nodedup, dedup=False), mols, truth, np.asarray(nodedup["supported"]).astype(bool), mode, budget)
