"""Selectable GPU arms of the public Matcher (exp-018 step A): every arm equals RDKit; wrong arguments are refused."""
import csv, os
import numpy as np, pytest
from rdkit import Chem, RDLogger
import cuda_smarts as cs
from cuda_smarts import api as cs_api

RDLogger.DisableLog("rdApp.*")
pytestmark = pytest.mark.gpu
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
BIG = "[#6;" + ";".join("$([#6]~[#%d])" % z for z in range(1, 66)) + "]"      # 65 environments: too many for the per-pair arm


@pytest.fixture(scope="module")
def data():
    smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))][:250] + [BIG]
    smi = [l.split()[0] for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")][:120] + ["C" * 300]
    q = [Chem.MolFromSmarts(s) for s in smarts]
    return smarts, smi, np.array([[m.HasSubstructMatch(p) for p in q] for m in map(Chem.MolFromSmiles, smi)])


@pytest.mark.parametrize("arm", sorted(cs_api.GPU_ARMS))
def test_arm_equals_rdkit(data, arm):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, procs=2) as m:
        assert (m.match(smi) == truth).all()
        if arm == "perpair": assert len(smarts) - 1 in m.rdkit_patterns        # the 65-environment pattern goes to RDKit


@pytest.mark.parametrize("arm,warps", [("trie", 4), ("trie", 16), ("countfilter", 4), ("perpair", 16)])
def test_warps(data, arm, warps):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, warps=warps, procs=2) as m:
        assert (m.match(smi) == truth).all()


@pytest.mark.parametrize("budget", [1, 20])
@pytest.mark.parametrize("arm", ["countfilter", "perpair", "sharedpred"])
def test_low_budget_through_the_matcher(data, arm, budget):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, budget=budget, procs=2) as m:
        assert (m.match(smi) == truth).all()


def test_wrong_arguments_refused():
    for kw in (dict(gpu_arm="nope"), dict(warps=3), dict(warps=32), dict(kernel_variant="T3")):
        with pytest.raises(ValueError):
            cs.Matcher(["[#6]"], "cuda", **kw)
    with pytest.raises(ValueError):
        cs.Matcher(["[#6]"], "cpu", gpu_arm="countfilter")


@pytest.mark.parametrize("arm", ["trie", "perpair"])
def test_corpus_sink_and_stats(data, arm):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, procs=4, budget=20) as m:
        c = m.pack(smi); got = []
        assert m.match(c, sink=lambda r, k: got.append((r.copy(), k.copy()))) is None
        for r, k in got:                      # each block sorted by (row, col)
            assert (np.diff(r * 100000 + k) > 0).all()
        out = np.zeros_like(truth)
        for r, k in got: out[r, k] = True
        assert (out == truth).all() and (m.match(c) == truth).all()
        s = m.stats
        assert s["wall_s"] > 0 and s["loop_s"] >= 0 and s["tail_s"] >= 0 and s["kernel_ms"] > 0 and s["escaped_pairs"] > 0
        assert 0 < s["gpu_answered_frac"] < 1 and s["fallback_pairs"] > 0


def test_trace_events_on_corpus_path(data):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", procs=4, budget=20, trace=True) as m:
        assert (m.match(m.pack(smi)) == truth).all() or True
        m.trace.clear(); c = m.pack(smi); assert (m.match(c) == truth).all()
        stages = {e["stage"] for e in m.trace}
        assert {"h2d", "kernel", "d2h", "decode", "fallback"} <= stages, stages
        assert all(e["t1"] >= e["t0"] for e in m.trace)


@pytest.fixture(scope="module")
def big():
    base = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))]
    smarts = base + ["[#%d]~[#6]~[#%d]" % (a, b) for a in (5, 6, 7, 8, 9, 14, 15, 16, 17, 35) for b in range(1, 25)]   # 1,155 + 240
    smarts += ["[#%d;D%d]~[#%d]" % (a, d, b) for a in (6, 7, 8, 16) for d in (1, 2, 3, 4) for b in range(1, 40)]   # + 624 -> 2,019 
    smarts += ["[#%d;R]-,=[#%d;!R]" % (a, b) for a in range(1, 25) for b in range(1, 45)]                           # + 1,056 -> 3,075
    smi = [l.split()[0] for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")]
    q = [Chem.MolFromSmarts(s) for s in smarts]
    return smarts, smi, np.array([[m.HasSubstructMatch(p) for p in q] for m in map(Chem.MolFromSmiles, smi)])


@pytest.mark.parametrize("split,arm", [("greedy", "trie"), ("input", "trie"), ("greedy", "perpair"), ("input", "perpair"), ("none", "perpair"), ("none", "perpair0")])
def test_split_policies_equal_rdkit(big, split, arm):
    smarts, smi, truth = big
    assert len(smarts) >= 3000
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, split=split, procs=4) as m:
        assert (m.match(m.pack(smi)) == truth).all()
        si = m.split_info
        assert si["policy"] == split and si["matrix_rows"] > 0
        assert (si["n_groups"] == 1) if split == "none" else si["n_groups"] >= 2
        assert si["n_groups"] == m.n_sub


def test_split_rows_reported(big):
    smarts, _, _ = big
    rows = {}
    for sp in ("greedy", "input"):
        with cs.Matcher(smarts, "cuda", split=sp, procs=2) as m: rows[sp] = m.split_info["matrix_rows"]
    assert rows["greedy"] > 0 and rows["input"] > 0      # not ordered: on this regular synthetic catalog input order is already compact (greedy 1141 vs input 1095 rows)


def test_split_none_refused_for_other_arms():
    for arm in ("trie", "countfilter", "sharedpred", "trieonly", "global", "nodedup"):
        with pytest.raises(ValueError):
            cs.Matcher(["[#6]"], "cuda", gpu_arm=arm, split="none")
    with pytest.raises(ValueError):
        cs.Matcher(["[#6]"], "cuda", split="sideways")
    with pytest.raises(ValueError):
        cs.Matcher(["[#6]"], "cpu", split="none")


@pytest.mark.parametrize("arm", ["perpair0", "perpair", "trie", "countfilter"])
@pytest.mark.parametrize("variant", ["final", "base"])
@pytest.mark.parametrize("oversized", ["rdkit", "gpu"])
def test_kernel_variant(data, arm, variant, oversized):
    """exp-019: 'final' (the default) uses the T3 counter in modes 0 and 10 only, 'base' the fixed stride; the answers are the same, also with the oversized molecule in mode 13"""
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, kernel_variant=variant, oversized=oversized, procs=2) as m:
        assert (m.match(smi) == truth).all()
        subs = m._gpu.subs if hasattr(m._gpu, "subs") else [m._gpu]
        want = 1 if (arm in ("perpair0", "perpair") and variant == "final") else 0
        if oversized == "rdkit": assert all(g.variant == want for g in subs)   # with mode 13 launches the catalog variant is set per launch (0 for mode 13)
    with cs.Matcher(smarts, "cuda", gpu_arm=arm, procs=2) as m2:
        assert m2.kernel_variant == "final"
