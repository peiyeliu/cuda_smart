"""Public API, CUDA backend: equals RDKit HasSubstructMatch, incl. split catalogs, escapes, forced re-launches and warm corpora."""
import csv, os
import numpy as np, pytest
from rdkit import Chem, RDLogger
import cuda_smarts as cs

RDLogger.DisableLog("rdApp.*")
pytestmark = [pytest.mark.gpu, pytest.mark.slow]
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
EXTRA = ["[C@@H](N)C(=O)O", "[#6]" + "~[#6]" * 35, "c1ccccc1.[Cl,Br]", "*", "[#1]"]
HARD = ["C" * 300, "C" * 200, "C" * 100, "[2H]O[2H]", "[H][H]", "[Na+].[Cl-]", "", "N[C@@H](C)C(=O)O"]


@pytest.fixture(scope="module")
def data():
    rows = list(csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv"))))
    smarts = [r["smarts"] for r in rows] + EXTRA + [rows[0]["smarts"]] * 2                  # > 1 sub-catalog or not: duplicates allowed
    smarts += ["[#%d]~[#6]~[#%d]" % (a, b) for a in (5, 6, 7, 8, 9, 14, 15, 16, 17, 35) for b in range(1, 25)]   # forces a split (> 1280)
    smi = [l.split()[0] for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")]
    smi = HARD + smi
    q = [Chem.MolFromSmarts(s) for s in smarts]
    truth = np.array([[m.HasSubstructMatch(p) for p in q] for m in map(Chem.MolFromSmiles, smi)])
    return smarts, smi, truth


def test_inline_and_split(data):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda") as m:
        assert m.n_sub >= 2
        out = m.match(smi)
        assert (out == truth).all(), np.argwhere(out != truth)[:5]
        assert m.stats["sub_catalog_passes"] == m.n_sub * m.stats["gpu_launch_parts"]


def test_forced_relaunch_and_escapes(data):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cuda", budget=2, esc_cap=16) as m:      # tiny step budget: escapes overflow the list
        assert (m.match(smi) == truth).all()
        assert m.stats["escaped_pairs"] > 16 and m.stats["relaunch_esc"] > 0
    with cs.Matcher(smarts, "cuda", coo_cap=64) as m:                # tiny hit list: the compaction is re-run
        assert (m.match(smi) == truth).all()
        assert m.stats["relaunch_coo"] > 0


def test_pool_stream_and_corpus(data, tmp_path):
    smarts, smi, truth = data
    big = smi * 3
    t = np.tile(truth, (3, 1))
    with cs.Matcher(smarts, "cuda", procs=6, budget=20) as m:
        assert (m.match(big) == t).all()
        outs = list(m.match_stream([big[:700], [], big[700:]]))
        assert (np.concatenate(outs) == t).all()
        c = m.pack(big)
        assert (m.match(c) == t).all()
        cs.save(c, str(tmp_path / "c"))
        assert (m.match(cs.load(str(tmp_path / "c"))) == t).all()


def test_all_rdkit_catalog(data):
    _, smi, _ = data
    out = cs.match(smi[:20], EXTRA[:1], "cuda")
    assert out.shape == (20, 1)
