"""Public API (cuda_smarts.api): CPU backend equals RDKit HasSubstructMatch, including the RDKit paths, warm corpora and errors."""
import csv, os, subprocess, sys
import numpy as np, pytest
from rdkit import Chem, RDLogger
import cuda_smarts as cs

RDLogger.DisableLog("rdApp.*")
ROOT = os.path.join(os.path.dirname(__file__), "..", "..")
EXTRA = ["[C@@H](N)C(=O)O", "C/C=C/C", "[#6]" + "~[#6]" * 35, "c1ccccc1.[Cl,Br]", "[!#1]", "*", "[#1]", "[$([OH]c)]"]   # incl. RDKit-path patterns
HARD = ["C" * 300, "C" * 200, "C" * 100, "[2H]O[2H]", "[H][H]", "[Na+].[Cl-]", "", "N[C@@H](C)C(=O)O", "C/C=C/C"]


@pytest.fixture(scope="module")
def data():
    smarts = [r["smarts"] for r in csv.DictReader(open(os.path.join(ROOT, "experiments/exp-001/catalogs/union.csv")))] + EXTRA
    smi = [l.split()[0] for l in open(os.path.join(ROOT, "tests/data/chembl36_sample1000.smi")) if not l.startswith("#")]
    smi = (HARD + smi)[:300]
    q = [Chem.MolFromSmarts(s) for s in smarts]
    truth = np.array([[m.HasSubstructMatch(p) for p in q] for m in map(Chem.MolFromSmiles, smi)])
    return smarts, smi, truth


@pytest.mark.parametrize("arm", ["cpu-d2", "cpu-c2"])
def test_match_inline(data, arm):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cpu", cpu_arm=arm) as m:
        out = m.match(smi)
        assert out.dtype == bool and out.shape == truth.shape
        assert (out == truth).all(), np.argwhere(out != truth)[:5]
        assert m.rdkit_patterns and m.stats["rdkit_mols"] >= 2 and m.stats["n_mols"] == len(smi)


def test_pool_stream_and_escapes(data):
    smarts, smi, truth = data
    with cs.Matcher(smarts, "cpu", procs=4, task_size=17, budget=5) as m:   # tiny budget forces escapes
        outs = list(m.match_stream([smi[:100], smi[100:101], [], smi[101:]]))
        assert [len(o) for o in outs] == [100, 1, 0, len(smi) - 101]
        assert (np.concatenate(outs) == truth).all()
        assert m.stats["escaped_pairs"] > 0


def test_mol_input_and_functions(data):
    smarts, smi, truth = data
    mols = [Chem.MolFromSmiles(s) for s in smi]
    assert (cs.match(mols, smarts) == truth).all()
    assert (cs.filter(smi, smarts[:50]) == ~truth[:, :50].any(axis=1)).all()
    assert cs.match([], smarts[:3]).shape == (0, 3)
    assert cs.match(smi[:3], []).shape == (3, 0)
    assert (cs.match(smi[:20], EXTRA[:2]) == truth[:20, -len(EXTRA):][:, :2]).all()   # nothing compiles: all RDKit


@pytest.mark.parametrize("procs", [1, 3])
def test_pack_save_load(data, tmp_path, procs):
    smarts, smi, truth = data
    big = smi * 8 if procs > 1 else smi   # > INLINE_MAX: uses the pool
    t = np.tile(truth, (len(big) // len(smi), 1))
    c = cs.pack(big, procs=procs)
    cs.save(c, str(tmp_path / "c"))
    c2 = cs.load(str(tmp_path / "c"))
    assert len(c2) == len(big)
    with cs.Matcher(smarts, "cpu", procs=procs, budget=50) as m:
        assert (m.match(c) == t).all()
        assert (m.match(c2) == t).all()
        assert (m.match(big) == t).all()
    with cs.Matcher(smarts[:40], "cpu", procs=procs) as m:    # a second policy on the same corpus
        assert (m.match(c2) == t[:, :40]).all()


def test_errors(data):
    smarts, smi, _ = data
    with pytest.raises(ValueError, match="position"):
        cs.match(["CCO", "not_a_smiles"], ["CO"])
    out = cs.match(["CCO", "not_a_smiles", None], ["CO"], invalid="false")
    assert out.tolist() == [[True], [False], [False]]
    assert cs.filter(["CCN", "not_a_smiles"], ["CO"], invalid="false").tolist() == [True, False]
    with pytest.raises(ValueError, match="SMARTS"):
        cs.match(["C"], ["[C"])
    with pytest.raises(ValueError, match="backend"):
        cs.match(["C"], ["C"], backend="auto")
    with pytest.raises(TypeError):
        cs.match("CCO", ["CO"])
    with pytest.raises(ValueError, match="unsanitized"):
        cs.match([Chem.MolFromSmiles("C1CC1", sanitize=False)], ["CO"])


def test_pack_name_stays_function_and_module():
    code = ("import cuda_smarts.pack as P, cuda_smarts as cs\nfrom cuda_smarts.pack import pack_mols\n"
            "assert callable(cs.pack) and P.pack_mols is pack_mols\nassert len(cs.pack(['CCO'])) == 1\n"
            "from cuda_smarts import pack\nassert pack.size_class and len(pack(['C'])) == 1")
    subprocess.run([sys.executable, "-c", code], check=True, env=dict(os.environ, PYTHONPATH=os.path.join(ROOT, "python")))
