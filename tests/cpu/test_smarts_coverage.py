"""docs/smarts_coverage.md: every 'compiled' / 'answered by RDKit' line, checked against the compiler's real behaviour and against RDKit."""
import numpy as np, pytest
from rdkit import Chem

import cuda_smarts as cs

chain = lambda n: "-".join(["[C]"] * n)
COMPILED = ["[#6]", "c", "[A]", "[a]", "[*]", "[N+]", "[13C]", "[CH3]", "[C;D3]", "[C;v4]", "[C;X4]", "[R]", "[r5]", "[R2]", "[C;x2]", "[C;z2]", "[C;Z1]", "[C;^2]", "[C;h1]",
            "[C,N;!R]", "[#6]=,#[#8]", "C-,=C", "C!@C", "C@C", "C~[#8]", "[$([OX2H])]", "[C;!$(C=O)]", "[$(C(=O)[$(N[$(C=O)])])]", "C.C", "[C;D257]", chain(32)]
ROUTED = {"chirality": ["[C@H](F)(Cl)Br", "[C;@]"], "bond stereo": ["C/C=C/C"], "more than 32 atoms": [chain(33), chain(64)], "value above 32767": ["[C;D40000]"]}
MOLS = ["CCO", "c1ccccc1O", "CC(=O)NC", "C[C@H](F)Cl", "C/C=C/C", "C" * 40, "[13CH4]", "N#CC(=O)O", "OCC(O)CO", "c1ccc2ccccc2c1", "C1CCC1", "CC(C)(C)C"]


def routed_of(pats):
    with cs.Matcher(pats, backend="cpu", procs=1) as m:
        return set(m.rdkit_patterns)


@pytest.mark.parametrize("p", COMPILED)
def test_compiled_patterns_stay_on_the_compiled_path(p):
    assert routed_of([p]) == set(), p


@pytest.mark.parametrize("reason,pats", ROUTED.items())
def test_routed_patterns_go_to_rdkit(reason, pats):
    assert routed_of(pats) == set(range(len(pats))), reason


def test_all_listed_patterns_equal_rdkit():
    pats = COMPILED + [p for v in ROUTED.values() for p in v]
    qs = [Chem.MolFromSmarts(p) for p in pats]; assert all(q is not None for q in qs)
    with cs.Matcher(pats, backend="cpu", procs=1) as m:
        got = m.match(MOLS)
    want = np.array([[Chem.MolFromSmiles(s).HasSubstructMatch(q) for q in qs] for s in MOLS])
    assert np.array_equal(got, want)


def test_unparsable_smarts_raise():
    with pytest.raises(ValueError):
        cs.Matcher(["[C;i]"], backend="cpu", procs=1)


@pytest.mark.parametrize("smi,routed", [("C" * 256, 0), ("C" * 257, 1), ("[255C]", 0), ("[256C]", 1), ("", 1), ("[H][H]", 0), ("[Na+].[Cl-]", 0)])
def test_molecule_routing(smi, routed):
    with cs.Matcher(["[CH3]", "C"], backend="cpu", procs=1) as m:
        m.match([smi]); assert m.stats["rdkit_mols"] == routed


def test_unparsable_molecule():
    with cs.Matcher(["C"], backend="cpu", procs=1) as m:
        with pytest.raises(ValueError):
            m.match(["not a smiles"])
    with cs.Matcher(["C"], backend="cpu", procs=1, invalid="false") as m:
        assert not m.match(["not a smiles"]).any()
