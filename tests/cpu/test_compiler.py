import numpy as np
from cuda_smarts.compile import compile_catalog
from cuda_smarts.compile2 import compile_v2

def test_all_1155_patterns_supported(catalog_v2, smarts_1155):
    C, pats, reasons, Z = catalog_v2
    assert Z["supported"].shape[0] == len(smarts_1155) == 1155 and int(Z["supported"].sum()) == 1155 and not reasons

def test_unsupported_reasons_reported():
    # chirality and reaction-style/atom-map features are not compiled: they must be flagged with a reason, never silently dropped
    smarts = ["[C@](F)(Cl)Br", "[C:1]O", "c1ccccc1", "[$(C=O)]N"]
    C, pats, reasons, Z = compile_v2(smarts, {})
    sup = Z["supported"].astype(bool)
    assert sup[2] and sup[3]
    for i in range(len(smarts)):
        if not sup[i]: assert i in reasons and reasons[i]

def test_no_dedup_flag(smarts_1155):
    sub = smarts_1155[:150]
    _, _, _, Zd = compile_v2(sub, {}); _, _, _, Zn = compile_v2(sub, {}, dedup=False)
    assert int(Zn["n_pred"]) >= int(Zd["n_pred"])           # no predicate sharing across occurrences
    assert int(Zn["trie_root_n"]) == 0 and int(Zd["trie_root_n"]) > 0   # no-dedup catalogs carry an empty trie
    assert np.array_equal(Zd["supported"], Zn["supported"])

def test_compile_is_deterministic(smarts_1155):
    sub = smarts_1155[:100]
    a = compile_v2(sub, {})[3]; b = compile_v2(sub, {})[3]
    for k in a: assert np.array_equal(a[k], b[k]), k
