"""nvMolKit baselines (optional dependency, tested with 0.7.0 built for sm_120). Patterns that nvMolKit rejects raise from its API; filter them first with
`nvmolkit_supported`."""
import numpy as np

def nvmolkit_available():
    try:
        import nvmolkit.substructure  # noqa: F401
        return True
    except Exception:
        return False

def _imports():
    try:
        from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
        from nvmolkit.substruct_library import SubstructLibrary
    except Exception as e:
        raise ImportError("nvMolKit (>=0.7, CUDA build) is required for this baseline: %s" % e)
    return hasSubstructMatch, SubstructSearchConfig, SubstructLibrary

def nvmolkit_supported(mols_probe, queries):
    """indices of the query molecules (Chem.MolFromSmarts) that nvMolKit accepts"""
    has, Cfg, _ = _imports(); ok = []
    for i, q in enumerate(queries):
        try: has(mols_probe, [q], Cfg()); ok.append(i)
        except Exception: pass
    return ok

def nvmolkit_raw(mols, queries, algorithm="dfs", batch=4096, chunk=100000):
    """raw API: hasSubstructMatch(mols, queries, SubstructSearchConfig(batchSize=batch, algorithm=...)), molecules in groups of `chunk`.
    algorithm: 'dfs' or 'gsi' (as accepted by SubstructSearchConfig in the installed nvMolKit)."""
    has, Cfg, _ = _imports(); cfg = Cfg(batchSize=batch, algorithm=algorithm); R, C = [], []
    for s in range(0, len(mols), chunk):
        i, j = np.nonzero(has(mols[s:s + chunk], queries, cfg)); R.append(i.astype(np.int64) + s); C.append(j.astype(np.int64))
    r = np.concatenate(R) if R else np.zeros(0, np.int64); c = np.concatenate(C) if C else np.zeros(0, np.int64)
    o = np.lexsort((c, r)); return r[o], c[o]

def nvmolkit_lib(mols, queries, algorithm="dfs", batch=4096):
    """library API: SubstructLibrary(config, True) built once, one asynchronous getMatches per query."""
    _, Cfg, Lib = _imports(); lib = Lib(Cfg(batchSize=batch, algorithm=algorithm), True); lib.addMols(mols); lib.finalize()
    futs = [lib.getMatches(q) for q in queries]; R, C = [], []
    for j, f in enumerate(futs):
        idx = np.asarray(f.result(), np.int64); R.append(idx); C.append(np.full(len(idx), j, np.int64))
    r = np.concatenate(R) if R else np.zeros(0, np.int64); c = np.concatenate(C) if C else np.zeros(0, np.int64)
    o = np.lexsort((c, r)); return r[o], c[o]
