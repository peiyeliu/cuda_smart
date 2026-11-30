import multiprocessing as mp, numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")

def _coo(res):
    """res: list (per molecule) of arrays of pattern indices -> (rows, cols) sorted"""
    if not res: return np.zeros(0, np.int64), np.zeros(0, np.int64)
    r = np.concatenate([np.full(len(x), i, np.int64) for i, x in enumerate(res)]); c = np.concatenate([np.asarray(x, np.int64) for x in res])
    o = np.lexsort((c, r)); return r[o], c[o]

_Q = None
def _init(smarts):
    global _Q; _Q = [Chem.MolFromSmarts(s) for s in smarts]
def _match(blobs):
    return [np.fromiter((k for k, q in enumerate(_Q) if Chem.Mol(b).HasSubstructMatch(q)), dtype=np.int64) for b in blobs]

def r1_loop(mols, smarts):
    """R1: single-threaded double loop of HasSubstructMatch."""
    qs = [Chem.MolFromSmarts(s) for s in smarts]
    return _coo([np.fromiter((k for k, q in enumerate(qs) if m.HasSubstructMatch(q)), dtype=np.int64) for m in mols])

def r3_pool(mols, smarts, procs=None, chunk=1000):
    """R3: R1 in a fork process pool over chunks of `chunk` molecules (molecules shipped as binary blobs; queries parsed once per worker)."""
    blobs = [m.ToBinary() for m in mols]; chunks = [blobs[i:i + chunk] for i in range(0, len(blobs), chunk)]
    with mp.get_context("fork").Pool(procs or mp.cpu_count(), initializer=_init, initargs=(list(smarts),)) as pool:
        return _coo([r for part in pool.imap(_match, chunks) for r in part])

def _filter_catalog(families):
    from rdkit.Chem import FilterCatalog as F
    p = F.FilterCatalogParams()
    for fam in families: p.AddCatalog(getattr(F.FilterCatalogParams.FilterCatalogs, fam))
    c = F.FilterCatalog(p)
    for i in range(c.GetNumEntries()): c.GetEntryWithIdx(i).SetProp("eidx", str(i))
    return c

def r2_filtercatalog(mols, entry_to_pattern, families=("PAINS_A", "PAINS_B", "PAINS_C", "BRENK", "NIH", "ZINC", "CHEMBL_BMS", "CHEMBL_Dundee", "CHEMBL_Glaxo",
                                                       "CHEMBL_Inpharmatica", "CHEMBL_LINT", "CHEMBL_MLSMR", "CHEMBL_SureChEMBL")):
    """R2: RDKit FilterCatalog.GetMatches (first-match-per-entry; the catalog's own SMARTS), single thread. entry_to_pattern: int array mapping catalog entry
    index -> pattern id (experiments/exp-001/catalogs/family_map.csv for the 13 families above)."""
    e2p = np.asarray(entry_to_pattern); cat = _filter_catalog(families)
    res = []
    for m in mols:
        ms = cat.GetMatches(m); res.append(np.unique(e2p[[int(e.GetProp("eidx")) for e in ms]]) if ms else np.zeros(0, np.int64))
    return _coo(res)

_CAT = None; _E2P = None
def _init_cat(families, e2p):
    global _CAT, _E2P; _CAT = _filter_catalog(families); _E2P = e2p
def _match_cat(blobs):
    out = []
    for b in blobs:
        ms = _CAT.GetMatches(Chem.Mol(b)); out.append(np.unique(_E2P[[int(e.GetProp("eidx")) for e in ms]]) if ms else np.zeros(0, np.int64))
    return out

def r4_filtercatalog_pool(mols, entry_to_pattern, procs=None, chunk=1000, families=("PAINS_A", "PAINS_B", "PAINS_C", "BRENK", "NIH", "ZINC", "CHEMBL_BMS", "CHEMBL_Dundee",
                          "CHEMBL_Glaxo", "CHEMBL_Inpharmatica", "CHEMBL_LINT", "CHEMBL_MLSMR", "CHEMBL_SureChEMBL")):
    """R4: R2 in a fork process pool."""
    blobs = [m.ToBinary() for m in mols]; chunks = [blobs[i:i + chunk] for i in range(0, len(blobs), chunk)]
    with mp.get_context("fork").Pool(procs or mp.cpu_count(), initializer=_init_cat, initargs=(tuple(families), np.asarray(entry_to_pattern))) as pool:
        return _coo([r for part in pool.imap(_match_cat, chunks) for r in part])

def r5_substructlibrary(mols, smarts, threads=None):
    """R5: rdSubstructLibrary with PatternHolder fingerprint prescreen, one query at a time with a multithreaded GetMatches."""
    from rdkit.Chem import rdSubstructLibrary as SL
    lib = SL.SubstructLibrary(SL.MolHolder(), SL.PatternHolder())
    for m in mols: lib.AddMol(m)
    hits = {}
    for k, s in enumerate(smarts):
        for i in lib.GetMatches(Chem.MolFromSmarts(s), numThreads=threads or mp.cpu_count(), maxResults=-1): hits.setdefault(int(i), []).append(k)
    return _coo([np.array(hits.get(i, []), np.int64) for i in range(len(mols))])
