"""Find a stored RDKit ground truth for a cell: the cell's molecules and patterns are looked up by their text in the truth folders made by ground_truth.py (on the CPU pod).
A cell's truth is a column selection (patterns that are a subset of the stored list, by SMARTS text) and a row selection (molecules found in the stored list by SMILES text, any order or prefix)
of a stored truth, so a smaller catalog, a nested list, the 100k sample of the full set or a first million rows need no new ground truth. Nothing is ever computed here.
  find_truth(truth_dir, smiles, patterns, lazy=False) -> (rows int32, cols int32, info)   raises TruthMissing (message names the closest folder and what is missing)
  With lazy=True and a cell that IS the stored truth (identity) whose folder has a valid fingerprint.json (made once by truth_fingerprint.py), nothing is loaded: the result is
  (LazyTruth, None, info); the truth's SHA-256 comes from counts.json and its fingerprint from fingerprint.json, and LazyTruth.load() reads the pairs only when a failure needs its differences."""
import csv, hashlib, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))


class TruthMissing(RuntimeError):
    pass


class LazyTruth:
    """the stored truth of an identity cell, not held in memory: its SHA-256 (counts.json) and fingerprint (fingerprint.json) are known; load() reads the int32 pairs when asked"""
    def __init__(self, folder, sha256, fingerprint, n_pairs, fname="pairs.npz"):
        self.folder, self.sha256, self.fingerprint, self.n_pairs, self.fname = folder, sha256, tuple(int(x) for x in fingerprint), int(n_pairs), fname

    def known(self):
        return dict(sha=self.sha256, fp=self.fingerprint)

    def load(self):
        z = np.load(os.path.join(self.folder, self.fname)); r = z["rows"].astype(np.int32, copy=False); c = z["cols"].astype(np.int32, copy=False); return r, c


def read_fingerprint(folder, cnt):
    """the folder's fingerprint.json when it belongs to this truth (same SHA-256 and pair count as counts.json), else None"""
    f = os.path.join(folder, "fingerprint.json")
    try:
        d = json.load(open(f))
        if d["sha256"] == cnt["sha256"] and int(d["n_pairs"]) == int(cnt["n_pairs"]) and len(d["fingerprint"]) == 3 and int(d["fingerprint"][0]) == int(cnt["n_pairs"]): return d
    except (OSError, ValueError, KeyError, TypeError): pass
    return None


def mol_keys(smiles):
    """same function as ground_truth.mol_key"""
    return np.array([int.from_bytes(hashlib.blake2b(x.encode(), digest_size=8).digest(), "little", signed=True) for x in smiles], np.int64)


def _folders(truth_dir):
    if not truth_dir or not os.path.isdir(truth_dir): return []
    out = []
    for d in sorted(os.listdir(truth_dir)):
        p = os.path.join(truth_dir, d)
        if all(os.path.exists(os.path.join(p, f)) for f in ("pairs.npz", "counts.json", "mol_keys.npy", "patterns.csv")): out.append(p)
    return out


def select_pairs(R, C, mrow, cidx, n_pat, n_mol, chunk=1 << 26):
    """the cell's pairs from the stored (sorted) master pairs R, C (int32). mrow[j]: master row of cell molecule j (a repeated molecule points at its FIRST stored copy: the molecule key is a hash of the
    SMILES text, so the copies have the same hits); cidx[k]: master column of cell pattern k. Vectorised in chunks with int32 lookups: pairs whose row and column occur once in the cell are mapped
    directly; the few pairs with a repeated molecule or pattern are expanded to every position (repeats are rare: 161 molecules of 2.85 M in ChEMBL)."""
    rcnt = np.bincount(mrow, minlength=n_mol).astype(np.int32); ccnt = np.bincount(cidx, minlength=n_pat).astype(np.int32)
    rmap = np.full(n_mol, -1, np.int32); rmap[mrow] = np.arange(len(mrow), dtype=np.int32); rmap[rcnt != 1] = -1
    cmap = np.full(n_pat, -1, np.int32); cmap[cidx] = np.arange(len(cidx), dtype=np.int32); cmap[ccnt != 1] = -1
    orr = np.argsort(mrow, kind="stable"); rst = np.cumsum(rcnt, dtype=np.int64) - rcnt; oc = np.argsort(cidx, kind="stable"); cst = np.cumsum(ccnt, dtype=np.int64) - ccnt
    outr, outc = [], []
    for a in range(0, len(R), chunk):
        r, c = R[a:a + chunk], C[a:a + chunk]; nr, nc = rcnt[r], ccnt[c]
        one = (nr == 1) & (nc == 1); outr.append(rmap[r[one]]); outc.append(cmap[c[one]])
        many = np.flatnonzero(((nr > 0) & (nc > 0)) & ~one)
        if len(many):
            er, ec = [], []
            for i in many.tolist():
                rr, cc = int(r[i]), int(c[i])
                for j in orr[rst[rr]:rst[rr] + rcnt[rr]].tolist():
                    for k in oc[cst[cc]:cst[cc] + ccnt[cc]].tolist(): er.append(j); ec.append(k)
            outr.append(np.array(er, np.int32)); outc.append(np.array(ec, np.int32))
        del r, c, nr, nc, one
    return (np.concatenate(outr) if outr else np.zeros(0, np.int32)), (np.concatenate(outc) if outc else np.zeros(0, np.int32))


def selection_key(folder, master_sha, smiles, patterns):
    """SHA-256 of the master folder name, the master's SHA-256, the cell's SMILES texts in order and its pattern texts in order"""
    h = hashlib.sha256(); h.update(("%s\n%s\n%d\n%d\n" % (folder, master_sha, len(smiles), len(patterns))).encode())
    for x in smiles: h.update(x.encode()); h.update(b"\n")
    h.update(b"\0")
    for x in patterns: h.update(x.encode()); h.update(b"\n")
    return h.hexdigest()


def cache_dir_for(truth_dir, cache_dir=None):
    """folder of the selection cache: the argument, else $CS_SELECTION_CACHE_DIR, else <$CS_RUN_DIR>/selections; None (cache off, with a warning) when none is set, when it lies under the truth
    folder (the truth must stay as the CPU pod made it) or when it cannot be written"""
    d = cache_dir or os.environ.get("CS_SELECTION_CACHE_DIR") or (os.path.join(os.environ["CS_RUN_DIR"], "selections") if os.environ.get("CS_RUN_DIR") else None)
    if not d: return None
    real, root = os.path.realpath(d), os.path.realpath(truth_dir)
    if real == root or real.startswith(root + os.sep): print("selection cache OFF: %s is under the truth folder %s" % (d, truth_dir), file=sys.stderr); return None
    try:
        os.makedirs(d, exist_ok=True); probe = os.path.join(d, ".write_test_%d" % os.getpid()); open(probe, "w").close(); os.remove(probe)
    except OSError as e: print("selection cache OFF: %s is not writable (%s)" % (d, e), file=sys.stderr); return None
    return d


def _cache_paths(d, key):
    return d, os.path.join(d, key + ".npz"), os.path.join(d, key + ".json")


def _cache_read(cdir, key, lazy):
    """(rows, cols, n_pairs) or (LazyTruth, None, n_pairs) when the cached selection is there and intact (pair count and fingerprint re-checked), else None (a damaged file is rebuilt)"""
    import common as C
    d, f, j = _cache_paths(cdir, key)
    try:
        meta = json.load(open(j)); z = np.load(f); r, c = z["rows"].astype(np.int32, copy=False), z["cols"].astype(np.int32, copy=False)
        if len(r) != int(meta["n_pairs"]) or len(c) != len(r) or tuple(C.pairs_fingerprint(r, c)) != tuple(meta["fingerprint"]): return None
    except Exception: return None
    if lazy: n = len(r); del r, c, z; return LazyTruth(d, meta["sha256"], meta["fingerprint"], n, fname=key + ".npz"), None, n
    return r, c, len(r)


def _cache_write(cdir, key, rows, cols, folder, master_sha):
    """stores the selection (atomic: temp name, then rename); returns the LazyTruth of the stored entry, or None when the folder cannot be written"""
    import common as C
    d, f, j = _cache_paths(cdir, key)
    try:
        os.makedirs(d, exist_ok=True); sha = C.pairs_sha256(rows, cols); fp = list(C.pairs_fingerprint(rows, cols)); tf, tj = f + ".tmp.npz", j + ".tmp"
        np.savez(tf, rows=rows, cols=cols); json.dump(dict(master_folder=folder, master_sha256=master_sha, n_pairs=int(len(rows)), sha256=sha, fingerprint=fp), open(tj, "w"), indent=1)
        os.replace(tf, f); os.replace(tj, j); return LazyTruth(d, sha, fp, len(rows), fname=key + ".npz")
    except OSError: return None


def find_truth(truth_dir, smiles, patterns, lazy=False, cache=True, cache_dir=None):
    folders = _folders(truth_dir); why = []
    q = mol_keys(smiles)
    best = None
    for p in folders:
        cnt = json.load(open(os.path.join(p, "counts.json"))); pats = [r["smarts"] for r in csv.DictReader(open(os.path.join(p, "patterns.csv")))]
        col = {}
        for j, x in enumerate(pats): col.setdefault(x, j)
        miss_p = sum(1 for x in patterns if x not in col)
        keys = np.load(os.path.join(p, "mol_keys.npy")); order = np.argsort(keys, kind="stable"); sk = keys[order]
        pos = np.searchsorted(sk, q); pos[pos >= len(sk)] = len(sk) - 1; hit = sk[pos] == q; miss_m = int((~hit).sum())
        if miss_p or miss_m:
            why.append("%s: %d of %d patterns and %d of %d molecules not in it" % (os.path.basename(p), miss_p, len(patterns), miss_m, len(smiles))); continue
        if best is None or cnt["n_pairs"] < best[0]: best = (cnt["n_pairs"], p, col, order[pos], cnt, keys)
    if best is None:
        raise TruthMissing("no stored ground truth covers this cell (%d molecules x %d patterns) in %r. %s. Ground truth is made once on the CPU pod (ground_truth.py) and is never computed on a GPU pod."
                           % (len(smiles), len(patterns), truth_dir, "; ".join(why) or "the folder holds no truth"))
    _, p, col, mrow, cnt, keys = best
    cidx = np.array([col[x] for x in patterns], np.int64); n_pat, n_mol = int(cnt["n_patterns"]), int(cnt["n_mols"])
    info = dict(folder=os.path.basename(p), master_pairs=int(cnt["n_pairs"]), master_sha256=cnt["sha256"], rdkit=cnt.get("rdkit"))
    identity = len(cidx) == n_pat and len(q) == n_mol and np.array_equal(cidx, np.arange(n_pat)) and np.array_equal(q, keys)   # same molecules in the same order as the master (compared by key: repeated molecules, as in ChEMBL, make the row lookup point twice at the first copy, so a lookup compared with arange is never the identity there)   # the cell is the stored truth itself (7,605 patterns on full ChEMBL)
    if identity and lazy:
        fpj = read_fingerprint(p, cnt)
        if fpj is not None:   # nothing is loaded: the SHA-256 is the one computed on the CPU pod (same definition), the fingerprint was computed from the verified pairs
            return LazyTruth(p, cnt["sha256"], fpj["fingerprint"], cnt["n_pairs"]), None, dict(selected_pairs=int(cnt["n_pairs"]), lazy=True, **info)
    if identity:   # no copy, no sort
        z = np.load(os.path.join(p, "pairs.npz")); R, C = z["rows"], z["cols"]
        return R.astype(np.int32, copy=False), C.astype(np.int32, copy=False), dict(selected_pairs=int(len(R)), lazy=False, **info)
    key, cdir = None, (cache_dir_for(truth_dir, cache_dir) if cache else None)
    if cdir:   # a selection already made for exactly this master, these molecules and these patterns (<cache dir>/<h>.npz + .json; never inside the truth folder)
        key = selection_key(os.path.basename(p), cnt["sha256"], smiles, patterns); hit = _cache_read(cdir, key, lazy)
        if hit is not None: return hit[0], hit[1], dict(selected_pairs=int(hit[2]), cache="hit", cache_dir=cdir, lazy=hit[1] is None, **info)
    z = np.load(os.path.join(p, "pairs.npz")); R, C = z["rows"], z["cols"]
    rows, cols = select_pairs(R, C, mrow, cidx, n_pat, n_mol); del R, C, z
    d = np.diff(rows.astype(np.int64)) if len(rows) else np.zeros(0, np.int64)
    if not (np.all(d >= 0) and np.all((d > 0) | (cols[1:] >= cols[:-1]) if len(d) else True)):   # not in (row, column) order: one sort through an int64 key
        o = np.argsort((rows.astype(np.int64) << 32) | cols.astype(np.int64), kind="stable"); rows, cols = rows[o], cols[o]
    if key is not None:
        w = _cache_write(cdir, key, rows, cols, os.path.basename(p), cnt["sha256"])
        if w is not None and lazy: del rows, cols; return w, None, dict(selected_pairs=int(w.n_pairs), cache="miss", cache_dir=cdir, lazy=True, **info)
    return rows, cols, dict(selected_pairs=int(len(rows)), cache="miss" if key else "off", cache_dir=cdir, lazy=False, **info)
