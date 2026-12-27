#!/usr/bin/env python
"""One nvMolKit run in its own environment and process (called by arms.py with that environment's Python).
usage: nvmolkit_run.py --smiles FILE --patterns CSV [--n-patterns N] [--limit N] --out DIR [--algorithm dfs|gsi] [--batch N] [--api raw|lib]
                       [--answered-cache DIR] [--mol-cache DIR] [--cache-procs N] [--probe-check]
Writes DIR/pairs.npz (rows, cols in the ORIGINAL pattern ids, sorted), DIR/answered.npy (pattern ids the version accepts) and DIR/info.json
(version, match_s: the timed matching; build_s: the library build (addMols + finalize, --api lib; 0 for the raw API, whose conversion cannot be separated); query_s: query parsing and, when the
accepted list is not cached, the acceptance probe; n_answered, n_rejected; probe_cached, probe_s, mol_cache, mols_s, threads_seen: the cost of the pieces outside the clock). Needs only rdkit, numpy and nvmolkit; no project package.
--answered-cache DIR: the accepted list is stored per (nvMolKit version, SHA-256 of the pattern texts and the 50 probe SMILES) and the probe is skipped on a hit; on a miss ONE call probes all patterns and bisects on an exception.
--mol-cache DIR: the molecules are read from a binary cache (Chem.Mol.ToBinary, key = SHA-256 of the SMILES used + RDKit version + nvMolKit version); it is built once, each molecule checked against a fresh parse.
--probe-check: run the batched probe and the per-pattern probe (the reference) on the same input, write DIR/probe_check.json and exit 1 when they differ; nothing is timed."""
import argparse, csv, hashlib, json, multiprocessing, os, tempfile, time

import numpy as np
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")
N_PROBE = 50


# ---- acceptance probe (outside the clock) ------------------------------------------------------------------------------------------------------------------------------------
def probe_per_pattern(match, probe, qs):
    """the reference definition: a pattern is accepted when a call with that pattern alone does not raise"""
    acc = []
    for j, q in enumerate(qs):
        try: match(probe, [q]); acc.append(j)
        except Exception: pass
    return acc


def probe_batched(match, probe, qs):
    """one call with all patterns; when it raises, the list is bisected until each rejected pattern is alone. Same accepted list as probe_per_pattern when a rejection is a property of the pattern"""
    acc = []
    stack = [list(range(len(qs)))]
    while stack:
        idx = stack.pop()
        if not idx: continue
        try: match(probe, [qs[j] for j in idx]); acc.extend(idx); continue
        except Exception: pass
        if len(idx) > 1: m = len(idx) // 2; stack.append(idx[m:]); stack.append(idx[:m])
    return sorted(acc)


def answered_key(pats, probe_smiles):
    h = hashlib.sha256()
    for p in pats: h.update(p.encode()); h.update(b"\n")
    h.update(b"\x00probe\x00")
    for s in probe_smiles: h.update(s.encode()); h.update(b"\n")
    return h.hexdigest()


def answered_load(cache_dir, version, h, n_pats):
    """the stored accepted list, or None (missing, damaged or not matching)"""
    if not cache_dir: return None
    base = os.path.join(cache_dir, "%s__%s" % (version, h[:24]))
    try:
        meta = json.load(open(base + ".json")); arr = np.load(base + ".npy")
        ok = (meta["version"] == version and meta["h"] == h and meta["n_patterns"] == n_pats and meta["n_accepted"] == len(arr) == len(set(arr.tolist()))
              and meta["n_accepted"] + meta["n_rejected"] == n_pats and (len(arr) == 0 or (int(arr.min()) >= 0 and int(arr.max()) < n_pats)) and meta.get("npy_sha256") == hashlib.sha256(arr.astype(np.int64).tobytes()).hexdigest())
        return arr.astype(np.int64) if ok else None
    except Exception:
        return None


def _atomic_write(path, data):
    d = os.path.dirname(path); os.makedirs(d, exist_ok=True)
    fd, tmp = tempfile.mkstemp(dir=d, prefix=".tmp_"); os.close(fd)
    with open(tmp, "wb") as fh: fh.write(data)
    os.replace(tmp, path)


def answered_store(cache_dir, version, h, n_pats, arr, probe_smiles_n):
    arr = np.asarray(arr, np.int64); base = os.path.join(cache_dir, "%s__%s" % (version, h[:24]))
    rej = sorted(set(range(n_pats)) - set(arr.tolist()))
    import io; b = io.BytesIO(); np.save(b, arr); _atomic_write(base + ".npy", b.getvalue())
    meta = dict(version=version, h=h, n_patterns=n_pats, n_accepted=int(len(arr)), n_rejected=len(rej), rejected_indices=rej[:5000], n_probe_molecules=probe_smiles_n,
                npy_sha256=hashlib.sha256(arr.tobytes()).hexdigest(), date=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    _atomic_write(base + ".json", json.dumps(meta).encode())      # the .json last: a list is used only when both files are complete


# ---- molecule cache (outside the clock) ----------------------------------------------------------------------------------------------------------------------------------------
def smiles_sha(smi):
    h = hashlib.sha256()
    for s in smi: h.update(s.encode()); h.update(b"\n")
    return h.hexdigest()


def mol_cache_key(smi, rdkit_version, nvmolkit_version):
    return hashlib.sha256(("%s|%s|%s|%d" % (smiles_sha(smi), rdkit_version, nvmolkit_version, len(smi))).encode()).hexdigest()


def _signature(m):
    return (Chem.MolToSmiles(m), tuple(a.GetIsAromatic() for a in m.GetAtoms()), m.GetRingInfo().NumRings())


def _build_chunk(chunk):
    """parse one chunk of SMILES; for every parsed molecule: the binary round trip must be byte-equal and the canonical SMILES, the aromatic flags and the ring count must equal the fresh parse (one mismatch stops the build)"""
    RDLogger.DisableLog("rdApp.*"); ok, blobs = [], []
    for i, s in chunk:
        m = Chem.MolFromSmiles(s)
        if m is None: continue
        b = m.ToBinary(); m2 = Chem.Mol(b)
        if m2.ToBinary() != b: raise ValueError("molecule cache: binary round trip differs for %r" % s)
        if _signature(m2) != _signature(m): raise ValueError("molecule cache: canonical SMILES, aromatic flags or ring count differ after the round trip for %r" % s)
        ok.append(i); blobs.append(b)
    return ok, blobs


def mol_cache_build(path, smi, procs, chunk=20000):
    parts = [[(i, smi[i]) for i in range(s, min(s + chunk, len(smi)))] for s in range(0, len(smi), chunk)]
    ok, blobs = [], []
    if procs > 1 and len(parts) > 1:
        with multiprocessing.get_context("spawn").Pool(procs) as pool:
            for o, b in pool.imap(_build_chunk, parts): ok += o; blobs += b
    else:
        for p in parts: o, b = _build_chunk(p); ok += o; blobs += b
    off = np.zeros(len(blobs) + 1, np.int64); off[1:] = np.cumsum([len(b) for b in blobs]); raw = b"".join(blobs)
    tmp = path + ".tmp_%d" % os.getpid(); os.makedirs(tmp, exist_ok=True)
    open(os.path.join(tmp, "blobs.bin"), "wb").write(raw); np.save(os.path.join(tmp, "offsets.npy"), off); np.save(os.path.join(tmp, "ok_idx.npy"), np.asarray(ok, np.int64))
    json.dump(dict(n_smiles=len(smi), n_ok=len(ok), blobs_sha256=hashlib.sha256(raw).hexdigest(), blobs_bytes=len(raw), date=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime())), open(os.path.join(tmp, "meta.json"), "w"))
    if os.path.isdir(path): import shutil; shutil.rmtree(path, ignore_errors=True)
    os.replace(tmp, path)


def mol_cache_read(path, n_smiles):
    meta = json.load(open(os.path.join(path, "meta.json")))
    raw = open(os.path.join(path, "blobs.bin"), "rb").read(); off = np.load(os.path.join(path, "offsets.npy")); ok = np.load(os.path.join(path, "ok_idx.npy"))
    if not (meta["n_smiles"] == n_smiles and meta["n_ok"] == len(ok) == len(off) - 1 and meta["blobs_bytes"] == len(raw) == int(off[-1]) and meta["blobs_sha256"] == hashlib.sha256(raw).hexdigest()):
        raise ValueError("molecule cache does not match its meta")
    return ok.tolist(), [Chem.Mol(raw[off[i]:off[i + 1]]) for i in range(len(ok))]


def load_molecules(smi, mol_cache, rdkit_version, nvmolkit_version, procs=1):
    """(ok_idx, mols, how): the parsable molecules and their positions in the SMILES list. how: 'off' (parsed here), 'hit' (read from the cache), 'built' (cache made now), 'rebuilt' (a damaged cache replaced)"""
    if not mol_cache:
        mols = [Chem.MolFromSmiles(s) for s in smi]; ok = [i for i, m in enumerate(mols) if m is not None]; return ok, [mols[i] for i in ok], "off"
    path = os.path.join(mol_cache, mol_cache_key(smi, rdkit_version, nvmolkit_version)); os.makedirs(mol_cache, exist_ok=True)
    how = "built"
    if os.path.isdir(path):
        try: ok, mols = mol_cache_read(path, len(smi)); return ok, mols, "hit"
        except Exception: how = "rebuilt"
    mol_cache_build(path, smi, procs); ok, mols = mol_cache_read(path, len(smi)); return ok, mols, how


def _sync():
    """device synchronisation around the timed part; nvMolKit's calls return numpy arrays (already synchronised), torch is used when present"""
    try:
        import torch
        return lambda: torch.cuda.synchronize() if torch.cuda.is_available() else None
    except Exception:
        return lambda: None


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--smiles", required=True); ap.add_argument("--patterns", required=True); ap.add_argument("--n-patterns", type=int, default=0)
    ap.add_argument("--limit", type=int, default=0); ap.add_argument("--out", required=True); ap.add_argument("--algorithm", default="dfs"); ap.add_argument("--batch", type=int, default=4096)
    ap.add_argument("--api", default="raw", choices=["raw", "lib"]); ap.add_argument("--only", default="", help="file with pattern ids to run (patterns both versions answer)")
    ap.add_argument("--answered-cache", default="", help="directory of stored accepted lists (probe once per version and pattern list)"); ap.add_argument("--mol-cache", default="", help="directory of the binary molecule cache")
    ap.add_argument("--cache-procs", type=int, default=0, help="processes that build the molecule cache (default: the CPUs this process may use)"); ap.add_argument("--probe-check", action="store_true")
    a = ap.parse_args()
    t_load = time.perf_counter()
    smi = [l.split()[0] for l in open(a.smiles) if l.strip() and not l.startswith("#")]
    if a.limit: smi = smi[:a.limit]
    pats = [r["smarts"] for r in csv.DictReader(open(a.patterns))]
    if a.n_patterns: pats = pats[:a.n_patterns]
    procs = a.cache_procs or (len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else (os.cpu_count() or 1))
    if a.mol_cache:          # built or read before nvMolKit starts its threads and CUDA context
        from importlib.metadata import version as _v
        try: nv_ver = _v("nvmolkit")
        except Exception: nv_ver = "?"
    else: nv_ver = "?"
    ok_mols, mol_list, mol_how = load_molecules(smi, a.mol_cache, Chem.rdBase.rdkitVersion, nv_ver, procs)
    mols_s = time.perf_counter() - t_load
    from nvmolkit.substructure import hasSubstructMatch, SubstructSearchConfig
    import nvmolkit
    version = getattr(nvmolkit, "__version__", "?")
    t0 = time.perf_counter(); qs = [Chem.MolFromSmarts(p) for p in pats]
    probe = mol_list[:N_PROBE]; probe_smiles = [smi[i] for i in ok_mols[:N_PROBE]]
    match = lambda ms, ql: hasSubstructMatch(ms, ql, SubstructSearchConfig())
    if a.probe_check:
        t = time.perf_counter(); fast = probe_batched(match, probe, qs); t_fast = time.perf_counter() - t
        t = time.perf_counter(); ref = probe_per_pattern(match, probe, qs); t_ref = time.perf_counter() - t
        os.makedirs(a.out, exist_ok=True)
        res = dict(version=version, n_patterns=len(pats), n_accepted_batched=len(fast), n_accepted_per_pattern=len(ref), equal=(fast == ref), batched_s=t_fast, per_pattern_s=t_ref, only_batched=sorted(set(fast) - set(ref))[:50], only_per_pattern=sorted(set(ref) - set(fast))[:50])
        json.dump(res, open(os.path.join(a.out, "probe_check.json"), "w")); print("probe check: %s" % json.dumps(res)); raise SystemExit(0 if res["equal"] else 1)
    h = answered_key(pats, probe_smiles); arr = answered_load(a.answered_cache, version, h, len(pats)); probe_cached = arr is not None; probe_s = 0.0
    if arr is None:
        t = time.perf_counter(); arr = np.asarray(probe_batched(match, probe, qs), np.int64); probe_s = time.perf_counter() - t
        if a.answered_cache: answered_store(a.answered_cache, version, h, len(pats), arr, len(probe))
    answered = arr.tolist()
    if a.only: answered = [j for j in answered if j in set(np.load(a.only).tolist())]
    query_s = time.perf_counter() - t0   # query parsing and, on a cache miss, the acceptance probe (not a library build)
    cfg = SubstructSearchConfig(batchSize=a.batch, algorithm=a.algorithm); qa = [qs[j] for j in answered]
    sync = _sync(); sync(); build_s = 0.0   # raw API: molecules are converted per batch inside hasSubstructMatch and cannot be separated (build_s = 0, said in info["build"])
    R, C = [], []
    if a.api == "lib":
        from nvmolkit.substruct_library import SubstructLibrary
        tb = time.perf_counter(); lib = SubstructLibrary(cfg, True); lib.addMols(mol_list); lib.finalize(); sync(); build_s = time.perf_counter() - tb   # library build: addMols + finalize
    t = time.perf_counter()
    okarr = np.asarray(ok_mols, np.int64)
    if a.api == "raw":
        for s in range(0, len(ok_mols), 100000):
            blk = mol_list[s:s + 100000]; i, j = np.nonzero(hasSubstructMatch(blk, qa, cfg)); R.append(okarr[s + i]); C.append(np.asarray(answered, np.int64)[j])
    else:
        futs = [lib.getMatches(q) for q in qa]
        for j, f in zip(answered, futs):
            idx = np.asarray(f.result(), np.int64); R.append(okarr[idx]); C.append(np.full(len(idx), j, np.int64))
    sync()
    match_s = time.perf_counter() - t
    try: threads_seen = len(os.listdir("/proc/self/task"))
    except Exception: threads_seen = -1
    r = np.concatenate(R).astype(np.int64) if R else np.zeros(0, np.int64); c = np.concatenate(C).astype(np.int64) if C else np.zeros(0, np.int64); o = np.lexsort((c, r))
    os.makedirs(a.out, exist_ok=True); np.savez(os.path.join(a.out, "pairs.npz"), rows=r[o], cols=c[o]); np.save(os.path.join(a.out, "answered.npy"), np.array(answered, np.int64))
    json.dump(dict(version=version, build_s=build_s, query_s=query_s, build=('library: addMols + finalize' if a.api == 'lib' else 'raw API: conversion inside the matching, not separable'), match_s=match_s, n_answered=len(answered), n_rejected=len(pats) - len(answered), api=a.api, algorithm=a.algorithm, batch=a.batch,
                   probe_cached=probe_cached, probe_s=probe_s, mol_cache=mol_how, mols_s=mols_s, threads_seen=threads_seen, cpus_visible=len(os.sched_getaffinity(0)) if hasattr(os, "sched_getaffinity") else -1),
              open(os.path.join(a.out, "info.json"), "w"))
    print("nvmolkit %s: %d patterns answered, %d rejected, match %.3f s" % (version, len(answered), len(pats) - len(answered), match_s))


if __name__ == "__main__":
    main()
