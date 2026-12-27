"""Matcher pipeline on the native packer (Matcher(..., packer="native")).

One producer thread parses and packs the tasks of the input in order, with `threads` OpenMP threads inside each native call; the RDKit
share (patterns the compiled path does not answer, molecules outside the packed format, escaped pairs) is matched in the same C++ call
on the molecules parsed there (delegate="native") or by the Python worker pool (delegate="python"). The CPU engine runs in the producer
thread after packing (`engine_threads` OpenMP threads), so the two never compete for cores; the CUDA kernels run in the calling thread
while the producer packs the next tasks. Python Mol objects are only built in the worker pool, for a per-molecule `extra_fn` without an
`extra_packed` equivalent (and for delegate="python")."""
import collections, time
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from rdkit import rdBase

from . import pack_native

AHEAD = 4          # tasks packed (or being packed) ahead of the consumer


def _py_pack(m, items, blobs):
    """tasks with items that are not str (Mol, None): the Python packer, in the producer thread"""
    w = m._inline_worker()
    t0 = time.monotonic(); mols, invalid, _ = w.prepare(items); t1 = time.monotonic()
    parts, fallback = w.pack(mols); t2 = time.monotonic()
    r = dict(n=len(mols), parts=parts, fallback=fallback, invalid=invalid, times=dict(parse=(t0, t1), pack=(t1, t2)), mols=mols)
    if blobs:
        b = [b"" if x is None else x.ToBinary() for x in mols]
        r["blobs"] = np.frombuffer(b"".join(b), np.uint8); r["blob_len"] = np.array([len(x) for x in b], np.int64)
    fb = set(fallback); R, C, pairs = [], [], 0
    for i, mol in enumerate(mols):
        if mol is None:
            continue
        pats = range(m.M) if i in fb else m.rdkit_patterns
        if len(pats):
            h = w.rdkit_hits(mol, pats); R += [i] * len(h); C += h; pairs += len(pats)
    r.update(R=np.array(R, np.int64), C=np.array(C, np.int64), rdkit_pairs=pairs); r["times"]["fallback"] = (t2, time.monotonic())
    return r


def _pack_task(m, items, blobs=False, match=True):
    q = m._native_queries() if match and m.delegate == "native" and m.M else None
    try:
        return pack_native.pack(items, m.threads, queries=q, rest=m.rdkit_patterns, blobs=blobs, other=m.extra_packed is not None, oversized=getattr(m, "oversized", "rdkit") == "gpu")
    except TypeError:
        if not all(isinstance(x, str) for x in items):
            return _py_pack(m, items, blobs)
        raise


def packed_extras(m, r, items):
    """per-molecule extras of a native task from the packed arrays: m.extra_packed(atom_off, atoms) -> one tuple per molecule, for each
    part and for the molecules outside the packed format (r["other"]: Z, h_atom, charge, aromatic flag only); invalid molecules: None.
    A task of the Python packer (items that are not str) evaluates extra_fn on its Mols instead."""
    out = [None] * r["n"]
    if "mols" not in r:
        for ids, off, atoms in [(ids, p["atom_off"], p["atoms"]) for _, ids, p in r["parts"]] + [r["other"]]:
            for i, e in zip(ids.tolist(), m.extra_packed(off, atoms)):
                out[i] = e
    else:
        fn = m._cfg["extra_fn"]
        out = [None if mol is None else fn(mol) for mol in r["mols"]]
    return out


def _produce(m, items, with_extra):
    r = _pack_task(m, items)
    t = r["times"]
    if with_extra and m.extra_packed is not None:
        t0 = time.monotonic(); r["extra"] = packed_extras(m, r, items); t["extra"] = (t0, time.monotonic())
    if m.backend == "cpu" and m._cfg["Z"] is not None:
        from . import cpu
        cat = m._inline_worker().cat; hits = []; t0 = time.monotonic()
        for W, ids, p in r["parts"]:
            q = dict(p, W=W, n_mols=len(ids))
            h, esc, _ = cpu.match(cat, q, m._cfg["mode"], m.budget, threads=m.engine_threads, esc_cap=len(ids) * m.M + 1)
            hits.append((ids, h, np.array(esc)))
        r["hits"] = hits; t["engine"] = (t0, time.monotonic())
    r["t_done"] = time.monotonic()
    return r


def _side_extras(m, part, inline):
    """the Python extras of one native task, split over the worker pool: one subtask per worker (the native task size is chosen for the
    packer; as one pool task per native task it would keep only AHEAD workers busy, each holding the Mols of a whole task)"""
    step = max(1, len(part) if inline else -(-len(part) // max(1, m.procs)))
    return [m._submit(("extra", (part[a:a + step], False)), inline) for a in range(0, len(part), step)]


def _escapes_native(m, rows, pats, items_of):
    """escaped (row, pattern) pairs matched by RDKit: in C++ for SMILES items (the molecules are parsed again), on the Mol objects
    for items that are not str"""
    t0 = time.monotonic()
    order = np.argsort(rows, kind="stable"); rows, pats = rows[order], pats[order]
    u, first = np.unique(rows, return_index=True); off = np.append(first, len(rows))
    items = [items_of(r) for r in u.tolist()]
    if all(isinstance(x, str) for x in items):
        hit = m._native_queries().match_pairs(items, off, pats, threads=m.threads)
    else:
        w = m._inline_worker(); mols = w.prepare(items)[0]
        hit = np.array([bool(w.rdkit_hits(mol, [int(p)])) for k, mol in enumerate(mols) for p in pats[off[k]:off[k + 1]]], bool)
    return dict(R=rows[hit], C=pats[hit], stats=dict(rdkit_s=time.monotonic() - t0), t=(t0, time.monotonic()))


class _Now:
    def __init__(self, v): self.v = v
    def result(self): return self.v


def stream(m, chunks, inline, with_extra):
    """the match_stream() of a native matcher: one bool array per chunk, in order"""
    quiet = rdBase.BlockLogs()
    side_extra = with_extra and m.extra_packed is None
    py_rest = m.delegate == "python"
    if (side_extra or py_rest) and not inline:
        m._start_pool()                  # fork before the producer thread and the CUDA context exist
    ex = None if inline else ThreadPoolExecutor(max_workers=1, thread_name_prefix="cs-pack")
    submit_native = (lambda f, *a: _Now(f(*a))) if inline else ex.submit
    queue = collections.deque(); open_chunks = collections.deque()
    it = iter(chunks); cur = None; pos = 0; exhausted = False; base = 0; n_chunk = 0
    try:
        while True:
            while not exhausted and len(queue) < (1 if inline else AHEAD):
                if cur is None:
                    items = next(it, None)
                    if items is None:
                        exhausted = True; break
                    items = items if isinstance(items, list) else list(items)
                    cur = dict(items=items, out=np.zeros((len(items), m.M), bool), pending=0, submitted=False, escapes=[], base=base, index=n_chunk,
                               extra=[None] * len(items) if with_extra else None)
                    base += len(items); n_chunk += 1; pos = 0
                    cur["step"] = m.task_size or max(1, len(items) if inline else min(20000, max(500, -(-len(items) // 16))))
                    open_chunks.append(cur)
                if pos < len(cur["items"]):
                    part = cur["items"][pos:pos + cur["step"]]
                    side = _side_extras(m, part, inline) if side_extra else None
                    queue.append((cur, pos, submit_native(_produce, m, part, with_extra), side))
                    cur["pending"] += 1; pos += cur["step"]
                if pos >= len(cur["items"]):
                    cur["submitted"] = True; cur = None
            if queue:
                ck, start, fut, side = queue.popleft()
                t = time.monotonic(); r = fut.result(); wait = time.monotonic() - t
                if side is not None:
                    r["extra"] = []
                    for sub in side:               # in submission order = input order
                        t = time.monotonic(); s = sub.get(); wait += time.monotonic() - t
                        r["extra"] += s["extra"]; m._add(s["stats"]); m._events(ck["index"], start, s.get("ev"))
                m.stats["wait_s"] += wait
                _consume(m, ck, start, r, inline, submit_native); ck["pending"] -= 1
            while open_chunks and open_chunks[0]["submitted"] and open_chunks[0]["pending"] == 0:
                ck = open_chunks.popleft()
                for kind, a in ck["escapes"]:
                    t = time.monotonic(); x = a.result() if kind == "native" else a.get(); m.stats["wait_s"] += time.monotonic() - t
                    ck["out"][x["R"], x["C"]] = True; m._add(x["stats"])
                    if "t" in x:
                        m._event("fallback", ck["index"], -1, *x["t"], who="producer")
                    else:
                        m._events(ck["index"], -1, x.get("ev"))
                yield (ck["out"], ck["extra"]) if with_extra else ck["out"]
            if exhausted and not queue and not open_chunks:
                return
    finally:
        if ex is not None:
            ex.shutdown(wait=True, cancel_futures=True)
        del quiet


def _consume(m, ck, start, r, inline, submit_native):
    out = ck["out"]; n = r["n"]; t = r["times"]; S = {}
    for stage, key in (("parse", "parse_s"), ("pack", "pack_s"), ("fallback", "rdkit_s"), ("engine", "engine_s"), ("extra", "extra_s")):
        if stage in t:
            S[key] = t[stage][1] - t[stage][0]
    for stage, (a, b) in t.items():
        m._event(stage, ck["index"], start, a, b, who="producer")
    m._event("handover", ck["index"], start, r["t_done"], time.monotonic(), who="main")
    S["rdkit_mols"] = len(r["fallback"]); m._add(S); m.stats["n_mols"] += n; m.stats["native_tasks"] += 1
    if r["invalid"]:
        if m.invalid_policy == "raise":
            raise ValueError("invalid molecule(s) at input position(s) %s%s" % ([ck["base"] + start + i for i in r["invalid"][:10]], " ..." if len(r["invalid"]) > 10 else ""))
        m.stats["n_invalid"] += len(r["invalid"])
    if ck["extra"] is not None:
        ck["extra"][start:start + n] = r["extra"]
    if m.delegate == "native":
        if "R" in r:
            out[start + r["R"], r["C"]] = True; m.stats["rdkit_pairs"] += r["rdkit_pairs"]
    else:                                      # the Python pool: every pattern outside the compiled path, fallback molecules all patterns
        fb = set(r["fallback"]); bad = set(r["invalid"]); every = list(range(m.M)); work = []
        for i in range(n):
            pats = every if i in fb else m.rdkit_patterns
            if i not in bad and len(pats):
                work.append((start + i, ck["items"][start + i], pats))
        m.stats["rdkit_pairs"] += sum(len(x[2]) for x in work)
        step = max(1, min(2000, -(-len(work) // (2 * max(1, m.procs)))))
        ck["escapes"] += [("pool", m._submit(("pairs", (work[i:i + step], False)), inline)) for i in range(0, len(work), step)]
    if not m.M:
        return

    def escaped(rows, pats):
        if m.delegate == "native":
            items = ck["items"]; m.stats["rdkit_pairs"] += len(rows)
            ck["escapes"].append(("native", submit_native(_escapes_native, m, rows, pats, lambda row: items[row])))
        else:
            ck["escapes"] += [("pool", a) for a in m._escape_tasks(rows, pats, lambda row: ck["items"][row], False, inline)]

    if m.backend == "cpu":
        for ids, hits, esc in r.get("hits", ()):
            t0 = time.monotonic(); rows = start + ids.astype(np.int64)
            out[rows] |= np.unpackbits(hits.view(np.uint8), axis=1, count=m.M, bitorder="little").view(bool)
            t1 = time.monotonic(); m.stats["decode_s"] += t1 - t0; m._event("decode", ck["index"], start, t0, t1, who="main")
            if len(esc):
                m.stats["escaped_pairs"] += len(esc)
                escaped(rows[esc[:, 0]], esc[:, 1].astype(np.int64))
        return
    if not m._parts_z:
        return
    for W, ids, p in r["parts"]:
        rows = start + ids.astype(np.int64)
        hr, hc, (er, ep) = m._gpu_part(dict(p, W=W, n_mols=len(ids), n_atoms=int(p["atom_off"][-1])), rows, where=(ck["index"], start))
        t0 = time.monotonic(); out[hr, hc] = True; t1 = time.monotonic(); m.stats["decode_s"] += t1 - t0
        m._event("decode", ck["index"], start, t0, t1, who="main")
        if len(er):
            escaped(er, ep)
