"""Hardened matching pipeline (exp-003 P1). Stages (threads; ctypes/numpy release the GIL):
  host-resident packed chunks -> [H2D thread: GpuChunk upload] -> [GPU thread: match] -> [decode thread: bits -> COO] ; RDKit pool for escapes / class-0 mols concurrent.
Wall = from packed chunks in host memory to decoded hits incl. fallback tail. Disk read is measured separately by load_host()."""
import time, queue, threading, numpy as np
from .pack import read_cspk
from . import gpu

def load_host(files):
    """read .cspk files into RAM (copies; timed by the caller). returns list of dicts"""
    out = []
    for f in files:
        p = read_cspk(f); out.append({k: (np.array(v) if isinstance(v, np.ndarray) else v) for k, v in p.items()})
    return out

def run(G, chunks, M, budget, submit_escapes, collect=True, depth=2, coo=False, sink=None, mode=1, warps=4):
    """chunks: host-resident dict list. submit_escapes(gids_by_mol: {gid:[pats]}) -> list of async results. returns (timing dict, coo_r, coo_c, fallback_async)"""
    q1, q2, err = queue.Queue(depth), queue.Queue(depth), []
    T = dict(h2d_ms=0.0, kernel_ms=0.0, d2h_ms=0.0, decode_s=0.0, n_escapes=0, n_mols=0); R, C, asyncs = [], [], []
    def h2d():
        try:
            for p in chunks:
                if isinstance(p, str): p = read_cspk(p)      # lazy: memmap from page cache/disk (ZINC streaming)
                q1.put((p, gpu.GpuChunk(p)))
        except Exception as e: err.append(e)
        q1.put(None)
    def gpu_stage():
        try:
            while (it := q1.get()) is not None:
                p, ch = it
                if coo:
                    cm, cp, esc, tm, k = gpu.match_coo(G, ch, budget=budget, mode=mode, warps=warps); h = (cm, cp)
                else: h, esc, tm, k = gpu.match(G, ch, budget=budget, mode=mode, warps=warps)
                T["h2d_ms"] += ch.h2d_ms; T["kernel_ms"] += tm[0]; T["d2h_ms"] += tm[1]; T["n_escapes"] += k; T["n_mols"] += ch.n
                if k:
                    d = {}
                    for g, pt in zip(p["mol_gid"][esc[:, 0]], esc[:, 1]): d.setdefault(int(g), []).append(int(pt))
                    asyncs.extend(submit_escapes(d))
                del ch; q2.put((p["mol_gid"], h))
        except Exception as e: err.append(e)
        q2.put(None)
    ts = [threading.Thread(target=h2d), threading.Thread(target=gpu_stage)]
    for t in ts: t.start()
    while (it := q2.get()) is not None:
        gid, h = it
        if sink is not None and isinstance(h, tuple):   # exp-007: hits are handed to sink(rows, cols) per chunk instead of being stored (full-ChEMBL x 7.6k patterns has ~1e9 hits)
            t0 = time.perf_counter(); sink(gid[h[0]].astype(np.int64), h[1].astype(np.int64)); T["decode_s"] += time.perf_counter() - t0
        elif collect and isinstance(h, tuple):
            t0 = time.perf_counter(); R.append(gid[h[0]].astype(np.int64)); C.append(h[1].astype(np.int64)); T["decode_s"] += time.perf_counter() - t0
        elif collect:
            t0 = time.perf_counter()
            for s in range(0, len(gid), 50000):
                bits = np.unpackbits(h[s:s + 50000].view(np.uint8), axis=1, bitorder="little")[:, :M]; r, c = np.nonzero(bits)
                R.append(gid[s + r].astype(np.int64)); C.append(c.astype(np.int64))
            T["decode_s"] += time.perf_counter() - t0
    for t in ts: t.join()
    if err: raise err[0]
    return T, R, C, asyncs


def merge_chunks(chunks, target=250000):
    """H0: concatenate consecutive same-W host chunks into super-chunks of >= target molecules (fewer launches/transfers; same code path for every arm)."""
    acc = {}; out = []
    def flush(W):
        g = acc.pop(W, [])
        if not g: return
        if len(g) == 1: out.append(g[0]); return
        offs = [np.asarray(p["atom_off"], np.int64) for p in g]; shift = np.concatenate([[0], np.cumsum([o[-1] for o in offs])[:-1]])
        ao = np.concatenate([offs[0]] + [o[1:] + sh for o, sh in zip(offs[1:], shift[1:])]).astype(np.uint32)
        out.append(dict(W=W, n_mols=sum(p["n_mols"] for p in g), n_atoms=sum(p["n_atoms"] for p in g), mol_gid=np.concatenate([p["mol_gid"] for p in g]), atom_off=ao,
                        atoms=np.concatenate([p["atoms"] for p in g]), adj=np.concatenate([p["adj"] for p in g])))
    for p in chunks:
        W = p["W"]; acc.setdefault(W, []).append(p)
        if sum(q["n_mols"] for q in acc[W]) >= target: flush(W)
    for W in list(acc): flush(W)
    return out
