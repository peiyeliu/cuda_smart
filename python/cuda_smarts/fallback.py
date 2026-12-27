"""RDKit fallback for the (molecule, pattern) pairs the compiled engines do not answer, and the core budget shared by every thread count.

`Fallback(patterns, kind)` has two engines with one result format: "native" (C++/OpenMP in the library pack_native, fallback_native.cpp) and
"python" (RDKit in a pool of forked worker processes). `whole(...)` tests whole molecules against a pattern list, `pairs(...)` only listed
(row, pattern) pairs. Molecule items are SMILES strings or RDKit binaries (Mol.ToBinary() of our own packed corpus: never load binaries of an
untrusted source). Results are int64 rows / int64 columns sorted by (row, column), independent of the thread count. An unreadable molecule
raises FallbackError naming its row; it never becomes "no match". Interfaces agreed with api.py."""
import ctypes
import multiprocessing as mp
import os
import threading
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from rdkit import Chem, rdBase

__all__ = ["core_budget", "Fallback", "FallbackError"]


class FallbackError(ValueError):
    """a molecule of the fallback cannot be read, or the matching failed"""


# ---------------------------------------------------------------------------------------------------------------- core budget
def _cgroup_quota(root="/sys/fs/cgroup"):
    """CPU quota in cores of this container (cgroup v2 cpu.max, else v1 cfs quota), or None"""
    try:
        with open(os.path.join(root, "cpu.max")) as f:
            q, per = f.read().split()[:2]
        if q != "max":
            return float(q) / float(per)
    except (OSError, ValueError):
        pass
    try:
        with open(os.path.join(root, "cpu", "cpu.cfs_quota_us")) as f:
            q = int(f.read())
        with open(os.path.join(root, "cpu", "cpu.cfs_period_us")) as f:
            per = int(f.read())
        if q > 0 and per > 0:
            return q / per
    except (OSError, ValueError):
        pass
    return None


def core_budget(cgroup_root="/sys/fs/cgroup"):
    """p = min(CPU affinity, cgroup quota rounded down), at least 1. The default of `procs` and of every thread count"""
    try:
        n = len(os.sched_getaffinity(0))
    except AttributeError:
        n = os.cpu_count() or 1
    q = _cgroup_quota(cgroup_root)
    if q is not None:
        n = min(n, max(1, int(q)))
    return max(1, n)


# ---------------------------------------------------------------------------------------------------------------- python engine
_PAT = None   # worker state: SMARTS list and parsed queries
_Q = None


def _py_init(patterns):
    global _PAT, _Q
    rdBase.DisableLog("rdApp.*"); _PAT = patterns; _Q = [None] * len(patterns)


def _py_query(p):
    if _Q[p] is None:
        q = Chem.MolFromSmarts(_PAT[p])
        if q is None:
            raise ValueError("unparsable SMARTS: " + _PAT[p])
        _Q[p] = q
    return _Q[p]


def _py_mol(item):
    m = Chem.MolFromSmiles(item) if isinstance(item, str) else (Chem.Mol(item) if item else None)
    if m is None:
        raise ValueError("molecule does not parse")
    return m


def _py_task(task):
    """task = [(k, item, [patterns])] -> (hits [(k, pattern)], busy seconds) or ("error", k, message)"""
    t = time.perf_counter(); out = []
    for k, item, pats in task:
        try:
            m = _py_mol(item)
            out += [(k, p) for p in pats if m.HasSubstructMatch(_py_query(p))]
        except Exception as e:   # reported with the molecule, never as "no match"
            return ("error", k, str(e))
    return out, time.perf_counter() - t


# ---------------------------------------------------------------------------------------------------------------- the fallback object
def _ptr(a):
    return a.ctypes.data_as(ctypes.c_void_p)


class Fallback:
    """patterns: SMARTS list. kind: "native" (default; C++ library, falls back to "python" with one warning when it is unavailable) or "python".
    threads: OpenMP threads (native) or worker processes (python); default core_budget(). One call runs at a time (submit_* queues them)."""

    def __init__(self, patterns, kind="native", *, threads=None):
        if kind not in ("native", "python"):
            raise ValueError("fallback must be 'native' or 'python'")
        self.patterns = list(patterns); self.threads = max(1, int(threads or core_budget()))
        self._lock = threading.Lock(); self._exec = None; self._pool = None; self._pool_n = 0; self._q = None
        self.stats = dict(fallback_native=0, fallback_threads=0, fallback_mols=0, fallback_pairs=0, fallback_cpu_s=0.0, fallback_wall_s=0.0)
        self.kind = kind
        if kind == "native":
            try:
                from . import pack_native
                pack_native.load(); self._pn = pack_native; self._q = pack_native.Queries(self.patterns)
            except Exception as e:
                warnings.warn("native fallback unavailable (%s); using the Python process pool" % e, RuntimeWarning, stacklevel=2)
                self.kind = "python"
        self.stats["fallback_native"] = int(self.kind == "native")

    # -- item packing
    @staticmethod
    def _pack(items):
        """list of str | list of bytes -> (fmt, buffer bytes, offsets int64[n+1] or None)"""
        if not items:
            return 0, b"", None
        if isinstance(items[0], str):
            return 0, "\0".join(items).encode(), None
        off = np.zeros(len(items) + 1, np.int64); off[1:] = np.cumsum([len(x) for x in items])
        return 1, b"".join(items), off

    def _check_input(self, rows, cols=None):
        rows = np.ascontiguousarray(rows, np.int64)
        if cols is not None:
            cols = np.ascontiguousarray(cols, np.int64)
            if len(rows) != len(cols):
                raise ValueError("rows and cols differ in length")
            if len(cols) and (cols.min() < 0 or cols.max() >= len(self.patterns)):
                raise ValueError("pattern index out of range")
        return rows, cols

    # -- synchronous calls
    def whole(self, rows, item_of, pats=None, *, threads=None):
        """molecules `rows` (global ids, item_of(row) -> str or bytes) x patterns `pats` (default all) -> (R, C), sorted"""
        rows = np.unique(np.ascontiguousarray(rows, np.int64)); th = max(1, int(threads or self.threads))
        P = None if pats is None else np.ascontiguousarray(pats, np.int32)
        if P is not None and len(P) and (P.min() < 0 or P.max() >= len(self.patterns)):
            raise ValueError("pattern index out of range")
        npat = len(self.patterns) if P is None else len(P)
        items = [item_of(int(r)) for r in rows]; t0 = time.perf_counter()
        if self.kind == "native":
            R, C, cpu = self._native_whole(rows, items, P, th)
        else:
            R, C, cpu = self._python(rows, items, [list(range(len(self.patterns))) if P is None else P.tolist()] * len(rows), th)
        self._note(th, len(rows), len(rows) * npat, cpu, time.perf_counter() - t0)
        return R, C

    def pairs(self, rows, cols, item_of, *, threads=None):
        """the pairs (rows[k], cols[k]) -> (R, C) of the pairs that match, sorted; item_of(row) -> str or bytes"""
        rows, cols = self._check_input(rows, cols); th = max(1, int(threads or self.threads))
        if not len(rows):
            return np.zeros(0, np.int64), np.zeros(0, np.int64)
        order = np.lexsort((cols, rows)); rows, cols = rows[order], cols[order]
        uniq, start = np.unique(rows, return_index=True); off = np.append(start, len(rows)).astype(np.int64)
        items = [item_of(int(r)) for r in uniq]; t0 = time.perf_counter()
        if self.kind == "native":
            R, C, cpu = self._native_pairs(uniq, items, off, cols, th)
        else:
            R, C, cpu = self._python(uniq, items, [cols[off[i]:off[i + 1]].tolist() for i in range(len(uniq))], th)
        self._note(th, len(uniq), len(rows), cpu, time.perf_counter() - t0)
        return R, C

    # -- asynchronous calls: one background thread, queued in submission order; the native work releases the GIL
    def submit_whole(self, *a, **k):
        return self._submit(self.whole, *a, **k)

    def submit_pairs(self, *a, **k):
        return self._submit(self.pairs, *a, **k)

    def _submit(self, fn, *a, **k):
        if self._exec is None:
            self._exec = ThreadPoolExecutor(1, thread_name_prefix="fallback")
        return self._exec.submit(fn, *a, **k)

    def _note(self, th, mols, pairs, cpu, wall):
        with self._lock:
            s = self.stats; s["fallback_threads"] = max(s["fallback_threads"], th); s["fallback_mols"] += mols
            s["fallback_pairs"] += pairs; s["fallback_cpu_s"] += cpu; s["fallback_wall_s"] += wall

    # -- native engine
    def _raise(self, rows):
        L = self._pn.load(); it = L.cs_fb_error_item(); msg = L.cs_fb_error().decode(errors="replace")
        who = " (row %d)" % int(rows[it]) if 0 <= it < len(rows) else ""
        raise FallbackError("native fallback failed: %s%s" % (msg, who))

    def _native_whole(self, rows, items, P, th):
        L = self._pn.load(); fmt, buf, off = self._pack(items); tested = ctypes.c_int64(0); cpu = ctypes.c_double(0)
        h = L.cs_fb_whole(self._q.h, fmt, buf, len(buf), None if off is None else _ptr(off), len(items), None if P is None else _ptr(P),
                          0 if P is None else len(P), th, ctypes.byref(tested), ctypes.byref(cpu))
        if not h:
            self._raise(rows)
        try:
            n = L.cs_fb_result_n(h); r = np.zeros(n, np.int64); c = np.zeros(n, np.int32); L.cs_fb_result_copy(h, _ptr(r), _ptr(c))
        finally:
            L.cs_fb_result_free(h)
        return rows[r], c.astype(np.int64), cpu.value

    def _native_pairs(self, rows, items, off, cols, th):
        L = self._pn.load(); fmt, buf, ioff = self._pack(items); P = np.ascontiguousarray(cols, np.int32); hit = np.zeros(len(P), np.uint8); cpu = ctypes.c_double(0)
        if L.cs_fb_pairs(self._q.h, fmt, buf, len(buf), None if ioff is None else _ptr(ioff), len(items), _ptr(off), _ptr(P), _ptr(hit), th, ctypes.byref(cpu)) < 0:
            self._raise(rows)
        k = np.nonzero(hit)[0]; owner = np.repeat(np.arange(len(rows)), np.diff(off))
        return rows[owner[k]], cols[k].astype(np.int64), cpu.value

    # -- python engine
    def _python(self, rows, items, pats, th):
        if self._pool is None or self._pool_n != th:
            self.close_pool(); self._pool = mp.get_context("fork").Pool(th, initializer=_py_init, initargs=(self.patterns,)); self._pool_n = th
        step = max(1, min(200, len(items) // (4 * th) + 1)); tasks = [[(k, items[k], pats[k]) for k in range(a, min(a + step, len(items)))] for a in range(0, len(items), step)]
        hits, cpu = [], 0.0
        for res in self._pool.imap(_py_task, tasks):
            if res[0] == "error":
                raise FallbackError("python fallback failed: %s (row %d)" % (res[2], int(rows[res[1]])))
            hits += res[0]; cpu += res[1]
        if not hits:
            return np.zeros(0, np.int64), np.zeros(0, np.int64), cpu
        a = np.array(hits, np.int64); o = np.lexsort((a[:, 1], rows[a[:, 0]]))
        return rows[a[o, 0]], a[o, 1], cpu

    # -- cleanup
    def close_pool(self):
        if self._pool is not None:
            self._pool.close(); self._pool.join(); self._pool = None

    def close(self):
        if self._exec is not None:
            self._exec.shutdown(wait=True); self._exec = None
        self.close_pool()

    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()
