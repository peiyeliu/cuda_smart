"""ctypes wrapper of csrc/cpu/cpu_engine.cpp (the CPU engine; header csrc/cpu/include/cuda_smarts/cpu_c_api.h). Modes: cpu-a, cpu-b2, cpu-c2, cpu-d2, cpu-d2-nofilter; decoding of hit words: decode, decode_dense."""
import ctypes, os, subprocess, numpy as np
from .compile import INSTR
from .compile2 import STEP, BACK
MODES = {"cpu-a": 0, "cpu-b2": 1, "cpu-c2": 2, "cpu-d2": 3, "cpu-d2-nofilter": 4}
_L = None
def _declare(L):
    """argument and result types of every exported function (csrc/cpu/include/cuda_smarts/cpu_c_api.h)"""
    P, I, LG, U32 = ctypes.c_void_p, ctypes.c_int, ctypes.c_long, ctypes.c_uint32
    for name, res, args in (("cpu_catalog_create", P, [I, I, I, P, P, P, P, P, P, P, P, P, I, P]), ("cpu_set_filter", None, [P] * 6), ("cpu_set_trie", None, [P] * 12 + [U32, U32]),
                            ("cpu_set_debug", None, [I]), ("cpu_leaves_per_occurrence", None, [P]), ("cpu_catalog_free", None, [P]),
                            ("cpu_match", I, [P, I, I, LG, I, I, P, P, P, P, P, LG, P, P]),
                            ("cpu_decode_count", ctypes.c_int64, [P, I, I, I, I]), ("cpu_decode_fill", ctypes.c_int64, [P, I, I, I, ctypes.c_int64, I, P, P]),
                            ("cpu_decode_dense", None, [P, I, I, I, P, P, ctypes.c_int64, I])):
        f = getattr(L, name); f.restype = res; f.argtypes = args
def lib(rebuild=False):
    global _L
    if _L is None:
        from . import _native
        so = _native.find("cpu_engine", source="cpu/cpu_engine.cpp", flags=_native.cpu_flags())
        _L = ctypes.CDLL(so); _declare(_L)
    return _L
def _p(a): return a.ctypes.data_as(ctypes.c_void_p)
class CpuCatalog:
    def __init__(self, cat):
        keys = cat.files if hasattr(cat, "files") else list(cat.keys()); c = {k: np.ascontiguousarray(cat[k]) for k in keys}; self.P = int(cat["n_patterns"]); self.HW = (self.P + 63) // 64
        c["pred_off"] = c["pred_off"].astype(np.uint32); c["pat_step_off"] = c["pat_step_off"].astype(np.uint32); c["rec_step_off"] = c["rec_step_off"].astype(np.uint32)
        c["supported"] = c["supported"].astype(np.uint8); c["sched"] = c["sched"].astype(np.uint16)
        for k, dt in (("pred_code", INSTR), ("steps", STEP), ("back", BACK), ("rec_steps", STEP), ("rec_back", BACK), ("tn_step", STEP), ("tn_back", BACK)):
            c[k] = np.ascontiguousarray(c[k]).astype(dt) if c[k].dtype != dt else c[k]
        for k, dt in (("pat_natoms", np.uint8), ("pat_nring_bonds", np.uint8), ("cf_off", np.uint32), ("cf_pred", np.uint16), ("cf_cnt", np.uint8), ("tn_first_child", np.uint32),
                      ("tn_n_child", np.uint16), ("tn_child_idx", np.uint32), ("tn_end_off", np.uint32), ("tn_end_pat", np.uint16), ("tn_sub_lo", np.uint32), ("tn_sub_hi", np.uint32),
                      ("tn_pat_order", np.uint16), ("tn_pat_pos", np.uint16)):
            c[k] = np.ascontiguousarray(c[k], dt)
        self.c = c; L = lib(); K = len(c["pred_off"]) - 1; R = len(c["rec_step_off"]) - 1; self.K, self.R = K, R
        self.h = ctypes.c_void_p(L.cpu_catalog_create(self.P, K, R, _p(c["pred_off"]), _p(c["pred_code"]), _p(c["steps"]), _p(c["back"]), _p(c["pat_step_off"]), _p(c["supported"]),
                                                       _p(c["rec_steps"]), _p(c["rec_back"]), _p(c["rec_step_off"]), len(c["sched"]), _p(c["sched"])))
        L.cpu_set_filter(self.h, _p(c["pat_natoms"]), _p(c["pat_nring_bonds"]), _p(c["cf_off"]), _p(c["cf_pred"]), _p(c["cf_cnt"]))
        L.cpu_set_trie(self.h, _p(c["tn_step"]), _p(c["tn_back"]), _p(c["tn_first_child"]), _p(c["tn_n_child"]), _p(c["tn_child_idx"]), _p(c["tn_end_off"]), _p(c["tn_end_pat"]),
                       _p(c["tn_sub_lo"]), _p(c["tn_sub_hi"]), _p(c["tn_pat_order"]), _p(c["tn_pat_pos"]), ctypes.c_uint32(int(cat["trie_root_first"])), ctypes.c_uint32(int(cat["trie_root_n"])))
    def leaves_per_occurrence(self):
        """exp-005: no leaf-bitset sharing across predicate columns (upper-bound variant of the no-dedup arm; leaf ids are i16 -> needs <32768 occurrences)"""
        lib().cpu_leaves_per_occurrence(self.h)
    def __del__(self):
        try: lib().cpu_catalog_free(self.h)
        except Exception: pass
def match(cat, chunk, mode, budget=100000, threads=None, esc_cap=1 << 22):
    """chunk: dict from pack (W, n_mols, atom_off u32, atoms ATOM_DTYPE, adj u64[n,6,W]). returns hits u64[n_mols, HW], escapes int64[k,2] (chunk-local mol, pattern), stats."""
    import time
    if threads is None:
        from .fallback import core_budget; threads = core_budget()
    t0 = time.perf_counter(); n = int(chunk["n_mols"]); hits = np.zeros((n, cat.HW), np.uint64); esc = np.zeros(2 * esc_cap, np.int64); en = ctypes.c_long(0); st = np.zeros(4, np.int64)
    ao = np.ascontiguousarray(chunk["atom_off"], np.uint32); at = np.ascontiguousarray(chunk["atoms"]); adj = np.ascontiguousarray(chunk["adj"])
    r = lib().cpu_match(cat.h, int(chunk["W"]), MODES[mode] if isinstance(mode, str) else mode, ctypes.c_long(budget), threads, n, _p(ao), _p(at), _p(adj), _p(hits), _p(esc), ctypes.c_long(esc_cap), ctypes.byref(en), _p(st))
    assert r == 0 and en.value <= esc_cap, (r, en.value)
    return hits, esc[:2 * en.value].reshape(-1, 2), dict(nodes=int(st[0]), mol_escapes=int(st[1]), pair_escapes=int(st[2]), alive_pairs=int(st[3]), engine_s=time.perf_counter() - t0)
def decode(hits, n_cols, row_offset=0, threads=None):
    """hit words u64[n, ceil(n_cols/64)] -> (rows int64[k], cols int32[k]) of the set bits, ordered by (row, column); rows are row_offset + index. The result does not
    depend on `threads`. Replaces unpackbits + nonzero (one thread)."""
    if threads is None:
        from .fallback import core_budget; threads = core_budget()
    hits = np.ascontiguousarray(hits, np.uint64); n, hw = hits.shape; L = lib()
    assert hw == (n_cols + 63) // 64, (hw, n_cols)
    k = L.cpu_decode_count(_p(hits), n, hw, n_cols, threads); rows = np.zeros(k, np.int64); cols = np.zeros(k, np.int32)
    if k: L.cpu_decode_fill(_p(hits), n, hw, n_cols, row_offset, threads, _p(rows), _p(cols))
    return rows, cols
def decode_dense(hits, n_cols, out, row_map=None, threads=None):
    """set out[row_map[i], c] = True (out: C-contiguous bool [rows, >= n_cols]; row_map None = row i) for every hit bit"""
    if threads is None:
        from .fallback import core_budget; threads = core_budget()
    hits = np.ascontiguousarray(hits, np.uint64); n, hw = hits.shape
    assert out.dtype == np.bool_ and out.flags.c_contiguous and out.shape[1] >= n_cols and hw == (n_cols + 63) // 64
    rm = None if row_map is None else np.ascontiguousarray(row_map, np.int64)
    lib().cpu_decode_dense(_p(hits), n, hw, n_cols, None if rm is None else _p(rm), _p(out), out.shape[1], threads)

