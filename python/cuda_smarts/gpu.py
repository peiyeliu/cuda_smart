"""ctypes wrapper for the CUDA matcher (csrc/cuda/include/cuda_smarts/cuda_c_api.h; library name arm_a). Layout: experiments/exp-002/INTERFACE.md."""
import ctypes, os, subprocess, numpy as np

INSTR = np.dtype([("op", "u1"), ("prim", "u1"), ("lo", "<i2"), ("hi", "<i2"), ("pad", "<u2")])
STEP = np.dtype([("pred", "<u2"), ("parent", "i1"), ("n_back", "u1"), ("bond", "<u2"), ("back_off", "<u2")])
BACK = np.dtype([("other", "u1"), ("pad", "u1"), ("bond", "<u2")])
MAX_STEPS = 32   # kMaxSteps in csrc/common/types.hpp (per-pattern step arrays: cand[], mp[], s_pm[])
OP_END, OP_PRIM, OP_AND, OP_OR, OP_NOT, OP_TRUE, OP_REC = range(7)

def cuda_flags():
    """sm_120 (RTX 50 series) is the only architecture the matcher was run on; others are compile-checked (release/multiarch).
    Override with CUDA_SMARTS_CUDA_ARCH (e.g. "sm_80" or "sm_80,sm_90")."""
    archs = os.environ.get("CUDA_SMARTS_CUDA_ARCH", "sm_120").split(",")
    f = ["-O3"]
    for a in archs: f += ["-gencode", "arch=compute_%s,code=%s" % (a.strip()[3:], a.strip())]
    return f + ["--default-stream", "per-thread", "--shared", "-Xcompiler", "-fPIC", "-std=c++17", "-lineinfo"]

def build():
    from . import _native
    nvcc = None if os.environ.get("CUDA_SMARTS_ARM_A_LIB") else _native.find_cuda_compiler()
    if nvcc is None and not os.environ.get("CUDA_SMARTS_ARM_A_LIB") and not os.path.exists(os.path.join(os.path.dirname(__file__), "_libs", "libarm_a.so")):
        raise RuntimeError("CUDA compiler not found (sm_120 needs CUDA >= 12.8): install the CUDA toolkit (nvcc on PATH, CUDA_HOME or NVCC) or install a wheel built with CUDA")
    return _native.find("arm_a", sources=_native.sources_in("cuda"), compiler=nvcc, flags=cuda_flags())   # every .cu / .cpp under csrc/cuda

# process-wide counters of kernel launches (one `passes` per sub-catalog per chunk) and of re-launches after a full output list
COUNTERS = dict(passes=0, relaunch_esc=0, relaunch_coo=0)

_lib = None
def lib():
    global _lib
    if _lib is None:
        L = ctypes.CDLL(build()); P = ctypes.c_void_p; I = ctypes.c_int
        L.cs_last_error.restype = ctypes.c_char_p; L.cs_last_error.argtypes = []; L.cs_set_device.argtypes = [I]; L.cs_match_coo.restype = I; L.cs_match_coo.argtypes = [P, P, ctypes.c_longlong, I, I, I, P, P, I, P, I, P, P]; L.cs_set_rq.argtypes = [P, I, P, P]; L.cs_set_variant.argtypes = [P, I]; L.cs_set_debug.argtypes = [P, I, I, I]; L.cs_get_stats.argtypes = [P, P]; L.cs_set_trie.argtypes = [P, I, I, I, I, P, I, P, P, P, P, P, I, P, P, P, P, P, I, P, I]; L.cs_set_filter.argtypes = [P, P, I, P, P, P, P]; L.cs_set_sched.argtypes = [P, I, I, I, P, P]; L.cs_set_perm.argtypes = [P, P]; L.cs_set_leaves.argtypes = [P, I, P, P, P]
        L.cs_catalog_create.restype = P
        L.cs_catalog_create.argtypes = [I, I, I, P, P, I, P, I, P, P, P, I, I, P, I, P, P, I, P, P]
        L.cs_catalog_destroy.restype = None; L.cs_catalog_destroy.argtypes = [P]
        L.cs_chunk_create.restype = P; L.cs_chunk_create.argtypes = [I, I, I, P, P, P]
        L.cs_chunk_h2d_ms.restype = ctypes.c_float; L.cs_chunk_h2d_ms.argtypes = [P]
        L.cs_chunk_destroy.restype = None; L.cs_chunk_destroy.argtypes = [P]
        L.cs_match.restype = I; L.cs_match.argtypes = [P, P, ctypes.c_longlong, I, I, I, P, P, I, P]
        if L.cs_set_device(0) < 0: raise RuntimeError("cs_set_device failed: " + L.cs_last_error().decode(errors="replace"))
        _lib = L
    return _lib

def _p(a): return a.ctypes.data_as(ctypes.c_void_p)

class LaunchTooLarge(RuntimeError):
    """The launch needs more dynamic shared memory than the device allows (the library's status kStatusTooLarge = -2): a configuration the device cannot run,
    not a fault. Every other failure (an illegal memory access too) is a plain RuntimeError."""


def _check(status, what):
    """Raise RuntimeError (LaunchTooLarge for status -2) with the library's message when a cs_* call returned a negative status."""
    if status == -2: raise LaunchTooLarge("%s failed: %s" % (what, lib().cs_last_error().decode(errors="replace")))
    if status < 0: raise RuntimeError("%s failed: %s" % (what, lib().cs_last_error().decode(errors="replace")))
    return status

def pattern_envs(cat):
    """per pattern: environments needed (transitively), in dependency order. Also flags patterns needing >32 (-> CPU)."""
    steps, rec_steps = cat["steps"], cat["rec_steps"]
    code, poff = np.asarray(cat["pred_code"]).view(INSTR) if cat["pred_code"].dtype != INSTR else cat["pred_code"], cat["pred_off"]
    rec_of_pred = {}
    def recs(pred):
        if pred not in rec_of_pred:
            seg = code[poff[pred]:poff[pred + 1]]; rec_of_pred[pred] = sorted({int(x) for x in seg["lo"][seg["op"] == OP_REC]})
        return rec_of_pred[pred]
    rank = {int(r): i for i, r in enumerate(cat["rec_order"])}
    roff = cat["rec_step_off"]; env_deps = {}
    def deps_env(r):
        if r not in env_deps:
            s = set()
            for st in rec_steps[roff[r]:roff[r + 1]]: s.update(recs(int(st["pred"])))
            env_deps[r] = s
        return env_deps[r]
    out = []
    for p in range(len(cat["pat_step_off"]) - 1):
        need, todo = set(), []
        for st in steps[cat["pat_step_off"][p]:cat["pat_step_off"][p + 1]]: todo += recs(int(st["pred"]))
        while todo:
            r = todo.pop()
            if r in need: continue
            need.add(r); todo += list(deps_env(r))
        out.append(sorted(need, key=lambda r: rank[r]))
    return out

class GpuCatalog:
    def __init__(self, cat, limit_envs=True, leaf=False):
        """cat: dict-like from np.load(catalog.npz) (arrays as in INTERFACE.md). limit_envs: a0/a1 need <=64 environments per pattern (per-pair arrays); the shared-matrix arms (b2*, c2, d2) do not -> False for the no-dedup catalog."""
        L = lib(); c = {k: np.asarray(cat[k]) for k in cat.files} if hasattr(cat, "files") else {k: np.asarray(v) for k, v in cat.items()}
        for k, dt in (("pred_code", INSTR), ("steps", STEP), ("back", BACK), ("rec_steps", STEP), ("rec_back", BACK)):
            if c[k].dtype != dt: c[k] = np.ascontiguousarray(c[k]).view(dt) if c[k].dtype.itemsize == dt.itemsize else c[k].astype(dt)
        envs = pattern_envs(c); P = len(envs)
        ok = np.ascontiguousarray(c["supported"], np.uint8).copy()
        self.too_many_envs = [p for p, e in enumerate(envs) if len(e) > 64] if limit_envs else []
        for p in self.too_many_envs: ok[p] = 0
        ns_ = np.diff(np.asarray(c["pat_step_off"], np.int64)); self.too_many_steps = [int(p) for p in np.nonzero((ns_ > MAX_STEPS) & (ok > 0))[0]]   # kernels hold kMaxSteps=32 step arrays per pattern
        for p in self.too_many_steps: ok[p] = 0
        self.gpu_unsupported = sorted(set(self.too_many_envs) | set(self.too_many_steps))   # patterns the caller must answer elsewhere (RDKit), besides the compiler's own `supported == 0`
        self.pat_ok = ok; self.M = P
        pr_off = np.zeros(P + 1, np.int32); pr_off[1:] = np.cumsum([len(e) if (len(e) <= 64 or not limit_envs) else 0 for e in envs])
        pr = np.array([r for e in envs if (len(e) <= 64 or not limit_envs) for r in e] or [0], np.int32)
        a = dict(pred_off=np.ascontiguousarray(c["pred_off"], np.int32), pred_code=np.ascontiguousarray(c["pred_code"]), steps=np.ascontiguousarray(c["steps"]),
                 back=np.ascontiguousarray(c["back"]), pat_step_off=np.ascontiguousarray(c["pat_step_off"], np.int32), pat_ok=ok,
                 rec_steps=np.ascontiguousarray(c["rec_steps"]), rec_back=np.ascontiguousarray(c["rec_back"]),
                 rec_step_off=np.ascontiguousarray(c["rec_step_off"], np.int32), pat_rec_off=pr_off, pat_rec=pr)
        if leaf:   # b2-nodedup-sl: unique (prim, lo, hi) leaves; Instr.pad = leaf id (read by mode 12)
            pc = a["pred_code"].copy(); isp = pc["op"] == OP_PRIM
            keys = np.stack([pc["prim"][isp].astype(np.int64), pc["lo"][isp].astype(np.int64), pc["hi"][isp].astype(np.int64)], 1)
            uk, inv = np.unique(keys, axis=0, return_inverse=True); assert len(uk) < 65535
            pc["pad"][isp] = inv.reshape(-1).astype(np.uint16); a["pred_code"] = pc
            self._leaf = (np.ascontiguousarray(uk[:, 0], np.uint8), np.ascontiguousarray(uk[:, 1], np.int16), np.ascontiguousarray(uk[:, 2], np.int16)); self.n_leaf = len(uk)
        self._keep = a; I = ctypes.c_int
        self.h = L.cs_catalog_create(P, len(a["pred_off"]) - 1, len(a["pred_code"]), _p(a["pred_off"]), _p(a["pred_code"]), len(a["steps"]), _p(a["steps"]),
                                     len(a["back"]), _p(a["back"]), _p(a["pat_step_off"]), _p(a["pat_ok"]), len(a["rec_step_off"]) - 1, len(a["rec_steps"]),
                                     _p(a["rec_steps"]), len(a["rec_back"]), _p(a["rec_back"]), _p(a["rec_step_off"]), len(pr), _p(pr_off), _p(pr))
        if not self.h: raise RuntimeError("catalog upload failed: " + L.cs_last_error().decode(errors="replace"))
        if leaf: _check(L.cs_set_leaves(self.h, self.n_leaf, _p(self._leaf[0]), _p(self._leaf[1]), _p(self._leaf[2])), "cs_set_leaves")
        self.hwords = 2 * ((P + 63) // 64)
    def set_sched(self, sched=None):
        """arms b/c/d: level-ordered schedule of predicate (k) and environment (0x8000|r) entries. sched: optional u16[K+R] from catalog v2 (dependency order);
        levels are recomputed here from the dependencies so each level is parallel."""
        k = self._keep; K = len(k["pred_off"]) - 1; R = len(k["rec_step_off"]) - 1; code, poff = k["pred_code"], k["pred_off"]
        lv = {}; 
        def pred_deps(p):
            seg = code[poff[p]:poff[p + 1]]; return [0x8000 | int(x) for x in seg["lo"][seg["op"] == OP_REC]]
        def env_deps(r):
            st = k["rec_steps"][k["rec_step_off"][r]:k["rec_step_off"][r + 1]]; return sorted({int(x) for x in st["pred"]})
        import sys; sys.setrecursionlimit(10000)
        def level(e):
            if e in lv: return lv[e]
            d = pred_deps(e) if e < 0x8000 else env_deps(e & 0x7fff)
            lv[e] = 1 + max([level(x) for x in d], default=-1); return lv[e]
        ents = list(range(K)) + [0x8000 | r for r in range(R)]
        for e in ents: level(e)
        nl = max(lv.values()) + 1; order = sorted(ents, key=lambda e: (lv[e], e)); off = np.zeros(nl + 1, np.int32)
        for e in ents: off[lv[e] + 1] += 1
        off = np.cumsum(off).astype(np.int32); self._sched = (off, np.array(order, np.uint16)); self.n_levels = nl
        _check(lib().cs_set_sched(self.h, K, R, nl, _p(off), _p(self._sched[1])), "cs_set_sched"); self.K, self.R = K, R
    def set_filter(self, v2=None):
        """count filter (arm c): from catalog v2 arrays if given (pat_natoms, pat_nring_bonds, cf_off, cf_pred, cf_cnt), else derived from v1.2 steps."""
        k = self._keep; M = self.M
        if v2 is not None: nat, nrb, off, cp, cc = (np.ascontiguousarray(v2[x]) for x in ("pat_natoms", "pat_nring_bonds", "cf_off", "cf_pred", "cf_cnt"))
        else:
            nat = np.zeros(M, np.uint8); nrb = np.zeros(M, np.uint8); off = np.zeros(M + 1, np.int32); cp, cc = [], []
            for p in range(M):
                s0, s1 = k["pat_step_off"][p], k["pat_step_off"][p + 1]
                if k["pat_ok"][p] and s1 > s0:
                    st = k["steps"][s0:s1]; nat[p] = s1 - s0; ring = lambda m: m != 0 and (int(m) & 0x1f) == 0   # classes 5..9 only
                    nb = sum(1 for x in st if x["parent"] >= 0 and ring(x["bond"])) + sum(1 for x in st for b in k["back"][x["back_off"]:x["back_off"] + x["n_back"]] if ring(b["bond"]))
                    nrb[p] = nb; u, c = np.unique(st["pred"], return_counts=True); cp += u.tolist(); cc += c.tolist()
                off[p + 1] = len(cp)
            cp, cc = np.array(cp or [0], np.uint16), np.array(cc or [0], np.uint8)
        self._cf = (np.ascontiguousarray(off, np.int32), np.ascontiguousarray(cp, np.uint16), np.ascontiguousarray(cc, np.uint8), np.ascontiguousarray(nat, np.uint8), np.ascontiguousarray(nrb, np.uint8))
        o, a, b, c, d = self._cf; _check(lib().cs_set_filter(self.h, _p(o), len(a), _p(a), _p(b), _p(c), _p(d)), "cs_set_filter")
    def set_trie(self, v):
        """arm d: trie arrays from catalog v2 (INTERFACE_v2 sect. 4). tn_pos = inverse of tn_order (computed if absent)."""
        g = lambda k, dt: np.ascontiguousarray(v[k], dt)
        order = g("tn_pat_order", np.uint16); pos = np.zeros(self.M, np.uint16)
        pos[order] = np.arange(len(order), dtype=np.uint16)
        if "tn_pat_pos" in (v.files if hasattr(v, "files") else v): pos = g("tn_pat_pos", np.uint16)
        a = dict(step=g("tn_step", STEP), back=np.ascontiguousarray(v["tn_back"]).view(BACK) if v["tn_back"].dtype != BACK else v["tn_back"], depth=g("tn_depth", np.uint8),
                 first=g("tn_first_child", np.uint32), nchild=g("tn_n_child", np.uint16), end_off=g("tn_end_off", np.uint32), end_pat=g("tn_end_pat", np.uint16),
                 lo=g("tn_sub_lo", np.uint32), hi=g("tn_sub_hi", np.uint32), order=order, pos=pos, child=g("tn_child_idx", np.uint32))
        a["step"] = np.ascontiguousarray(a["step"]); self._trie = a; N = len(a["step"])
        _check(lib().cs_set_trie(self.h, N, int(v["trie_root_first"]), int(v["trie_root_n"]), len(order), _p(a["step"]), len(a["back"]), _p(a["back"]), _p(a["depth"]), _p(a["first"]), _p(a["nchild"]),
                          _p(a["end_off"]), len(a["end_pat"]), _p(a["end_pat"]), _p(a["lo"]), _p(a["hi"]), _p(a["order"]), _p(a["pos"]), self.M, _p(a["child"]), len(a["child"])), "cs_set_trie")
    def set_debug(self, phase=0, f1=1, stats=False):
        """phase 1=predicate/env only, 2=+filter, 0=full; f1=1: budget = steps per (mol, pattern, root atom) in every arm (a1: x n_atoms, d: x live patterns of the root subtree); stats resets counters"""
        _check(lib().cs_set_debug(self.h, phase, f1, int(stats)), "cs_set_debug")
    def get_stats(self):
        o = np.zeros(4, np.uint64); _check(lib().cs_get_stats(self.h, _p(o)), "cs_get_stats"); return dict(pattern_steps=int(o[0]), env_steps=int(o[1]), pairs_pruned=int(o[2]), pairs_considered=int(o[3]))
    def set_variant(self, variant=0):
        """kernel variant of later launches: 0 = the paper's kernels, 1 = exp-019 T3 (the warps of a block fetch pattern positions from a shared counter; mode 10)"""
        _check(lib().cs_set_variant(self.h, int(variant)), "cs_set_variant"); self.variant = int(variant)
    def set_rq(self, v, split=True):
        """d v2 work queue: items = (root child, first-level child) so heavy root subtrees are split across threads (split=False: one item per root child)."""
        rf, rn = int(v["trie_root_first"]), int(v["trie_root_n"]); ci = v["tn_child_idx"]; rcs = ci[rf:rf + rn]; nch = v["tn_n_child"]; rc, kk = [], []
        for r in rcs:
            n = int(nch[r])
            if split and n > 0: rc += [int(r)] * (n + 1); kk += [-2] + list(range(n))
            else: rc.append(int(r)); kk.append(-1)
        self._rq = (np.array(rc, np.int32), np.array(kk, np.int32)); self.n_rq = len(rc); _check(lib().cs_set_rq(self.h, len(rc), _p(self._rq[0]), _p(self._rq[1])), "cs_set_rq")
    def set_perm(self, perm):
        self._perm = np.ascontiguousarray(perm, np.int32); _check(lib().cs_set_perm(self.h, _p(self._perm)), "cs_set_perm")
    def cost_perm(self, mode="steps"):
        """order patterns by (needs recursion, step count) so lanes in a warp have similar work"""
        k = self._keep; ns = np.diff(k["pat_step_off"]); nr = np.diff(k["pat_rec_off"])
        return np.lexsort((ns, nr)) if mode == "steps" else np.arange(self.M)
    def __del__(self):
        if getattr(self, "h", None): lib().cs_catalog_destroy(self.h)

class GpuChunk:
    def __init__(self, packed):
        """packed: dict from read_cspk (W, n_mols, n_atoms, atom_off, atoms, adj)."""
        L = lib(); self.n = int(packed["n_mols"]); self.W = int(packed["W"])
        ao = np.ascontiguousarray(packed["atom_off"], np.int32); at = np.ascontiguousarray(packed["atoms"]); adj = np.ascontiguousarray(packed["adj"])
        self.h = L.cs_chunk_create(self.W, self.n, int(packed["n_atoms"]), _p(ao), _p(at), _p(adj))
        if not self.h: raise RuntimeError("chunk upload failed: " + L.cs_last_error().decode(errors="replace"))
        self.h2d_ms = L.cs_chunk_h2d_ms(self.h)
    def __del__(self):
        if getattr(self, "h", None): lib().cs_chunk_destroy(self.h)

def match(cat, chunk, budget=100000, esc_cap=1 << 20, blocks=0, mode=1, warps=4):
    if isinstance(cat, SplitGpuCatalog):
        hits, escs, t, k = None, [], np.zeros(2), 0
        for g in cat.subs:
            h, e, tm, kk = match(g, chunk, budget, esc_cap, blocks, mode, warps); hits = h if hits is None else (hits | h); escs.append(e); t += np.array(tm); k += kk
        return hits, np.concatenate(escs), (float(t[0]), float(t[1])), k
    """returns hits uint32[n, hwords] (== u64[n, ceil(M/64)] little-endian), escapes int32[k,2], (kernel_ms, d2h_ms)."""
    hits = np.empty((chunk.n, cat.hwords), np.uint32); esc = np.empty((esc_cap, 2), np.int32); t = np.zeros(2, np.float32)
    k = _check(lib().cs_match(cat.h, chunk.h, budget, blocks, mode, warps, _p(hits), _p(esc), esc_cap, _p(t)), "cs_match"); COUNTERS["passes"] += 1
    if k > esc_cap:
        COUNTERS["relaunch_esc"] += 1   # escape list too small: re-run with room for all of them (silently truncated before exp-007)
        esc_cap = k + 1024; esc = np.empty((esc_cap, 2), np.int32); k = _check(lib().cs_match(cat.h, chunk.h, budget, blocks, mode, warps, _p(hits), _p(esc), esc_cap, _p(t)), "cs_match")
    if k > esc_cap: raise RuntimeError("escape list still too small after re-launch (%d > %d)" % (k, esc_cap))
    return hits, esc[:min(k, esc_cap)].copy(), (float(t[0]), float(t[1])), k


def match_coo(cat, chunk, budget=100000, esc_cap=1 << 20, blocks=0, coo_cap=None, mode=1, warps=4):
    if isinstance(cat, SplitGpuCatalog):
        parts = [match_coo(g, chunk, budget, esc_cap, blocks, coo_cap, mode, warps) for g in cat.subs]
        return (np.concatenate([x[0] for x in parts]), np.concatenate([x[1] for x in parts]), np.concatenate([x[2] for x in parts]),
                (sum(x[3][0] for x in parts), sum(x[3][1] for x in parts)), sum(x[4] for x in parts))
    """H0 path: hit pairs compacted on the device. returns (mol_local int32[k], pat uint16[k], escapes int32[m,2], (kernel_ms, d2h_ms), n_esc_total)."""
    cap = coo_cap or max(1 << 16, chunk.n * 16, 0 if os.environ.get('CUDA_SMARTS_NO_COO_HINT') else getattr(cat, '_coo_hint', 0)); esc = np.empty((esc_cap, 2), np.int32); t = np.zeros(2, np.float32); out = np.zeros(2, np.int32)
    COUNTERS["passes"] += 1
    for _ in range(4):
        cm = np.empty(cap, np.uint32); cp = np.empty(cap, np.uint16)
        _check(lib().cs_match_coo(cat.h, chunk.h, budget, blocks, mode, warps, _p(cm), _p(cp), cap, _p(esc), esc_cap, _p(t), _p(out)), "cs_match_coo")
        if out[0] <= cap and out[1] <= esc_cap: break
        if out[0] > cap: COUNTERS["relaunch_coo"] += 1
        if out[1] > esc_cap: COUNTERS["relaunch_esc"] += 1
        cap = max(cap, int(out[0]) + 1024)
        if out[1] > esc_cap: esc_cap = int(out[1]) + 1024; esc = np.empty((esc_cap, 2), np.int32)   # escapes beyond the list capacity were silently dropped before exp-007
    if out[0] > len(cm) or out[1] > len(esc): raise RuntimeError("hit or escape list still too small after re-launches (%d hits, %d escapes)" % (out[0], out[1]))
    k = int(out[0]); cat._coo_hint = max(getattr(cat, '_coo_hint', 0), k + (k >> 3))   # exp-007: remember the largest pair count so later chunks do not re-launch the kernel to grow the buffer
    return cm[:k], cp[:k], esc[:min(int(out[1]), esc_cap)].copy(), (float(t[0]), float(t[1])), int(out[1])


class SplitGpuCatalog:
    """exp-007 B: sub-catalogs (each a GpuCatalog over the full pattern-id space, keep=group) launched in sequence on the same uploaded chunk; hits are OR-ed, escapes and COO pairs concatenated."""
    def set_variant(self, variant=0):
        for g in self.subs: g.set_variant(variant)
    def __init__(self, parts, configure, limit_envs=False, leaf=False):
        """parts: list of Z dicts; configure(GpuCatalog, Z): applies perm/sched/filter/trie/rq like the unsplit catalog"""
        self.subs = []
        for Z in parts:
            g = GpuCatalog(Z, limit_envs=limit_envs, leaf=leaf); configure(g, Z); self.subs.append(g)
        self.gpu_unsupported = sorted(set().union(*(set(g.gpu_unsupported) for g in self.subs))); self.M = self.subs[0].M; self.hwords = self.subs[0].hwords; self.n_sub = len(self.subs)
