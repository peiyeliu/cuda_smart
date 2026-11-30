"""Public API: has-match matrices, equal to RDKit's ``Mol.HasSubstructMatch`` with default parameters (README.md, "Python API").

Pipeline: worker processes build each molecule and pack it (packer="python", the reference; the compiled catalog is matched by the CPU engine
inside the workers, or by the CUDA kernels in the parent process), or C++ threads do so (packer="native", stream_native.py). Everything the compiled path does not answer is answered by RDKit and counted in ``Matcher.stats``:
patterns the compiler rejects (or over the engine's limits), molecules with more than 256 atoms (or an isotope > 255, or no atoms), and
step-budget escapes."""
import collections, json, math, os, time, multiprocessing as mp
import numpy as np
from rdkit import Chem, rdBase

from .compile import OP_PRIM, OP_TRUE, OP_REC, OP_AND, OP_OR
from .compile2 import compile_v2
from .pack import pack_mols, size_class, write_cspk, read_cspk
from .split import compile_split, pattern_bits, KMAX, NMAX, BMAX, MAXSTEPS

BACKENDS = ("cpu", "cuda")
CPU_STACK, GPU_STACK = 8, 32          # predicate evaluation stack depth of the C++ engine / the kernels (bit stack)
CPU_BUDGET, GPU_BUDGET = 100000, 1000  # DFS step budgets; exceeded -> RDKit (settings of the exp-004 / exp-007 runs)
INLINE_MAX = 2000                     # inputs up to this size are processed in the calling process (no worker pool)
TASK_MIN, TASK_MAX = 500, 20000
PART_TARGET = 100000                  # molecules per packed part of a PackedCorpus
CORPUS_VERSION = 1
STAT_KEYS = ("n_mols", "n_invalid", "rdkit_mols", "rdkit_pairs", "escaped_pairs", "gpu_launch_parts", "sub_catalog_passes", "relaunch_esc", "relaunch_coo",
             "parse_s", "extra_s", "pack_s", "engine_s", "rdkit_s", "h2d_ms", "kernel_ms", "d2h_ms", "gpu_busy_s", "wait_s", "decode_s", "native_tasks")
PACKERS = ("native", "python")
DEFAULT_PACKER = "python"             # CUDA_SMARTS_PACKER overrides it


def default_mol(smiles):
    return Chem.MolFromSmiles(smiles)


def _to_mol(item, mol_fn):
    if isinstance(item, Chem.Mol):
        if item.NeedsUpdatePropertyCache():
            raise ValueError("molecule without a property cache (unsanitized); sanitize it or call UpdatePropertyCache() and ring perception first")
        return item
    if isinstance(item, str):
        return mol_fn(item)
    if item is None:
        return None
    raise TypeError("molecules must be SMILES strings or RDKit Mol objects, got %s" % type(item).__name__)


def _stack_depth(code):
    d = best = 0
    for ins in code:
        op = int(ins["op"])
        if op in (OP_PRIM, OP_TRUE, OP_REC):
            d += 1; best = max(best, d)
        elif op in (OP_AND, OP_OR):
            d -= 1
    return best


def _engine_patterns(Z, max_stack):
    """ids the compiled path may answer: compiled, <= 32 steps, and no predicate (transitively) deeper than the engine's stack."""
    bits, K = pattern_bits(Z)
    po = Z["pred_off"]; deep = {k for k in range(K) if _stack_depth(Z["pred_code"][po[k]:po[k + 1]]) > max_stack}
    n_atoms = np.diff(Z["pat_step_off"].astype(np.int64))
    return sorted(p for p, b in bits.items() if n_atoms[p] > 0 and not (b & deep))


# ---------------------------------------------------------------------------------------------------------------- worker side
class _Worker:
    """state of one process: parsed queries (lazily), the CPU catalog (cpu backend)"""
    def __init__(self, cfg):
        self.cfg = cfg; self._q = None; self._cat = None

    @property
    def q(self):
        if self._q is None:
            self._q = [None] * len(self.cfg["patterns"])
        return self._q

    def rdkit_hits(self, mol, pats):
        q = self.q; out = []
        for p in pats:
            if q[p] is None:
                q[p] = Chem.MolFromSmarts(self.cfg["patterns"][p])
            if mol.HasSubstructMatch(q[p]):
                out.append(p)
        return out

    @property
    def cat(self):
        if self._cat is None:
            from . import cpu
            self._cat = cpu.CpuCatalog(self.cfg["Z"])
        return self._cat

    def prepare(self, items, from_blobs=False):
        """items -> (mols, invalid local ids, parse seconds)"""
        t = time.perf_counter()
        if from_blobs:
            mols = [Chem.Mol(b) if b else None for b in items]
        else:
            mols = [_to_mol(x, self.cfg["mol_fn"]) for x in items]
        return mols, [i for i, m in enumerate(mols) if m is None], time.perf_counter() - t

    def pack(self, mols):
        """(parts [(W, local ids, packed dict)], local ids that go to RDKit)"""
        cls = np.array([-1 if m is None else (size_class(m) if m.GetNumAtoms() else 0) for m in mols], np.int8)
        parts = []
        for W in (1, 2, 4):
            s = np.nonzero(cls == W)[0]
            if len(s):
                parts.append((W, s.astype(np.uint32), pack_mols([mols[i] for i in s], W)))
        return parts, np.nonzero(cls == 0)[0].tolist()


_W = None


def _init_worker(cfg):
    global _W
    rdBase.DisableLog("rdApp.*")
    _W = _Worker(cfg)


def _run_task(task, w=None):
    """(kind, payload) executed in a worker (or inline with w given)"""
    w = w or _W; kind, payload = task
    if kind == "pairs":          # [(row, item or blob, [pattern ids])], from_blobs
        rows, from_blobs = payload; t = time.perf_counter(); R, C = [], []
        for row, item, pats in rows:
            m = Chem.Mol(item) if from_blobs else _to_mol(item, w.cfg["mol_fn"])
            h = w.rdkit_hits(m, pats); R += [row] * len(h); C += h
        dt = time.perf_counter() - t; t1 = time.monotonic()
        return dict(R=np.array(R, np.int64), C=np.array(C, np.int64), stats=dict(rdkit_s=dt),
                    ev=[("fallback", t1 - dt, t1, os.getpid())] if w.cfg.get("trace") else None)
    items, from_blobs = payload
    ev = [] if w.cfg.get("trace") else None

    def mark(stage, t0):
        if ev is not None:
            ev.append((stage, t0, time.monotonic(), os.getpid()))

    t0 = time.monotonic(); mols, invalid, t_parse = w.prepare(items, from_blobs); mark("parse", t0)
    S = dict(parse_s=t_parse); out = dict(n=len(mols), invalid=invalid, stats=S, ev=ev)
    fn = w.cfg["extra_fn"]
    if fn is not None and not from_blobs:
        t0 = time.monotonic(); t = time.perf_counter(); out["extra"] = [None if m is None else fn(m) for m in mols]; S["extra_s"] = time.perf_counter() - t; mark("extra", t0)
    if kind == "extra":          # the Python extras of a native task
        return out
    if kind == "corpus":         # pack only; blobs for the RDKit path of any later matcher
        t = time.perf_counter(); out["parts"], out["fallback"] = w.pack(mols)
        out["blobs"] = [b"" if m is None else m.ToBinary() for m in mols]; S["pack_s"] = time.perf_counter() - t
        return out
    cfg = w.cfg; rest = cfg["rdkit_patterns"]; M = len(cfg["patterns"])
    t0 = time.monotonic(); t = time.perf_counter(); parts, fallback = w.pack(mols); S["pack_s"] = time.perf_counter() - t; mark("pack", t0)
    t0 = time.monotonic(); t = time.perf_counter(); R, C = [], []
    fb = set(fallback)
    if rest or fb:
        every = range(M)
        for i, m in enumerate(mols):
            if m is None:
                continue
            pats = every if i in fb else rest
            if len(pats):
                h = w.rdkit_hits(m, pats); R += [i] * len(h); C += h; S["rdkit_pairs"] = S.get("rdkit_pairs", 0) + len(pats)
    S["rdkit_mols"] = len(fb); S["rdkit_s"] = time.perf_counter() - t; mark("fallback", t0)
    if kind == "cpu":
        from . import cpu
        bits = np.zeros((len(mols), (M + 7) // 8), np.uint8); t_engine = 0.0
        t0 = time.monotonic()
        if cfg["Z"] is not None:
            for W, ids, p in parts:
                p = dict(p, W=W, n_mols=len(ids)); t = time.perf_counter()
                hits, esc, _ = cpu.match(w.cat, p, cfg["mode"], cfg["budget"], threads=1, esc_cap=len(ids) * M + 1)   # upper bound (untouched pages)
                t_engine += time.perf_counter() - t
                bits[ids] = hits.view(np.uint8)[:, :bits.shape[1]]
                if len(esc):
                    t = time.perf_counter()
                    for mol, pat in esc:
                        i = int(ids[mol])
                        if w.rdkit_hits(mols[i], [int(pat)]):
                            R.append(i); C.append(int(pat))
                    S["escaped_pairs"] = S.get("escaped_pairs", 0) + len(esc); S["rdkit_s"] += time.perf_counter() - t
        S["engine_s"] = t_engine; mark("engine", t0)     # the interval includes the escaped pairs of the task
        for i, p in zip(R, C):
            bits[i, p >> 3] |= 1 << (p & 7)
        out["bits"] = bits
    else:                        # "cuda": the parent runs the kernels
        out["parts"] = parts; out["R"] = np.array(R, np.int64); out["C"] = np.array(C, np.int64)
    out["t_done"] = time.monotonic()
    return out


class _Done:
    def __init__(self, v): self.v = v
    def get(self): return self.v


# ---------------------------------------------------------------------------------------------------------------- packed corpus
class PackedCorpus:
    """molecules packed once, matched many times by any Matcher (warm mode). Rows keep the input order."""
    def __init__(self, n, parts, blobs, blob_off, fallback, invalid, extra=None):
        self.n, self.parts, self.blobs, self.blob_off, self.fallback, self.invalid = n, parts, blobs, blob_off, fallback, invalid
        self.extra = extra      # float64 [n, k] from the packing Matcher's extra_fn (NaN rows: invalid molecules), or None

    def __len__(self):
        return self.n

    def blob(self, i):
        return bytes(self.blobs[int(self.blob_off[i]):int(self.blob_off[i + 1])])

    def save(self, path):
        os.makedirs(path, exist_ok=True)
        meta_f = os.path.join(path, "meta.json")
        if os.path.exists(meta_f):
            os.remove(meta_f)    # written last: an interrupted save does not load
        for i, p in enumerate(self.parts):
            write_cspk(os.path.join(path, "part_%04d.cspk" % i), p["W"], p["mol_gid"], p)
        with open(os.path.join(path, "blobs.bin"), "wb") as f:
            f.write(memoryview(self.blobs))
        np.save(os.path.join(path, "blob_off.npy"), self.blob_off)
        np.save(os.path.join(path, "fallback.npy"), self.fallback)
        np.save(os.path.join(path, "invalid.npy"), self.invalid)
        extra_f = os.path.join(path, "extra.npy")
        if self.extra is not None:
            np.save(extra_f, self.extra)
        elif os.path.exists(extra_f):
            os.remove(extra_f)
        json.dump(dict(version=CORPUS_VERSION, n_mols=self.n, n_parts=len(self.parts), rdkit=rdBase.rdkitVersion), open(meta_f, "w"))

    @classmethod
    def load(cls, path):
        meta = json.load(open(os.path.join(path, "meta.json")))
        if meta["version"] != CORPUS_VERSION:
            raise ValueError("unsupported corpus version %r" % meta["version"])
        if meta["rdkit"] != rdBase.rdkitVersion:
            raise ValueError("corpus was packed with RDKit %s, this is %s; pack it again" % (meta["rdkit"], rdBase.rdkitVersion))
        parts = [read_cspk(os.path.join(path, "part_%04d.cspk" % i)) for i in range(meta["n_parts"])]
        f = os.path.join(path, "blobs.bin")
        blobs = np.memmap(f, np.uint8, "r") if os.path.getsize(f) else np.zeros(0, np.uint8)
        extra_f = os.path.join(path, "extra.npy")
        return cls(meta["n_mols"], parts, blobs, np.load(os.path.join(path, "blob_off.npy")), np.load(os.path.join(path, "fallback.npy")),
                   np.load(os.path.join(path, "invalid.npy")), np.load(extra_f) if os.path.exists(extra_f) else None)


def save(corpus, path):
    corpus.save(path)


def load(path):
    return PackedCorpus.load(path)


# ---------------------------------------------------------------------------------------------------------------- matcher
class Matcher:
    """A compiled pattern list. Use as a context manager, or call close() to stop the worker pool.

    backend    "cpu" or "cuda"
    procs      worker processes (default: all cores, at most 32); <= 1 runs everything in the calling process
    mol_fn     SMILES -> Mol used by the workers (default Chem.MolFromSmiles)
    invalid    "raise" (default) or "false": unparsable molecules give an all-False row and are counted
    task_size  molecules per worker task (default: chosen from the input size)
    freq       optional {predicate SMARTS: atom frequency}; affects search order and speed only
    cpu_arm    "cpu-d2" (default) or "cpu-c2"
    extra_fn   optional Mol -> tuple of numbers, evaluated in the workers (per-molecule properties a caller needs next to the matrix):
               match_stream(..., with_extra=True) yields (matrix, list of tuples / None); pack() stores them as corpus.extra
    packer     "python" (default, or the environment variable CUDA_SMARTS_PACKER; worker processes, the reference) or "native" (C++ threads, stream_native.py). "native" needs the native
               library, SMILES input and the default molecule parser (mol_fn None, or mol_fn_native=True: the caller states that mol_fn
               gives the same molecule as Chem.MolFromSmiles); otherwise the Python packer is used and info()["packer_note"] says why
    threads    OpenMP threads of the native packer (default: procs); engine_threads: of the CPU engine on the native path (default: procs)
    extra_packed  optional (atom_off, atoms) -> one tuple per molecule, equal to extra_fn's: computed from the packed arrays on the native
               path, so that no Python Mol is needed
    delegate   native path: "native" (default) matches the RDKit share in C++ on the parsed molecules, "python" in the worker pool
    trace      collect per-stage intervals (monotonic clock) in Matcher.trace """
    def __init__(self, patterns, backend="cpu", *, procs=None, mol_fn=None, invalid="raise", task_size=None, freq=None, cpu_arm="cpu-d2",
                 budget=None, esc_cap=1 << 20, coo_cap=None, extra_fn=None, packer=None, threads=None, engine_threads=None,
                 mol_fn_native=False, extra_packed=None, delegate="native", trace=False):
        if backend not in BACKENDS:
            raise ValueError("backend must be one of %s, got %r" % (BACKENDS, backend))
        if invalid not in ("raise", "false"):
            raise ValueError("invalid must be 'raise' or 'false'")
        if cpu_arm not in ("cpu-d2", "cpu-c2"):
            raise ValueError("cpu_arm must be 'cpu-d2' or 'cpu-c2'")
        if packer is None:
            packer = os.environ.get("CUDA_SMARTS_PACKER") or DEFAULT_PACKER
        if packer not in PACKERS:
            raise ValueError("packer must be one of %s, got %r" % (PACKERS, packer))
        if delegate not in ("native", "python"):
            raise ValueError("delegate must be 'native' or 'python'")
        if isinstance(patterns, str):
            raise TypeError("patterns must be a sequence of SMARTS strings")
        patterns = list(patterns)
        for i, s in enumerate(patterns):
            if not isinstance(s, str):
                raise TypeError("pattern %d is not a SMARTS string" % i)
            if Chem.MolFromSmarts(s) is None:
                raise ValueError("pattern %d is not valid SMARTS: %r" % (i, s))
        self.patterns, self.backend, self.M = patterns, backend, len(patterns)
        self.procs = min(os.cpu_count() or 1, 32) if procs is None else int(procs)
        self.invalid_policy, self.task_size, self.esc_cap, self.coo_cap = invalid, task_size, esc_cap, coo_cap
        self.budget = budget if budget is not None else (CPU_BUDGET if backend == "cpu" else GPU_BUDGET)
        t = time.perf_counter(); freq = freq or {}
        supported, Zcpu, self._parts_z = [], None, []
        quiet = rdBase.BlockLogs()   # the compiler blanks excluded patterns with an unparsable string
        if self.M:
            Zw = compile_v2(patterns, freq)[3]
            supported = _engine_patterns(Zw, CPU_STACK if backend == "cpu" else GPU_STACK)
        if supported:
            if backend == "cpu":
                Zcpu = Zw if len(supported) == int(Zw["supported"].sum()) else compile_v2(patterns, freq, keep=supported)[3]
            else:     # the split drops what pattern_bits() skips (> 32 steps) by itself; recompile only if something else is excluded
                Zs = Zw if sorted(pattern_bits(Zw)[0]) == supported else compile_v2(patterns, freq, keep=supported)[3]
                parts, _ = compile_split(patterns, freq, "grouped", Zwhole=Zs)
                got = sorted(p for g, _ in parts for p in g)
                if got != supported:
                    raise RuntimeError("catalog split lost patterns: %d of %d assigned" % (len(got), len(supported)))
                for g, Z in parts:
                    k, r = int(Z["n_pred"]), int(Z["n_env"])
                    if k > KMAX or k + r > BMAX or len(g) > NMAX or int(np.diff(Z["pat_step_off"].astype(np.int64)).max()) > MAXSTEPS:
                        raise RuntimeError("sub-catalog over the kernel limits: %d patterns, %d predicate bits, %d environments" % (len(g), k, r))
                    self._parts_z.append(Z)
        del quiet
        self.rdkit_patterns = sorted(set(range(self.M)) - set(supported))
        self.n_sub = len(self._parts_z)
        self._cfg = dict(patterns=patterns, mol_fn=mol_fn or default_mol, rdkit_patterns=self.rdkit_patterns, Z=Zcpu, mode=cpu_arm, budget=self.budget, extra_fn=extra_fn)
        self.threads = max(1, int(threads or self.procs)); self.engine_threads = max(1, int(engine_threads or self.procs))
        self.extra_packed, self.delegate = extra_packed, delegate
        self.packer, self.packer_note = packer, ""
        if packer == "native":
            if mol_fn not in (None, default_mol) and not mol_fn_native:
                self.packer, self.packer_note = "python", "mol_fn is not declared equivalent to Chem.MolFromSmiles (mol_fn_native)"
            else:
                try:
                    from . import pack_native; pack_native.load()
                except RuntimeError as e:
                    self.packer, self.packer_note = "python", str(e)
        self._cfg["trace"] = bool(trace); self.trace = [] if trace else None; self._queries = None
        self.compile_s = time.perf_counter() - t
        self._pool = self._inline = self._gpu = None
        self.stats = {}; self.reset_stats()

    # ---- resources
    def __enter__(self):
        return self

    def __exit__(self, *a):
        self.close()

    def close(self):
        if self._pool is not None:
            self._pool.close(); self._pool.join(); self._pool = None
        self._gpu = None

    def reset_stats(self):
        self.stats = dict.fromkeys(STAT_KEYS, 0)

    def info(self):
        d = dict(backend=self.backend, patterns=self.M, rdkit_patterns=len(self.rdkit_patterns), sub_catalogs=self.n_sub, compile_s=self.compile_s, packer=self.packer)
        if self.packer_note:
            d["packer_note"] = self.packer_note
        if self.packer == "native":
            d.update(threads=self.threads, engine_threads=self.engine_threads, delegate=self.delegate)
        return d

    def _inline_worker(self):
        if self._inline is None:
            self._inline = _Worker(self._cfg)
        return self._inline

    def _native_queries(self):
        if self._queries is None:
            from . import pack_native
            self._queries = pack_native.Queries(self.patterns)
        return self._queries

    def _event(self, stage, chunk, start, t0, t1, who="main"):
        if self.trace is not None:
            self.trace.append(dict(stage=stage, chunk=chunk, start=start, who=who, t0=t0, t1=t1))

    def _events(self, chunk, start, ev):
        for stage, t0, t1, who in ev or ():
            self._event(stage, chunk, start, t0, t1, who)

    def _start_pool(self):
        if self._pool is None:
            self._pool = mp.get_context("fork").Pool(self.procs, initializer=_init_worker, initargs=(self._cfg,))
        return self._pool

    def _submit(self, task, inline):
        if inline:
            if self._inline is None:
                self._inline = _Worker(self._cfg)
            return _Done(_run_task(task, self._inline))
        return self._start_pool().apply_async(_run_task, (task,))

    def _gpu_catalog(self):
        if self._gpu is None and self._parts_z:
            from . import gpu
            def configure(g, Z):
                g.set_perm(g.cost_perm()); g.set_sched(); g.set_filter(Z); g.set_trie(Z); g.set_rq(Z)
            self._gpu = gpu.SplitGpuCatalog(self._parts_z, configure)
        return self._gpu

    def _add(self, S):
        for k, v in S.items():
            self.stats[k] = self.stats.get(k, 0) + v

    # ---- GPU stage
    def _gpu_part(self, p, ids, where=(-1, -1)):
        """kernels on one packed part -> (rows, cols, escaped (rows, pattern ids)); ids: output row of each molecule of the part"""
        from . import gpu
        G = self._gpu_catalog()
        L = gpu.lib(); L.cs_set_mode(6); L.cs_set_warps(8)    # arm d2, 8 warps (process-global in the library)
        before = dict(gpu.COUNTERS); t = time.perf_counter()
        ch = gpu.GpuChunk(p)
        cm, cp, esc, tm, _ = gpu.match_coo(G, ch, budget=self.budget, esc_cap=self.esc_cap, coo_cap=self.coo_cap)
        self._add(dict(h2d_ms=ch.h2d_ms, kernel_ms=tm[0], d2h_ms=tm[1], gpu_launch_parts=1, gpu_busy_s=time.perf_counter() - t,
                       sub_catalog_passes=gpu.COUNTERS["passes"] - before["passes"], relaunch_esc=gpu.COUNTERS["relaunch_esc"] - before["relaunch_esc"],
                       relaunch_coo=gpu.COUNTERS["relaunch_coo"] - before["relaunch_coo"], escaped_pairs=len(esc)))
        if self.trace is not None:      # upload, then kernels and read-back; the split inside the interval is given by the measured durations
            t1 = time.perf_counter(); now = time.monotonic(); a = now - (t1 - t); b = a + ch.h2d_ms / 1e3
            self._event("h2d", where[0], where[1], a, b); self._event("kernel", where[0], where[1], b, b + tm[0] / 1e3)
            self._event("d2h", where[0], where[1], b + tm[0] / 1e3, b + (tm[0] + tm[1]) / 1e3); self._event("gpu_call", where[0], where[1], a, now)
        del ch
        return ids[cm], cp.astype(np.int64), (ids[esc[:, 0]], esc[:, 1].astype(np.int64))

    @staticmethod
    def _group_pairs(rows, pats):
        d = collections.defaultdict(list)
        for r, p in zip(rows.tolist(), pats.tolist()):
            d[r].append(p)
        return d

    def _escape_tasks(self, rows, pats, item_of, from_blobs, inline):
        d = self._group_pairs(rows, pats); work = [(r, item_of(r), ps) for r, ps in d.items()]
        self._add(dict(rdkit_pairs=len(rows)))
        return [self._submit(("pairs", (work[i:i + 200], from_blobs)), inline) for i in range(0, len(work), 200)]

    # ---- matching SMILES / Mols
    def match(self, mols):
        """mols: SMILES strings / RDKit Mols (sequence), or a PackedCorpus. Returns a bool array [n_mols, n_patterns]."""
        if isinstance(mols, PackedCorpus):
            return self._match_corpus(mols)
        if isinstance(mols, (str, Chem.Mol)):
            raise TypeError("pass a sequence of molecules")
        items = mols if isinstance(mols, list) else list(mols)
        return next(self.match_stream([items], inline=self.procs <= 1 or len(items) <= INLINE_MAX))

    def match_stream(self, chunks, inline=None, with_extra=False):
        """chunks: iterable of molecule lists. Yields one bool array per chunk, in order; tasks of several chunks are in flight at once."""
        if with_extra and self._cfg["extra_fn"] is None:
            raise ValueError("with_extra needs a Matcher with extra_fn")
        inline = self.procs <= 1 if inline is None else inline
        if self.packer == "native":
            from . import stream_native
            return stream_native.stream(self, chunks, inline, with_extra)
        return self._stream_python(chunks, inline, with_extra)

    def _stream_python(self, chunks, inline, with_extra):
        window = 1 if inline else 3 * self.procs
        kind = self.backend
        if not inline:
            self._start_pool()           # fork before the CUDA context exists
        queue = collections.deque()      # (chunk record, local start, async result)
        open_chunks = collections.deque()
        it = iter(chunks); cur = None; pos = 0; exhausted = False; base = 0; n_chunk = 0

        def new_chunk(items):
            return dict(items=items, out=np.zeros((len(items), self.M), bool), pending=0, submitted=False, escapes=[], base=0, index=0,
                        extra=[None] * len(items) if with_extra else None)

        while True:
            while not exhausted and len(queue) < window:
                if cur is None:
                    items = next(it, None)
                    if items is None:
                        exhausted = True; break
                    cur = new_chunk(items if isinstance(items, list) else list(items)); cur["base"] = base; base += len(cur["items"]); pos = 0
                    cur["index"] = n_chunk; n_chunk += 1
                    cur["step"] = self.task_size or (max(1, len(cur["items"])) if inline else
                                                     min(TASK_MAX, max(TASK_MIN, math.ceil(len(cur["items"]) / (2 * self.procs)))))
                    open_chunks.append(cur)
                if pos < len(cur["items"]):
                    queue.append((cur, pos, self._submit((kind, (cur["items"][pos:pos + cur["step"]], False)), inline)))
                    cur["pending"] += 1; pos += cur["step"]
                if pos >= len(cur["items"]):
                    cur["submitted"] = True; cur = None
            if queue:
                ck, start, res = queue.popleft()
                t = time.perf_counter(); r = res.get(); self.stats["wait_s"] += time.perf_counter() - t
                self._consume(ck, start, r, inline); ck["pending"] -= 1
            while open_chunks and open_chunks[0]["submitted"] and open_chunks[0]["pending"] == 0:
                ck = open_chunks.popleft()
                for a in ck["escapes"]:
                    t = time.perf_counter(); r = a.get(); self.stats["wait_s"] += time.perf_counter() - t
                    ck["out"][r["R"], r["C"]] = True; self._add(r["stats"]); self._events(ck["index"], -1, r.get("ev"))
                yield (ck["out"], ck["extra"]) if with_extra else ck["out"]
            if exhausted and not queue and not open_chunks:
                return

    def _consume(self, ck, start, r, inline):
        out = ck["out"]; n = r["n"]; self._add(r["stats"]); self.stats["n_mols"] += n
        if self.trace is not None:
            self._events(ck["index"], start, r["ev"]); self._event("handover", ck["index"], start, r["t_done"], time.monotonic())
        if r["invalid"]:
            if self.invalid_policy == "raise":
                bad = [ck["base"] + start + i for i in r["invalid"]]
                self._abort()
                raise ValueError("invalid molecule(s) at input position(s) %s%s" % (bad[:10], " ..." if len(bad) > 10 else ""))
            self.stats["n_invalid"] += len(r["invalid"])
        if ck["extra"] is not None:
            ck["extra"][start:start + n] = r["extra"]
        if "bits" in r:
            t0 = time.monotonic(); t = time.perf_counter()
            if self.M:
                out[start:start + n] = np.unpackbits(r["bits"], axis=1, count=self.M, bitorder="little").view(bool)
            self.stats["decode_s"] += time.perf_counter() - t; self._event("decode", ck["index"], start, t0, time.monotonic())
            return
        out[start + r["R"], r["C"]] = True
        if not self._parts_z:
            return
        for W, ids, p in r["parts"]:
            rows = start + ids.astype(np.int64)
            hr, hc, (er, ep) = self._gpu_part(dict(p, W=W, n_mols=len(ids), n_atoms=int(p["atom_off"][-1])), rows, where=(ck["index"], start))
            t0 = time.monotonic(); t = time.perf_counter(); out[hr, hc] = True; self.stats["decode_s"] += time.perf_counter() - t
            self._event("decode", ck["index"], start, t0, time.monotonic())
            if len(er):
                ck["escapes"] += self._escape_tasks(er, ep, lambda row: ck["items"][row], False, inline)

    def _abort(self):
        if self._pool is not None:
            self._pool.terminate(); self._pool.join(); self._pool = None

    # ---- warm mode
    def pack(self, mols):
        """pack molecules once (independent of the patterns) -> PackedCorpus"""
        items = mols if isinstance(mols, list) else list(mols)
        inline = self.procs <= 1 or len(items) <= INLINE_MAX
        step = self.task_size or (max(1, len(items)) if inline else min(TASK_MAX, max(TASK_MIN, math.ceil(len(items) / (4 * self.procs)))))
        acc = {1: [], 2: [], 4: []}; done = []; blobs, lens, fallback, invalid, extra = [], [np.zeros(1, np.int64)], [], [], []

        def flush(W):
            g = acc[W]
            if not g:
                return
            off = np.concatenate([[0]] + [np.diff(p["atom_off"].astype(np.int64)) for _, p in g]).cumsum().astype(np.uint32)
            done.append(dict(W=W, n_mols=len(off) - 1, n_atoms=int(off[-1]), mol_gid=np.concatenate([i for i, _ in g]).astype(np.uint32), atom_off=off,
                             atoms=np.concatenate([p["atoms"] for _, p in g]), adj=np.concatenate([p["adj"] for _, p in g])))
            acc[W] = []

        starts = range(0, len(items), step)
        if self.packer == "native":
            results = self._pack_results_native(items, starts, step, inline)
        else:
            res = [self._submit(("corpus", (items[a:a + step], False)), inline) for a in starts]
            results = (x.get() for x in res)
        for a, r in zip(starts, results):
            self._add(r["stats"])
            if r["invalid"] and self.invalid_policy == "raise":
                self._abort()
                raise ValueError("invalid molecule(s) at input position(s) %s" % [a + i for i in r["invalid"][:10]])
            invalid += [a + i for i in r["invalid"]]; fallback += [a + i for i in r["fallback"]]
            extra += r.get("extra", [])
            if "blob_len" in r:
                blobs.append(r["blobs"]); lens.append(r["blob_len"])
            else:
                blobs.append(b"".join(r["blobs"])); lens.append(np.array([len(b) for b in r["blobs"]], np.int64))
            for W, ids, p in r["parts"]:
                acc[W].append((a + ids.astype(np.int64), p))
                if sum(len(i) for i, _ in acc[W]) >= PART_TARGET:
                    flush(W)
        for W in acc:
            flush(W)
        return PackedCorpus(len(items), done, np.frombuffer(b"".join(bytes(b) if isinstance(b, bytes) else b.tobytes() for b in blobs), np.uint8),
                            np.cumsum(np.concatenate(lens)), np.array(fallback, np.int64), np.array(invalid, np.int64), self._extra_array(extra))

    def _pack_results_native(self, items, starts, step, inline):
        """the task results of pack() from the native packer (in this thread; extras from the packed arrays or from the worker pool)"""
        from . import stream_native
        has_extra = self._cfg["extra_fn"] is not None
        side = None
        if has_extra and self.extra_packed is None:
            if not inline:
                self._start_pool()
            side = [self._submit(("extra", (items[a:a + step], False)), inline) for a in starts]
        quiet = rdBase.BlockLogs()
        for k, a in enumerate(starts):
            part = items[a:a + step]
            r = stream_native._pack_task(self, part, blobs=True, match=False)
            t = r["times"]; r["stats"] = dict(parse_s=t["parse"][1] - t["parse"][0], pack_s=t["pack"][1] - t["pack"][0], native_tasks=1)
            if side is not None:
                s = side[k].get(); r["extra"] = s["extra"]; r["stats"]["extra_s"] = s["stats"]["extra_s"]
            elif has_extra:
                t0 = time.monotonic(); r["extra"] = stream_native.packed_extras(self, r, part); r["stats"]["extra_s"] = time.monotonic() - t0
            yield r
        del quiet

    def _extra_array(self, extra):
        if self._cfg["extra_fn"] is None:
            return None
        k = next((len(x) for x in extra if x is not None), 0)
        return np.array([x if x is not None else (np.nan,) * k for x in extra], np.float64).reshape(len(extra), k)

    def _match_corpus(self, c):
        if len(c.invalid) and self.invalid_policy == "raise":
            raise ValueError("corpus holds %d invalid molecule(s); use invalid='false'" % len(c.invalid))
        self.stats["n_invalid"] += len(c.invalid); self.stats["n_mols"] += c.n
        out = np.zeros((c.n, self.M), bool)
        inline = self.procs <= 1 or c.n <= INLINE_MAX
        if not inline:
            self._start_pool()
        asyncs = []
        # RDKit share: rejected patterns on every molecule, all patterns on molecules outside the packed format
        fb = set(c.fallback.tolist()); bad = set(c.invalid.tolist())
        work = []
        if self.rdkit_patterns:
            work += [(i, self.rdkit_patterns) for i in range(c.n) if i not in fb and i not in bad]
        work += [(i, list(range(self.M))) for i in sorted(fb)]
        self.stats["rdkit_mols"] += len(fb); self.stats["rdkit_pairs"] += sum(len(p) for _, p in work)
        step = 200 if inline else max(50, min(2000, len(work) // (4 * self.procs) + 1))
        for a in range(0, len(work), step):
            asyncs.append(self._submit(("pairs", ([(i, c.blob(i), p) for i, p in work[a:a + step]], True)), inline))
        for p in c.parts:
            if self.backend == "cuda":
                if not self._parts_z:
                    break
                hr, hc, (er, ep) = self._gpu_part(p, np.asarray(p["mol_gid"], np.int64))
                out[hr, hc] = True
                if len(er):
                    asyncs += self._escape_tasks(er, ep, c.blob, True, inline)
            elif self._cfg["Z"] is not None:
                from . import cpu
                if self._inline is None:
                    self._inline = _Worker(self._cfg)
                gid = np.asarray(p["mol_gid"], np.int64); n = len(gid)
                for a in range(0, n, 20000):   # the engine runs here on `procs` OpenMP threads
                    b = min(a + 20000, n); ao = np.asarray(p["atom_off"][a:b + 1], np.int64); lo, hi = int(ao[0]), int(ao[-1])
                    q = dict(W=p["W"], n_mols=b - a, atom_off=(ao - lo).astype(np.uint32), atoms=p["atoms"][lo:hi], adj=p["adj"][lo:hi])
                    t = time.perf_counter()
                    hits, esc, _ = cpu.match(self._inline.cat, q, self._cfg["mode"], self.budget, threads=max(1, self.procs), esc_cap=(b - a) * self.M + 1)
                    self.stats["engine_s"] += time.perf_counter() - t
                    out[gid[a:b]] |= np.unpackbits(hits.view(np.uint8), axis=1, count=self.M, bitorder="little").view(bool)
                    if len(esc):
                        self.stats["escaped_pairs"] += len(esc)
                        asyncs += self._escape_tasks(gid[a:b][esc[:, 0]], esc[:, 1], c.blob, True, inline)
        for x in asyncs:
            r = x.get(); out[r["R"], r["C"]] = True; self._add(r["stats"])
        return out


# ---------------------------------------------------------------------------------------------------------------- functions
def match(mols_or_smiles, patterns, backend="cpu", **kwargs):
    """bool array [n_mols, n_patterns]: out[i, j] == mol_i.HasSubstructMatch(pattern_j). kwargs: see Matcher."""
    with Matcher(patterns, backend, **kwargs) as m:
        return m.match(mols_or_smiles)


def filter(mols_or_smiles, patterns, backend="cpu", **kwargs):
    """bool array [n_mols]: True for molecules that match none of the patterns (the ones that pass an alert filter).
    With invalid="false", unparsable molecules are False (they do not pass)."""
    kwargs.setdefault("invalid", "raise")
    with Matcher(patterns, backend, **kwargs) as m:
        if isinstance(mols_or_smiles, PackedCorpus):
            keep = ~m.match(mols_or_smiles).any(axis=1); keep[mols_or_smiles.invalid] = False
            return keep
        items = list(mols_or_smiles)
        keep = ~m.match(items).any(axis=1)
        if m.stats["n_invalid"]:
            for i, x in enumerate(items):
                if x is None or (isinstance(x, str) and (m._cfg["mol_fn"](x) is None)):
                    keep[i] = False
        return keep


def pack(mols_or_smiles, **kwargs):
    """pack molecules for repeated matching (warm mode) -> PackedCorpus; kwargs: procs, mol_fn, extra_fn, invalid, task_size"""
    with Matcher([], "cpu", **kwargs) as m:
        return m.pack(mols_or_smiles)
