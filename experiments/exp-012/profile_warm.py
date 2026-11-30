#!/usr/bin/env python
"""exp-012 v2: warm (packed-corpus) path, Gw vs CEw (cpu-c2, the variant exp-010 found best), with stage timers. No optimisation.
Runs the exp-010 code (--code: an export of that commit; the library is not modified, this script only wraps its calls).

  pack  --out DIR --files *.smi          pack every file once (rd_filters adapter, as X2) and save the corpora
  run   --arm Gw|CEw --set policies|M1155|K7605 --corpus DIR --files *.smi --rep R --out DIR [--calls N] [--ref ref.json]
        one fresh process: the 10 X2 policies in session order, or a has-match matrix (1155 union / 7,605 pool) called N times on one Matcher.
  gtref --files *.smi --out DIR          reference digest per chunk of the 1155 matrix from the archived RDKit ground truth (untimed)
Timeline: exclusive main-thread time per stage (a nested stage is subtracted from its parent), monotonic stamps per chunk.
Fallback work in pool workers overlaps the main thread: its worker-seconds (stats rdkit_s) are reported separately.
"""
import time
T_START = time.monotonic()      # process start (T(k) of the plan includes imports and load)
import argparse, collections, glob, json, math, os, sys, warnings
warnings.filterwarnings("ignore")

ap = argparse.ArgumentParser()
ap.add_argument("cmd", choices=["pack", "run", "gtref", "rdref", "gtsum"]); ap.add_argument("--code", required=True); ap.add_argument("--corpus", required=True)
ap.add_argument("--files", nargs="+", required=True); ap.add_argument("--out", required=True)
ap.add_argument("--arm", choices=["Gw", "CEw"]); ap.add_argument("--set", choices=["policies", "M1155", "K7605"]); ap.add_argument("--rep", type=int, default=0)
ap.add_argument("--ref"); ap.add_argument("--calls", type=int, default=1)
ap.add_argument("--hit-checksum", action="store_true", help="run, K7605: 128-bit multiset checksum of the hits over the exp-007 GPU-scope mask (call 0, outside the walls)")
ap.add_argument("--procs", type=int, default=22); ap.add_argument("--tasks", type=int, default=16); ap.add_argument("--chunk", type=int, default=250000)
a = ap.parse_args()
CODE = os.path.abspath(a.code); E10 = os.path.join(CODE, "experiments", "exp-010")
sys.path[:0] = [os.path.join(CODE, "python"), E10]
os.environ.setdefault("PYTHONWARNINGS", "ignore")
import numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
import cuda_smarts as cs
from cuda_smarts import api, cpu
from harness_arm import adapter, chunks
assert os.path.abspath(cs.__file__).startswith(CODE), cs.__file__
POL = json.load(open(os.path.join(E10, "policies.json")))["policies"]


class Timeline:
    def __init__(self):
        self.stack = []; self.ex = collections.defaultdict(float); self.events = []; self.pol = None; self.chunk = -1; self.call = 0

    def push(self):
        self.stack.append([time.monotonic(), 0.0])

    def pop(self, stage):
        t0, nested = self.stack.pop(); t1 = time.monotonic(); self.ex[stage] += t1 - t0 - nested
        if self.stack:
            self.stack[-1][1] += t1 - t0
        self.events.append((self.pol, self.chunk, stage, t0, t1, t1 - t0 - nested, self.call))

    def wrap(self, stage, fn):
        def f(*x, **k):
            self.push()
            try:
                return fn(*x, **k)
            finally:
                self.pop(stage)
        return f


T = Timeline()


if a.cmd == "gtref":
    g = np.load("data/chembl36/gt/R3_full.npz"); r, c = g["row"].astype(np.int64), g["col"].astype(np.int64)
    assert "flagged" not in g.files or not len(g["flagged"]), "ground truth has flagged patterns"
    o = np.argsort(r, kind="stable"); r, c = r[o], c[o]
    from adapters.common import MatrixAdapter
    lo = 0; ref = []
    for fn in a.files:
        n = sum(1 for _ in open(fn, "rb")); i, j = np.searchsorted(r, [lo, lo + n])
        m = np.zeros((n, 1155), np.uint8); m[r[i:j] - lo, c[i:j]] = 1; ref.append(MatrixAdapter().digest(m)); lo += n
    assert lo == int(g["n_mols"]), (lo, int(g["n_mols"]))
    json.dump({"M1155": ref}, open(os.path.join(a.out, "ref_M1155.json"), "w")); print("ground-truth digests for", len(ref), "chunks,", lo, "molecules"); sys.exit(0)


# ---- exp-012 C1: checks of the 7,605 matrix. Checksum = Sink of experiments/exp-007/t_pipeline.py (copied: that driver parses its arguments on import)
MASK = "research/results/exp-007/exp-007-20261124-183246-qq0u/masks/mask_K7605.npy"
M64 = (1 << 64) - 1


def mix(x, c):
    x = (x + np.uint64(c)) * np.uint64(0x9E3779B97F4A7C15); x ^= x >> np.uint64(30); x *= np.uint64(0xBF58476D1CE4E5B9); x ^= x >> np.uint64(27); x *= np.uint64(0x94D049BB133111EB); x ^= x >> np.uint64(31); return x


class Sum:
    def __init__(self):
        self.pm = np.zeros(16384, bool); self.pm[np.load(MASK)] = True; self.n = self.s1 = self.s2 = 0

    def add(self, r, c):
        k = self.pm[c]; r, c = r[k], c[k]; self.n += len(r)
        if len(r):
            key = (r.astype(np.uint64) << np.uint64(14)) | c.astype(np.uint64)
            self.s1 = (self.s1 + int(mix(key, 1).sum(dtype=np.uint64))) & M64; self.s2 = (self.s2 + int(mix(key, 7).sum(dtype=np.uint64))) & M64

    def value(self):
        return [self.n, self.s1, self.s2]


if a.cmd == "gtsum":      # checksum of the archived RDKit ground truth that job qq0u matched (full ChEMBL, K = 7605)
    g = np.load("data/exp007/gt/gt_full_K7605.npz"); r, c = g["row"], g["col"]; S = Sum()
    for i in range(0, len(r), 50_000_000):
        S.add(r[i:i + 50_000_000].astype(np.int64), c[i:i + 50_000_000].astype(np.int64))
    del r, c
    mine = [json.loads(l) for l in open(os.path.join(a.out, "runs.jsonl"))]
    got = {(x["arm"], x["rep"]): x["hit_checksum"] for x in mine if x.get("hit_checksum")}
    q = [json.loads(l) for l in open("research/results/exp-007/exp-007-20261124-183246-qq0u/runs.jsonl")]
    qhits = sorted({x["exactness"]["gt_hits"] for x in q if x.get("data") == "Bfull_K7605" and "exactness" in x})
    res = dict(gt=S.value(), qq0u_gt_hits=qhits, runs={"%s rep %d" % k: dict(checksum=v, equal=v == S.value()) for k, v in got.items()})
    json.dump(res, open(os.path.join(a.out, "check_K7605_full.json"), "w"), indent=1); print(json.dumps(res))
    sys.exit(0 if got and qhits == [S.n] and all(v == S.value() for v in got.values()) else "7605: full-ChEMBL checksum differs from the archived ground truth")

_RQ = None


def _rd_init(patterns):
    global _RQ
    RDLogger.DisableLog("rdApp.*"); _RQ = [Chem.MolFromSmarts(s) for s in patterns]


def _rd_row(s):
    m = Chem.MolFromSmiles(s)
    row = np.zeros(len(_RQ), bool) if m is None else np.fromiter((m.HasSubstructMatch(q) for q in _RQ), bool, len(_RQ))
    return np.packbits(row)


if a.cmd == "rdref":      # RDKit pool reference of the 7,605 matrix on the given files (edge100k), one digest per file
    import multiprocessing as mp
    from adapters.common import MatrixAdapter
    pats = [l for l in open("research/results/exp-007/catalogs/catalog_K7605.smarts").read().split("\n") if l.strip()]; assert len(pats) == 7605
    ref = []; t = time.perf_counter()
    with mp.get_context("fork").Pool(a.procs, _rd_init, (pats,)) as pool:
        for fn in a.files:
            rows = pool.map(_rd_row, [l.split()[0] for l in open(fn)], chunksize=50)
            ref.append(MatrixAdapter().digest(np.unpackbits(np.stack(rows), axis=1, count=7605)))
    json.dump({"K7605": ref}, open(os.path.join(a.out, "ref_K7605_edge.json"), "w")); print("RDKit reference 7605:", len(ref), "file(s), %.0f s" % (time.perf_counter() - t)); sys.exit(0)


def a1():
    return adapter("pol1")


def items_of(A, path):
    class N: pass
    n = N(); n.file = path; n.first = 0; n.chunk = a.chunk; n.files = None
    return chunks(n, A)


def task_size(files):
    with open(files[0], "rb") as f:
        n = min(sum(1 for _ in f), a.chunk)
    return max(500, math.ceil(n / a.tasks))


def corpus_dirs():
    return sorted(glob.glob(os.path.join(a.corpus, "*", "")))


if a.cmd == "pack":
    A = a1(); t = time.perf_counter(); i = 0; n = 0; save_s = 0.0
    with A.matcher("cuda", procs=a.procs, task_size=task_size(a.files)) as m:
        for fn in a.files:
            for c in items_of(A, fn):
                corpus = m.pack(A.smiles(c)); t0 = time.perf_counter(); corpus.save(os.path.join(a.corpus, "%03d" % i)); save_s += time.perf_counter() - t0
                n += len(c); i += 1; del corpus
    size = sum(os.path.getsize(os.path.join(d, f)) for d, _, fs in os.walk(a.corpus) for f in fs)
    dt = time.perf_counter() - t
    # probe (not part of any wall): what getting the fallback's molecules costs on one stored chunk, single thread
    corpus = cs.load(sorted(glob.glob(os.path.join(a.corpus, "*", "")))[0])
    t0 = time.perf_counter(); blobs = [corpus.blob(j) for j in range(len(corpus))]; t1 = time.perf_counter()
    mols = [Chem.Mol(b) for b in blobs if b]; t2 = time.perf_counter()
    json.dump(dict(probe=dict(n=len(blobs), copy_blobs_s=t1 - t0, mol_from_blob_s=t2 - t1), pack_and_save_s=dt, save_s=save_s, packer="python (exp-010 code)",
                   stored="per chunk: packed atom/adjacency parts by width class, RDKit binary of every molecule, six descriptors (extra.npy), fallback/invalid ids", n_chunks=i, n_mols=n, bytes=size, files=a.files),
              open(os.path.join(a.out, "pack.json"), "w"), indent=1)
    print(open(os.path.join(a.out, "pack.json")).read()); sys.exit(0)


def matrix_adapter(key):
    from adapters.common import MatrixAdapter
    from adapters.rdfilters import to_mol

    class K(MatrixAdapter):
        mol_fn = staticmethod(to_mol)     # same molecules as the corpus
        invalid = "false"
    M = dict(M1155=1155, K7605=7605)[key]
    A = K(); A.key = key; A.patterns = [l for l in open("research/results/exp-007/catalogs/catalog_K%d.smarts" % M).read().split("\n") if l.strip()]
    assert len(A.patterns) == M, len(A.patterns)
    return A


# ---- wrappers around the library's own calls (class level, so every Matcher of this process is timed)
backend = "cuda" if a.arm == "Gw" else "cpu"
api.Matcher._gpu_part = T.wrap("gpu_call_other", api.Matcher._gpu_part)
api.Matcher._gpu_catalog = T.wrap("setup_upload", api.Matcher._gpu_catalog)
api.Matcher._start_pool = T.wrap("setup_pool", api.Matcher._start_pool)
api.Matcher._escape_tasks = T.wrap("escape_group", api.Matcher._escape_tasks)
cpu.match = T.wrap("cpu_engine", cpu.match)
cpu.CpuCatalog.__init__ = T.wrap("setup_compile", cpu.CpuCatalog.__init__)
_submit = api.Matcher._submit


class Waited:
    def __init__(self, r): self.r = r

    def get(self):
        T.push()
        try:
            return self.r.get()
        finally:
            T.pop("fallback_wait")


def submit(self, task, inline):
    T.push()
    try:
        r = _submit(self, task, inline)
    finally:
        T.pop("fallback_submit")
    return Waited(r)


api.Matcher._submit = submit

ref = json.load(open(a.ref)) if a.ref else None
dirs = corpus_dirs(); assert len(dirs) == len(a.files), (len(dirs), len(a.files))
tsize = task_size(a.files); out_rows = []; T.events.clear(); digest_total = 0.0


def one_call(A, M, hsum=None):
    """one pass of one pattern set over the whole corpus on matcher M -> (digests, digest seconds, stats of this pass)"""
    digest_s = 0.0; digests = []; i = 0; before = dict(M.stats)
    for fn in a.files:
        it = items_of(A, fn)
        while True:
            T.chunk = i; T.push(); c = next(it, None); T.pop("read_smiles")
            if c is None:
                break
            T.push(); corpus = cs.load(dirs[i]); T.pop("load_corpus")
            assert len(c) == len(corpus)
            T.push(); matrix = M.match(corpus); T.pop("match_other")
            T.push(); extra = A.corpus_extra(corpus); T.pop("library_extras")
            T.push(); out = A.consume(c, matrix, extra); T.pop("output")
            t = time.monotonic(); digests.append(A.digest(out))
            if hsum is not None:
                hr, hc = np.nonzero(out); hsum.add(hr.astype(np.int64) + hsum.base, hc.astype(np.int64)); hsum.base += len(out); del hr, hc
            digest_s += time.monotonic() - t
            T.push(); del out, matrix, extra, corpus, c; T.pop("free")
            i += 1
    st = {k: v - before.get(k, 0) for k, v in M.stats.items()}
    return digests, digest_s, st


sets = [p["id"] for p in POL] if a.set == "policies" else [a.set]
calls = 1 if a.set == "policies" else a.calls
for pid in sets:
    T.ex.clear(); T.pol = pid; T.chunk = -1; t_set = time.monotonic()
    T.push(); A = adapter(pid) if a.set == "policies" else matrix_adapter(a.set); T.pop("setup_adapter")
    T.push(); M = A.matcher(backend, procs=a.procs, task_size=tsize, **({"cpu_arm": "cpu-c2"} if backend == "cpu" else {})); T.pop("setup_compile")
    first = None
    for call in range(calls):
        if call:
            T.ex.clear(); t_set = time.monotonic()
        T.call = call
        hsum = None
        if a.hit_checksum and call == 0:
            hsum = Sum(); hsum.base = 0
        digests, digest_s, st = one_call(A, M, hsum)
        info = M.info(); n_rdkit = len(M.rdkit_patterns)
        if call == calls - 1:
            T.chunk = -1; T.push(); M.close(); T.pop("setup_close")
        now = time.monotonic(); wall = now - t_set - digest_s; digest_total += digest_s
        ex = dict(T.ex)
        if backend == "cuda":      # split the GPU call by the measured device durations (launch stamps); the rest is upload preparation / list handling
            dev = dict(h2d=st.get("h2d_ms", 0) / 1e3, gpu_kernel=st.get("kernel_ms", 0) / 1e3, hit_transfer_d2h=st.get("d2h_ms", 0) / 1e3)
            ex["gpu_call_other"] = ex.get("gpu_call_other", 0.0) - sum(dev.values()); ex.update(dev)
        ex["other_unattributed"] = wall - sum(ex.values())
        if first is None:
            first = digests
        want = ref[pid] if ref is not None else None
        row = dict(arm=a.arm, rep=a.rep, set=pid, call=call, n_patterns=len(A.patterns), rdkit_patterns=n_rdkit, wall_s=wall, digest_s=digest_s,
                   t_since_start_s=now - T_START - digest_total, stages_s=ex, stats=st, info=info, digests=digests,
                   digest_equals_ref=None if want is None else digests == want, digest_equals_call0=digests == first, hit_checksum=None if hsum is None else hsum.value())
        out_rows.append(row)
        with open(os.path.join(a.out, "runs.jsonl"), "a") as f:
            f.write(json.dumps(row, default=str) + "\n")
        print(a.arm, a.rep, pid, "call", call, "wall %.2f T %.2f ref %s" % (wall, row["t_since_start_s"], row["digest_equals_ref"]),
              {k: round(v, 2) for k, v in sorted(ex.items(), key=lambda x: -x[1]) if v > 0.3}, flush=True)
        if row["digest_equals_ref"] is False or not row["digest_equals_call0"]:
            sys.exit("DIGEST MISMATCH: %s %s rep %d call %d: the job is void" % (a.arm, pid, a.rep, call))
with open(os.path.join(a.out, "timeline.jsonl"), "a") as f:
    for e in T.events:
        f.write(json.dumps(dict(arm=a.arm, rep=a.rep, set=e[0], call=e[6], chunk=e[1], stage=e[2], t0=e[3], t1=e[4], exclusive_s=e[5])) + "\n")
