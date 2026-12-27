"""The arms of the suite behind one interface. An arm is built (prepare, untimed), run (timed by the caller) and closed.
run() returns dict(finish=callable -> list of (rows, cols) int32 parts, or rows and cols, answered=None | sorted column ids the arm answers, info=timings from the arm, wall_override=seconds).
WALL TIME (one definition for every arm): from the start of matching to the moment the hits exist as plain per-block arrays (GPU and CPU engine arms: the library's own stats["wall_s"], packed corpus
to decoded hits with the fallback included; RDKit arms: the instant the baseline has the per-molecule hit arrays; nvMolKit: its own match_s). Converting, joining and sorting the pairs
happens in finish(), after the clock has stopped. R4 cold runs time the whole process. Used pairs are int32 (common.narrow).
Names: rdkit_1t, rdkit_pool, cpu_c2, cpu_d2, gpu_<perpair0|perpair|sharedpred|countfilter|trie|trieonly|global|nodedup>[_base][_a128][_pyfb][_split_input|_split_greedy],
nvmolkit_<version>, cold_rdkit, cold_gpu_trie. GPU arms use the public Matcher API only (no cs_set_mode / cs_set_warps)."""
import hashlib, re, time, inspect, os, subprocess, sys, tempfile

import numpy as np

HERE_A = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE_A)
import common as C  # noqa: E402

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "python"))
from rdkit import Chem  # noqa: E402

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", ".."))
GPU_ARMS = ("perpair0", "perpair", "sharedpred", "countfilter", "trie", "trieonly", "global", "nodedup")


class ArmUnavailable(Exception):
    """the arm cannot run here (missing environment, API not yet present); recorded in the results, never silently dropped"""


class Arm:
    def __init__(self, name, ctx):
        self.name, self.ctx = name, ctx

    def check(self): pass   # raises ArmUnavailable when the arm cannot run here; cheap (no corpus, no GPU)
    def prepare(self): pass
    def run(self): raise NotImplementedError
    def close(self): pass


def _mols(ctx):
    if "mols" not in ctx:
        ctx["mols"] = [Chem.MolFromSmiles(s) for s in ctx["smiles"]]
        if any(m is None for m in ctx["mols"]):
            raise ValueError("a molecule of the dataset does not parse; clean the dataset first")
    return ctx["mols"]


class RdkitArm(Arm):
    def _sublib(self, mols):
        res, build_s, match_s = _sublib_run(mols, self.ctx["patterns"], self.ctx["threads"])   # build (AddMol and fingerprints) is reported as build_s; the wall time is the matching that follows
        return dict(finish=lambda: [_join_hits(res)], answered=None, info=dict(build_s=build_s), wall_override=match_s)

    def run(self):
        from cuda_smarts.baselines import rdkit_baselines as rb
        mols = _mols(self.ctx); cap = {}; orig = rb._coo
        if self.name == "rdkit_sublib": return self._sublib(mols)

        def stop_clock(res):   # the baselines end with _coo (join and sort of the hit arrays): the clock stops when it is entered, the join happens in finish()
            cap["t"] = time.perf_counter(); cap["res"] = res; return np.zeros(0, np.int64), np.zeros(0, np.int64)
        rb._coo = stop_clock; t0 = time.perf_counter()
        try:
            if self.name == "rdkit_1t": rb.r1_loop(mols, self.ctx["patterns"])
            else: rb.r3_pool(mols, self.ctx["patterns"], procs=self.ctx["threads"])
        finally:
            rb._coo = orig
        if "t" not in cap: raise RuntimeError("the RDKit baseline did not reach its final join; the timing hook needs updating")
        return dict(finish=lambda res=cap["res"]: [_join_hits(res)], answered=None, info={}, wall_override=cap["t"] - t0)


def _sublib_run(mols, smarts, threads):
    """the same computation as rdkit_baselines.r5_substructlibrary (SubstructLibrary with the PatternHolder fingerprint prescreen, one query at a time, multithreaded GetMatches), with the library build
    (AddMol: the molecules and their pattern fingerprints) timed apart from the matching. Returns (per-molecule hit arrays, build_s, matching_s); the test compares it with rb.r5"""
    from rdkit.Chem import rdSubstructLibrary as SL
    import multiprocessing as mp
    t0 = time.perf_counter(); lib = SL.SubstructLibrary(SL.MolHolder(), SL.PatternHolder())
    for m in mols: lib.AddMol(m)
    t1 = time.perf_counter(); hits = {}
    for k, s_ in enumerate(smarts):
        for i in lib.GetMatches(Chem.MolFromSmarts(s_), numThreads=threads or mp.cpu_count(), maxResults=-1): hits.setdefault(int(i), []).append(k)
    t2 = time.perf_counter()
    return [np.array(hits.get(i, []), np.int64) for i in range(len(mols))], t1 - t0, t2 - t1


def _join_hits(res):
    """per-molecule arrays of pattern ids -> (rows, cols) int32 (unsorted)"""
    if not len(res): return np.zeros(0, np.int32), np.zeros(0, np.int32)
    lens = np.fromiter((len(x) for x in res), np.int64, len(res))
    return np.repeat(np.arange(len(res), dtype=np.int32), lens), (np.concatenate([np.asarray(x) for x in res]).astype(np.int32) if lens.sum() else np.zeros(0, np.int32))


def _pairs_from_dense(m):
    r, c = np.nonzero(m); return r.astype(np.int32), c.astype(np.int32)


def _join_blocks(blocks):
    if not blocks: return np.zeros(0, np.int32), np.zeros(0, np.int32)
    n = sum(len(b[0]) for b in blocks); r, c = np.empty(n, np.int32), np.empty(n, np.int32); k = 0
    for j in range(len(blocks)):   # each block is narrowed into the int32 arrays and freed at once, so the int64 blocks and the int32 copy are never alive together
        br, bc = blocks[j]; blocks[j] = None
        r[k:k + len(br)] = br; c[k:k + len(bc)] = bc; k += len(br); del br, bc
    blocks.clear(); return r, c


class MatcherArm(Arm):
    """cpu_* and gpu_*: warm mode, a PackedCorpus packed once in prepare()"""
    pack_s = 0.0
    def _kwargs(self):
        n = self.name; t = self.ctx["threads"]
        if n.startswith("cpu_"):
            return dict(backend="cpu", cpu_arm=n.replace("_", "-"), procs=t), None
        parts = n.split("_"); arm = parts[1]
        if arm not in GPU_ARMS:
            raise ArmUnavailable("unknown GPU arm %r" % arm)
        sig = inspect.signature(__import__("cuda_smarts").Matcher).parameters
        if "gpu_arm" not in sig:
            raise ArmUnavailable("Matcher has no gpu_arm option in this checkout (exp-018 step A)")
        kw = dict(backend="cuda", gpu_arm=arm, procs=t)
        base = "base" in parts[2:]      # exp-019: the paper's first kernel version of perpair/perpair0 (the default is the final one, with T3); tuned separately
        if base and arm not in ("perpair", "perpair0"): raise ArmUnavailable("the _base version exists for perpair and perpair0 only")
        tuned = self.ctx.get("tuned", {}).get(n) or self.ctx.get("tuned", {}).get("gpu_" + arm + ("_base" if base else ""), {})   # a tuned entry under the full arm name (e.g. gpu_perpair_pyfb) wins
        if "budget" in tuned: kw["budget"] = tuned["budget"]
        if "warps" in tuned: kw["warps"] = tuned["warps"]
        if base:
            if "kernel_variant" not in sig: raise ArmUnavailable("Matcher has no kernel_variant option in this checkout (exp-019)")
            kw["kernel_variant"] = "base"
        if "a128" in parts[2:]: kw["max_atoms"] = 128
        if "big" in parts[2:]: kw["oversized"] = "gpu"   # molecules of 257-1024 atoms on the GPU (mode 13)
        if "pyfb" in parts[2:]: kw["fallback" if "fallback" in sig else "delegate"] = "python"
        if "split" in parts[2:]:   # gpu_<arm>_split_input | _split_greedy | _split_none
            pol = parts[parts.index("split") + 1] if len(parts) > parts.index("split") + 1 else "greedy"
            if "split" not in sig: raise ArmUnavailable("Matcher has no split option in this checkout")
            kw["split"] = pol
        return kw, arm

    def check(self): self._kwargs()

    def prepare(self):
        import cuda_smarts
        kw, _ = self._kwargs(); self.m = cuda_smarts.Matcher(self.ctx["patterns"], **kw)
        # the packed corpus depends on the packer options only: a tuning run (or a cell) packs it once and every configuration reuses it (ctx["corpus_cache"])
        cache = self.ctx.get("corpus_cache"); key = (kw.get("max_atoms", 256), kw.get("oversized"), kw.get("backend"))
        if cache is not None and key in cache: self.corpus, self.pack_s = cache[key]
        else:
            t0 = time.perf_counter(); self.corpus = self.m.pack(self.ctx["smiles"]); self.pack_s = time.perf_counter() - t0   # our packing is outside the wall time and recorded here (info pack_s)
            if cache is not None: cache[key] = (self.corpus, self.pack_s)

    def prime(self, n=1000):
        """untimed warm-up of a fresh Matcher (it uploads its GPU catalog and starts its fallback pool lazily inside the first match()): one match() of the cell's first n molecules, packed once per cell.
        Returns (seconds, molecules sent to the fallback)"""
        kw, _ = self._kwargs(); cache = self.ctx.setdefault("prime_cache", {}); key = (kw.get("max_atoms", 256), kw.get("oversized"), kw.get("backend"))
        if key not in cache: cache[key] = self.m.pack(self.ctx["smiles"][:n])
        self.m.reset_stats(); t0 = time.perf_counter(); self.m.match(cache[key], sink=lambda r, c: None); dt = time.perf_counter() - t0
        fb = int(self.m.stats.get("fallback_mols", 0)); self.m.reset_stats(); return dt, fb

    def run(self):
        self.m.reset_stats()
        sig = inspect.signature(self.m.match).parameters; blocks = []
        if "sink" in sig:
            self.m.match(self.corpus, sink=lambda r, c: blocks.append((r, c)))   # the sink only keeps the blocks; nothing is converted or sorted while the library runs
            wall = float(self.m.stats["wall_s"]); fin = lambda: [_join_blocks(blocks)]
        else:
            t0 = time.perf_counter(); dense = self.m.match(self.corpus); wall = time.perf_counter() - t0; fin = lambda: [_pairs_from_dense(dense)]
        return dict(finish=fin, answered=None, wall_override=wall, info=dict({k: (float(v) if isinstance(v, (int, float, np.floating, np.integer)) else v) for k, v in dict(self.m.stats).items()}, pack_s=float(self.pack_s)))

    def close(self):
        if getattr(self, "m", None): self.m.close()


def nvmk_cache_args(procs, mols=True):
    """--answered-cache (and --mol-cache) for nvmolkit_run.py: one folder per pod, CS_NVMK_CACHE_DIR or <output folder>/nvmk_cache; CS_NVMK_CACHE=off turns both off, CS_NVMK_MOL_CACHE=off only the molecule cache"""
    if os.environ.get("CS_NVMK_CACHE", "").lower() == "off": return []
    d = os.environ.get("CS_NVMK_CACHE_DIR") or os.path.join(C.OUT, "nvmk_cache")
    out = ["--answered-cache", os.path.join(d, "answered")]
    if mols and os.environ.get("CS_NVMK_MOL_CACHE", "").lower() != "off": out += ["--mol-cache", os.path.join(d, "mols"), "--cache-procs", str(max(1, int(procs or 1)))]
    return out


class NvMolKitArm(Arm):
    """one environment and one process per version (Python path from CS_NVMOLKIT_<VERSION>_PYTHON, dots as underscores, e.g. CS_NVMOLKIT_0_8_0_PYTHON)"""
    def check(self):
        ver = self.name.split("_", 1)[1]; env = os.environ.get("CS_NVMOLKIT_%s_PYTHON" % ver.replace(".", "_"))
        if not env or not os.path.exists(env):
            raise ArmUnavailable("no Python for nvMolKit %s (set CS_NVMOLKIT_%s_PYTHON)" % (ver, ver.replace(".", "_")))
        return ver, env

    def prepare(self):
        ver, env = self.check()
        self.py, self.ver = env, ver; self.tmp = tempfile.mkdtemp(prefix="nvmk_")
        self.smi = os.path.join(self.tmp, "mols.smi"); open(self.smi, "w").write("\n".join(self.ctx["smiles"]) + "\n")
        self.csv = os.path.join(self.tmp, "pats.csv"); open(self.csv, "w").write("smarts\n" + "\n".join('"%s"' % p.replace('"', '""') for p in self.ctx["patterns"]) + "\n")

    def run(self):
        out = os.path.join(self.tmp, "out"); cmd = [self.py, os.path.join(os.path.dirname(os.path.abspath(__file__)), "nvmolkit_run.py"), "--smiles", self.smi, "--patterns", self.csv, "--out", out]
        tn = self.ctx.get("tuned", {}).get("nvmolkit_" + self.ver, {})
        cmd += ["--algorithm", tn.get("algorithm", "dfs"), "--batch", str(tn.get("batch", 4096)), "--api", tn.get("api", "raw")]   # the tuned interface (raw or library API); untuned: raw as before
        cmd += nvmk_cache_args(self.ctx.get("threads"))   # accepted lists stored per version and pattern list, molecules from a binary cache: both outside match_s
        if self.ctx.get("only_patterns") is not None:
            only = os.path.join(self.tmp, "only.npy"); np.save(only, np.asarray(self.ctx["only_patterns"], np.int64)); cmd += ["--only", only]
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode: raise RuntimeError("nvMolKit %s failed (exit %d): %s %s" % (self.ver, r.returncode, r.stderr[-500:], r.stdout[-300:]))
        import json
        z = np.load(os.path.join(out, "pairs.npz")); info = json.load(open(os.path.join(out, "info.json")))
        return dict(finish=lambda: [(C.narrow(z["rows"]), C.narrow(z["cols"]))], answered=np.load(os.path.join(out, "answered.npy")), info=info, wall_override=info["match_s"])   # match_s: nvmolkit_run.py stops its clock before the sort


class ColdArm(Arm):
    """R4: SMILES in, hits out, everything included"""
    def prepare(self):
        if self.name == "cold_gpu_trie":
            import cuda_smarts
            self.m = cuda_smarts.Matcher(self.ctx["patterns"], backend="cuda", procs=self.ctx["threads"])

    def run(self):
        if self.name == "cold_rdkit":
            from cuda_smarts.baselines import rdkit_baselines as rb
            mols = [Chem.MolFromSmiles(s) for s in self.ctx["smiles"]]; r, c = rb.r3_pool(mols, self.ctx["patterns"], procs=self.ctx["threads"])
        else:
            r, c = _pairs_from_dense(self.m.match(self.ctx["smiles"]))   # R4 cold arms: SMILES in, hits out, everything included (dense matrix to pairs too)
        return dict(finish=lambda: [(C.narrow(r), C.narrow(c))], answered=None, info={})

    def close(self):
        if getattr(self, "m", None): self.m.close()


L_BATCH = 200   # medchem batch_size of arm L on W1a, as in exp-010's reference runs; the library's default batching is about 10 times slower


class HarnessArm(Arm):
    """R4 cold runs (SMILES to output, a fresh process each, the whole process timed) through the exp-010 harness (experiments/exp-010/harness_arm.py), name h_<ARM>_<WORKLOAD> with
    ARM in L (library as shipped), P (tuned RDKit pool), P-ee, CE_d2, CE_c2, G (our GPU pipeline) and WORKLOAD in w1a (medchem), w1b (rd_filters 1,251), w1b_default (91), w2 (Klekota-Roth), nc (fr_),
    or m<M> (has-match matrix of M patterns of the union of the sets). The harness python is CS_EXP010_PYTHON (the pinned environment; default: this interpreter). Exactness: the per-chunk digests
    of every arm of a cell must equal those of the cell's first arm (digest comparison, the harness has no pair list)."""
    def check(self):
        """the interpreter exists and the harness runs this arm on the first 20 molecules of the cell's file (when that file exists)"""
        self.tmp = getattr(self, "tmp", None) or tempfile.mkdtemp(prefix="harness_"); out = os.path.join(self.tmp, "probe.json"); cmd = self._cmd(out, 20)
        if not os.path.isfile(self.ctx.get("smi_path", "")): return
        r = subprocess.run(cmd, capture_output=True, text=True)
        if r.returncode: raise ArmUnavailable("harness arm %s cannot run here: %s" % (self.name, (r.stderr.strip().splitlines() or ["?"])[-1][:200]))

    def _cmd(self, out, first):
        m = re.match(r"^h_(L|P-ee|P|F|CE_d2|CE_c2|G)_(w1a|w1b_default|w1b|w2|nc|m\d+)$", self.name)
        if not m: raise ArmUnavailable("unknown harness arm %r" % self.name)
        py = os.environ.get("CS_EXP010_PYTHON") or sys.executable
        if not os.path.exists(py): raise ArmUnavailable("CS_EXP010_PYTHON does not exist")
        cmd = [py, os.path.join(REPO_ROOT, "experiments", "exp-010", "harness_arm.py"), "--workload", m.group(2), "--arm", m.group(1), "--file", self.ctx["smi_path"], "--first", str(first),
               "--procs", str(self.ctx["threads"]), "--out", out]
        if m.group(1) == "L" and m.group(2) == "w1a": cmd += ["--l-batch", str(L_BATCH), "--l-jobs", str(self.ctx["threads"])]   # exp-010's reference setting (batch 200) and the stage's thread count for every arm (R4-1, R4-2)
        return cmd

    def prepare(self):
        self.check()

    def run(self):
        import json
        out = os.path.join(self.tmp, "run.json"); t = time.perf_counter(); r = subprocess.run(self._cmd(out, self.ctx["n_mols"]), capture_output=True, text=True); wall = time.perf_counter() - t
        if r.returncode: raise RuntimeError("harness %s failed: %s" % (self.name, r.stderr[-400:]))
        R = json.load(open(out)); dg = [d for c in R["calls"] for d in c["digests"]]
        rows = np.arange(len(dg), dtype=np.int64); cols = np.array([int(hashlib.sha256((d or "none").encode()).hexdigest()[:15], 16) for d in dg], np.int64)
        return dict(finish=lambda: [(C.narrow(rows), C.narrow(cols))], answered=None, wall_override=wall, info=dict(in_process_s=float(R.get("in_process_s", 0)), setup_s=float(R.get("setup_s", 0)), n_patterns=float(R.get("M", 0)), l_batch=float(R.get("l_batch", 0)), l_jobs=float(R.get("l_jobs", 0)), procs=float(R.get("procs", 0))))


ROUND_ENC = 100000


class RoundsArm(Arm):
    """R6: Q = 10 rounds, a different catalog in every round, on one warm corpus (packed once, outside the timing). Each round compiles its catalog (a new Matcher) and matches the corpus;
    the reported time is the whole sequence: per round the catalog compilation plus the library's own wall_s of the match (closing the Matcher and joining the pairs are outside), and info holds the
    cumulative time after rounds 1, 2, 5 and 10 (cum_q1, ...). The hits of a round are one part (rows, columns of the round's catalog) of the result: the check is made round by round."""
    def check(self): MatcherArm(self.name, self.ctx)._kwargs()

    def prepare(self):
        import cuda_smarts
        kw, _ = MatcherArm(self.name, self.ctx)._kwargs(); self.kw = kw; ids = self.ctx["rounds"]["ids"]; self.cats = [[self.ctx["patterns"][i] for i in r] for r in ids]
        m0 = cuda_smarts.Matcher(self.cats[0], **kw); self.corpus = m0.pack(self.ctx["smiles"]); m0.close()

    def run(self):
        import cuda_smarts
        cum, t_all = {}, 0.0; rep = self.ctx["rounds"].get("report_at", [1, 2, 5, 10]); per_round = []
        for r, cat in enumerate(self.cats):
            t0 = time.perf_counter(); m = cuda_smarts.Matcher(cat, **self.kw); t_compile = time.perf_counter() - t0; blocks = []
            m.match(self.corpus, sink=lambda a, b, blocks=blocks: blocks.append((a, b)))
            t_all += t_compile + float(m.stats["wall_s"]); m.close(); per_round.append(blocks)
            if (r + 1) in rep: cum["cum_q%d" % (r + 1)] = t_all
        return dict(finish=lambda: [_join_blocks(b) for b in per_round], answered=None, wall_override=t_all, info=cum)


def make_arm(name, ctx):
    if name.startswith("h_"): return HarnessArm(name, ctx)
    if ctx.get("rounds") and (name.startswith("cpu_") or name.startswith("gpu_")): return RoundsArm(name, ctx)
    if name in ("rdkit_1t", "rdkit_pool", "rdkit_sublib"): return RdkitArm(name, ctx)
    if name.startswith("cpu_") or name.startswith("gpu_"): return MatcherArm(name, ctx)
    if name.startswith("nvmolkit_"): return NvMolKitArm(name, ctx)
    if name.startswith("cold_"): return ColdArm(name, ctx)
    raise ArmUnavailable("unknown arm %r" % name)


def common_nvmolkit_set(smiles, patterns, versions=("0.8.0", "0.7.0"), n_probe=50):
    """ids of the patterns that every listed nvMolKit version accepts (each version in its own environment, probed on n_probe molecules); None when a version is not available"""
    ids = None
    for v in versions:
        a = NvMolKitArm("nvmolkit_" + v, dict(smiles=smiles[:n_probe], patterns=patterns, threads=1)); a.prepare()
        out = os.path.join(a.tmp, "probe"); r = subprocess.run([a.py, os.path.join(os.path.dirname(os.path.abspath(__file__)), "nvmolkit_run.py"), "--smiles", a.smi, "--patterns", a.csv, "--out", out] + nvmk_cache_args(1, mols=False), capture_output=True, text=True)
        if r.returncode: raise RuntimeError("nvMolKit %s probe failed: %s" % (v, r.stderr[-300:]))
        got = set(np.load(os.path.join(out, "answered.npy")).tolist()); ids = got if ids is None else ids & got
    return sorted(ids)
