"""Shared helpers of the RunPod suite: paths from options or environment variables, hashing, JSONL, bootstrap, system information. No absolute paths."""
import sys, hashlib, json, os, platform, subprocess, time

import numpy as np

REPO = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
DATA = os.environ.get("CS_DATA_DIR", os.path.join(REPO, "data"))                 # raw and prepared datasets
OUT = os.environ.get("CS_OUT_DIR", os.path.join(REPO, "research", "results", "runpod_suite"))   # on a pod: /workspace/out/<run-id>
CATALOG_CSV = os.path.join(REPO, "experiments", "exp-001", "catalogs", "union.csv")   # the 1,155-pattern catalog
SAMPLE_SMI = os.path.join(REPO, "tests", "data", "chembl36_sample1000.smi")


def sha256_file(path, block=1 << 20):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(block), b""):
            h.update(b)
    return h.hexdigest()


def release_memory():
    """give freed memory back to the system before the arms fork their pools: garbage collection and glibc's malloc_trim (no effect elsewhere)"""
    import gc, ctypes
    gc.collect()
    try: ctypes.CDLL("libc.so.6").malloc_trim(0)
    except OSError: pass


def mem_snapshot():
    """GiB of this process (VmRSS, VmHWM) and of the container's cgroup (anon, file; memory.max) where they can be read; missing values are None"""
    g = lambda kb: round(kb / 2 ** 20, 3)
    out = dict(rss_gib=None, hwm_gib=None, cg_anon_gib=None, cg_file_gib=None, cg_max_gib=None)
    try:
        for l in open("/proc/self/status"):
            if l.startswith("VmRSS:"): out["rss_gib"] = g(int(l.split()[1]))
            elif l.startswith("VmHWM:"): out["hwm_gib"] = g(int(l.split()[1]))
    except OSError: pass
    root = os.environ.get("CS_CGROUP_ROOT", "/sys/fs/cgroup")   # a test points it at a fake tree
    try:
        if os.path.exists(os.path.join(root, "memory.stat")):   # cgroup v2: anon, file, memory.max
            st = dict(l.split()[:2] for l in open(os.path.join(root, "memory.stat")) if len(l.split()) >= 2); anon, fil = st.get("anon"), st.get("file")
            lim = open(os.path.join(root, "memory.max")).read().strip(); lim = None if lim == "max" else int(lim)
        else:   # cgroup v1: memory/memory.stat total_rss (anon) and total_cache (file), memory.limit_in_bytes (>= 2**60 = no limit)
            d = os.path.join(root, "memory"); st = dict(l.split()[:2] for l in open(os.path.join(d, "memory.stat")) if len(l.split()) >= 2)
            anon, fil = st.get("total_rss", st.get("rss")), st.get("total_cache", st.get("cache")); lim = int(open(os.path.join(d, "memory.limit_in_bytes")).read().strip()); lim = None if lim >= 2 ** 60 else lim
        if anon is not None: out["cg_anon_gib"] = round(int(anon) / 2 ** 30, 3)
        if fil is not None: out["cg_file_gib"] = round(int(fil) / 2 ** 30, 3)
        out["cg_max_gib"] = None if lim is None else round(lim / 2 ** 30, 3)
    except (OSError, ValueError, KeyError): pass
    return out


def _cg_root():
    return os.environ.get("CS_CGROUP_ROOT", "/sys/fs/cgroup")


def mem_events():
    """memory-limit counters of the container's cgroup: v2 memory.events (low, high, max, oom, oom_kill); v1 memory/memory.failcnt (as 'max') and oom_kill from memory/memory.oom_control. None when unreadable.
    A rise of 'max', 'high' or 'oom' means the container hit its memory limit during that time"""
    root = _cg_root()
    try: return {k: int(v) for k, v in (l.split() for l in open(os.path.join(root, "memory.events")))}
    except (OSError, ValueError): pass
    try:
        out = dict(max=int(open(os.path.join(root, "memory", "memory.failcnt")).read().split()[0]))
        try: out.update({k: int(v) for k, v in (l.split() for l in open(os.path.join(root, "memory", "memory.oom_control"))) if k == "oom_kill"})
        except (OSError, ValueError): pass
        return out
    except (OSError, ValueError, IndexError): return None


def cg_cpu():
    """container CPU time so far, in seconds: dict(user, system, total, src) from cgroup v2 cpu.stat (usage_usec, user_usec, system_usec) or v1 cpuacct (cpuacct.stat ticks / SC_CLK_TCK, cpuacct.usage ns); None when unreadable"""
    root = _cg_root()
    try:
        d = {k: int(v) for k, v in (l.split() for l in open(os.path.join(root, "cpu.stat")) if len(l.split()) == 2)}
        if "usage_usec" in d: return dict(user=d["user_usec"] / 1e6, system=d["system_usec"] / 1e6, total=d["usage_usec"] / 1e6, src="v2")
    except (OSError, ValueError, KeyError): pass
    for sub in ("cpuacct", "cpu,cpuacct", "cpuacct,cpu"):
        try:
            p = os.path.join(root, sub); tick = os.sysconf("SC_CLK_TCK"); d = {k: int(v) for k, v in (l.split() for l in open(os.path.join(p, "cpuacct.stat")))}
            tot = int(open(os.path.join(p, "cpuacct.usage")).read().split()[0]) / 1e9
            return dict(user=d["user"] / tick, system=d["system"] / tick, total=tot, src="v1")
        except (OSError, ValueError, KeyError, IndexError): continue
    return None


def cg_cpu_fields(a, b):
    """row fields from two cg_cpu() readings: differences in seconds (None when either reading is missing)"""
    if not a or not b: return dict(cg_user_s=None, cg_system_s=None, cg_cpu_s=None, cg_cpu_src=None)
    return dict(cg_user_s=round(b["user"] - a["user"], 4), cg_system_s=round(b["system"] - a["system"], 4), cg_cpu_s=round(b["total"] - a["total"], 4), cg_cpu_src=b["src"])


def mem_event_rises(before, after):
    """(rise of max+high (v1: failcnt), rise of oom+oom_kill) between two mem_events() readings; (None, None) when a reading is missing. 'max' and 'high' rise whenever the page cache reaches the limit and is reclaimed:
    routine and harmless for timing; 'oom' or 'oom_kill' means the container ran out of memory"""
    if not before or not after: return None, None
    g = lambda d, ks: sum(d.get(k, 0) for k in ks)
    return g(after, ("max", "high")) - g(before, ("max", "high")), g(after, ("oom", "oom_kill")) - g(before, ("oom", "oom_kill"))


def mem_pressure(before, after):
    """True when the container ran out of memory between two readings (oom or oom_kill rose); a rise of max/high alone is not pressure"""
    return bool((mem_event_rises(before, after)[1] or 0) > 0)


def mem_log(path, step, **kw):
    """one line of memory.jsonl per step (truth, each prepare, run, narrow, check): where the memory goes in a cell"""
    jsonl_append(path, dict(kind="mem", step=step, time=time.time(), **kw, **mem_snapshot()))


def narrow(a):
    """ids as int32 when they fit (half the memory of int64 for 929 million pairs), else int64 (the R4 digests are 60-bit numbers)"""
    a = np.asarray(a)
    if a.dtype == np.int32: return a
    if len(a) and (int(a.min()) < 0 or int(a.max()) >= 2 ** 31): return a.astype(np.int64, copy=False)
    return a.astype(np.int32)


def _narrow_ok(rows, cols):
    return len(rows) == 0 or (int(rows.min()) >= 0 and int(cols.min()) >= 0 and int(rows.max()) < 2 ** 31 and int(cols.max()) < 2 ** 32)


def sorted_keys(rows, cols):
    """the pairs as one sorted int64 key each (row << 32 | column); the key array is built in chunks, so the peak is 8 bytes per pair on top of the caller's arrays"""
    key = np.empty(len(rows), np.int64)
    for k in range(0, len(key), 1 << 22):
        key[k:k + (1 << 22)] = (rows[k:k + (1 << 22)].astype(np.int64) << 32) | cols[k:k + (1 << 22)].astype(np.int64)
    key.sort(); return key


def pairs_sha256(rows, cols):
    """checksum of a sorted (row, column) pair list, independent of the thread count: SHA-256 of the sorted int64 (row, column) pairs (the definition of the stored ground truth).
    Sorted through one int64 key per pair and hashed in chunks: 8 bytes per pair on top of the caller's (int32) arrays"""
    rows, cols = np.asarray(rows), np.asarray(cols)
    if len(rows) == 0: return hashlib.sha256(b"").hexdigest()
    if not _narrow_ok(rows, cols):
        a = np.stack([rows.astype(np.int64), cols.astype(np.int64)], 1); a = a[np.lexsort((a[:, 1], a[:, 0]))]; return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
    key = sorted_keys(rows, cols); h = hashlib.sha256()
    for k in range(0, len(key), 1 << 22):
        c = key[k:k + (1 << 22)]; h.update(np.ascontiguousarray(np.stack([c >> 32, c & 0xFFFFFFFF], 1)).tobytes())
    return h.hexdigest()


def _mix(z):
    z = z + np.uint64(0x9E3779B97F4A7C15); z = (z ^ (z >> np.uint64(30))) * np.uint64(0xBF58476D1CE4E5B9); z = (z ^ (z >> np.uint64(27))) * np.uint64(0x94D049BB133111EB); return z ^ (z >> np.uint64(31))


def pairs_fingerprint(rows, cols):
    """order-free check of a pair list for the timed repeats: (number of pairs, sum of one 64-bit mix of every (row, column) key, sum of a second, independent mix), all sums modulo 2**64.
    No sort and no copy of the whole list (chunks of 4 M pairs). Two lists that are equal as multisets have the same fingerprint; a difference changes it with probability 1 - 2**-128"""
    rows, cols = np.asarray(rows), np.asarray(cols); s1 = s2 = 0
    wide = not _narrow_ok(rows, cols)
    with np.errstate(over="ignore"):
        for k in range(0, len(rows), 1 << 22):
            r, c = rows[k:k + (1 << 22)].astype(np.uint64), cols[k:k + (1 << 22)].astype(np.uint64)
            key = _mix(r + _mix(c)) if wide else (r << np.uint64(32)) | c
            s1 += int(_mix(key).sum(dtype=np.uint64)); s2 += int(_mix(key ^ np.uint64(0xD6E8FEB86659FD93)).sum(dtype=np.uint64))
    return (int(len(rows)), s1 & (2 ** 64 - 1), s2 & (2 ** 64 - 1))


def combine_fingerprints(fps):
    return (sum(f[0] for f in fps), sum(f[1] for f in fps) & (2 ** 64 - 1), sum(f[2] for f in fps) & (2 ** 64 - 1))


def diff_pairs(rows, cols, exp_rows, exp_cols, n_example=5):
    """pairs that are in the result but not in the truth (false positives) and the other way round, from sorted keys (no Python sets); counts and the first examples. Keys need rows < 2**31 and columns < 2**32"""
    a, b = sorted_keys(np.asarray(rows), np.asarray(cols)), sorted_keys(np.asarray(exp_rows), np.asarray(exp_cols))

    def missing(x, y):   # keys of x that are not in y (multiset difference by position in the sorted lists)
        out = []
        for k in range(0, len(x), 1 << 22):
            c = x[k:k + (1 << 22)]; lo = np.searchsorted(y, c, "left"); hi = np.searchsorted(y, c, "right"); out.append(c[hi == lo])
        return np.concatenate(out) if out else np.zeros(0, np.int64)
    fp, fn = missing(a, b), missing(b, a)
    ex = lambda k: [(int(x >> 32), int(x & 0xFFFFFFFF)) for x in k[:n_example].tolist()]
    return dict(false_positives=int(len(fp)), false_negatives=int(len(fn)), example_fp=ex(fp), example_fn=ex(fn), count_result=int(len(a)), count_truth=int(len(b)))


CAP_MOLS = CAP_PATS = 0   # rehearsal caps set by run_stage.py / make_truth.py (--max-mols, --max-patterns); 0 in every real run


def read_smiles(path, limit=None):
    out = []
    for l in open(path):
        if l.startswith("#") or not l.strip():
            continue
        out.append(l.split()[0]); 
        if limit and len(out) >= limit:
            break
    return out


def read_patterns(path):
    import csv
    return [r["smarts"] for r in csv.DictReader(open(path))]


def lines_sha256(pats):
    """sha256 of the pattern list written one per line (the format of the exp-007 / exp-013 catalog files)"""
    import hashlib
    return hashlib.sha256("".join(p + "\n" for p in pats).encode()).hexdigest()


def resolve_patterns(ps, data_dir=None):
    """pattern list of a pattern_sets entry of configs/datasets.json, checked against its recorded count and checksum (SystemExit on a mismatch):
    csv (+ n | family_prefix + ids_file | perm_seed: first n of default_rng(seed).permutation(rows)) or list (a file of one pattern per line)"""
    import csv
    import numpy as np
    if "json" in ps:
        return [x[ps["field"]] for x in json.load(open(os.path.join(REPO, ps["json"])))["cases"]]
    if "list" in ps:
        pats = [l.rstrip("\n") for l in open(os.path.join(data_dir or DATA, ps["list"]) if ps.get("data_relative") else os.path.join(REPO, ps["list"])) if l.strip()]
    else:
        path = os.path.join(data_dir or DATA, ps["csv"]) if ps.get("data_relative") else os.path.join(REPO, ps["csv"])
        rows = list(csv.DictReader(open(path)))
        if "family_prefix" in ps:
            idx = [i for i, r in enumerate(rows) if r.get("families", "").startswith(ps["family_prefix"])]
            if "ids_file" in ps and not np.array_equal(idx, np.load(os.path.join(REPO, ps["ids_file"]))):
                sys.exit("pattern set: rows of family %s differ from %s" % (ps["family_prefix"], ps["ids_file"]))
        elif "perm_seed" in ps:
            idx = np.random.default_rng(ps["perm_seed"]).permutation(len(rows))[:ps["n"]].tolist()
        else:
            idx = list(range(min(ps["n"], len(rows))))
        pats = [rows[i]["smarts"] for i in idx]
    if len(pats) != ps["n"] and "list" not in ps: sys.exit("pattern set has %d patterns, expected %d" % (len(pats), ps["n"]))
    pats = pats[:ps["n"]]
    if ps.get("sha256") and lines_sha256(pats) != ps["sha256"]: sys.exit("pattern set checksum mismatch (%s)" % (ps.get("list") or ps.get("csv")))
    return pats


def jsonl_append(path, obj):
    with open(path, "a") as f:
        f.write(json.dumps(obj, sort_keys=True) + "\n"); f.flush(); os.fsync(f.fileno())


def jsonl_read(path):
    return [json.loads(l) for l in open(path)] if os.path.exists(path) else []


def bootstrap_ci(x, n=2000, seed=0, q=(2.5, 97.5)):
    """median and 95% bootstrap interval of the median"""
    x = np.asarray(x, float)
    if len(x) == 0:
        return None, None, None
    rng = np.random.default_rng(seed); m = np.median(rng.choice(x, (n, len(x))), axis=1)
    return float(np.median(x)), float(np.percentile(m, q[0])), float(np.percentile(m, q[1]))


def git_commit(retries=5):
    """the commit the run uses: $CS_COMMIT, else the file COMMIT in the repository root (a code bundle without .git), else `git rev-parse HEAD` (retried: git can fail for a moment while another process
    updates the repository). None only when all fail; a real run (not --dry-run) then stops instead of writing a manifest without a commit"""
    if os.environ.get("CS_COMMIT"): return os.environ["CS_COMMIT"].strip()
    f = os.path.join(REPO, "COMMIT")
    if os.path.exists(f):
        v = open(f).read().strip()
        if v: return v
    for k in range(retries):
        try:
            r = subprocess.run(["git", "-C", REPO, "rev-parse", "HEAD"], capture_output=True, text=True, timeout=10)
            if r.returncode == 0 and r.stdout.strip(): return r.stdout.strip()
        except Exception:
            pass
        time.sleep(0.2 * (k + 1))
    return None


def system_info():
    """CPU model, core quota, GPU and driver; no secrets"""
    info = dict(platform=platform.platform(), python=platform.python_version(), time=time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()))
    try:
        info["cpu_model"] = next(l.split(":", 1)[1].strip() for l in open("/proc/cpuinfo") if l.startswith("model name"))
        info["vcpus"] = os.cpu_count()
    except Exception:
        pass
    try:
        from cuda_smarts.fallback import core_budget
        info["core_budget"] = core_budget()
    except Exception:
        info["core_budget"] = len(os.sched_getaffinity(0))
    try:
        q = subprocess.run(["nvidia-smi", "--query-gpu=name,driver_version,memory.total,pci.bus_id", "--format=csv,noheader"], capture_output=True, text=True, timeout=20)
        info["gpu"] = q.stdout.strip().splitlines()
    except Exception:
        info["gpu"] = None
    return info


def cpu_stat(path=None):
    """container CPU throttling counters {nr_throttled, throttled_usec} from the cgroup file (v2 cpu.stat; v1 cpu/cpu.stat, throttled_time in ns), None when no file exists.
    CS_CPU_STAT overrides the path (tests)."""
    for p in ([path] if path else [os.environ.get("CS_CPU_STAT"), "/sys/fs/cgroup/cpu.stat", "/sys/fs/cgroup/cpu/cpu.stat"]):
        if not p or not os.path.exists(p): continue
        try:
            d = {}
            for line in open(p):
                k, _, v = line.partition(" ")
                if k in ("nr_throttled", "throttled_usec", "throttled_time"): d[k] = int(v)
            if "nr_throttled" in d: return dict(nr_throttled=d["nr_throttled"], throttled_usec=d.get("throttled_usec", d.get("throttled_time", 0) // 1000))
        except (OSError, ValueError):
            continue
    return None
