#!/usr/bin/env python
"""Run a stage R1-R8 by ID from the stage config (arms, datasets, budgets, repeats).
usage: run_stage.py --stage R1 --out DIR [--gpu A100] [--dry-run] [--tuned tuned.json] [--time-limit-s N] [--threads P] [--arms a,b] [--cells id,id] [--repeats N]
  --dry-run          every dataset is the 1,000-molecule sample, every pattern set a prefix of the 1,155-pattern catalog (runs R1-R8 end to end)
  --inject-fault A[:REP]   test hook: flip one hit of arm A in repetition REP (0 = warm-up): the stage must stop with exit code 3
Rules (design 6.2, 6.3): arms interleaved in rotated order, 1 warm-up + n repeats (cell "repeats"; slow baselines 1 + 2); the full hit matrix is compared with the
RDKit ground truth in the warm-up and its SHA-256 in every repeat; ANY difference stops the stage (exit 3, failure.json, nothing from that cell is valid);
a repeat with GPU throttling is kept, flagged and re-run once; manifest.json (commit, environment, CPU and GPU, quota); raw JSONL per repeat;
summary.json / summary.csv (median and 95% bootstrap interval) rebuilt from the JSONL; resumes without repeating finished cells and refuses to resume when code or
config changed (exit 5); stops at --time-limit-s (status 'timeout', exit 4). Exit codes: 0 done, 3 exactness failure, 4 time limit, 5 changed code/config, 6 no commit to record, 7 no ground truth, 8 an arm planned for the pod cannot run (--pod), 2 usage.
Checking (F2): the warm-up compares the full sorted SHA-256 with the ground truth; every timed repeat compares the number of pairs and two order-free 64-bit sums (common.pairs_fingerprint) with the
truth's; the time spent on checking is logged per record (check_s). Pairs are int32. Wall time: see arms.py (library wall_s; joining and sorting come after the clock)."""
import argparse, csv, hashlib, json, os, subprocess, sys, threading, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import arms as A  # noqa: E402
import common as C  # noqa: E402
import truth_store as T  # noqa: E402

THROTTLE_BITS = 0x4 | 0x8 | 0x20 | 0x40 | 0x80   # SW power cap, HW slowdown, SW/HW thermal, HW power brake
EXIT_FAIL, EXIT_TIMEOUT, EXIT_CHANGED, EXIT_NO_TRUTH, EXIT_ARM_MISSING = 3, 4, 5, 7, 8


def uses_gpu(arm):
    """arms that run on the GPU (and are judged by GPU throttling): gpu_*, nvmolkit_*, cold_gpu_*, harness G arms and the rounds"""
    return arm.startswith(("gpu_", "nvmolkit_", "cold_gpu", "h_G_", "rounds_"))


class Throttle:
    """polls nvidia-smi once per second while an arm runs; mask = union of the active throttle reasons"""
    def __init__(self, gpu=True): self.mask = 0; self.gpu = gpu; self._stop = threading.Event(); self._t = None   # gpu=False: a CPU-only arm is not judged by GPU throttling

    def _poll(self):
        while not self._stop.is_set():
            try:
                v = subprocess.run(["nvidia-smi", "--query-gpu=clocks_throttle_reasons.active", "--format=csv,noheader"], capture_output=True, text=True, timeout=10).stdout.split()[0]
                self.mask |= int(v, 16)
            except Exception:
                return
            self._stop.wait(1.0)

    def __enter__(self):
        self._c0 = C.cpu_stat(); self._c1 = None
        if self.gpu: self._t = threading.Thread(target=self._poll, daemon=True); self._t.start()
        return self

    def __exit__(self, *a):
        self._stop.set(); self._c1 = C.cpu_stat()
        if self._t: self._t.join(timeout=5)

    def cpu_fields(self):
        """CPU throttling of the container during the timed call (cpu.stat before and after): number of throttled periods and microseconds throttled; None if the file does not exist"""
        if not self._c0 or not self._c1: return dict(cpu_nr_throttled=None, cpu_throttled_usec=None)
        return dict(cpu_nr_throttled=self._c1["nr_throttled"] - self._c0["nr_throttled"], cpu_throttled_usec=self._c1["throttled_usec"] - self._c0["throttled_usec"])

    @property
    def flagged(self): return bool(self.mask & THROTTLE_BITS)


def load_inputs(cell, dcfg, dry, data_dir, limit_patterns=None):
    ds = dcfg["datasets"][cell["dataset"]]; ps = dcfg["pattern_sets"][cell["patterns"]]
    if dry and "json" in ds:   # the reproducers are tiny: run them as they are
        smi = [x[ds["field"]] for x in json.load(open(os.path.join(C.REPO, ds["json"])))["cases"]]; pats = C.resolve_patterns(ps)
        return smi, pats, os.path.join(C.OUT, "dry_repro.csv"), "dry/reproducers"
    if dry:
        smi = C.read_smiles(C.SAMPLE_SMI); pats = C.read_patterns(C.CATALOG_CSV)[:min(ps["n"], 1155)]; key = "dry_%d" % len(pats)
        csv_path = os.path.join(C.OUT, "dry_patterns_%d.csv" % len(pats))
        os.makedirs(os.path.dirname(csv_path), exist_ok=True)
        with open(csv_path, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([p]) for p in pats]
        return smi, pats, csv_path, os.path.join("dry", "sample1000_" + key)
    if "json" in ds:
        smi = [x[ds["field"]] for x in json.load(open(os.path.join(C.REPO, ds["json"])))["cases"]]; pats = C.resolve_patterns(ps, data_dir)
        return smi, pats, os.path.join(C.OUT, "repro_patterns.csv"), "%s__%s" % (cell["dataset"], cell["patterns"])
    smi_path = os.path.join(data_dir, ds["smi"]); csv_path = os.path.join(data_dir, ps.get("csv") or ps["list"]) if ps.get("data_relative") else os.path.join(C.REPO, ps.get("csv") or ps["list"])
    smi = C.read_smiles(smi_path)
    if not cell.get("n_mols") and not C.CAP_MOLS and len(smi) != ds["n"]: sys.exit("%s has %d molecules, datasets.json says %d" % (ds["smi"], len(smi), ds["n"]))
    smi = smi[:cell.get("n_mols") or None]; pats = C.resolve_patterns(ps, data_dir)
    if C.CAP_MOLS: smi = smi[:C.CAP_MOLS]       # rehearsal only (--max-mols / --max-patterns): the first rows of the real files
    if C.CAP_PATS: pats = pats[:C.CAP_PATS]
    return smi, pats, csv_path, "%s__%s" % (cell["dataset"], cell["patterns"])


def truth_for(smi_list, pats, csv_path, key, out, n_patterns, truth_dir=None, compute=False, lazy=False):
    """the cell's RDKit ground truth. A real run takes it from the stored truth of the CPU pod (--truth-dir, found by the text of molecules and patterns, see truth_store.py) and
    stops (exit 7) when it is missing: it is never computed on a GPU pod. lazy=True: a cell that is the stored truth (with a valid fingerprint.json) is not loaded; the result is (LazyTruth, None) (see truth_store.py). --compute-truth (dry runs, rehearsals, the CPU pod) computes it into the stage folder as before."""
    if truth_dir and not compute:
        import truth_store as T
        try: r, c, info = T.find_truth(truth_dir, smi_list, pats, lazy=lazy)
        except T.TruthMissing as e: print("NO GROUND TRUTH: %s" % e); raise SystemExit(EXIT_NO_TRUTH)
        C.jsonl_append(os.path.join(out, "results.jsonl"), dict(kind="truth", key=key, **info)); C.release_memory(); return r, c
    if not truth_dir and not compute:
        print("NO GROUND TRUTH: no --truth-dir (or CS_TRUTH_DIR); a real run never computes it (use --compute-truth only on the CPU pod or in a rehearsal)"); raise SystemExit(EXIT_NO_TRUTH)
    d = os.path.join(out, "truth", key); f = os.path.join(d, "pairs.npz")
    if not os.path.exists(f):
        os.makedirs(d, exist_ok=True); tmp = os.path.join(d, "mols.smi"); open(tmp, "w").write("\n".join(smi_list) + "\n")
        sub = os.path.join(d, "patterns.csv")
        with open(sub, "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["smarts"]); [w.writerow([p]) for p in pats]
        env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}   # imports nothing of this project
        r = subprocess.run([sys.executable, os.path.join(HERE, "ground_truth.py"), "--smiles", tmp, "--patterns", sub, "--out", d], env=env, capture_output=True, text=True)
        if r.returncode: sys.exit("ground truth failed: " + r.stderr[-800:])
    z = np.load(f); return C.narrow(z["rows"]), C.narrow(z["cols"])


def missing_is_fatal(a, arm):
    """with --pod an arm planned for the pod that cannot run stops the stage (exit 8), unless --allow-missing names it (a glob such as nvmolkit_*; rehearsals on a machine without that library)"""
    import fnmatch
    return bool(a.pod) and not any(fnmatch.fnmatch(arm, g) for g in a.allow_missing.split(",") if g)


def precheck_arms(a, cells, pod_arms, p, dcfg):
    """before any timing: every arm planned for the pod must be able to run here (Arm.check: environment, Python for nvMolKit, harness probe, API options); returns the missing ones"""
    bad = []
    for cell in cells:
        names = [x for x in cell["arms"] if (not a.arms or x in a.arms.split(",")) and (not pod_arms.get(cell["id"]) or x in pod_arms[cell["id"]])]
        ctx = dict(smiles=[], patterns=[], threads=p, tuned={}, smi_path=os.path.join(a.data_dir, dcfg["datasets"][cell["dataset"]].get("smi", "")), n_mols=20, rounds=({"ids": []} if cell.get("rounds") else None))
        for nm in names:
            try: A.make_arm(nm, ctx).check()
            except A.ArmUnavailable as e:
                if missing_is_fatal(a, nm): bad.append("%s %s: %s" % (cell["id"], nm, e))
    return bad


def _arm_letter(nm):
    import re
    m = re.match(r"^h_(L|P-ee|P|F|CE_d2|CE_c2|G)_", nm); return m.group(1) if m else ""


def harness_setup(cell, smi_path, n_mols, p, a, res_f):
    """builds the arms of an R4 cell; returns (state, exit code)"""
    ctx = dict(smi_path=smi_path, n_mols=n_mols, threads=cell.get("threads", p), tuned={})
    pa = getattr(a, "pod_arms", {}).get(cell["id"])
    names = [x for x in cell["arms"] if (not a.arms or x in a.arms.split(",")) and (not pa or x in pa)]; objs = {}
    for nm in names:
        try:
            o = A.make_arm(nm, ctx); o.prepare(); objs[nm] = o
        except A.ArmUnavailable as e:
            C.jsonl_append(res_f, dict(kind="unavailable", cell=cell["id"], arm=nm, reason=str(e)))
            if missing_is_fatal(a, nm): print("ARM MISSING on pod %s: %s %s: %s" % (a.pod, cell["id"], nm, e)); return None, EXIT_ARM_MISSING
    names = [x for x in names if x in objs]
    return dict(cell=cell, ctx=ctx, objs=objs, names=names, n_mols=n_mols, n_rep=a.repeats or cell.get("repeats", 3), rule=cell.get("library_rule"), a=a, res_f=res_f, keep=[], ours=[], probe_median={}, probe_n=n_mols), 0


def harness_phase(S, cell_id, arms, n, reps, ref, done):
    """warm-up (rep 0) when 0 in reps, then the repeats; digests of every arm must equal those of the first arm that ran in this phase"""
    a, res_f, ctx, objs = S["a"], S["res_f"], S["ctx"], S["objs"]; ctx["n_mols"] = n
    for rep in reps:
        for nm in arms:
            if (cell_id, nm, rep) in done: continue
            with Throttle(uses_gpu(nm)) as th: out = objs[nm].run()
            rows, cols = out["finish"]()[0]; sha = C.pairs_sha256(rows, cols)
            if ref.get("v") is None: ref["v"] = (nm, sha)
            if sha != ref["v"][1]:
                json.dump(dict(cell=cell_id, arm=nm, rep=rep, reference_arm=ref["v"][0], note="per-chunk digests differ from the reference arm"), open(os.path.join(a.out, "failure.json"), "w"), indent=1)
                C.jsonl_append(res_f, dict(kind="failure", cell=cell_id, arm=nm, rep=rep, sha256=sha, expected=ref["v"][1])); print("EXACTNESS FAILURE (digests): %s %s" % (cell_id, nm)); return EXIT_FAIL
            C.jsonl_append(res_f, dict(kind="repeat", cell=cell_id, arm=nm, rep=rep, n_mols=n, wall_s=out["wall_override"], n_pairs=int(len(rows)), sha256=sha, ok=True, flagged=th.flagged, throttle_mask=th.mask, **th.cpu_fields(),
                                       answered=None, info={k: v for k, v in out.get("info", {}).items() if isinstance(v, (int, float))}, try_=1))
    return 0


def harness_probe(S, done):
    """cells with a library rule: the library baselines L and P (and P-ee, probe only) on the first probe_mols molecules, warm-up + repeats; our arms (CE, G) on the same molecules, warm-up + 1 repeat, for the
    projection only; then the decision: only the faster library runs at full size when the slower takes more than `ratio` times as long, otherwise both; written to the results"""
    cell, rule, names, res_f = S["cell"], S["rule"], S["names"], S["res_f"]
    probe_n = min(rule["probe_mols"], S["n_mols"]); libs = [x for x in names if _arm_letter(x) in rule["libraries"]]; pee = [x for x in names if _arm_letter(x) in rule.get("probe_only", [])]
    ours = [x for x in names if x not in libs and x not in pee]; S.update(libs=libs, pee=pee, ours=ours, probe_n=probe_n)
    rc = harness_phase(S, cell["id"] + "_probe", libs + pee, probe_n, range(0, S["n_rep"] + 1), {}, done)
    if rc: return rc
    rc = harness_phase(S, cell["id"] + "_probe", ours, probe_n, range(0, 2), {}, done)   # one warm-up and one repeat: used only for the projection
    if rc: return rc
    recs = [r for r in C.jsonl_read(res_f) if r.get("kind") == "repeat" and r["cell"] == cell["id"] + "_probe" and r["rep"] >= 1]
    med = {nm: float(np.median([r["wall_s"] for r in recs if r["arm"] == nm])) for nm in libs + ours + pee if any(r["arm"] == nm for r in recs)}; S["probe_median"] = med
    lm = {nm: med[nm] for nm in libs if nm in med}; keep = list(libs); ratio = None
    if len(lm) == 2:
        slow, fast = sorted(lm, key=lm.get, reverse=True); ratio = lm[slow] / max(lm[fast], 1e-9); keep = [fast] if ratio > rule["ratio"] else list(libs)
    S["keep"] = keep
    if not any(r.get("kind") == "decision" and r["cell"] == cell["id"] for r in C.jsonl_read(res_f)):
        C.jsonl_append(res_f, dict(kind="decision", cell=cell["id"], rule="library baselines at probe size; only the faster at full size when the ratio exceeds %.2f" % rule["ratio"], probe_mols=probe_n, full_mols=S["n_mols"],
                                   median_s=lm, ratio_slower_over_faster=ratio, full_size_arms=keep, probe_only_arms=pee))
    return 0


def harness_full(S, done):
    cell, rule = S["cell"], S["rule"]
    if not rule: return harness_phase(S, cell["id"], S["names"], S["n_mols"], range(0, S["n_rep"] + 1), {}, done)
    fullref = {}   # all full-size runs of the cell (ours and the libraries kept) must give the digests of the first of them
    rc = harness_phase(S, cell["id"], S["ours"], S["n_mols"], range(0, S["n_rep"] + 1), fullref, done)     # our arms: warm-up and repeats at full size
    if rc: return rc
    return harness_phase(S, cell["id"], S["keep"], S["n_mols"], range(1, rule["full_repeats"] + 1), fullref, done)   # the libraries kept: their warm-up was the probe


def harness_projection(states, a, done, probe_scale=1.0):
    """hours of the whole R4 stage on this pod, from the probes (R4-5): hours used so far + sum over the cold cells of (full-size runs still to do) x (probe median of the arm) x (molecules / probe molecules)
    x 1.10 + the break-even cells (from the probe rate of the same arm kinds, else 0.6 h) + 0.5 h"""
    used = (time.time() - a.pod_start_ts) / 3600.0; cold, brk = [], []; rate = {}
    for S in states:
        if not S["rule"]: brk.append(S); continue
        cid = S["cell"]["id"]; row = dict(cell=cid, arms={}); h = 0.0
        for nm in S["ours"] + S["keep"]:
            m = S["probe_median"].get(nm)
            if m is None: continue
            m = m * probe_scale; runs = range(0, S["n_rep"] + 1) if nm in S["ours"] else range(1, S["rule"]["full_repeats"] + 1); todo = sum(1 for r in runs if (cid, nm, r) not in done)
            est = todo * m * (S["n_mols"] / S["probe_n"]) * 1.10 / 3600.0; h += est; row["arms"][nm] = dict(probe_median_s=m, runs_to_do=todo, hours=est)
            rate.setdefault(_arm_letter(nm), []).append(m / S["probe_n"])
        row["hours"] = h; cold.append(row)
    per_mol = {k: float(np.mean(v)) for k, v in rate.items()}; bh = 0.0; basis = "probe rate"
    for S in brk:
        for nm in S["names"]:
            L = _arm_letter(nm)
            if L not in per_mol: bh = None; break
            bh += per_mol[L] * S["n_mols"] * (S["n_rep"] + 1) * 1.10 / 3600.0
        if bh is None: break
    if bh is None: bh, basis = 0.6, "fallback 0.6 h (no probe rate for an arm kind)"
    base = used + sum(r["hours"] for r in cold) + 0.5
    return dict(hours_used=used, cold_cells=cold, breakeven_hours=bh, breakeven_basis=basis, breakeven_cells=[S["cell"]["id"] for S in brk], overhead_hours=0.5, with_breakeven=base + bh, without_breakeven=base, cap_hours=a.pod_cap_hours)


def run_harness_stage(hcells, dcfg, p, a, res_f, done):
    """all harness cells of the stage: set up, 100k probes of the cells with a library rule, the projection against the pod's cap (cut order: the break-even cells, then exit 4 before any full-size run), the full-size runs"""
    states = []
    for cell in hcells:
        ds = dcfg["datasets"][cell["dataset"]]; smi_path = os.path.join(a.data_dir, ds["smi"])
        if a.dry_run:   # the sample without its comment line: the harness reads strict SMILES files with a name column
            smi_path = os.path.join(a.out, "dry_sample.smi"); open(smi_path, "w").write("".join("%s\tmol%d\n" % (x, i) for i, x in enumerate(C.read_smiles(C.SAMPLE_SMI))))
        n = 1000 if a.dry_run else min(cell.get("n_mols", ds["n"]), C.CAP_MOLS or 10 ** 12)
        S, rc = harness_setup(cell, smi_path, n, p, a, res_f)
        if rc: return rc
        states.append(S)
    for S in states:
        if S["rule"]:
            rc = harness_probe(S, done)
            if rc: return rc
    if a.pod_cap_hours is not None:
        pr = harness_projection(states, a, done, a.inject_probe_scale); decision = "run all"
        if pr["with_breakeven"] > a.pod_cap_hours: decision = "cut the break-even cells" if pr["without_breakeven"] <= a.pod_cap_hours else "stop (exit 4)"
        pr["decision"] = decision; C.jsonl_append(res_f, dict(kind="projection", **pr)); json.dump(pr, open(os.path.join(a.out, "projection.json"), "w"), indent=1)
        print("R4 projection: %.2f h with the break-even cells, %.2f h without, cap %.2f h: %s" % (pr["with_breakeven"], pr["without_breakeven"], a.pod_cap_hours, decision))
        if decision == "stop (exit 4)": return EXIT_TIMEOUT
        if decision == "cut the break-even cells": states = [S for S in states if S["rule"]]
    for S in states:
        rc = harness_full(S, done)
        if rc: return rc
    return 0


def run_harness_cell(cell, smi_path, n_mols, p, a, res_f, done):
    """one cell on its own (probe, decision, full-size runs); the stage runs all cells together through run_harness_stage"""
    S, rc = harness_setup(cell, smi_path, n_mols, p, a, res_f)
    if rc: return rc
    if S["rule"]:
        rc = harness_probe(S, done)
        if rc: return rc
    return harness_full(S, done)


def rounds_spec(spec, n_pats, dry):
    """ids per round: from the committed manifest (seed 42, 1,155 of 7,605), or in a dry run drawn the same way from the available prefix with a smaller catalog"""
    if dry:
        rng = np.random.default_rng(42); size = min(200, n_pats // 2); ids = [np.sort(rng.choice(n_pats, size, replace=False)).tolist() for _ in range(spec.get("n", 10))]
    else:
        m = json.load(open(os.path.join(C.REPO, spec["manifest"]))); ids = [c["ids"] for c in m["catalogs"]][:spec.get("n", 10)]
        if m["n_source"] != n_pats: sys.exit("R6 manifest was made for %d patterns, the cell has %d" % (m["n_source"], n_pats))
    return dict(ids=ids, report_at=spec.get("report_at", [1, 2, 5, 10]))


def rounds_parts(trows, tcols, ids, n_pats):
    """the truth of R6 round by round: a lookup table master column -> column in the round's catalog (no Python loop); returns part(i) -> (rows, cols) int32 of round i"""
    def part(i):
        lut = np.full(n_pats, -1, np.int32); lut[np.asarray(ids[i], np.int64)] = np.arange(len(ids[i]), dtype=np.int32)
        m = lut[tcols]; k = m >= 0; return trows[k], m[k]
    return part


def restrict(rows, cols, answered):
    if answered is None: return rows, cols
    k = np.isin(cols, answered); return rows[k], cols[k]


def inject(rows, cols, n_pat):
    """flip one hit: drop the first pair, or add (0, 0) when there is none"""
    if len(rows): return rows[1:], cols[1:]
    return np.array([0], np.int32), np.array([0], np.int32)


class Checker:
    """compares an arm's result (a list of parts: one part, or one per R6 round) with the truth's. Warm-up: the full sorted SHA-256 (per part; several parts are combined by hashing their hex digests).
    Repeats: (pairs, two order-free sums). The truth's values are computed once per part and kept (the answered subset of an nvMolKit version is part of the key)."""
    def __init__(self, part_fn, n_parts, known=None):
        """known: dict(sha=, fp=) of the truth of part 0 when it is not held in memory (a LazyTruth): the checks use it and part_fn is called only for the differences of a failure"""
        self.part_fn, self.n_parts, self.cache, self.known = part_fn, n_parts, {}, known

    def want(self, i, answered, need_sha):
        if self.known is not None and i == 0 and answered is None: return self.known
        key = (i, None if answered is None else hashlib.md5(np.asarray(answered, np.int64).tobytes()).hexdigest()); e = self.cache.setdefault(key, {})
        if "fp" not in e or (need_sha and "sha" not in e):
            r, c = restrict(*self.part_fn(i), answered)
            if "fp" not in e: e["fp"] = C.pairs_fingerprint(r, c)
            if need_sha and "sha" not in e: e["sha"] = C.pairs_sha256(r, c)
        return e

    def check(self, parts, rep, answered):
        """returns (ok, sha or None, fingerprint)"""
        if len(parts) != self.n_parts: return False, None, None
        if rep == 0:
            got = [C.pairs_sha256(r, c) for r, c in parts]; want = [self.want(i, answered, True)["sha"] for i in range(self.n_parts)]
            join = lambda l: l[0] if len(l) == 1 else hashlib.sha256("".join(l).encode()).hexdigest()
            return join(got) == join(want), join(got), None
        fp = C.combine_fingerprints([C.pairs_fingerprint(r, c) for r, c in parts]); want = C.combine_fingerprints([self.want(i, answered, False)["fp"] for i in range(self.n_parts)])
        return fp == want, None, list(fp)

    def diff(self, parts, answered):
        out = dict(false_positives=0, false_negatives=0, example_fp=[], example_fn=[])
        for i, (r, c) in enumerate(parts):
            er, ec = restrict(*self.part_fn(i), answered)
            try: d = C.diff_pairs(r, c, er, ec)
            except Exception:   # 60-bit digests of R4: small lists, compare as sets
                a, b = set(zip(np.asarray(r).tolist(), np.asarray(c).tolist())), set(zip(np.asarray(er).tolist(), np.asarray(ec).tolist()))
                d = dict(false_positives=len(a - b), false_negatives=len(b - a), example_fp=sorted(a - b)[:5], example_fn=sorted(b - a)[:5])
            out["false_positives"] += d["false_positives"]; out["false_negatives"] += d["false_negatives"]
            out["example_fp"] += [[i] + list(x) for x in d["example_fp"]][:5]; out["example_fn"] += [[i] + list(x) for x in d["example_fn"]][:5]
        out["example_fp"], out["example_fn"] = out["example_fp"][:5], out["example_fn"][:5]; return out


CUMULATIVE_INFO = ("fallback_mols", "fallback_pairs", "fallback_cpu_s", "fallback_wall_s")   # running totals of the arm's Fallback object (fallback.py _note): one object per arm and cell


def per_run(records, fields=CUMULATIVE_INFO):
    """The records with the cumulative fallback counters replaced by the per-run difference. For each (cell, arm), in file order and over EVERY repeat record (warm-up and superseded re-runs
    included: they add to the totals too), the field is the difference to the previous record of that (cell, arm). A new total starts (the record keeps its value) at the first record, at
    rep 0 (the warm-up of a freshly prepared arm: a resume inside a cell prepares the arm again), when rep is neither the previous record's rep (a superseded re-run) nor that rep + 1
    (records are missing: the arm was prepared again), and when a total is smaller than the previous one. Rows with memory_mode "fresh" are not differenced (see below); "default", "trim", "alt_*" rows are one warm arm per cell and differenced as above. Other records and fields are untouched; the input is not modified."""
    last = {}; out = []
    for r in records:
        if r.get("kind") != "repeat" or not isinstance(r.get("info"), dict): out.append(r); continue
        if r.get("memory_mode") == "fresh":   # a fresh arm starts its counters at zero: nothing to difference; the untimed priming match is taken out of the molecule count (the other counters keep it: only prime_fallback is recorded)
            info = dict(r["info"])
            if isinstance(info.get("fallback_mols"), (int, float)) and isinstance(r.get("prime_fallback"), (int, float)): info["fallback_mols"] = max(0, info["fallback_mols"] - r["prime_fallback"])
            out.append(dict(r, info=info)); continue
        key = (r.get("cell"), r.get("arm")); info = dict(r["info"]); st = last.setdefault(key, {}); rep = r.get("rep")
        fresh = key not in last or "rep" not in st or rep == 0 or rep not in (st["rep"], st["rep"] + 1)
        for f in fields:
            if f in info and isinstance(info[f], (int, float)):
                v = info[f]; p = st.get(f); st[f] = v
                info[f] = v - p if (not fresh and p is not None and v >= p) else v
        st["rep"] = rep; out.append(dict(r, info=info))
    return out


def summarize(out):
    recs = [r for r in per_run(C.jsonl_read(os.path.join(out, "results.jsonl"))) if r.get("kind") == "repeat" and r["rep"] >= 1]
    keyed = {}
    for r in recs: keyed.setdefault((r["cell"], r["arm"]), []).append(r)
    rows = []; summ = {}
    for (cell, arm), rs in sorted(keyed.items()):
        good = [x for x in rs if not x.get("superseded")]; w = [x["wall_s"] for x in good]; med, lo, hi = C.bootstrap_ci(w)
        infokeys = sorted({k for x in good for k, v in x.get("info", {}).items() if isinstance(v, (int, float))})
        wb = [x["wall_s"] + float((x.get("info") or {}).get("build_s") or (x.get("info") or {}).get("pack_s") or 0) for x in good]   # wall time plus the library build (SubstructLibrary, nvMolKit library API) or our packing
        def _med(k):
            v = [x[k] for x in good if x.get(k) is not None]; return float(np.median(v)) if v else None
        sh = [x["anon_gib_after_run"] / x["mem_limit_gib"] for x in good if x.get("anon_gib_after_run") and x.get("mem_limit_gib")]; max_share = max(sh) if sh else None
        press = any((x.get("mem_max_events") or 0) > 0 and x.get("anon_gib_after_run") and x.get("mem_limit_gib") and x["anon_gib_after_run"] >= 0.9 * x["mem_limit_gib"] for x in good)
        nmax = sum(1 for x in good if (x.get("mem_max_events") or 0) > 0); wo = [x["wall_s"] for x in good if not (x.get("mem_max_events") or 0) > 0]
        cu, cs_ = _med("cg_user_s"), _med("cg_system_s"); csrc = _med("cg_cpu_s")
        row = dict(cell=cell, arm=arm, n=len(w), median_s=med, memory_mode=",".join(sorted({x.get("memory_mode") or "default" for x in good})), n_rep_limit_hits=nmax, max_anon_share=max_share, memory_pressure=press, median_without_max_events_s=(float(np.median(wo)) if wo else None), mem_pressure_rows=sum(1 for x in good if x.get("mem_pressure")), median_cg_user_s=cu, median_cg_system_s=cs_, cg_system_share=(cs_ / csrc if (cs_ is not None and csrc) else None), median_with_build_s=float(np.median(wb)), ci95_lo=lo, ci95_hi=hi, min_s=min(w), max_s=max(w), flagged=sum(1 for x in rs if x.get("flagged")), cpu_throttled_periods=sum(x.get("cpu_nr_throttled") or 0 for x in good), cpu_throttled_usec=sum(x.get("cpu_throttled_usec") or 0 for x in good), cpu_stat_available=all(x.get("cpu_nr_throttled") is not None for x in good),
                   sha256=good[0]["sha256"], exact=all(x["ok"] for x in good), disagreements=sum(1 for x in good if x.get("disagreement")), false_positives=(good[0].get("disagreement") or {}).get("false_positives", 0), false_negatives=(good[0].get("disagreement") or {}).get("false_negatives", 0), **{"info_" + k: float(np.median([x["info"].get(k, np.nan) for x in good])) for k in infokeys})
        rows.append(row); summ["%s/%s" % (cell, arm)] = row
    unavailable = [r for r in C.jsonl_read(os.path.join(out, "results.jsonl")) if r.get("kind") == "unavailable"]
    json.dump(dict(cells=summ, unavailable=unavailable), open(os.path.join(out, "summary.json"), "w"), indent=1)
    keys = sorted({k for r in rows for k in r})
    with open(os.path.join(out, "summary.csv"), "w", newline="") as f:
        w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow(r) for r in rows]
    return rows


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--stage", required=True); ap.add_argument("--out", required=True); ap.add_argument("--gpu", default=None)
    ap.add_argument("--stages-config", default=os.path.join(HERE, "configs", "stages.json")); ap.add_argument("--datasets-config", default=os.path.join(HERE, "configs", "datasets.json"))
    ap.add_argument("--data-dir", default=C.DATA); ap.add_argument("--tuned", default=None); ap.add_argument("--dry-run", action="store_true"); ap.add_argument("--time-limit-s", type=float, default=0)
    ap.add_argument("--threads", type=int, default=0); ap.add_argument("--arms", default=""); ap.add_argument("--cells", default=""); ap.add_argument("--repeats", type=int, default=0)
    ap.add_argument("--inject-fault", default=""); ap.add_argument("--fresh-arm", action="store_true", help="every run builds, primes (untimed), runs and closes its own arm"); ap.add_argument("--trim-alternate", action="store_true", help="diagnostic: gc and malloc_trim after odd repeats only (untrimmed/trimmed pairs in one process); rows say whether the run started trimmed"); ap.add_argument("--trim-after-run", action="store_true", help="warm arms; gc and malloc_trim after every run (outside the clock)"); ap.add_argument("--truth-dir", default=os.environ.get("CS_TRUTH_DIR")); ap.add_argument("--compute-truth", action="store_true")
    ap.add_argument("--pod", default=None, help="a pod of configs/pods.json: its GPU, and only its cells and arms of the stage"); ap.add_argument("--pod-cap-hours", type=float, default=None, help="R4: the hours the pod may run; the projection after the 100k probes is checked against it (exit 4 above it)"); ap.add_argument("--pod-start-utc", default=None, help="R4: when the pod started (ISO time, UTC)"); ap.add_argument("--inject-probe-scale", type=float, default=1.0, help="test hook: scales the probe medians used in the projection"); ap.add_argument("--allow-missing", default="", help="with --pod: arms (globs, comma separated) that may be missing; every other missing arm stops the stage before timing (exit 8)"); ap.add_argument("--max-mols", type=int, default=0); ap.add_argument("--max-patterns", type=int, default=0); ap.add_argument("--summary-only", action="store_true"); a = ap.parse_args(); C.CAP_MOLS, C.CAP_PATS = a.max_mols, a.max_patterns
    a = ap.parse_args(); C.CAP_MOLS, C.CAP_PATS = a.max_mols, a.max_patterns
    os.makedirs(a.out, exist_ok=True); C.OUT = a.out
    if a.summary_only:
        summarize(a.out); return 0
    if a.stage == "R4" and (a.pod or a.pod_cap_hours is not None or a.pod_start_utc) and (a.pod_cap_hours is None or not a.pod_start_utc):
        print("R4 on a pod needs --pod-cap-hours and --pod-start-utc (the projection after the 100k probes is checked against the cap)"); return 2
    if a.pod_start_utc:
        import datetime
        t = datetime.datetime.fromisoformat(a.pod_start_utc.replace("Z", "+00:00")); a.pod_start_ts = (t if t.tzinfo else t.replace(tzinfo=datetime.timezone.utc)).timestamp()
    stages = json.load(open(a.stages_config)); dcfg = json.load(open(a.datasets_config))
    if a.stage not in stages: sys.exit("unknown stage %s" % a.stage)
    st = stages[a.stage]
    pod_arms = {}
    if a.pod:
        pods = json.load(open(os.path.join(HERE, "configs", "pods.json")))["pods"]
        if a.pod not in pods: sys.exit("unknown pod %r (configs/pods.json: %s)" % (a.pod, ", ".join(pods)))
        a.gpu = a.gpu or pods[a.pod]["gpu"]; listed = pods[a.pod]["stages"].get(a.stage)
        if listed is None: print("stage %s is not run on pod %s" % (a.stage, a.pod)); return 0
        pod_arms = a.pod_arms = listed; a.cells = ",".join(c for c in (a.cells.split(",") if a.cells else listed) if c in listed)
    if a.gpu and a.gpu not in st["gpus"] and not a.dry_run:
        print("stage %s is not run on %s (design table: %s)" % (a.stage, a.gpu, st["gpus"])); return 0
    cells = [c for c in st["cells"] if (not a.cells or c["id"] in a.cells.split(",")) and (not a.gpu or "gpus_only" not in c or a.gpu in c["gpus_only"] or a.dry_run)]
    try:
        from cuda_smarts.fallback import core_budget; p = a.threads or core_budget()
    except Exception:
        p = a.threads or len(os.sched_getaffinity(0))
    if a.pod and not a.dry_run:
        bad = precheck_arms(a, cells, pod_arms, p, dcfg)
        if bad: print("ARMS MISSING on pod %s, stopped before timing:\n  %s" % (a.pod, "\n  ".join(bad))); return EXIT_ARM_MISSING
    tuned = json.load(open(a.tuned)) if a.tuned else {}
    tuned = tuned.get("tuned", tuned)
    cfg = dict(stage=a.stage, cells=cells, dry_run=a.dry_run, threads=p, arms=a.arms, repeats=a.repeats, tuned=tuned, gpu=a.gpu)
    cfg_sha = hashlib.sha256(json.dumps(cfg, sort_keys=True).encode()).hexdigest(); commit = C.git_commit()
    if commit is None and not a.dry_run:
        print("no commit recorded: set CS_COMMIT or put the commit id in the file COMMIT of the code bundle (every pod run must record its commit)"); return 6
    mf = os.path.join(a.out, "manifest.json")
    if os.path.exists(mf):
        old = json.load(open(mf))
        if old.get("config_sha256") != cfg_sha or old.get("commit") != commit:
            print("refusing to resume: code or config changed (commit %s -> %s, config %s -> %s)" % (old.get("commit"), commit, old.get("config_sha256", "")[:8], cfg_sha[:8])); return EXIT_CHANGED
    else:
        json.dump(dict(stage=a.stage, commit=commit, config_sha256=cfg_sha, config=cfg, system=C.system_info(), argv=sys.argv[1:], inject_fault=a.inject_fault or None), open(mf, "w"), indent=1)
    res_f = os.path.join(a.out, "results.jsonl"); done = {(r["cell"], r["arm"], r["rep"]) for r in C.jsonl_read(res_f) if r.get("kind") == "repeat" and not r.get("superseded")}
    t_start = time.time()
    inj_arm, _, inj_rep = (a.inject_fault.partition(":") if a.inject_fault else ("", "", ""))
    inj_rep = int(inj_rep) if inj_rep else 0

    def timeout():
        return a.time_limit_s and time.time() - t_start > a.time_limit_s

    def status(state, **kw): json.dump(dict(state=state, time=time.time(), **kw), open(os.path.join(a.out, "status.json"), "w"))
    status("running")
    hcells = [c for c in cells if c.get("harness")]
    if hcells:
        rc = run_harness_stage(hcells, dcfg, p, a, res_f, done)
        if rc:
            status("projection_over_cap" if rc == EXIT_TIMEOUT else "failed"); return rc
    for cell in cells:
        if cell.get("harness"): continue   # R4 cells run together before the other cells (run_harness_stage)
        smi, pats, csv_path, key = load_inputs(cell, dcfg, a.dry_run, a.data_dir)
        common = None
        if cell.get("common_set") == "nvmolkit":   # every arm on the patterns that both nvMolKit versions accept
            try:
                common = A.common_nvmolkit_set(smi, pats); pats = [pats[i] for i in common]; key += "__common"; C.jsonl_append(res_f, dict(kind="common_set", cell=cell["id"], n=len(common), ids_sha256=C.pairs_sha256(np.asarray(common, np.int64), np.asarray(common, np.int64))))
            except A.ArmUnavailable as e:
                C.jsonl_append(res_f, dict(kind="unavailable", cell=cell["id"], arm="common_set", reason=str(e))); continue
        memf = os.path.join(a.out, "memory.jsonl"); C.mem_log(memf, "cell start", cell=cell["id"])
        trows, tcols = truth_for(smi, pats, csv_path, key, a.out, len(pats), a.truth_dir, a.compute_truth or a.dry_run, lazy=not cell.get("rounds"))
        lazy_truth = trows if isinstance(trows, T.LazyTruth) else None   # the truth of an identity cell stays on disk (R6 needs the master columns in memory, so it is loaded)
        C.mem_log(memf, "truth", cell=cell["id"], lazy=lazy_truth is not None)
        ctx = dict(smiles=smi, patterns=pats, threads=(p if cell.get("threads") == "all" else cell.get("threads", p)), tuned=tuned, corpus_cache={})
        part_fn, n_parts = ((lambda i: lazy_truth.load()) if lazy_truth else (lambda i: (trows, tcols))), 1
        if cell.get("rounds"):   # R6: ground truth of the full list; each round is a column selection of it, checked round by round
            ctx["rounds"] = rounds_spec(cell["rounds"], len(pats), a.dry_run or bool(C.CAP_PATS)); part_fn, n_parts = rounds_parts(trows, tcols, ctx["rounds"]["ids"], len(pats)), len(ctx["rounds"]["ids"])
        checker = Checker(part_fn, n_parts, known=lazy_truth.known() if lazy_truth else None)
        fresh = bool(a.fresh_arm)   # --fresh-arm: every run gets a new arm (prepare -> prime -> run -> check -> close -> release) because a run leaves ~50 GiB in the process at 7,605 patterns; only run() is timed. --trim-after-run keeps warm arms and returns freed memory after each run
        names = [x for x in cell["arms"] if (not a.arms or x in a.arms.split(",")) and (not pod_arms.get(cell["id"]) or x in pod_arms[cell["id"]])]; objs = {}
        for nm in names:
            try:
                o = A.make_arm(nm, ctx)
                if fresh: o.check(); objs[nm] = None   # fresh arm per run: availability is checked here; each run builds, runs and closes its own arm
                else: o.prepare(); objs[nm] = o; C.mem_log(memf, "prepared", cell=cell["id"], arm=nm)
            except A.ArmUnavailable as e:
                if not any(r.get("kind") == "unavailable" and r["cell"] == cell["id"] and r["arm"] == nm for r in C.jsonl_read(res_f)):
                        C.jsonl_append(res_f, dict(kind="unavailable", cell=cell["id"], arm=nm, reason=str(e)))
                if missing_is_fatal(a, nm): print("ARM MISSING on pod %s: %s %s: %s" % (a.pod, cell["id"], nm, e)); return EXIT_ARM_MISSING
        names = [x for x in names if x in objs]; n_rep = a.repeats or cell.get("repeats", 5); want_cache = {}
        slow = set(cell.get("slow", [])); trimmed_last = False
        # nvMolKit versions are compared on the patterns BOTH answer: rerun is not needed for the dry run; answered sets are recorded per arm
        for rep in range(0, n_rep + 1):
            order = names[rep % len(names):] + names[:rep % len(names)] if names else []   # rotated order
            for nm in order:
                if (cell["id"], nm, rep) in done: continue
                if nm in slow and rep > 2: continue   # slow baselines: warm-up + 2 repeats
                if timeout():
                    status("timeout", cell=cell["id"]); print("time limit reached"); return EXIT_TIMEOUT
                tries = 0
                while True:
                    tries += 1
                    started_trimmed = trimmed_last; trimmed_last = False   # --trim-alternate: did the process start this run from a trimmed state
                    if fresh:   # outside the timed interval
                        obj = A.make_arm(nm, ctx); obj.prepare(); C.mem_log(memf, "prepared", cell=cell["id"], arm=nm, rep=rep); prime_s = prime_fb = None
                        if hasattr(obj, "prime"): prime_s, prime_fb = obj.prime(); C.mem_log(memf, "primed", cell=cell["id"], arm=nm, rep=rep, prime_s=round(prime_s, 3), prime_fallback=prime_fb)   # a fresh Matcher uploads its catalog and starts its pool in its first match(): not inside a timed run
                    else: obj = objs[nm]
                    ev0, cpu0 = C.mem_events(), C.cg_cpu()   # readings outside the timed interval
                    with Throttle(uses_gpu(nm)) as th:
                        t0 = time.perf_counter(); out = obj.run(); wall = out.get("wall_override", time.perf_counter() - t0)
                    C.mem_log(memf, "run", cell=cell["id"], arm=nm, rep=rep)
                    ev1, cpu1 = C.mem_events(), C.cg_cpu(); memp = C.mem_pressure(ev0, ev1); mx, oo = C.mem_event_rises(ev0, ev1); snap = C.mem_snapshot(); cgf = dict(C.cg_cpu_fields(cpu0, cpu1), mem_max_events=mx, mem_oom_events=oo, anon_gib_after_run=snap["cg_anon_gib"], mem_limit_gib=snap["cg_max_gib"])   # right after run() returns: pressure in the check (outside the clock) must not re-run a repeat
                    fin = out.pop("finish", None); parts = [(C.narrow(r), C.narrow(c)) for r, c in (fin() if fin else [(out["rows"], out["cols"])])]; del fin; out.pop("rows", None); out.pop("cols", None)
                    C.mem_log(memf, "narrowed", cell=cell["id"], arm=nm, rep=rep)
                    if nm == inj_arm and rep == inj_rep: parts[0] = inject(parts[0][0], parts[0][1], len(pats))
                    answered = out.get("answered"); tc = time.perf_counter()
                    ok, sha, fp = checker.check(parts, rep, answered)
                    dis = None
                    if not ok and cell.get("audit") and nm.startswith("nvmolkit_"):   # audit cells: a library's disagreements with RDKit are the result, not a failure (our own arms and RDKit still stop the stage)
                        dis = checker.diff(parts, answered); ok = True
                    check_s = time.perf_counter() - tc; C.mem_log(memf, "checked", cell=cell["id"], arm=nm, rep=rep, events=C.mem_events()); n_pairs = int(sum(len(r) for r, _ in parts))
                    if not ok:   # any difference stops the stage; the details come from sorted keys, not Python sets
                        d = checker.diff(parts, answered)
                        json.dump(dict(cell=cell["id"], arm=nm, rep=rep, **d), open(os.path.join(a.out, "failure.json"), "w"), indent=1)
                        C.jsonl_append(res_f, dict(kind="failure", cell=cell["id"], arm=nm, rep=rep, sha256=sha, fingerprint=fp)); status("failed", cell=cell["id"], arm=nm, rep=rep)
                        print("EXACTNESS FAILURE: %s %s rep %d (see failure.json); nothing of this cell is valid" % (cell["id"], nm, rep)); return EXIT_FAIL
                    rec = dict(kind="repeat", cell=cell["id"], arm=nm, rep=rep, wall_s=wall, n_pairs=n_pairs, sha256=sha, fingerprint=fp, check_s=check_s, ok=True, flagged=th.flagged, throttle_mask=th.mask, **th.cpu_fields(),
                               answered=None if answered is None else int(len(answered)), disagreement=dis, mem_pressure=memp, memory_mode=("fresh" if fresh else "trim" if a.trim_after_run else ("alt_trimmed_start" if started_trimmed else "alt_untrimmed_start") if a.trim_alternate else "default"), prime_s=(prime_s if fresh else None), prime_fallback=(prime_fb if fresh else None), **cgf, info={k: v for k, v in out.get("info", {}).items() if isinstance(v, (int, float, str))}, try_=tries)
                    del parts
                    if fresh: obj.close(); del obj, out; C.release_memory(); C.mem_log(memf, "closed", cell=cell["id"], arm=nm, rep=rep)
                    elif a.trim_alternate and rep % 2 == 1: C.release_memory(); C.mem_log(memf, "trimmed", cell=cell["id"], arm=nm, rep=rep); trimmed_last = True   # diagnostic: untrimmed/trimmed pairs back to back in one process
                    elif a.trim_after_run: C.release_memory(); C.mem_log(memf, "trimmed", cell=cell["id"], arm=nm, rep=rep)   # warm arms; freed memory returned to the system after the run (outside the clock)
                    if th.flagged and tries == 1:   # kept, flagged (throttled), re-run once; a rise of memory.events max/high is only recorded (routine page-cache reclaim), an oom is recorded as mem_pressure
                        rec["superseded"] = True; C.jsonl_append(res_f, rec); continue
                    C.jsonl_append(res_f, rec); break
        for o in objs.values():
            if o is not None: o.close()
    summarize(a.out); status("done"); print("stage %s complete: %s" % (a.stage, os.path.join(a.out, "summary.json"))); return 0


if __name__ == "__main__":
    sys.exit(main())
