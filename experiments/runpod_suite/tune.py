#!/usr/bin/env python
"""One shared budget-and-warps rule per arm and GPU, on the disjoint seed-1 100k sample (never on the evaluation sample); a separate sweep for each nvMolKit version.
Rule (same for every arm): among the configurations that reproduce the RDKit ground truth exactly, take the one with the lowest median wall time of
`--repeats` runs; a configuration within 2% of the best is preferred if it has the smaller budget (less escape traffic), then fewer warps.
An arm name with the suffix _pyfb tunes that arm with the Python fallback (the result is stored under the full name, e.g. gpu_perpair_pyfb; the suite reads it from there).
usage: tune.py --out tuned.json --gpu NAME [--dry-run] [--arms gpu_trie,gpu_countfilter,nvmolkit_0.8.0] [--repeats 3] [--dataset chembl_100k_seed1]
Writes tuned.json {arm: {budget, warps} | {algorithm, batch}} and tuning_table.csv (every configuration with its median and exactness)."""
import argparse, csv, json, os, sys, time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import arms as A, common as C, truth_store as T  # noqa: E402
from cuda_smarts import gpu as _gpu  # noqa: E402
from run_stage import load_inputs, truth_for, restrict, Checker  # noqa: E402

GRID = dict(budget=(100, 300, 1000, 3000), warps=(4, 8, 16))
NV_GRID = dict(algorithm=("dfs", "gsi"), batch=(1024, 4096, 16384), api=("raw", "lib"))   # api: the raw hasSubstructMatch call or the library API (build_s apart); exp-014 found lib/DFS/4,096 fastest


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--gpu", default="gpu"); ap.add_argument("--dry-run", action="store_true")
    ap.add_argument("--arms", default="gpu_perpair,gpu_perpair_base,gpu_perpair0,gpu_perpair0_base,gpu_sharedpred,gpu_countfilter,gpu_trie,gpu_trieonly"); ap.add_argument("--repeats", type=int, default=3)
    ap.add_argument("--dataset", default="chembl_100k_seed1"); ap.add_argument("--patterns", default="union1155"); ap.add_argument("--threads", type=int, default=0)
    ap.add_argument("--datasets-config", default=os.path.join(HERE, "configs", "datasets.json")); ap.add_argument("--data-dir", default=C.DATA)
    ap.add_argument("--truth-dir", default=os.environ.get("CS_TRUTH_DIR")); ap.add_argument("--compute-truth", action="store_true"); ap.add_argument("--max-mols", type=int, default=0); ap.add_argument("--max-patterns", type=int, default=0); a = ap.parse_args(); C.CAP_MOLS, C.CAP_PATS = a.max_mols, a.max_patterns
    outdir = os.path.dirname(os.path.abspath(a.out)); os.makedirs(outdir, exist_ok=True); C.OUT = outdir
    dcfg = json.load(open(a.datasets_config)); cell = dict(dataset=a.dataset, patterns=a.patterns)
    if a.dataset == "chembl_100k_seed0": sys.exit("tuning on the evaluation sample (seed 0) is not allowed; use the disjoint seed-1 sample")
    table = []
    smi, pats, csv_path, key = load_inputs(cell, dcfg, a.dry_run, a.data_dir); trows, tcols = truth_for(smi, pats, csv_path, key, outdir, len(pats), a.truth_dir, a.compute_truth or a.dry_run, lazy=True)
    lt = trows if isinstance(trows, T.LazyTruth) else None   # a cached or stored truth stays on disk; its SHA-256 and fingerprint are known
    checker = Checker((lambda i: lt.load()) if lt else (lambda i: (trows, tcols)), 1, known=lt.known() if lt else None)   # one checker for the whole tuning: the truth's values are computed once
    results_f = os.path.join(outdir, "results.jsonl")

    def flush(row):   # after every configuration: the table and one results.jsonl line, so a stopped call keeps what was measured
        table.append(row); C.jsonl_append(results_f, dict(kind="tune_config", **row)); keys = sorted({k for r in table for k in r})
        with open(os.path.join(outdir, "tuning_table.csv"), "w", newline="") as f:
            w = csv.DictWriter(f, keys); w.writeheader(); [w.writerow(r) for r in table]
    try:
        from cuda_smarts.fallback import core_budget; p = a.threads or core_budget()
    except Exception:
        p = a.threads or len(os.sched_getaffinity(0))
    tuned = {}; corpus_cache = {}   # the corpus is packed once and shared by every configuration of every arm
    for arm in a.arms.split(","):
        is_nv = arm.startswith("nvmolkit_"); grid = [dict(algorithm=al, batch=b, api=ap_) for al in NV_GRID["algorithm"] for b in NV_GRID["batch"] for ap_ in NV_GRID["api"]] if is_nv else [dict(budget=b, warps=w) for b in GRID["budget"] for w in GRID["warps"]]
        cands = []
        for cfg in grid:
            ctx = dict(smiles=smi, patterns=pats, threads=p, tuned={arm: cfg}, corpus_cache=corpus_cache)
            try:
                o = A.make_arm(arm, ctx); o.prepare()
            except A.ArmUnavailable as e:
                flush(dict(arm=arm, **cfg, median_s="", exact="", note="unavailable: %s" % e)); break
            walls, exact = [], True
            try:
                for r in range(a.repeats + 1):
                    if os.environ.get("CS_TUNE_INJECT") == "fault_after_2" and len(table) >= 2: raise RuntimeError("test hook: stopped after two configurations")   # tests/gpu/test_tune_gate.py
                    if os.environ.get("CS_TUNE_INJECT") == "fault": raise RuntimeError("test hook: an illegal memory access was encountered")   # tests/cpu/test_tune_gate.py
                    t = time.perf_counter(); out = o.run(); w = out.get("wall_override", time.perf_counter() - t)
                    fin = out.pop("finish", None); parts = [(C.narrow(x), C.narrow(y)) for x, y in (fin() if fin else [(out["rows"], out["cols"])])]; exact &= checker.check(parts, 0, out.get("answered"))[0]; del parts
                    if r: walls.append(w)
            except _gpu.LaunchTooLarge as e:   # the library's own refusal: the launch needs more dynamic shared memory than the device offers: recorded, not a crash; every other error (an illegal memory access too) stops the tuning
                o.close(); flush(dict(arm=arm, **cfg, median_s="", exact="", note="refused: %s" % str(e)[:160])); continue
            o.close(); med = float(np.median(walls)); flush(dict(arm=arm, **cfg, median_s=med, exact=exact, note="", wall_all_s=[round(x, 4) for x in walls], at=time.strftime("%H:%M:%S", time.gmtime())))
            if exact: cands.append((med, cfg))
        if cands:   # the shared rule: exact, within 2% of the fastest, then the smallest budget, then fewer warps
            fastest = min(m for m, _ in cands); tuned[arm] = min((c for m, c in cands if m <= fastest * 1.02), key=lambda c: (c.get("budget", 0), c.get("warps", 0), c.get("batch", 0), c.get("api", "")))
    json.dump(dict(gpu=a.gpu, dataset=a.dataset, patterns=a.patterns, dry_run=a.dry_run, tuned=tuned), open(a.out, "w"), indent=1)
    print("tuned:", json.dumps(tuned))
    missing = [x for x in a.arms.split(",") if x not in tuned and not any(r["arm"] == x and str(r["note"]).startswith("unavailable") for r in table)]
    if missing:   # an arm without a single exact, accepted configuration must not pass silently (the suite would run it with defaults)
        print("NO EXACT CONFIGURATION for: %s" % ", ".join(missing)); sys.exit(3)


def _smaller(cfg, other):
    return (cfg.get("budget", 0), cfg.get("warps", 0)) < (other.get("budget", 0), other.get("warps", 0))


if __name__ == "__main__":
    main()
