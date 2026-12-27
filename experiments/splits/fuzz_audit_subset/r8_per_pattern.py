"""R8 audit_fuzz after the timed cell, untimed: per-pattern answered / FP / FN of each nvMolKit version on edge_100k x the subset, and the cell's truth_info.json (review 2026-12-21, fixes 3 and 4).

For each version the suite's own NvMolKitArm is prepared and run once with the cell's context (same tuned entry, same answered and molecule caches, same arguments), so the answers are those of the timed run;
their fingerprint and the answered count are checked against the suite row (results.jsonl, cell audit_fuzz), the pairs are compared with the stored RDKit truth column by column, and the sums of FP/FN over
the answered columns are asserted equal to the row's disagreement totals.
usage: r8_per_pattern.py --nvmk-cache-dir CS_NVMK_CACHE_DIR --suite-dir BUNDLE/experiments/runpod_suite --overlay OUT --data-dir DATA --truth-dir TRUTH --tuned tuned.json --results R8/results.jsonl --out DIR [--versions 0.7.0,0.8.0]
writes in DIR: per_pattern.csv (row, exp004_id, in_uniform, in_targeted, version, api, timed, answered, fp, fn, fp_in_rejected, truth_hits), r8_truth_info.json, per_pattern_check.json. Exit 3 on a mismatch with the suite row."""
import argparse, csv, json, os, sys
import numpy as np


def per_pattern_counts(tr, tc, ar, ac, answered, n_cols):
    """per column: FP and FN pairs over the answered columns, and the library's pairs in REJECTED columns (counted as FP by the suite's checker.diff, here kept apart as fp_in_rejected).
    tr/tc: truth pairs, ar/ac: the library's pairs (any order); returns (answered bool[n_cols], fp, fn, fp_in_rejected), each int[n_cols]"""
    ans = np.zeros(n_cols, bool); ans[np.asarray(answered, np.int64)] = True
    tr, tc, ar, ac = (np.asarray(x, np.int64) for x in (tr, tc, ar, ac))
    keep = ans[tc]; tk = np.unique(tr[keep] * n_cols + tc[keep]); ak = np.unique(ar * n_cols + ac)
    fpk = ak[~np.isin(ak, tk, assume_unique=True)]; fnk = tk[~np.isin(tk, ak, assume_unique=True)]   # tk holds only answered columns, so every pair in a rejected column lands in fpk
    fp_all = np.bincount(fpk % n_cols, minlength=n_cols); fn = np.bincount(fnk % n_cols, minlength=n_cols)
    return ans, np.where(ans, fp_all, 0), fn, np.where(ans, 0, fp_all)


def plan_jobs(versions, tuned, timed_only=False):
    """(version, api, is_the_timed_configuration): per version the interface the cell timed first, then the other one (untimed)"""
    jobs = []
    for ver in versions:
        t_api = tuned["nvmolkit_" + ver]["api"]; jobs += [(ver, t_api, True)] + [(ver, x, False) for x in ("raw", "lib") if x != t_api and not timed_only]
    return jobs


def master_recount(folder, patterns):
    """pairs of the stored master truth whose column is one of the cell's patterns (by SMARTS text), recounted by a column mask"""
    pats = [r["smarts"] for r in csv.DictReader(open(os.path.join(folder, "patterns.csv")))]; col = {}
    for j, x in enumerate(pats): col.setdefault(x, j)
    mask = np.zeros(len(pats), bool); mask[[col[p] for p in patterns]] = True
    z = np.load(os.path.join(folder, "pairs.npz")); return int(mask[z["cols"]].sum()), int(mask.sum())


def main():
    ap = argparse.ArgumentParser()
    for k in ("suite-dir", "overlay", "data-dir", "truth-dir", "tuned", "results", "out"): ap.add_argument("--" + k, required=True)
    ap.add_argument("--nvmk-cache-dir", required=True, help="the run's CS_NVMK_CACHE_DIR (answered and molecule caches of the timed cell); the arm's arguments are the cell's only with it")
    ap.add_argument("--versions", default="0.7.0,0.8.0"); ap.add_argument("--timed-api-only", action="store_true", help="skip the untimed pass with the interface the cell did not use"); ap.add_argument("--cell", default="audit_fuzz"); a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    os.environ["CS_NVMK_CACHE_DIR"] = os.path.abspath(a.nvmk_cache_dir); sys.path.insert(0, a.suite_dir)
    import common as C, truth_store as T, arms as A
    from run_stage import load_inputs
    dcfg = json.load(open(os.path.join(a.overlay, "datasets.json"))); cell = dict(dataset="edge_100k", patterns="fuzz_audit_subset")
    smi, pats, csv_path, key = load_inputs(cell, dcfg, False, a.data_dir)
    flags = list(csv.DictReader(open(os.path.join(a.overlay, "row_flags.csv")))); assert len(flags) == len(pats)
    rows, cols, info = T.find_truth(a.truth_dir, smi, pats, lazy=False, cache=False); n_cols = len(pats)
    recount, n_sel_cols = master_recount(os.path.join(a.truth_dir, info["folder"]), pats)
    tinfo = dict(info=info, master_folder=info["folder"], master_sha256=info["master_sha256"], master_pairs=info["master_pairs"], n_pairs=int(len(rows)), sha256=C.pairs_sha256(rows, cols),
                 fingerprint=list(C.pairs_fingerprint(rows, cols)), n_columns=n_cols, columns_selected_in_master=n_sel_cols, n_rows=len(smi), pattern_list_sha256=C.lines_sha256(pats),
                 master_recount_by_column_mask=recount, recount_equals_n_pairs=(recount == len(rows)))
    json.dump(tinfo, open(os.path.join(a.out, "r8_truth_info.json"), "w"), indent=1)
    assert tinfo["recount_equals_n_pairs"], "truth pairs by column mask (%d) differ from the cell's n_pairs (%d)" % (recount, len(rows))
    try:
        from cuda_smarts.fallback import core_budget; threads = core_budget()
    except Exception:
        threads = len(os.sched_getaffinity(0))
    tuned = json.load(open(a.tuned)); tuned = tuned.get("tuned", tuned)
    suite_rows = [json.loads(l) for l in open(a.results)]; check = {}; out_rows = []; bad = False
    jobs = plan_jobs(a.versions.split(","), tuned, a.timed_api_only)
    for ver, api, timed in jobs:
        name = "nvmolkit_" + ver; rr = [r for r in suite_rows if r.get("kind") == "repeat" and r.get("cell") == a.cell and r.get("arm") == name] if timed else []
        tn = dict(tuned); tn[name] = dict(tuned[name], api=api)   # the cell's tuned entry with only the interface changed (untimed second pass of the other interface, review 2026-12-21)
        arm = A.make_arm(name, dict(smiles=smi, patterns=pats, threads=threads, tuned=tn)); arm.prepare()
        try:
            out = arm.run(); parts = out["finish"](); answered = np.asarray(out["answered"], np.int64)
        finally:
            arm.close()
        ar = np.concatenate([p[0] for p in parts]).astype(np.int64); ac = np.concatenate([p[1] for p in parts]).astype(np.int64)
        fp = list(C.combine_fingerprints([C.pairs_fingerprint(r, c) for r, c in parts])); fps = [r["fingerprint"] for r in rr if r.get("fingerprint")]; dis = [r["disagreement"] for r in rr if r.get("disagreement")]
        ans, fpc, fnc, fpr = per_pattern_counts(rows, cols, ar, ac, answered, n_cols); truth_hits = np.bincount(np.asarray(cols, np.int64), minlength=n_cols)
        c = dict(version=ver, api=api, timed_configuration=timed, fingerprint=fp, suite_fingerprints=fps[:1], fingerprint_equal=bool(fps) and all(list(f) == fp for f in fps), answered=int(len(answered)), suite_answered=[r.get("answered") for r in rr][:1],
                 answered_equal=all(r.get("answered") == int(len(answered)) for r in rr), fp_sum=int(fpc.sum() + fpr.sum()), fp_in_answered=int(fpc.sum()), fp_in_rejected=int(fpr.sum()), fn_sum=int(fnc.sum()),
                 probe_cached=out["info"].get("probe_cached"), mol_cache=out["info"].get("mol_cache"), cache_dir=os.environ["CS_NVMK_CACHE_DIR"],
                 suite_disagreement=[(d["false_positives"], d["false_negatives"]) for d in dis][:1])
        if not timed: c.update(fingerprint_equal=None, answered_equal=None, disagreement_equal=None, note="untimed pass of the interface that was not timed: no comparison with the suite row")
        else: c["disagreement_equal"] = all((d["false_positives"], d["false_negatives"]) == (c["fp_sum"], c["fn_sum"]) for d in dis) and (bool(dis) or (c["fp_sum"], c["fn_sum"]) == (0, 0))
        check[ver if timed else ver + "/" + api] = c; bad |= timed and not (c["fingerprint_equal"] and c["answered_equal"] and c["disagreement_equal"])
        for k, f in enumerate(flags): out_rows.append([k, f["exp004_id"], f["in_uniform"], f["in_targeted"], ver, api, int(timed), int(ans[k]), int(fpc[k]), int(fnc[k]), int(fpr[k]), int(truth_hits[k])])
    with open(os.path.join(a.out, "per_pattern.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["row", "exp004_id", "in_uniform", "in_targeted", "version", "api", "timed", "answered", "fp", "fn", "fp_in_rejected", "truth_hits"]); w.writerows(out_rows)
    json.dump(check, open(os.path.join(a.out, "per_pattern_check.json"), "w"), indent=1); print(json.dumps(check, indent=1))
    if bad: sys.exit(3)


if __name__ == "__main__":
    main()
