"""CPU tests of the R8 tools (experiments/splits/fuzz_audit_subset): the per-pattern counts on a tiny pair set and the overlay's relative list path."""
import importlib.util, json, os, shutil, subprocess, sys
import numpy as np

D = os.path.join(os.path.dirname(__file__), "..", "..", "experiments", "splits", "fuzz_audit_subset")


def load(name):
    spec = importlib.util.spec_from_file_location(name, os.path.join(D, name + ".py")); m = importlib.util.module_from_spec(spec); spec.loader.exec_module(m); return m


def test_per_pattern_counts_fp_fn_only_over_answered_columns():
    R = load("r8_per_pattern")
    tr, tc = [0, 1, 2, 3, 0], [0, 0, 1, 2, 2]            # truth: (0,0) (1,0) (2,1) (3,2) (0,2); column 3 has no truth, column 2 is not answered
    ar, ac = [0, 1, 5, 2], [0, 0, 0, 1]                    # library: (0,0) (1,0) (5,0) (2,1): one FP in column 0; column 1 exact
    ans, fp, fn, fr = R.per_pattern_counts(tr, tc, ar, ac, [0, 1, 3], 4)
    assert ans.tolist() == [True, True, False, True] and fp.tolist() == [1, 0, 0, 0] and fn.tolist() == [0, 0, 0, 0]
    ans, fp, fn, fr = R.per_pattern_counts(tr, tc, [0, 5], [0, 0], [0, 1], 4)   # misses (1,0) and (2,1), adds (5,0)
    assert fp.tolist() == [1, 0, 0, 0] and fn.tolist() == [1, 1, 0, 0]


def test_pair_in_a_rejected_column_is_fp_in_rejected():
    R = load("r8_per_pattern")
    tr, tc = [0, 1], [0, 0]; ar, ac = [0, 1, 7], [0, 0, 2]   # column 2 is rejected (not answered) yet the library returned (7, 2)
    ans, fp, fn, fr = R.per_pattern_counts(tr, tc, ar, ac, [0, 1], 4)
    assert fp.tolist() == [0, 0, 0, 0] and fn.tolist() == [0, 0, 0, 0] and fr.tolist() == [0, 0, 1, 0]


def test_plan_jobs_runs_both_interfaces_timed_one_first():
    R = load("r8_per_pattern"); tuned = {"nvmolkit_0.7.0": {"api": "lib"}, "nvmolkit_0.8.0": {"api": "raw"}}
    assert R.plan_jobs(["0.7.0", "0.8.0"], tuned) == [("0.7.0", "lib", True), ("0.7.0", "raw", False), ("0.8.0", "raw", True), ("0.8.0", "lib", False)]
    assert R.plan_jobs(["0.7.0"], tuned, True) == [("0.7.0", "lib", True)]


def _rows(spec, raw=True):
    cols = "row,exp004_id,in_uniform,in_targeted,version,api,timed,answered,fp,fn,fp_in_rejected,truth_hits".split(",")
    def row(k, api, fn, fp, truth, u=1, t=0): return dict(zip(cols, [k, k, u, t, "0.8.0", api, 1 if api == "lib" else 0, 1, fp, fn, 0, truth]))
    rows = []
    for k, (lib_fn, raw_fn, truth, lib_fp) in enumerate(spec):
        rows.append(row(k, "lib", lib_fn, lib_fp, truth))
        if raw: rows.append(row(k, "raw", raw_fn, lib_fp, truth))
    return rows


def test_classify_partitions_the_fn_patterns_with_wilson_intervals():
    C = load("r8_classify")
    # total loss, partial, matcher fn (lib = raw), exact, matcher fn whose FN is offset by FP (net hits above truth), FP only
    rows = _rows([(10, 0, 10, 0), (3, 0, 10, 0), (4, 4, 10, 0), (0, 0, 10, 0), (2, 2, 10, 5), (0, 0, 10, 3)])
    r = C.classify(rows)["0.8.0"]["uniform"]
    assert r["n_answered_patterns"] == 6 and r["fn_any"]["count"] == 4
    assert (r["prescreen_total_loss"]["count"], r["prescreen_partial"]["count"], r["matcher_fn"]["count"]) == (1, 1, 2)
    assert r["prescreen_total_loss"]["count"] + r["prescreen_partial"]["count"] + r["matcher_fn"]["count"] == r["fn_any"]["count"]
    assert r["fp_any"]["count"] == 2 and r["fn_pairs"] == 19 and r["fp_pairs"] == 8 and r["prescreen_fn_pairs_by_counts"] == 13 and abs(r["prescreen_share_of_fn_pairs"] - 13 / 19) < 1e-12
    assert r["violations_fn_lib_lt_fn_raw"]["count"] == 0
    lo, hi = r["fn_any"]["wilson95"]; assert 0.29 < lo < 0.67 < hi < 0.91
    assert C.wilson(0, 0) == (None, None) and "targeted" not in C.classify(rows)["0.8.0"]


def test_classify_reports_violations_and_a_missing_raw_interface():
    C = load("r8_classify")
    r = C.classify(_rows([(1, 5, 10, 0)]))["0.8.0"]["uniform"]          # fn_lib < fn_raw: kept (as matcher), reported
    assert r["violations_fn_lib_lt_fn_raw"] == dict(count=1, rows=[0]) and r["matcher_fn"]["count"] == 1
    r = C.classify(_rows([(1, 0, 10, 0), (0, 0, 10, 2)], raw=False))["0.8.0"]["uniform"]
    assert r["raw_available"] is False and "note" in r and "matcher_fn" not in r and r["fn_any"]["count"] == 1 and r["fp_any"]["count"] == 1


def test_classify_h_primitive_share_excludes_element_symbols():
    C = load("r8_classify")
    assert C.has_h("[h3C]") and C.has_h("[#6;!h0]") and C.has_h("[$([N;h2])]") and not C.has_h("[Rh]") and not C.has_h("[Th]") and not C.has_h("[#6;H1]") and not C.has_h("CCh")
    rows = _rows([(2, 0, 10, 0), (0, 0, 10, 4)]); sm = {0: "[h3C]", 1: "[Rh]"}
    h = C.classify(rows, smarts=sm)["0.8.0"]["uniform"]["h"]
    assert h["patterns_with_h"]["count"] == 1 and h["fn_pairs_with_h"] == 2 and h["fn_pairs_share"] == 1.0 and h["fp_pairs_share"] == 0.0


def test_overlay_list_path_is_relative_to_the_bundle_root(tmp_path):
    root = tmp_path / "bundle"; cfg = root / "experiments" / "runpod_suite" / "configs"; cfg.mkdir(parents=True)
    repo = os.path.abspath(os.path.join(D, "..", "..", ".."))
    for f in ("datasets.json", "stages.json"): shutil.copy(os.path.join(repo, "experiments", "runpod_suite", "configs", f), cfg / f)
    data = tmp_path / "data" / "fuzz"; data.mkdir(parents=True)
    ex = {int(l) for l in open(os.path.join(repo, "experiments/splits/fuzz_excluded/ids.txt")).read().split("\n") if l.strip() and not l.startswith("#")}
    with open(data / "fuzz_patterns.csv", "w") as f:
        f.write("smarts,exp004_id\n"); [f.write("[#6;D%d],%d\n" % (i, i)) for i in range(100000) if i not in ex]
    out = tmp_path / "out"
    r = subprocess.run([sys.executable, os.path.join(D, "make_overlay.py"), "--data-dir", str(tmp_path / "data"), "--configs", str(cfg), "--out", str(out)], capture_output=True, text=True)
    assert r.returncode == 0, r.stderr
    info = json.load(open(out / "overlay_info.json")); ds = json.load(open(out / "datasets.json"))["pattern_sets"]["fuzz_audit_subset"]
    assert not os.path.isabs(ds["list"]) and "data_relative" not in ds and os.path.samefile(os.path.join(str(root), ds["list"]), out / "fuzz_audit_subset.txt")
    assert info["list_path_in_config"] == ds["list"] and info["n_targeted"] == 2935 and info["n"] == 12635
