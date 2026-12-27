"""CPU test of the nvMolKit tuning selection rule (experiments/exp-020/nv_tune/nv_select.py)."""
import importlib.util, os

P = os.path.join(os.path.dirname(__file__), "..", "..", "experiments", "exp-020", "nv_tune", "nv_select.py")
spec = importlib.util.spec_from_file_location("nv_select", P); S = importlib.util.module_from_spec(spec); spec.loader.exec_module(S)
K = lambda a, i, b: (a, i, b)
FA, FB = (10, 1, 2), (11, 3, 4)


def test_fastest_eligible_wins_and_off_mode_is_excluded():
    med = {K("dfs", "lib", 4096): 7.4, K("dfs", "raw", 4096): 15.1, K("gsi", "lib", 4096): 8.4, K("gsi", "raw", 4096): 17.7}
    fps = {K("dfs", "lib", 4096): [FA] * 4, K("dfs", "raw", 4096): [FA] * 4, K("gsi", "lib", 4096): [FB] * 4, K("gsi", "raw", 4096): [FA] * 4}
    r = S.select(med, fps)
    assert r["choice"] == dict(algorithm="dfs", api="lib", batch=4096) and list(r["mode"]) == list(FA)
    assert any("gsi/lib/4096" in e["config"] and "differs" in e["why"] for e in r["excluded"])


def test_ties_within_two_percent_take_smaller_batch_then_raw():
    med = {K("dfs", "lib", 4096): 7.00, K("dfs", "lib", 1024): 7.05, K("dfs", "raw", 1024): 7.06, K("dfs", "lib", 16384): 6.95}   # limit 6.95 * 1.02 = 7.089: all four are near
    assert S.select(med, {k: [FA] * 4 for k in med})["choice"] == dict(algorithm="dfs", api="raw", batch=1024)
    med2 = {K("dfs", "lib", 4096): 7.00, K("dfs", "lib", 1024): 7.20, K("dfs", "lib", 16384): 6.95}   # 1024 is 3.6 % slower: out
    assert S.select(med2, {k: [FA] * 4 for k in med2})["choice"] == dict(algorithm="dfs", api="lib", batch=4096)


def test_inconsistent_runs_and_no_mode():
    med = {K("dfs", "lib", 4096): 7.0, K("dfs", "raw", 4096): 8.0}
    r = S.select(med, {K("dfs", "lib", 4096): [FA, FB, FA, FA], K("dfs", "raw", 4096): [FA] * 4})
    assert r["choice"] == dict(algorithm="dfs", api="raw", batch=4096) and r["inconsistent"] == ["dfs/lib/4096"]
    assert S.select(med, {K("dfs", "lib", 4096): [FA] * 4, K("dfs", "raw", 4096): [FB] * 4})["choice"] is None   # tie: no mode
    assert S.select(med, {})["choice"] is None


def test_config_without_fingerprints_is_never_chosen():
    med = {K("dfs", "lib", 4096): 7.0, K("dfs", "raw", 4096): 8.0}
    r = S.select(med, {K("dfs", "raw", 4096): [FA] * 4})
    assert r["choice"] == dict(algorithm="dfs", api="raw", batch=4096)


def test_nan_median_rows_are_ignored(tmp_path):
    import json
    d1, d2 = tmp_path / "a", tmp_path / "b"; d1.mkdir(); d2.mkdir()
    row = lambda m: json.dumps(dict(kind="tune_config", algorithm="dfs", api="lib", batch=4096, median_s=m)) + "\n"
    (d1 / "results.jsonl").write_text(row(7.4)); (d2 / "results.jsonl").write_text(row(float("nan")))
    (d2 / "nv_fingerprints.jsonl").write_text(json.dumps(dict(config=dict(algorithm="dfs", api="lib", batch=4096), fingerprint=[1, 2, 3])) + "\n")
    med, stage, fps, _ = S.load([str(d1), str(d2)])
    assert med == {("dfs", "lib", 4096): 7.4} and fps[("dfs", "lib", 4096)] == [(1, 2, 3)]
