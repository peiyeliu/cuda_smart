"""Pieces of exp-018 check 6 that need no GPU: ground truth without the project, a wrong hit stops a stage, resume after a kill and refusal after a change,
the time limit, detach.sh within 25 s, transfer.py round trip and a changed byte, preflight failing without a GPU requirement, no absolute path or token."""
import json, os, re, shutil, signal, subprocess, sys, time
import numpy as np, pytest

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "..", ".."))
SUITE = os.path.join(ROOT, "experiments", "runpod_suite")
ENV = dict(os.environ, PYTHONPATH=os.path.join(ROOT, "python"))


def run_stage(out, *extra, env=None, timeout=900):
    return subprocess.run([sys.executable, os.path.join(SUITE, "run_stage.py"), "--stage", "R1", "--out", str(out), "--dry-run", "--threads", "2", "--arms", "cpu_d2,cpu_c2",
                           "--cells", "chembl100k", "--repeats", "2", *extra], capture_output=True, text=True, env=env or ENV, timeout=timeout)


def test_ground_truth_without_the_project(tmp_path, smarts_1155):
    csv_p = tmp_path / "p.csv"; import csv
    with open(csv_p, "w", newline="") as fh:
        w = csv.writer(fh); w.writerow(["smarts"]); [w.writerow([x]) for x in smarts_1155[:30]]
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    r = subprocess.run([sys.executable, "-I", os.path.join(SUITE, "ground_truth.py"), "--smiles", os.path.join(ROOT, "tests", "data", "chembl36_sample1000.smi"), "--patterns", str(csv_p),
                        "--out", str(tmp_path / "gt"), "--limit", "100", "--processes", "2"], capture_output=True, text=True, env=env, cwd=str(tmp_path)); assert r.returncode == 0, r.stderr
    src = open(os.path.join(SUITE, "ground_truth.py")).read(); assert "cuda_smarts" not in src
    z = np.load(tmp_path / "gt" / "pairs.npz"); assert len(z["rows"]) > 0 and json.load(open(tmp_path / "gt" / "counts.json"))["n_pairs"] == len(z["rows"])


def test_wrong_hit_stops_the_stage_and_resume_rules(tmp_path):
    out = tmp_path / "s"
    r = run_stage(out, "--inject-fault", "cpu_c2:1"); assert r.returncode == 3, r.stdout + r.stderr
    f = json.load(open(out / "failure.json")); assert f["arm"] == "cpu_c2" and f["false_negatives"] == 1
    assert not (out / "summary.json").exists()   # nothing of the cell is reported
    # changed config -> refuse to resume
    r = run_stage(out, "--repeats", "3"); assert r.returncode == 5, r.stdout
    # a clean run in a fresh folder completes, and a second call resumes without repeating anything
    ok = tmp_path / "ok"; r = run_stage(ok); assert r.returncode == 0, r.stdout + r.stderr
    n = len(open(ok / "results.jsonl").readlines()); r = run_stage(ok); assert r.returncode == 0 and len(open(ok / "results.jsonl").readlines()) == n
    s = json.load(open(ok / "summary.json")); assert set(s["cells"]) == {"chembl100k/cpu_d2", "chembl100k/cpu_c2"} and all(c["exact"] for c in s["cells"].values())
    m = json.load(open(ok / "manifest.json")); assert m["commit"] is not None and "cpu_model" in m["system"] and m["system"]["core_budget"] >= 1
    # summary rebuilt from the raw JSONL only
    os.remove(ok / "summary.json"); subprocess.run([sys.executable, os.path.join(SUITE, "run_stage.py"), "--stage", "R1", "--out", str(ok), "--summary-only"], check=True, env=ENV)
    assert json.load(open(ok / "summary.json")) == s


def test_killed_stage_resumes_without_repeating_cells(tmp_path):
    out = tmp_path / "k"; p = subprocess.Popen([sys.executable, os.path.join(SUITE, "run_stage.py"), "--stage", "R1", "--out", str(out), "--dry-run", "--threads", "2", "--arms", "cpu_d2,cpu_c2",
                                               "--cells", "chembl100k", "--repeats", "30"], env=ENV, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    f = out / "results.jsonl"; t0 = time.time()
    while time.time() - t0 < 120 and not (f.exists() and len(open(f).readlines()) >= 6): time.sleep(0.2)
    p.send_signal(signal.SIGKILL); p.wait()
    before = [json.loads(l) for l in open(f)]; assert 6 <= len(before) < 62
    r = subprocess.run([sys.executable, os.path.join(SUITE, "run_stage.py"), "--stage", "R1", "--out", str(out), "--dry-run", "--threads", "2", "--arms", "cpu_d2,cpu_c2", "--cells", "chembl100k",
                        "--repeats", "30"], capture_output=True, text=True, env=ENV); assert r.returncode == 0, r.stdout + r.stderr
    keys = [(x["cell"], x["arm"], x["rep"]) for x in (json.loads(l) for l in open(f)) if x["kind"] == "repeat" and not x.get("superseded")]
    assert len(keys) == len(set(keys)) == 2 * 31   # every (arm, repetition) exactly once, the finished ones were not repeated


def test_time_limit_marks_the_stage(tmp_path):
    out = tmp_path / "t"; r = run_stage(out, "--time-limit-s", "0.01"); assert r.returncode == 4
    assert json.load(open(out / "status.json"))["state"] == "timeout"


def test_detach_returns_quickly_and_enforces_the_limit(tmp_path):
    env = dict(os.environ, CS_RUN_DIR=str(tmp_path / "rs")); d = os.path.join(SUITE, "detach.sh")
    def call(*a):
        t = time.time(); r = subprocess.run(["bash", d, *a], capture_output=True, text=True, env=env, timeout=25); assert time.time() - t < 25; return r
    r = call("start", "job1", "2", "--", "bash", "-c", "echo hello; sleep 30"); assert "started" in r.stdout, r.stdout + r.stderr
    assert call("start", "job1", "2", "--", "true").returncode == 2           # already running
    assert call("status", "job1").stdout.startswith("running"); time.sleep(1); assert "hello" in call("tail", "job1").stdout
    for _ in range(40):
        if "timeout" in call("status", "job1").stdout: break
        time.sleep(0.5)
    assert '"state": "timeout"' in open(tmp_path / "rs" / "job1.status").read()
    call("start", "job2", "20", "--", "true"); time.sleep(1.5); assert '"state": "finished"' in open(tmp_path / "rs" / "job2.status").read()


def test_transfer_round_trip_detects_a_changed_byte(tmp_path):
    src = tmp_path / "src"; (src / "sub").mkdir(parents=True); (src / "a.json").write_text('{"x": 1}'); (src / "sub" / "b.csv").write_text("1,2\n"); (src / "w.safetensors").write_bytes(b"0" * 10)
    t = os.path.join(SUITE, "transfer.py"); dst = tmp_path / "dst"
    r = subprocess.run([sys.executable, t, "push", "--src", str(src), "--to", str(dst)], capture_output=True, text=True); assert r.returncode == 0, r.stdout + r.stderr
    assert (dst / "a.json").exists() and not (dst / "w.safetensors").exists()      # weights are not transferred
    back = tmp_path / "back"; r = subprocess.run([sys.executable, t, "pull", "--from", str(dst), "--dst", str(back)], capture_output=True, text=True); assert r.returncode == 0
    with open(dst / "sub" / "b.csv", "r+b") as f: f.write(b"9")
    assert subprocess.run([sys.executable, t, "verify", "--bundle", str(dst)], capture_output=True, text=True).returncode == 1


def test_preflight_runs_and_never_prints_the_token(tmp_path):
    env = dict(os.environ, HF_TOKEN="hf_SECRET_TOKEN_VALUE", MIN_VCPUS="1", MIN_DISK_GB="1", MIN_MEM_GB="1", PYTHON=sys.executable, CS_PYTHONPATH=os.path.join(ROOT, "python"), CS_OUT_DIR=str(tmp_path))
    r = subprocess.run(["bash", os.path.join(SUITE, "preflight.sh")], capture_output=True, text=True, env=env, timeout=120)
    assert "hf_SECRET_TOKEN_VALUE" not in r.stdout + r.stderr and "HF_TOKEN present" in r.stdout and "rdkit" in r.stdout
    env2 = dict(env, MIN_VCPUS="100000"); assert subprocess.run(["bash", os.path.join(SUITE, "preflight.sh")], capture_output=True, text=True, env=env2, timeout=120).returncode != 0


def test_no_absolute_path_token_or_user_name_in_the_suite():
    bad = []
    for d, _, fs in os.walk(SUITE):
        for f in fs:
            if f.endswith((".pyc",)) or "__pycache__" in d: continue
            txt = open(os.path.join(d, f)).read()
            for pat in (r"/home/\w+", r"/Users/\w+", r"hf_[A-Za-z0-9]{20,}", r"\bpyl\b", r"peiye", r"(?<![\w.$\"'{<(])/(?:data|mnt|opt|srv)/\w"):
                if re.search(pat, txt): bad.append((f, pat))
    assert not bad, bad


# ---- pattern sets, R6 catalogs (exp-020 gaps 2, 3, 5)
def _suite_mod(name):
    sys.path.insert(0, SUITE)
    try: return __import__(name)
    finally: sys.path.pop(0)


def test_real_pains_list_equals_recorded_ids():
    C = _suite_mod("common"); sets = json.load(open(os.path.join(SUITE, "configs", "datasets.json")))["pattern_sets"]
    pats = C.resolve_patterns(sets["pains480"]); assert len(pats) == 480


def test_nested_lists_by_name_and_checksum():
    C = _suite_mod("common"); sets = json.load(open(os.path.join(SUITE, "configs", "datasets.json")))["pattern_sets"]
    n300, n600 = C.resolve_patterns(sets["n300"]), C.resolve_patterns(sets["n600"])
    assert n600[:300] == n300 and C.lines_sha256(n300) == sets["n300"]["sha256"]
    bad = dict(sets["n600"], sha256="0" * 64)
    with pytest.raises(SystemExit): C.resolve_patterns(bad)
    for k in ("n3000", "n5000", "n7605"):
        assert sets[k]["sha256"] and sets[k]["data_relative"]


def test_r6_manifest_is_reproducible_and_catalogs_differ():
    m = json.load(open(os.path.join(os.path.dirname(SUITE), "splits", "r6_catalogs", "manifest.json")))
    assert m["seed"] == 42 and m["rounds"] == 10 and m["size"] == 1155 and m["n_source"] == 7605 and len(m["catalogs"]) == 10
    ids = [tuple(c["ids"]) for c in m["catalogs"]]
    assert len(set(ids)) == 10 and all(len(set(i)) == 1155 and max(i) < 7605 for i in ids)
    G = _suite_mod("make_r6_catalogs"); fake = ["P%d" % i for i in range(7605)]; a, b = G.build(fake), G.build(fake)
    assert a == b and [c["ids"] for c in a["catalogs"]] == [list(i) for i in ids]


def test_spend_log_costs_and_cap(tmp_path):
    log = str(tmp_path / "spend.jsonl"); S = [sys.executable, os.path.join(SUITE, "spend_log.py"), "--log", log]
    run = lambda *a: subprocess.run(S + list(a), capture_output=True, text=True)
    run("pod-start", "--pod", "p1", "--gpu", "A100", "--price", "1.5", "--at", "2026-01-01T00:00:00Z")
    run("stage-start", "--stage", "R1", "--pod", "p1", "--at", "2026-01-01T01:00:00Z"); run("stage-end", "--stage", "R1", "--pod", "p1", "--at", "2026-01-01T03:00:00Z")
    run("pod-stop", "--pod", "p1", "--at", "2026-01-01T04:00:00Z")
    r = run("report", "--cap", "100", "--at", "2026-01-02T00:00:00Z"); d = json.loads(r.stdout)
    assert d["pods"]["p1"]["usd"] == 6.0 and d["stages"]["R1"] == 3.0 and d["unattributed_usd"] == 3.0 and r.returncode == 0
    assert run("report", "--cap", "6", "--at", "2026-01-02T00:00:00Z").returncode == 2
    assert run("report", "--cap", "6.5", "--at", "2026-01-02T00:00:00Z").returncode == 1


def test_r6_zinc_manifest_is_ten_catalogs_of_578_from_1155():
    m = json.load(open(os.path.join(os.path.dirname(SUITE), "splits", "r6_catalogs", "manifest_zinc.json")))
    assert (m["seed"], m["rounds"], m["size"], m["n_source"]) == (42, 10, 578, 1155)
    assert all(len(c["ids"]) == 578 and len(set(c["ids"])) == 578 and max(c["ids"]) < 1155 for c in m["catalogs"])
    G = _suite_mod("make_r6_catalogs"); fake = ["P%d" % i for i in range(1155)]
    assert G.build(fake, 578)["catalogs"][3]["ids"] == m["catalogs"][3]["ids"]


def test_cpu_stat_reads_v2_and_v1_files(tmp_path):
    C = _suite_mod("common")
    p = tmp_path / "cpu.stat"; p.write_text("usage_usec 5\nnr_periods 10\nnr_throttled 3\nthrottled_usec 1200\n")
    assert C.cpu_stat(str(p)) == dict(nr_throttled=3, throttled_usec=1200)
    p.write_text("nr_periods 10\nnr_throttled 2\nthrottled_time 5000000\n")
    assert C.cpu_stat(str(p)) == dict(nr_throttled=2, throttled_usec=5000)


def test_h2_verdict_picks_the_reference_among_eight_and_reports_native_against_native():
    H = _suite_mod("h2_verdict")
    names = [a + s for a in H.PER_PAIR for s in ("", "_pyfb")]
    cells = {"h2_block/" + n: dict(median_s=1.0 + 0.1 * i, exact=True, flagged=0) for i, n in enumerate(names)}
    cells["h2_block/gpu_perpair_a128_pyfb"]["median_s"] = 0.5      # the fastest of the eight is a Python-fallback arm
    cells["h2_block/gpu_countfilter"] = dict(median_s=0.4, exact=True, flagged=0)
    v = H.verdict(cells)
    assert v["ok"] and v["reference"] == "gpu_perpair_a128_pyfb" and abs(v["ratio"] - 1.25) < 1e-9 and v["band"] == "small"
    assert v["native_vs_native"]["reference"] == "gpu_perpair0" and abs(v["native_vs_native"]["ratio"] - 2.5) < 1e-9 and v["native_vs_native"]["band"] == "clear"
    del cells["h2_block/gpu_perpair"]
    assert not H.verdict(cells)["ok"]


def test_h2_block_has_18_arms_and_the_base_verdict_is_labelled_informative():
    H = _suite_mod("h2_verdict"); cfg = json.load(open(os.path.join(SUITE, "configs", "stages.json")))
    arms = [c for c in cfg["R1"]["cells"] if c["id"] == "h2_block"][0]["arms"]
    assert len(arms) == 18 and len([a for a in arms if "_base" in a]) == 8
    cells = {"h2_block/" + a: dict(exact=True, median_s=2.0, flagged=0) for a in arms}
    cells["h2_block/gpu_countfilter"]["median_s"] = 1.0; cells["h2_block/gpu_perpair_base"]["median_s"] = 1.6
    v = H.verdict(cells, per_pair=H.PER_PAIR_BASE)
    assert v["ok"] and v["reference"] == "gpu_perpair_base" and abs(v["ratio"] - 1.6) < 1e-9
    assert H.BASE_LABEL.startswith("informative: BASE rule 3 not triggered")


def test_entry_points_return_nonzero_when_a_step_fails(tmp_path):
    """a hidden failure on a paid pod costs money: provoke a failure in each script and check the exit code"""
    import subprocess, sys
    py = sys.executable; S = SUITE
    # h2_verdict: summary without the h2_block cell, and a missing file
    (tmp_path / "s.json").write_text(json.dumps(dict(cells={})))
    assert subprocess.run([py, os.path.join(S, "h2_verdict.py"), "--summary", str(tmp_path / "s.json"), "--out", str(tmp_path / "o.json")], capture_output=True).returncode == 1
    assert subprocess.run([py, os.path.join(S, "h2_verdict.py"), "--summary", str(tmp_path / "none.json"), "--out", str(tmp_path / "o.json")], capture_output=True).returncode != 0
    # tune.py: refuses the evaluation sample
    assert subprocess.run([py, os.path.join(S, "tune.py"), "--out", str(tmp_path / "t.json"), "--dataset", "chembl_100k_seed0"], capture_output=True).returncode != 0
    # fallback_check.sh: the data directory does not exist
    r = subprocess.run(["bash", os.path.join(S, "fallback_check.sh"), str(tmp_path / "fb"), "--data-dir", str(tmp_path / "nodata")], capture_output=True, env=dict(os.environ, PATH=os.path.dirname(py) + os.pathsep + os.environ["PATH"]))
    assert r.returncode != 0
    # detach.sh: the exit code of the command is stored in the status file
    d = tmp_path / "run"; env = dict(os.environ, CS_RUN_DIR=str(d))
    subprocess.run(["bash", os.path.join(S, "detach.sh"), "start", "x", "30", "--", "bash", "-c", "exit 7"], env=env, capture_output=True)
    import time
    for _ in range(50):
        st = subprocess.run(["bash", os.path.join(S, "detach.sh"), "status", "x"], env=env, capture_output=True, text=True).stdout
        if "finished" in st: break
        time.sleep(0.1)
    assert '"exit": 7' in st


def test_commit_comes_from_env_then_file_then_git(tmp_path, monkeypatch):
    C = _suite_mod("common")
    monkeypatch.setenv("CS_COMMIT", "abc123"); assert C.git_commit() == "abc123"
    monkeypatch.delenv("CS_COMMIT"); monkeypatch.setattr(C, "REPO", str(tmp_path))
    (tmp_path / "COMMIT").write_text("deadbeef\n"); assert C.git_commit() == "deadbeef"      # a code bundle without .git
    os.remove(tmp_path / "COMMIT"); assert C.git_commit(retries=1) is None                    # nothing available: None, and a real run then stops with exit 6


def _mini_repo(tmp_path):
    """a git checkout holding only what a dry-run stage needs (tracked files of python/, the suite, tests/data, csrc, the pattern files)"""
    repo = tmp_path / "repo"; repo.mkdir()
    keep = subprocess.run(["git", "-C", ROOT, "ls-files", "python", "csrc", "experiments/runpod_suite", "tests/data", "tests/cpu/conftest.py", "data", "experiments/exp-001/catalogs/union.csv"], capture_output=True, text=True).stdout.split()
    for rel in keep:
        if os.path.getsize(os.path.join(ROOT, rel)) > 5 * 2 ** 20: continue
        d = repo / rel; d.parent.mkdir(parents=True, exist_ok=True); shutil.copy2(os.path.join(ROOT, rel), d)
    g = lambda *a: subprocess.run(["git", "-C", str(repo), "-c", "user.name=t", "-c", "user.email=t@t", *a], capture_output=True, text=True, check=True)
    g("init", "-q"); g("add", "-A"); g("commit", "-qm", "bundle test"); return repo, g("rev-parse", "HEAD").stdout.strip()


def test_pack_writes_its_commit_refuses_dirty_trees_and_the_stage_manifest_carries_it(tmp_path):
    repo, head = _mini_repo(tmp_path); T = os.path.join(SUITE, "transfer.py")
    pk = lambda *a: subprocess.run([sys.executable, T, "pack", "--src", str(repo), "--out", str(tmp_path / "b"), *a], capture_output=True, text=True)
    r = pk(); assert r.returncode == 0 and head in r.stdout, r.stdout + r.stderr
    assert open(tmp_path / "b" / "COMMIT").read().strip() == head
    assert json.load(open(tmp_path / "b" / "MANIFEST.json"))["COMMIT"]
    assert subprocess.run([sys.executable, T, "verify", "--bundle", str(tmp_path / "b")], capture_output=True).returncode == 0
    (repo / "stray.txt").write_text("x")                                                    # an untracked file: refuse
    r = pk(); assert r.returncode != 0 and "uncommitted" in (r.stdout + r.stderr)
    shutil.rmtree(tmp_path / "b"); r = pk("--allow-dirty"); assert r.returncode == 0 and open(tmp_path / "b" / "COMMIT").read().strip() == head + "-dirty"
    shutil.rmtree(tmp_path / "b"); (repo / "stray.txt").unlink(); assert pk().returncode == 0
    # an exported tree (no .git) needs --commit, or its own COMMIT file
    exp = tmp_path / "exp"; shutil.copytree(repo, exp, ignore=shutil.ignore_patterns(".git", "COMMIT"))
    r = subprocess.run([sys.executable, T, "pack", "--src", str(exp), "--out", str(tmp_path / "e")], capture_output=True, text=True); assert r.returncode != 0 and "--commit" in (r.stdout + r.stderr)
    r = subprocess.run([sys.executable, T, "pack", "--src", str(exp), "--out", str(tmp_path / "e"), "--commit", "abc123"], capture_output=True, text=True); assert r.returncode == 0
    # the bundle has no .git; a stage run from it, with no CS_COMMIT, records the packed commit in its manifest
    env = {k: v for k, v in os.environ.items() if k != "CS_COMMIT"}; env["PYTHONPATH"] = str(tmp_path / "b" / "python")
    out = tmp_path / "run"; r = subprocess.run([sys.executable, str(tmp_path / "b" / "experiments" / "runpod_suite" / "run_stage.py"), "--stage", "R1", "--out", str(out), "--dry-run", "--threads", "2",
                                                "--arms", "cpu_d2", "--cells", "chembl100k", "--repeats", "1"], capture_output=True, text=True, env=env, cwd=str(tmp_path), timeout=900)
    assert r.returncode == 0, r.stdout[-1500:] + r.stderr[-1500:]
    assert json.load(open(out / "manifest.json"))["commit"] == head


def test_pods_json_names_existing_cells_and_arms_and_respects_gpu_restrictions():
    cfgd = os.path.join(SUITE, "configs"); st = json.load(open(os.path.join(cfgd, "stages.json"))); pods = json.load(open(os.path.join(cfgd, "pods.json")))["pods"]
    for name, pod in pods.items():
        for stage, cells in pod["stages"].items():
            assert stage in st and pod["gpu"] in st[stage]["gpus"], (name, stage)
            by_id = {c["id"]: c for c in st[stage]["cells"]}
            for cid, arms in cells.items():
                assert cid in by_id, (name, cid)
                for x in arms or []: assert x in by_id[cid]["arms"], (name, cid, x)
    assert "R5" not in st
    for name, pod in pods.items():       # a cell with a GPU restriction is only listed for those GPUs
        for stage, cells in pod["stages"].items():
            for c in st[stage]["cells"]:
                if c["id"] in cells and "gpus_only" in c: assert pod["gpu"] in c["gpus_only"], (name, c["id"])
    order = json.load(open(os.path.join(cfgd, "pods.json")))["order"]
    for name, pod in pods.items():      # the ordered steps cover exactly the pod's cells, each once
        steps = [(stg, c) for stg, cs in order[name] for c in (cs if cs else list(pod["stages"][stg]))]
        assert sorted(steps) == sorted((stg, c) for stg, cells in pod["stages"].items() for c in cells), name
    assert order["h100_s1"][-2:] == [["R1", ["big_chemblfull"]], ["R1", ["ladder_100k"]]] and order["h100_s1"][-3] == ["R4", None] and not any("big_chemblfull" in p["stages"].get("R1", {}) for n, p in pods.items() if n != "h100_s1")
    assert not any("cpu_d2" in (p["stages"].get("R1", {}).get("chemblfull") or []) for n, p in pods.items() if n in ("rtx4090", "h100_s1"))
    for c in st["R1"]["cells"]:      # H2 is decided on the two H100 sessions only
        if c["id"] == "h2_block": assert [n for n, p in pods.items() if "h2_block" in p["stages"].get("R1", {})] == ["h100_s1", "h100_s2"]
    assert any(c["id"] == "big_chemblfull" for c in st["R1"]["cells"])


def test_a_real_run_without_stored_ground_truth_stops_with_exit_7_and_a_stored_one_is_found_by_text(tmp_path):
    import csv
    sys.path.insert(0, SUITE); import truth_store as T
    smi = ["CCO", "c1ccccc1O", "CC(=O)O", "CCN"]; pats = ["[OX2H]", "c", "C(=O)O", "[NX3]"]
    m = tmp_path / "m.smi"; m.write_text("\n".join(smi) + "\n"); p = tmp_path / "p.csv"
    with open(p, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
    store = tmp_path / "store"; r = subprocess.run([sys.executable, os.path.join(SUITE, "ground_truth.py"), "--smiles", str(m), "--patterns", str(p), "--out", str(store / "t"), "--part-size", "3", "--processes", "2"], capture_output=True, text=True, env=env); assert r.returncode == 0, r.stderr
    direct = tmp_path / "d"; r = subprocess.run([sys.executable, os.path.join(SUITE, "ground_truth.py"), "--smiles", str(m), "--patterns", str(p), "--out", str(direct), "--part-size", "100", "--processes", "1"], capture_output=True, text=True, env=env); assert r.returncode == 0
    assert json.load(open(store / "t" / "counts.json"))["sha256"] == json.load(open(direct / "counts.json"))["sha256"]      # parts of 3 molecules merge to the checksum of a direct run
    assert not (store / "t" / "parts").exists()
    # selection by text: other order, a subset of molecules and patterns, a repeated molecule
    rows, cols, info = T.find_truth(str(store), ["CCN", "CCO", "CCO"], ["[NX3]", "[OX2H]"])
    got = sorted(zip(rows.tolist(), cols.tolist())); assert got == [(0, 0), (1, 1), (2, 1)], got
    rows, cols, info = T.find_truth(str(store), ["CCN"], ["[NX3]"]); assert list(zip(rows.tolist(), cols.tolist())) == [(0, 0)]      # master rows and columns beyond the cell's own
    rows, cols, info = T.find_truth(str(store), ["CCO"], ["[OX2H]"]); assert list(zip(rows.tolist(), cols.tolist())) == [(0, 0)]
    import common as C
    assert C.pairs_sha256(*T.find_truth(str(store), smi, pats)[:2]) == json.load(open(store / "t" / "counts.json"))["sha256"]
    with pytest.raises(T.TruthMissing): T.find_truth(str(store), ["CCCl"], pats)
    with pytest.raises(T.TruthMissing): T.find_truth(str(store), smi, ["[Cl]"])
    # a real run never computes ground truth: no folder, or a folder that does not cover the cell, ends with exit code 7
    import run_stage as RS
    for td in (None, str(tmp_path / "empty")):
        with pytest.raises(SystemExit) as e: RS.truth_for(["CCCl"], pats, str(p), "k", str(tmp_path / "o"), len(pats), td, False)
        assert e.value.code == 7
    os.makedirs(tmp_path / "o", exist_ok=True); r2, c2 = RS.truth_for(smi, pats, str(p), "k", str(tmp_path / "o"), len(pats), str(store), False)
    assert C.pairs_sha256(r2, c2) == json.load(open(store / "t" / "counts.json"))["sha256"]


def test_pairs_sha256_streaming_equals_the_lexsort_definition():
    sys.path.insert(0, SUITE); import common as C, hashlib
    rng = np.random.default_rng(1); r = rng.integers(0, 5000, 20000); c = rng.integers(0, 3000, 20000)
    a = np.stack([r.astype(np.int64), c.astype(np.int64)], 1); a = a[np.lexsort((a[:, 1], a[:, 0]))]
    assert C.pairs_sha256(r, c) == hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()
    assert C.pairs_sha256(np.array([], np.int64), np.array([], np.int64)) == hashlib.sha256(b"").hexdigest()


def test_wall_time_is_the_librarys_own_and_joining_and_sorting_come_after_the_clock(monkeypatch):
    """F1: a slow step after matching (joining, sorting, checking) must not change the reported wall time, for the matcher arms, the rounds and the RDKit arms"""
    sys.path.insert(0, SUITE); sys.path.insert(0, os.path.join(ROOT, "python"))
    import arms as A

    class FakeMatcher:
        stats = {"wall_s": 0.25}
        def reset_stats(self): pass
        def match(self, corpus, sink=None):
            sink(np.array([2, 0], np.int64), np.array([1, 3], np.int32)); sink(np.array([1], np.int64), np.array([0], np.int32))
        def close(self): pass
    slow = {"n": 0}
    orig = A._join_blocks

    def slow_join(b): time.sleep(0.4); slow["n"] += 1; return orig(b)
    monkeypatch.setattr(A, "_join_blocks", slow_join)
    arm = A.MatcherArm("cpu_d2", dict(threads=1)); arm.m = FakeMatcher(); arm.corpus = None
    t = time.perf_counter(); out = arm.run(); took = time.perf_counter() - t
    assert out["wall_override"] == 0.25 and took < 0.3 and slow["n"] == 0        # nothing joined while the clock runs
    (rows, cols), = out["finish"](); assert slow["n"] == 1 and rows.dtype == np.int32 and sorted(zip(rows.tolist(), cols.tolist())) == [(0, 3), (1, 0), (2, 1)]
    mols = ["CCO", "CCN", "c1ccccc1O", "CC(=O)O"]; pats = ["[OX2H]", "[NX3]", "c"]
    monkeypatch.setattr(A, "_join_hits", lambda res: (time.sleep(0.4), orig and (np.zeros(0, np.int32), np.zeros(0, np.int32)))[1])
    ra = A.RdkitArm("rdkit_1t", dict(smiles=mols, patterns=pats, threads=1)); t = time.perf_counter(); o = ra.run(); took = time.perf_counter() - t
    assert took < 0.3 and o["wall_override"] <= took + 1e-3       # the final join of the baseline (and our slow join) is outside
    monkeypatch.undo(); (rows, cols), = A.RdkitArm("rdkit_1t", dict(smiles=mols, patterns=pats, threads=1)).run()["finish"]()
    assert sorted(zip(rows.tolist(), cols.tolist())) == [(0, 0), (1, 1), (2, 0), (2, 2), (3, 0)] and rows.dtype == np.int32


def test_fingerprint_is_order_free_detects_changes_and_the_diff_uses_sorted_keys():
    sys.path.insert(0, SUITE); import common as C
    rng = np.random.default_rng(3); r = rng.integers(0, 5000, 20000).astype(np.int32); c = rng.integers(0, 7605, 20000).astype(np.int32); p = rng.permutation(len(r))
    assert C.pairs_fingerprint(r, c) == C.pairs_fingerprint(r[p], c[p])
    r2 = r.copy(); r2[17] ^= 1; assert C.pairs_fingerprint(r2, c) != C.pairs_fingerprint(r, c); assert C.pairs_fingerprint(r[1:], c[1:]) != C.pairs_fingerprint(r, c)
    wide = c.astype(np.int64) << 40; assert C.pairs_fingerprint(r, wide) == C.pairs_fingerprint(r[p], wide[p]) and C.pairs_sha256(r, wide) == C.pairs_sha256(r[p], wide[p])
    d = C.diff_pairs(r2, c, r, c); assert d["false_positives"] == 1 and d["false_negatives"] == 1
    assert C.pairs_sha256(r, c) == C.pairs_sha256(r[p].astype(np.int64), c[p].astype(np.int64))   # the checksum definition does not depend on dtype or order


def test_repeats_use_the_cheap_check_and_the_warm_up_the_full_one(tmp_path):
    out = tmp_path / "s"; r = run_stage(out); assert r.returncode == 0, r.stdout + r.stderr
    recs = [json.loads(l) for l in open(out / "results.jsonl") if '"repeat"' in l]
    assert recs and all("check_s" in x and x["ok"] for x in recs)
    assert all(x["sha256"] and x["fingerprint"] is None for x in recs if x["rep"] == 0)
    assert all(x["sha256"] is None and len(x["fingerprint"]) == 3 and x["fingerprint"][0] == x["n_pairs"] for x in recs if x["rep"] >= 1)
    r = run_stage(tmp_path / "t", "--inject-fault", "cpu_d2:2"); assert r.returncode == 3 and json.load(open(tmp_path / "t" / "failure.json"))["rep"] == 2   # caught by the fingerprint in a repeat


def test_a_missing_planned_arm_stops_a_pod_stage_before_any_timing(tmp_path):
    env = {k: v for k, v in ENV.items() if not k.startswith("CS_NVMOLKIT")}; env.pop("CS_EXP010_PYTHON", None); env["CS_EXP010_PYTHON"] = str(tmp_path / "nope")
    cmd = [sys.executable, os.path.join(SUITE, "run_stage.py"), "--stage", "R4", "--out", str(tmp_path / "o"), "--pod", "rtx4090", "--pod-cap-hours", "5", "--pod-start-utc", "2026-12-20T00:00:00Z", "--truth-dir", str(tmp_path / "none")]
    r = subprocess.run(cmd, capture_output=True, text=True, env=env); assert r.returncode == 8 and "ARMS MISSING" in r.stdout, r.stdout + r.stderr
    assert not os.path.exists(tmp_path / "o" / "results.jsonl") or "repeat" not in open(tmp_path / "o" / "results.jsonl").read()
    r = subprocess.run(cmd + ["--allow-missing", "h_*"], capture_output=True, text=True, env=dict(env, CS_COMMIT="x")); assert r.returncode != 8, r.stdout + r.stderr   # named arms may be missing in a rehearsal


def test_r4_arm_l_gets_batch_200_and_the_stage_threads_and_the_library_rule_is_in_the_cells(tmp_path):
    sys.path.insert(0, SUITE); sys.path.insert(0, os.path.join(ROOT, "python"))
    import arms as A
    py = tmp_path / "py"; py.write_text("#!/bin/sh\n"); py.chmod(0o755); os.environ["CS_EXP010_PYTHON"] = str(py)
    try:
        cmd = A.HarnessArm("h_L_w1a", dict(smi_path="x.smi", n_mols=10, threads=7))._cmd("o.json", 10)
        assert cmd[cmd.index("--l-batch") + 1] == "200" and cmd[cmd.index("--l-jobs") + 1] == "7" and cmd[cmd.index("--procs") + 1] == "7"
        assert "--l-batch" not in A.HarnessArm("h_P_w1a", dict(smi_path="x.smi", n_mols=10, threads=7))._cmd("o.json", 10)
        assert "--l-batch" not in A.HarnessArm("h_L_w1b", dict(smi_path="x.smi", n_mols=10, threads=7))._cmd("o.json", 10)
    finally: os.environ.pop("CS_EXP010_PYTHON")
    st = json.load(open(os.path.join(SUITE, "configs", "stages.json")))["R4"]["cells"]
    for c in st:
        if c["id"].startswith("cold_"): assert c["library_rule"]["probe_mols"] == 100000 and c["library_rule"]["ratio"] == 1.5 and c["library_rule"]["full_repeats"] == 2 and c["library_rule"]["probe_only"] == ["P-ee"], c["id"]
    assert "--l-jobs" in open(os.path.join(ROOT, "experiments", "exp-010", "harness_arm.py")).read()


def test_the_library_rule_runs_the_faster_library_at_full_size_and_writes_the_decision(tmp_path, monkeypatch):
    sys.path.insert(0, SUITE); import run_stage as RS, arms as A, common as C
    walls = {"h_L_w1a": 3.0, "h_P_w1a": 1.0, "h_CE_d2_w1a": 0.5}; calls = []

    class Fake(A.Arm):
        def prepare(self): pass
        def run(self):
            calls.append((self.name, self.ctx["n_mols"])); return dict(finish=lambda: [(np.arange(3, dtype=np.int32), np.arange(3, dtype=np.int32))], wall_override=walls[self.name], info={})
    monkeypatch.setattr(A, "make_arm", lambda nm, ctx: Fake(nm, ctx))
    cell = dict(id="c", arms=list(walls), repeats=2, library_rule=dict(probe_mols=100, ratio=1.5, full_repeats=2, libraries=["L", "P"], probe_only=["P-ee"]))
    class Args: arms = ""; repeats = 0; out = str(tmp_path); pod = None; allow_missing = ""
    res = str(tmp_path / "r.jsonl"); assert RS.run_harness_cell(cell, "x", 1000, 4, Args, res, set()) == 0
    full = [c for c in calls if c[1] == 1000]; probe = [c for c in calls if c[1] == 100]
    assert {n for n, _ in full} == {"h_P_w1a", "h_CE_d2_w1a"} and sum(n == "h_P_w1a" for n, _ in full) == 2 and {n for n, _ in probe} == {"h_L_w1a", "h_P_w1a", "h_CE_d2_w1a"}   # our arm too, for the projection
    d = [r for r in C.jsonl_read(res) if r["kind"] == "decision"][0]; assert d["full_size_arms"] == ["h_P_w1a"] and abs(d["ratio_slower_over_faster"] - 3.0) < 1e-9
    walls["h_L_w1a"] = 1.2; calls.clear(); res2 = str(tmp_path / "r2.jsonl"); RS.run_harness_cell(cell, "x", 1000, 4, Args, res2, set())
    assert {n for n, k in calls if k == 1000} == {"h_L_w1a", "h_P_w1a", "h_CE_d2_w1a"}      # ratio 1.2 <= 1.5: both at full size


def test_sublibrary_build_is_timed_apart_and_gives_the_baseline_hits():
    sys.path.insert(0, SUITE); sys.path.insert(0, os.path.join(ROOT, "python"))
    import arms as A
    from cuda_smarts.baselines import rdkit_baselines as rb
    from rdkit import Chem
    mols = [Chem.MolFromSmiles(s) for s in ["CCO", "CCN", "c1ccccc1O", "CC(=O)O", "CCCl"]]; pats = ["[OX2H]", "[NX3]", "c", "C=O"]
    res, build_s, match_s = A._sublib_run(mols, pats, 2); r, c = A._join_hits(res); r0, c0 = rb.r5_substructlibrary(mols, pats, threads=2)
    assert sorted(zip(r.tolist(), c.tolist())) == sorted(zip(r0.tolist(), c0.tolist())) and build_s >= 0 and match_s >= 0
    out = A.RdkitArm("rdkit_sublib", dict(smiles=["CCO", "CCN"], patterns=pats, threads=2, mols=mols[:2])).run(); assert "build_s" in out["info"] and out["wall_override"] >= 0


def _r4_fixture(monkeypatch, tmp_path):
    sys.path.insert(0, SUITE); import run_stage as RS, arms as A
    walls = {"h_L_w1a": 3.0, "h_P_w1a": 1.0, "h_CE_d2_w1a": 0.5, "h_P_m10": 0.2, "h_CE_d2_m10": 0.1}

    class Fake(A.Arm):
        def prepare(self): pass
        def run(self): return dict(finish=lambda: [(np.arange(3, dtype=np.int32), np.arange(3, dtype=np.int32))], wall_override=walls[self.name], info={})
    monkeypatch.setattr(A, "make_arm", lambda nm, ctx: Fake(nm, ctx))
    rule = dict(probe_mols=100, ratio=1.5, full_repeats=2, libraries=["L", "P"], probe_only=["P-ee"])
    cells = [dict(id="cold_w1a", dataset="d", arms=["h_L_w1a", "h_P_w1a", "h_CE_d2_w1a"], repeats=2, harness=True, library_rule=rule, n_mols=100000),
             dict(id="breakeven_m10", dataset="d", arms=["h_P_m10", "h_CE_d2_m10"], repeats=2, harness=True, n_mols=100000)]
    dcfg = dict(datasets=dict(d=dict(smi="x.smi", n=100000)))
    import types, time as _t

    def args(cap, out):
        os.makedirs(out, exist_ok=True)
        return types.SimpleNamespace(arms="", repeats=0, out=str(out), pod=None, allow_missing="", dry_run=False, data_dir=str(tmp_path), pod_cap_hours=cap, pod_start_ts=_t.time(), inject_probe_scale=1.0)
    return RS, cells, dcfg, args


def test_r4_projection_fits_is_cut_or_stops_before_any_full_size_run(monkeypatch, tmp_path):
    import common as C
    RS, cells, dcfg, args = _r4_fixture(monkeypatch, tmp_path)

    def full(res): return [r for r in C.jsonl_read(res) if r.get("kind") == "repeat" and not r["cell"].endswith("_probe") and r["n_mols"] == 100000]
    a = args(1e9, tmp_path / "a"); res = str(tmp_path / "a" / "r.jsonl"); assert RS.run_harness_stage(cells, dcfg, 4, a, res, set()) == 0
    pr = json.load(open(tmp_path / "a" / "projection.json")); assert pr["decision"] == "run all" and pr["with_breakeven"] > pr["without_breakeven"] > 0 and pr["breakeven_basis"] == "probe rate"
    assert any(r["kind"] == "projection" for r in C.jsonl_read(res)) and any(r["cell"] == "breakeven_m10" for r in full(res))
    mid = (pr["with_breakeven"] + pr["without_breakeven"]) / 2      # fits after the cut: the break-even cells are dropped, the cold cells run
    a = args(mid, tmp_path / "b"); res = str(tmp_path / "b" / "r.jsonl"); assert RS.run_harness_stage(cells, dcfg, 4, a, res, set()) == 0
    assert json.load(open(tmp_path / "b" / "projection.json"))["decision"] == "cut the break-even cells" and not any(r["cell"] == "breakeven_m10" for r in full(res)) and any(r["cell"] == "cold_w1a" for r in full(res))
    a = args(pr["without_breakeven"] / 2, tmp_path / "c"); res = str(tmp_path / "c" / "r.jsonl"); assert RS.run_harness_stage(cells, dcfg, 4, a, res, set()) == 4      # still above: exit 4 before any full-size run
    assert json.load(open(tmp_path / "c" / "projection.json"))["decision"] == "stop (exit 4)" and not full(res)


def test_r4_on_a_pod_refuses_without_cap_and_start():
    r = subprocess.run([sys.executable, os.path.join(SUITE, "run_stage.py"), "--stage", "R4", "--dry-run", "--pod", "a100", "--out", "unused_out"], capture_output=True, text=True)
    assert r.returncode == 2 and "--pod-cap-hours" in r.stdout, r.stdout + r.stderr


def test_the_tuned_nvmolkit_api_reaches_the_command_and_the_grid_has_both_interfaces():
    sys.path.insert(0, SUITE); import arms as A, tune
    assert set(tune.NV_GRID["api"]) == {"raw", "lib"}
    src = open(os.path.join(SUITE, "arms.py")).read(); assert '"--api", tn.get("api", "raw")' in src


def test_fuzz_exclusion_removes_the_17_ids_keeps_order_and_refuses_a_bad_file(tmp_path):
    import gzip, hashlib, csv, shutil
    P = _suite_mod("prepare_data")
    cands = [os.path.join(ROOT, d, "exp-004", "fuzz", "patterns.tsv.gz") for d in ("results", os.path.join("research", "results"))]   # shipped copy, or the working copy of the research repository
    src = next((c for c in cands if os.path.exists(c)), cands[0])
    if not os.path.exists(src): pytest.skip("exp-004 pattern file is not in this checkout")
    text = gzip.open(src).read().decode()
    ex = P.fuzz_excluded_ids()
    assert len(ex) == 17 and {6656, 93182, 35001, 77096} <= ex
    out = tmp_path / "fuzz_patterns.csv"
    assert P.write_fuzz(text, str(out)) == 99983
    rows = list(csv.DictReader(open(out)))
    allrows = list(csv.DictReader(text.splitlines(), delimiter="\t"))
    assert len(rows) == 99983 and not ({int(r["exp004_id"]) for r in rows} & ex)
    assert [r["exp004_id"] for r in rows] == [r["id"] for r in allrows if int(r["id"]) not in ex]      # order of the rest unchanged
    assert [r["smarts"] for r in rows] == [r["smarts"] for r in allrows if int(r["id"]) not in ex]
    D = json.load(open(os.path.join(SUITE, "configs", "datasets.json")))["pattern_sets"]["fuzz_100k"]
    assert D["n"] == 99983 and D["exclusion_sha256"] == hashlib.sha256(open(P.FUZZ_EXCLUDED, "rb").read()).hexdigest()
    # a missing or altered exclusion file is an error
    with pytest.raises(SystemExit): P.fuzz_excluded_ids(path=str(tmp_path / "none.txt"))
    bad = tmp_path / "ids.txt"; shutil.copy(P.FUZZ_EXCLUDED, bad); bad.write_text(bad.read_text() + "5\n")
    with pytest.raises(SystemExit): P.fuzz_excluded_ids(path=str(bad))


def _small_store(tmp_path):
    import csv
    smi = ["CCO", "c1ccccc1O", "CC(=O)O", "CCN", "CCOC(=O)C", "OCCO"]; pats = ["[OX2H]", "c", "C(=O)O", "[NX3]"]
    m = tmp_path / "m.smi"; m.write_text("\n".join(smi) + "\n"); p = tmp_path / "p.csv"
    with open(p, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}; store = tmp_path / "store"
    r = subprocess.run([sys.executable, os.path.join(SUITE, "ground_truth.py"), "--smiles", str(m), "--patterns", str(p), "--out", str(store / "t"), "--part-size", "3", "--processes", "2"], capture_output=True, text=True, env=env); assert r.returncode == 0, r.stderr
    return smi, pats, store


def test_memfix_identity_cell_is_not_loaded_and_its_checks_equal_the_loaded_path(tmp_path):
    sys.path.insert(0, SUITE); import truth_store as T, common as C, run_stage as RS
    smi, pats, store = _small_store(tmp_path); folder = store / "t"; cnt = json.load(open(folder / "counts.json"))
    r0, c0, i0 = T.find_truth(str(store), smi, pats, lazy=True)
    assert isinstance(r0, np.ndarray) and not i0["lazy"]      # no fingerprint.json yet: the truth is loaded as before
    r = subprocess.run([sys.executable, os.path.join(SUITE, "truth_fingerprint.py"), "--truth-dir", str(store)], capture_output=True, text=True); assert r.returncode == 0, r.stdout + r.stderr
    lt, none, info = T.find_truth(str(store), smi, pats, lazy=True)
    assert isinstance(lt, T.LazyTruth) and none is None and info["lazy"] and lt.sha256 == cnt["sha256"] and lt.fingerprint == C.pairs_fingerprint(r0, c0)
    lr, lc = lt.load(); assert np.array_equal(lr, r0) and np.array_equal(lc, c0) and lr.dtype == np.int32
    # a cell that is not the stored truth (subset, other order) is not lazy and equals the rc2 path
    a = T.find_truth(str(store), smi[:3], pats[:2], lazy=True, cache=False); b = T.find_truth(str(store), smi[:3], pats[:2], lazy=False, cache=False)
    assert isinstance(a[0], np.ndarray) and np.array_equal(a[0], b[0]) and np.array_equal(a[1], b[1])
    # same verdicts and same SHA through the Checker, lazy or loaded; a wrong result is caught and its differences are printed
    ck_lazy = RS.Checker(lambda i: lt.load(), 1, known=lt.known()); ck_full = RS.Checker(lambda i: (r0, c0), 1)
    for rep in (0, 1):
        assert ck_lazy.check([(r0, c0)], rep, None) == ck_full.check([(r0, c0)], rep, None)
    assert ck_lazy.check([(r0, c0)], 0, None)[:2] == (True, cnt["sha256"])
    bad = [(r0[1:], c0[1:])]
    for rep in (0, 1):
        assert ck_lazy.check(bad, rep, None)[0] is False and ck_full.check(bad, rep, None)[0] is False
    d = ck_lazy.diff(bad, None); assert d == ck_full.diff(bad, None) and d["false_negatives"] == 1 and d["example_fn"]
    # R6 style cells (rounds) and an altered fingerprint.json fall back to loading
    fj = json.load(open(folder / "fingerprint.json")); fj["sha256"] = "0" * 64; json.dump(fj, open(folder / "fingerprint.json", "w"))
    assert isinstance(T.find_truth(str(store), smi, pats, lazy=True)[0], np.ndarray)


def test_memfix_fingerprint_script_refuses_pairs_that_do_not_match_counts_json(tmp_path):
    smi, pats, store = _small_store(tmp_path); folder = store / "t"; cnt = json.load(open(folder / "counts.json")); cnt["sha256"] = "1" * 64; json.dump(cnt, open(folder / "counts.json", "w"))
    r = subprocess.run([sys.executable, os.path.join(SUITE, "truth_fingerprint.py"), "--truth-dir", str(store)], capture_output=True, text=True)
    assert r.returncode == 1 and "MISMATCH" in r.stdout and not (folder / "fingerprint.json").exists()


def test_memfix_join_blocks_frees_each_block_and_equals_the_concatenation():
    sys.path.insert(0, SUITE); import arms as A
    rng = np.random.default_rng(3); blocks = [(rng.integers(0, 100, n).astype(np.int64), rng.integers(0, 50, n).astype(np.int32)) for n in (5, 0, 17, 3)]
    want = (np.concatenate([b[0] for b in blocks]).astype(np.int32), np.concatenate([b[1] for b in blocks]))
    r, c = A._join_blocks(blocks); assert blocks == [] and r.dtype == c.dtype == np.int32 and np.array_equal(r, want[0]) and np.array_equal(c, want[1])


def test_memfix_memory_snapshot_and_log(tmp_path):
    sys.path.insert(0, SUITE); import common as C
    s = C.mem_snapshot(); assert set(s) == {"rss_gib", "hwm_gib", "cg_anon_gib", "cg_file_gib", "cg_max_gib"}
    C.mem_log(str(tmp_path / "memory.jsonl"), "truth", cell="x"); l = json.loads(open(tmp_path / "memory.jsonl").read().splitlines()[0]); assert l["step"] == "truth" and l["cell"] == "x"
    C.release_memory()


def test_memfix_memory_snapshot_reads_cgroup_v2_and_v1(tmp_path, monkeypatch):
    sys.path.insert(0, SUITE); import common as C
    v2 = tmp_path / "v2"; v2.mkdir(); (v2 / "memory.stat").write_text("anon %d\nfile %d\n" % (3 * 2 ** 30, 2 ** 30)); (v2 / "memory.max").write_text(str(10 * 2 ** 30))
    monkeypatch.setenv("CS_CGROUP_ROOT", str(v2)); s = C.mem_snapshot(); assert (s["cg_anon_gib"], s["cg_file_gib"], s["cg_max_gib"]) == (3.0, 1.0, 10.0)
    (v2 / "memory.max").write_text("max"); assert C.mem_snapshot()["cg_max_gib"] is None
    v1 = tmp_path / "v1"; (v1 / "memory").mkdir(parents=True); (v1 / "memory" / "memory.stat").write_text("cache %d\nrss %d\ntotal_cache %d\ntotal_rss %d\n" % (1, 2, 2 ** 30, 5 * 2 ** 30)); (v1 / "memory" / "memory.limit_in_bytes").write_text(str(20 * 2 ** 30))
    monkeypatch.setenv("CS_CGROUP_ROOT", str(v1)); s = C.mem_snapshot(); assert (s["cg_anon_gib"], s["cg_file_gib"], s["cg_max_gib"]) == (5.0, 1.0, 20.0)
    (v1 / "memory" / "memory.limit_in_bytes").write_text("9223372036854771712"); assert C.mem_snapshot()["cg_max_gib"] is None


def test_memfix_memory_events_pressure(tmp_path, monkeypatch):
    sys.path.insert(0, SUITE); import common as C
    monkeypatch.setenv("CS_CGROUP_ROOT", str(tmp_path)); assert C.mem_events() is None and not C.mem_pressure(None, None)
    (tmp_path / "memory.events").write_text("low 0\nhigh 0\nmax 5\noom 0\noom_kill 0\n"); a = C.mem_events(); assert a["max"] == 5
    assert not C.mem_pressure(a, C.mem_events())
    (tmp_path / "memory.events").write_text("low 0\nhigh 0\nmax 6\noom 0\noom_kill 0\n"); assert not C.mem_pressure(a, C.mem_events()) and C.mem_event_rises(a, C.mem_events()) == (1, 0)
    (tmp_path / "memory.events").write_text("low 0\nhigh 0\nmax 6\noom 0\noom_kill 1\n"); assert C.mem_pressure(a, C.mem_events())


def test_memfix_identity_cell_with_repeated_molecules_is_recognised(tmp_path):
    import csv
    sys.path.insert(0, SUITE); import truth_store as T, common as C
    smi = ["CCO", "c1ccccc1O", "CCO", "CCN", "CC(=O)O", "CCN"]; pats = ["[OX2H]", "c", "C(=O)O", "[NX3]"]       # ChEMBL has repeated molecules
    m = tmp_path / "m.smi"; m.write_text("\n".join(smi) + "\n"); p = tmp_path / "p.csv"
    with open(p, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}; store = tmp_path / "store"
    r = subprocess.run([sys.executable, os.path.join(SUITE, "ground_truth.py"), "--smiles", str(m), "--patterns", str(p), "--out", str(store / "t"), "--part-size", "4", "--processes", "1"], capture_output=True, text=True, env=env); assert r.returncode == 0, r.stderr
    r = subprocess.run([sys.executable, os.path.join(SUITE, "truth_fingerprint.py"), "--truth-dir", str(store)], capture_output=True, text=True); assert r.returncode == 0, r.stdout + r.stderr
    lt, none, info = T.find_truth(str(store), smi, pats, lazy=True)
    assert isinstance(lt, T.LazyTruth) and info["lazy"], "a cell equal to the master (repeated molecules included) must take the identity path"
    rr, cc, info2 = T.find_truth(str(store), smi, pats, lazy=False); lr, lc = lt.load(); assert info2["lazy"] is False and np.array_equal(rr, lr) and np.array_equal(cc, lc)
    assert C.pairs_sha256(rr, cc) == json.load(open(store / "t" / "counts.json"))["sha256"]
    # a reordered cell is not the identity and still selects correctly
    a = T.find_truth(str(store), smi[::-1], pats, lazy=True, cache=False); assert isinstance(a[0], np.ndarray)


def _brute_selection(store_pairs, smi, mols_master, pats_master, cell_smi, cell_pats):
    """reference: the cell's pairs by plain Python from the master's hit matrix (hits depend on the SMILES text and the pattern text only)"""
    hits = {(m, p) for m, p in store_pairs}; mi = {s: i for i, s in reversed(list(enumerate(mols_master)))}; pi = {s: i for i, s in reversed(list(enumerate(pats_master)))}
    return sorted((j, k) for j, s in enumerate(cell_smi) for k, t in enumerate(cell_pats) if (mi[s], pi[t]) in hits)


def test_memfix_vectorised_selection_with_repeated_molecules_and_the_selection_cache(tmp_path, monkeypatch):
    monkeypatch.setenv("CS_SELECTION_CACHE_DIR", str(tmp_path / "cache")); monkeypatch.delenv("CS_RUN_DIR", raising=False)
    import csv
    sys.path.insert(0, SUITE); import truth_store as T, common as C
    master = ["CCO", "c1ccccc1O", "CCO", "CCN", "CC(=O)O", "CCN", "OCCO", "CCO"]; pats = ["[OX2H]", "c", "C(=O)O", "[NX3]", "[CX4]"]      # three copies of CCO, two of CCN
    m = tmp_path / "m.smi"; m.write_text("\n".join(master) + "\n"); p = tmp_path / "p.csv"
    with open(p, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}; store = tmp_path / "store"
    r = subprocess.run([sys.executable, os.path.join(SUITE, "ground_truth.py"), "--smiles", str(m), "--patterns", str(p), "--out", str(store / "t"), "--part-size", "3", "--processes", "1"], capture_output=True, text=True, env=env); assert r.returncode == 0, r.stderr
    z = np.load(store / "t" / "pairs.npz"); master_pairs = list(zip(z["rows"].tolist(), z["cols"].tolist()))
    cells = [(master[::-1], pats), (["CCO", "CCN", "CCO", "OCCO"], ["[NX3]", "[OX2H]", "[OX2H]"]), (["CCO", "CCO"], ["[CX4]"]), (["CCN"], ["[NX3]", "c"]), (master[2:6], pats[1:4])]
    for smi, cp in cells:
        want = _brute_selection(master_pairs, None, master, pats, smi, cp)
        for cache in (False, True, True):      # no cache, a miss that writes it, a hit
            rows, cols, info = T.find_truth(str(store), smi, cp, lazy=False, cache=cache)
            assert sorted(zip(rows.tolist(), cols.tolist())) == want and rows.dtype == np.int32, (smi, cp, cache, info)
        lt, none, info = T.find_truth(str(store), smi, cp, lazy=True); assert isinstance(lt, T.LazyTruth) and info["cache"] == "hit" and none is None
        lr, lc = lt.load(); assert sorted(zip(lr.tolist(), lc.tolist())) == want and lt.sha256 == C.pairs_sha256(lr, lc) and tuple(lt.fingerprint) == C.pairs_fingerprint(lr, lc)
        # rounds_parts on this selection equals selecting the round's columns directly
        import run_stage as RS
        part = RS.rounds_parts(lr, lc, [list(range(len(cp))), [0]], len(cp)); a, b = part(1); assert sorted(zip(a.tolist(), b.tolist())) == [(x, y) for x, y in want if y == 0]
    # the key changes with the master SHA, the molecule list and the pattern list; a damaged cache file is rebuilt
    k = lambda ms, sm, pt: T.selection_key("t", ms, sm, pt)
    assert len({k("a", ["CCO"], ["c"]), k("b", ["CCO"], ["c"]), k("a", ["CCN"], ["c"]), k("a", ["CCO"], ["[NX3]"]), k("a", ["CCO", "CCN"], ["c"])}) == 5
    smi, cp = cells[0]; key = T.selection_key("t", json.load(open(store / "t" / "counts.json"))["sha256"], smi, cp); f = tmp_path / "cache" / (key + ".npz"); assert f.exists() and not (store / "selections").exists()
    f.write_bytes(b"garbage"); rows, cols, info = T.find_truth(str(store), smi, cp, lazy=False); assert info["cache"] == "miss" and sorted(zip(rows.tolist(), cols.tolist())) == _brute_selection(master_pairs, None, master, pats, smi, cp)
    assert T.find_truth(str(store), smi, cp, lazy=False)[2]["cache"] == "hit"


def test_memfix_cgroup_events_and_cpu_for_v2_v1_and_missing(tmp_path, monkeypatch):
    sys.path.insert(0, SUITE); import common as C
    monkeypatch.setenv("CS_CGROUP_ROOT", str(tmp_path / "none")); assert C.mem_events() is None and C.cg_cpu() is None and C.cg_cpu_fields(None, None)["cg_cpu_src"] is None
    v2 = tmp_path / "v2"; v2.mkdir(); monkeypatch.setenv("CS_CGROUP_ROOT", str(v2))
    (v2 / "cpu.stat").write_text("usage_usec 3000000\nuser_usec 2000000\nsystem_usec 1000000\nnr_throttled 0\nthrottled_usec 0\n"); a = C.cg_cpu()
    (v2 / "cpu.stat").write_text("usage_usec 5500000\nuser_usec 3000000\nsystem_usec 2500000\nnr_throttled 0\nthrottled_usec 0\n"); f = C.cg_cpu_fields(a, C.cg_cpu())
    assert f == dict(cg_user_s=1.0, cg_system_s=1.5, cg_cpu_s=2.5, cg_cpu_src="v2")
    v1 = tmp_path / "v1"; (v1 / "memory").mkdir(parents=True); (v1 / "cpuacct").mkdir(); monkeypatch.setenv("CS_CGROUP_ROOT", str(v1))
    (v1 / "memory" / "memory.failcnt").write_text("4\n"); (v1 / "memory" / "memory.oom_control").write_text("oom_kill_disable 0\nunder_oom 0\noom_kill 2\n")
    e = C.mem_events(); assert e["max"] == 4 and e["oom_kill"] == 2
    (v1 / "memory" / "memory.failcnt").write_text("9\n"); assert not C.mem_pressure(e, C.mem_events()) and C.mem_event_rises(e, C.mem_events())[0] == 5
    tick = os.sysconf("SC_CLK_TCK")
    (v1 / "cpuacct" / "cpuacct.stat").write_text("user %d\nsystem %d\n" % (2 * tick, 1 * tick)); (v1 / "cpuacct" / "cpuacct.usage").write_text("3000000000\n"); a = C.cg_cpu()
    (v1 / "cpuacct" / "cpuacct.stat").write_text("user %d\nsystem %d\n" % (3 * tick, 3 * tick)); (v1 / "cpuacct" / "cpuacct.usage").write_text("6000000000\n"); f = C.cg_cpu_fields(a, C.cg_cpu())
    assert f == dict(cg_user_s=1.0, cg_system_s=2.0, cg_cpu_s=3.0, cg_cpu_src="v1")


def test_memfix_max_events_are_recorded_not_pressure_and_oom_is(tmp_path, monkeypatch):
    sys.path.insert(0, SUITE); import common as C
    v1 = tmp_path / "v1"; (v1 / "memory").mkdir(parents=True); monkeypatch.setenv("CS_CGROUP_ROOT", str(v1))
    (v1 / "memory" / "memory.failcnt").write_text("4\n"); (v1 / "memory" / "memory.oom_control").write_text("oom_kill 0\n"); a = C.mem_events()
    (v1 / "memory" / "memory.failcnt").write_text("9\n"); b = C.mem_events()
    assert C.mem_event_rises(a, b) == (5, 0) and not C.mem_pressure(a, b)      # a failcnt rise is recorded, not pressure (no re-run)
    (v1 / "memory" / "memory.oom_control").write_text("oom_kill 1\n"); c = C.mem_events()
    assert C.mem_event_rises(b, c) == (0, 1) and C.mem_pressure(b, c)
    v2 = tmp_path / "v2"; v2.mkdir(); monkeypatch.setenv("CS_CGROUP_ROOT", str(v2))
    (v2 / "memory.events").write_text("low 0\nhigh 1\nmax 5\noom 0\noom_kill 0\n"); a = C.mem_events(); (v2 / "memory.events").write_text("low 0\nhigh 2\nmax 8\noom 0\noom_kill 0\n")
    assert C.mem_event_rises(a, C.mem_events()) == (4, 0) and not C.mem_pressure(a, C.mem_events()) and C.mem_event_rises(None, a) == (None, None)


def test_memfix_selection_chunks_dropped_pair_and_cache_refusals(tmp_path, monkeypatch):
    import csv
    sys.path.insert(0, SUITE); import truth_store as T, common as C, run_stage as RS
    master = ["CCO", "c1ccccc1O", "CCO", "CCN", "CC(=O)O", "CCN", "OCCO", "CCO"]; pats = ["[OX2H]", "c", "C(=O)O", "[NX3]", "[CX4]"]
    m = tmp_path / "m.smi"; m.write_text("\n".join(master) + "\n"); p = tmp_path / "p.csv"
    with open(p, "w", newline="") as f:
        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}; store = tmp_path / "store"
    assert subprocess.run([sys.executable, os.path.join(SUITE, "ground_truth.py"), "--smiles", str(m), "--patterns", str(p), "--out", str(store / "t"), "--part-size", "3", "--processes", "1"], capture_output=True, text=True, env=env).returncode == 0
    z = np.load(store / "t" / "pairs.npz"); R, Cc = z["rows"].astype(np.int32), z["cols"].astype(np.int32)
    smi = ["CCO", "CCN", "CCO", "OCCO", "c1ccccc1O"]; cp = ["[OX2H]", "[NX3]", "[OX2H]", "c"]
    col = {x: i for i, x in enumerate(pats)}; keys = T.mol_keys(master); order = np.argsort(keys, kind="stable"); mrow = order[np.searchsorted(keys[order], T.mol_keys(smi))]; cidx = np.array([col[x] for x in cp], np.int64)
    ref = T.select_pairs(R, Cc, mrow, cidx, len(pats), len(master))
    for ch in (2, 3, 1 << 20):
        got = T.select_pairs(R, Cc, mrow, cidx, len(pats), len(master), chunk=ch); assert sorted(zip(*map(np.ndarray.tolist, got))) == sorted(zip(*map(np.ndarray.tolist, ref))), ch
    # a cached lazy truth with one pair dropped is caught by the check (false_negatives 1)
    monkeypatch.setenv("CS_SELECTION_CACHE_DIR", str(tmp_path / "cache"))
    lt, none, info = T.find_truth(str(store), smi, cp, lazy=True); assert info["cache"] == "miss" and info["cache_dir"] == str(tmp_path / "cache")
    r, c = lt.load(); ck = RS.Checker(lambda i: lt.load(), 1, known=lt.known())
    assert ck.check([(r, c)], 0, None)[0] and ck.check([(r, c)], 1, None)[0]
    bad = [(r[1:], c[1:])]; assert not ck.check(bad, 0, None)[0] and not ck.check(bad, 1, None)[0] and ck.diff(bad, None)["false_negatives"] == 1
    # refusals: a cache folder under the truth folder, or one that cannot be written, runs uncached
    for d in (store / "t" / "sel", tmp_path / "blocked" / "x"):
        if d.parent.name == "blocked": (tmp_path / "blocked").write_text("a file, not a folder")
        monkeypatch.setenv("CS_SELECTION_CACHE_DIR", str(d)); rr, cc, info = T.find_truth(str(store), smi, cp, lazy=True)
        assert info["cache"] == "off" and isinstance(rr, np.ndarray) and not d.exists()
    monkeypatch.delenv("CS_SELECTION_CACHE_DIR"); monkeypatch.delenv("CS_RUN_DIR", raising=False); assert T.find_truth(str(store), smi, cp, lazy=True)[2]["cache"] == "off"


def test_memfix_summary_flags_limit_hits_only_near_the_limit(tmp_path):
    sys.path.insert(0, SUITE); import run_stage as RS, common as C
    def row(rep, hit, share, wall): return dict(kind="repeat", cell="c", arm="a", rep=rep, wall_s=wall, ok=True, sha256="x", flagged=False, mem_max_events=hit, mem_oom_events=0, anon_gib_after_run=share * 100.0, mem_limit_gib=100.0, info={})
    for name, share, want in (("near", 0.95, True), ("far", 0.5, False)):
        d = tmp_path / name; d.mkdir()
        for r in (row(1, 0, 0.4, 1.0), row(2, 3, share, 5.0), row(3, 0, 0.4, 1.2)): C.jsonl_append(str(d / "results.jsonl"), r)
        s = RS.summarize(str(d))[0]
        assert s["n_rep_limit_hits"] == 1 and s["memory_pressure"] is want and abs(s["max_anon_share"] - max(share, 0.4)) < 1e-9 and s["median_without_max_events_s"] == 1.1 and s["median_s"] == 1.2


def test_memory_modes_default_trim_fresh_give_the_same_pairs_and_fields(tmp_path):
    outs = {}
    for mode, extra in (("default", ()), ("trim", ("--trim-after-run",)), ("fresh", ("--fresh-arm",))):
        outs[mode] = tmp_path / mode; r = run_stage(outs[mode], *extra); assert r.returncode == 0, mode + r.stderr[-600:]
    rows = lambda d: sorted(((r["cell"], r["arm"], r["rep"]), r["sha256"], r["fingerprint"], r["n_pairs"], r["memory_mode"]) for r in map(json.loads, open(d / "results.jsonl")) if r.get("kind") == "repeat")
    strip = lambda rs: [x[:4] for x in rs]
    assert strip(rows(outs["default"])) == strip(rows(outs["trim"])) == strip(rows(outs["fresh"])) and len(rows(outs["default"])) == 6
    assert {x[4] for x in rows(outs["default"])} == {"default"} and {x[4] for x in rows(outs["trim"])} == {"trim"} and {x[4] for x in rows(outs["fresh"])} == {"fresh"}
    steps = lambda d: [json.loads(l)["step"] for l in open(d / "memory.jsonl")]
    f, t, d = steps(outs["fresh"]), steps(outs["trim"]), steps(outs["default"])
    assert f.count("prepared") == f.count("primed") == f.count("closed") == 6 and "primed" not in d + t and "closed" not in d + t and t.count("trimmed") == 6 and "trimmed" not in d + f
    fr = [json.loads(l) for l in open(outs["fresh"] / "results.jsonl") if '"repeat"' in l]; assert all(r["prime_s"] is not None and r["prime_fallback"] is not None for r in fr)
    assert json.load(open(outs["fresh"] / "summary.json"))["cells"] and "fresh" in open(outs["fresh"] / "summary.csv").read()


def test_trim_alternate_trims_after_odd_repeats_and_labels_the_start_state(tmp_path):
    d = tmp_path / "alt"; r = run_stage(d, "--trim-alternate"); assert r.returncode == 0, r.stderr[-600:]
    rows = [json.loads(l) for l in open(d / "results.jsonl")]; rows = [x for x in rows if x.get("kind") == "repeat"]   # in execution order
    prev_odd = False
    for x in rows:
        assert x["memory_mode"] == ("alt_trimmed_start" if prev_odd else "alt_untrimmed_start"), (x["arm"], x["rep"], x["memory_mode"]); prev_odd = x["rep"] % 2 == 1
    t = [(json.loads(l)["arm"], json.loads(l)["rep"]) for l in open(d / "memory.jsonl") if json.loads(l)["step"] == "trimmed"]; assert len(t) == 2 * 1 and all(rep % 2 == 1 for _, rep in t) and {x["memory_mode"] for x in rows} == {"alt_trimmed_start", "alt_untrimmed_start"}

# ---- rc3 item 5/6: nvMolKit acceptance probe once, binary molecule cache (both outside match_s) --------------------------------------------------------------------------------
def _nvr():
    sys.path.insert(0, SUITE)
    import importlib; return importlib.import_module("nvmolkit_run")


def _fake_match(rejected_texts):
    """stands in for hasSubstructMatch: raises (for the whole call) when any query of the call is one nvMolKit would reject"""
    from rdkit import Chem
    def match(mols, qs):
        for q in qs:
            if q.GetProp("t") in rejected_texts: raise RuntimeError("query not supported")
        return np.zeros((len(mols), len(qs)), bool)
    return match


def _queries(texts):
    from rdkit import Chem
    out = []
    for t in texts:
        q = Chem.MolFromSmarts(t)
        if q is not None: q.SetProp("t", t); out.append(q)
    return out


@pytest.mark.parametrize("k", [0, 1, 7, 30, 1155])
def test_batched_probe_equals_the_per_pattern_probe_on_the_1155_list(smarts_1155, k):
    from rdkit import Chem
    R = _nvr(); qs = _queries(smarts_1155); texts = [q.GetProp("t") for q in qs]
    rng = np.random.default_rng(42); rej = set(rng.choice(texts, size=min(k, len(texts)), replace=False).tolist()) if k else set()
    m = _fake_match(rej); probe = [Chem.MolFromSmiles("CCO")] * 5
    ref = R.probe_per_pattern(m, probe, qs); got = R.probe_batched(m, probe, qs)
    assert got == ref and len(ref) == len(set(range(len(qs))) - {i for i, t in enumerate(texts) if t in rej})
    assert R.probe_batched(m, probe, []) == [] and R.probe_batched(m, probe, qs[:1]) == R.probe_per_pattern(m, probe, qs[:1])


def test_batched_probe_equals_the_per_pattern_probe_on_edge_cases_and_a_fuzz_sample():
    from rdkit import Chem
    R = _nvr(); edge = ["[#6]", "[$([#6]-[#8])]", "[#6;R2]", "[H]", "[2H]", "[#6]~[#7]", "C(=O)[O,N;!$(*C)]", "[!#1]", "*", "[+,-]", "[R0]", "[#6]1~[#6]~[#6]~[#6]~[#6]~[#6]1"]
    fz = os.path.join(ROOT, "research", "results", "exp-004", "fuzz", "patterns.tsv.gz")
    fuzz = []
    if os.path.exists(fz):
        import gzip, csv as _csv
        rows = _csv.DictReader(gzip.open(fz, "rt"), delimiter="\t"); fuzz = [r["smarts"] for _, r in zip(range(2000), rows)]
    for texts in (edge, fuzz or edge * 50):
        qs = _queries(texts); tx = [q.GetProp("t") for q in qs]
        rej = {t for i, t in enumerate(tx) if (i * 2654435761) % 11 == 0}
        m = _fake_match(rej); probe = [Chem.MolFromSmiles("c1ccccc1O")] * 3
        assert R.probe_batched(m, probe, qs) == R.probe_per_pattern(m, probe, qs)
    qs = _queries(edge); assert R.probe_batched(_fake_match({q.GetProp("t") for q in qs}), [Chem.MolFromSmiles("C")], qs) == []   # everything rejected


def test_batched_probe_uses_few_calls_when_nothing_is_rejected(smarts_1155):
    R = _nvr(); qs = _queries(smarts_1155); calls = []
    def m(mols, ql): calls.append(len(ql)); return None
    assert R.probe_batched(m, [None], qs) == list(range(len(qs))) and calls == [len(qs)]


def test_answered_cache_key_store_load_and_a_damaged_cache(tmp_path):
    R = _nvr(); pats = ["[#6]", "[#7]", "[#8]"]; ps = ["CCO", "CCN"]
    h = R.answered_key(pats, ps)
    assert h != R.answered_key(pats[::-1], ps) and h != R.answered_key(pats + ["[#9]"], ps) and h != R.answered_key(pats, ps[::-1]) and h != R.answered_key(pats, ps + ["C"])
    assert R.answered_load(str(tmp_path), "0.8.0", h, 3) is None and R.answered_load("", "0.8.0", h, 3) is None
    R.answered_store(str(tmp_path), "0.8.0", h, 3, np.array([0, 2]), 2)
    assert R.answered_load(str(tmp_path), "0.8.0", h, 3).tolist() == [0, 2] and R.answered_load(str(tmp_path), "0.7.0", h, 3) is None   # per version
    assert R.answered_load(str(tmp_path), "0.8.0", h, 4) is None                                                                   # other pattern count
    meta = json.load(open(next(tmp_path.glob("0.8.0__*.json")))); assert meta["n_accepted"] == 2 and meta["n_rejected"] == 1 and meta["rejected_indices"] == [1] and meta["h"] == h
    npy = next(tmp_path.glob("0.8.0__*.npy")); data = npy.read_bytes()
    npy.write_bytes(data[:-3]); assert R.answered_load(str(tmp_path), "0.8.0", h, 3) is None                                          # truncated
    np.save(npy, np.array([0, 1])); assert R.answered_load(str(tmp_path), "0.8.0", h, 3) is None                                       # other content, meta hash differs
    next(tmp_path.glob("0.8.0__*.json")).write_text("{"); assert R.answered_load(str(tmp_path), "0.8.0", h, 3) is None                   # damaged meta
    R.answered_store(str(tmp_path), "0.8.0", h, 3, np.array([1]), 2); assert R.answered_load(str(tmp_path), "0.8.0", h, 3).tolist() == [1]   # rebuilt


def _sample_smiles(n=300):
    p = os.path.join(ROOT, "tests", "data", "chembl36_sample1000.smi")
    return [l.split()[0] for l in open(p) if l.strip() and not l.startswith("#")][:n] + ["not_a_smiles", "C1CC"]      # two unparsable lines


def test_molecule_cache_equals_the_parse_hits_included(tmp_path, smarts_1155):
    from rdkit import Chem
    R = _nvr(); smi = _sample_smiles(); cdir = str(tmp_path / "mc")
    ok0, m0, how0 = R.load_molecules(smi, "", Chem.rdBase.rdkitVersion, "0.8.0"); assert how0 == "off" and len(ok0) == len(smi) - 2
    ok1, m1, how1 = R.load_molecules(smi, cdir, Chem.rdBase.rdkitVersion, "0.8.0", procs=2); assert how1 == "built"
    ok2, m2, how2 = R.load_molecules(smi, cdir, Chem.rdBase.rdkitVersion, "0.8.0"); assert how2 == "hit"
    assert ok0 == ok1 == ok2
    for a, b, c in zip(m0, m1, m2): assert a.ToBinary() == b.ToBinary() == c.ToBinary() and Chem.MolToSmiles(a) == Chem.MolToSmiles(c) and a.GetRingInfo().NumRings() == c.GetRingInfo().NumRings()
    qs = _queries(smarts_1155[:150])
    hits = lambda ms: np.array([[m.HasSubstructMatch(q) for q in qs] for m in ms])
    assert (hits(m0[:60]) == hits(m2[:60])).all()                       # the same hits with and without the cache


def test_molecule_cache_key_changes_and_a_damaged_cache_is_rebuilt(tmp_path):
    R = _nvr(); smi = _sample_smiles(60); k = R.mol_cache_key(smi, "2026.03.6", "0.8.0")
    assert len({k, R.mol_cache_key(smi[:-1], "2026.03.6", "0.8.0"), R.mol_cache_key(smi[::-1], "2026.03.6", "0.8.0"), R.mol_cache_key(smi, "2026.03.5", "0.8.0"), R.mol_cache_key(smi, "2026.03.6", "0.7.0")}) == 5
    cdir = str(tmp_path / "mc"); ok, ms, how = R.load_molecules(smi, cdir, "2026.03.6", "0.8.0"); assert how == "built"
    d = os.path.join(cdir, k); blobs = os.path.join(d, "blobs.bin"); b = bytearray(open(blobs, "rb").read()); b[10] ^= 0xFF; open(blobs, "wb").write(bytes(b))
    ok2, ms2, how2 = R.load_molecules(smi, cdir, "2026.03.6", "0.8.0"); assert how2 == "rebuilt" and ok2 == ok and [m.ToBinary() for m in ms2] == [m.ToBinary() for m in ms]
    os.remove(os.path.join(d, "meta.json")); assert R.load_molecules(smi, cdir, "2026.03.6", "0.8.0")[2] == "rebuilt"


def test_molecule_cache_build_stops_on_one_mismatch(tmp_path, monkeypatch):
    R = _nvr(); smi = _sample_smiles(40); n = []
    real = R._signature
    def odd(m): n.append(1); return real(m) if len(n) % 2 else ("different",)
    monkeypatch.setattr(R, "_signature", odd)
    with pytest.raises(ValueError, match="differ"): R.load_molecules(smi, str(tmp_path / "mc"), "2026.03.6", "0.8.0", procs=1)
    assert not any(p.is_dir() and not p.name.startswith(".") and "tmp_" not in p.name for p in (tmp_path / "mc").iterdir())      # no cache was written


NVMK = [os.environ.get("CS_NVMOLKIT_0_8_0_PYTHON"), os.environ.get("CS_NVMOLKIT_0_7_0_PYTHON")]


@pytest.mark.skipif(not any(NVMK), reason="no nvMolKit environment (CS_NVMOLKIT_*_PYTHON): the pod-side equality checks run there")
def test_nvmolkit_cache_and_probe_equal_the_plain_run(tmp_path, smarts_1155):
    import csv as _csv
    py = next(p for p in NVMK if p); smi = tmp_path / "m.smi"; smi.write_text("\n".join(_sample_smiles(120)) + "\n")
    pc = tmp_path / "p.csv"
    with open(pc, "w", newline="") as fh:
        w = _csv.writer(fh); w.writerow(["smarts"]); [w.writerow([x]) for x in smarts_1155[:80]]
    def run(out, *extra): r = subprocess.run([py, os.path.join(SUITE, "nvmolkit_run.py"), "--smiles", str(smi), "--patterns", str(pc), "--out", str(out), *extra], capture_output=True, text=True); assert r.returncode == 0, r.stderr[-800:]; return json.load(open(out / "info.json")), np.load(out / "pairs.npz"), np.load(out / "answered.npy")
    i0, z0, a0 = run(tmp_path / "plain"); c = str(tmp_path / "c")
    i1, z1, a1 = run(tmp_path / "first", "--answered-cache", c + "/a", "--mol-cache", c + "/m"); i2, z2, a2 = run(tmp_path / "second", "--answered-cache", c + "/a", "--mol-cache", c + "/m")
    assert not i1["probe_cached"] and i2["probe_cached"] and i1["mol_cache"] == "built" and i2["mol_cache"] == "hit" and i2["threads_seen"] >= 1
    for z, a in ((z1, a1), (z2, a2)): assert (z["rows"] == z0["rows"]).all() and (z["cols"] == z0["cols"]).all() and (a == a0).all()
    r = subprocess.run([py, os.path.join(SUITE, "nvmolkit_run.py"), "--smiles", str(smi), "--patterns", str(pc), "--out", str(tmp_path / "chk"), "--probe-check"], capture_output=True, text=True); assert r.returncode == 0, r.stdout[-500:]


def test_nvmolkit_cache_switches(monkeypatch, tmp_path):
    sys.path.insert(0, SUITE); sys.path.insert(0, os.path.join(ROOT, "python")); import importlib; A = importlib.import_module("arms")
    monkeypatch.setenv("CS_NVMK_CACHE_DIR", str(tmp_path)); [monkeypatch.delenv(k, raising=False) for k in ("CS_NVMK_CACHE", "CS_NVMK_MOL_CACHE")]
    both = A.nvmk_cache_args(4); assert "--answered-cache" in both and "--mol-cache" in both and both[both.index("--cache-procs") + 1] == "4" and both[1].startswith(str(tmp_path))
    assert A.nvmk_cache_args(4, mols=False) == both[:2]                                     # the probe-only call never gets the molecule cache
    monkeypatch.setenv("CS_NVMK_MOL_CACHE", "off"); only = A.nvmk_cache_args(4); assert only == both[:2]   # probe cache yes, molecule cache no
    monkeypatch.setenv("CS_NVMK_CACHE", "off"); assert A.nvmk_cache_args(4) == []           # both off
    monkeypatch.delenv("CS_NVMK_MOL_CACHE"); assert A.nvmk_cache_args(4) == []
