"""R8 audit_fuzz on the subset, without touching the frozen bundle: writes, into the run's output folder, a pattern list and copies of datasets.json and stages.json.

On the pod (read-only data folder; nothing is written there):
  python make_overlay.py --data-dir DIR(with fuzz/fuzz_patterns.csv) --configs BUNDLE/experiments/runpod_suite/configs --out OUT [--ids ids.txt --uniform-ids uniform_ids.txt]
Writes in OUT: fuzz_audit_subset.txt (SMARTS lines of the fuzz_patterns.csv rows whose exp004_id is in ids.txt, ascending id; 12,635 expected), row_flags.csv (row, exp004_id, in_uniform, in_targeted),
datasets.json and stages.json (copies; the only differences: pattern set `fuzz_audit_subset` added, audit_fuzz.patterns = fuzz_audit_subset), overlay.diff, overlay_info.json (counts, sha256s, this tool's inputs).
The list path in the config copy is relative to the bundle root (configs/../../..), not absolute and not data_relative (the data folder is read-only on the pods).
Self-test on the pod before R8: --selftest also resolves the pattern set with the bundle's own resolve_patterns (12,635 patterns, recorded SHA-256) and, with --dry-run-stage, runs
run_stage.py --dry-run --stage R8 --cells audit_fuzz with both copies (output in OUT/dryrun).
Run: run_stage.py ... --datasets-config OUT/datasets.json --stages-config OUT/stages.json. Rates come from the uniform rows only (in_uniform); the targeted rows (in_targeted and not in_uniform) are reported separately."""
import argparse, csv, difflib, hashlib, json, os, re, sys

HERE = os.path.dirname(os.path.abspath(__file__))


def read_ids(p):
    return [int(l) for l in open(p).read().split("\n") if l.strip() and not l.startswith("#")]


def sha_lines(pats):
    return hashlib.sha256("".join(p + "\n" for p in pats).encode()).hexdigest()


def sha_file(p):
    return hashlib.sha256(open(p, "rb").read()).hexdigest()


def overlay(datasets_text, stages_text, list_path, n, sha):
    """the two configs with the subset set added; asserts that each replacement happened exactly once"""
    i = datasets_text.index('"fuzz_100k": {'); j = datasets_text.index("\n  },\n", i) + len("\n  },\n")   # end of the fuzz_100k block (same indentation as its siblings)
    block = ('  "fuzz_audit_subset": {\n   "list": %s,\n   "n": %d,\n   "sha256": "%s",\n   "note": "R8 audit subset: 10,000 uniform fuzz patterns (seed 42) plus the exp-004 nvMolKit-disagreeing patterns (experiments/splits/fuzz_audit_subset/); list written by make_overlay.py"\n  },\n'
             % (json.dumps(list_path), n, sha))
    d2 = datasets_text[:j] + block + datasets_text[j:]
    k = stages_text.index('"id": "audit_fuzz"'); m = stages_text.index('"patterns": "fuzz_100k"', k)
    s2 = stages_text[:m] + '"patterns": "fuzz_audit_subset"' + stages_text[m + len('"patterns": "fuzz_100k"'):]
    return d2, s2


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--data-dir", required=True); ap.add_argument("--configs", required=True); ap.add_argument("--out", required=True)
    ap.add_argument("--ids", default=os.path.join(HERE, "ids.txt")); ap.add_argument("--uniform-ids", default=os.path.join(HERE, "uniform_ids.txt")); ap.add_argument("--expect", type=int, default=12635)
    ap.add_argument("--selftest", action="store_true"); ap.add_argument("--dry-run-stage", action="store_true")
    a = ap.parse_args(); os.makedirs(a.out, exist_ok=True)
    ids, uni = read_ids(a.ids), set(read_ids(a.uniform_ids))
    man = json.load(open(os.path.join(HERE, "manifest.json")))["sha256"]
    for f, k in ((a.ids, "ids"), (a.uniform_ids, "uniform_ids")):
        if sha_file(f) != man[k]: sys.exit("%s differs from manifest.json (%s)" % (f, k))
    rows = {int(r["exp004_id"]): r["smarts"] for r in csv.DictReader(open(os.path.join(a.data_dir, "fuzz", "fuzz_patterns.csv")))}
    miss = [i for i in ids if i not in rows]
    if miss: sys.exit("%d subset ids are not in fuzz_patterns.csv (first: %s)" % (len(miss), miss[:5]))
    order = sorted(ids); pats = [rows[i] for i in order]
    if len(pats) != a.expect: sys.exit("expected %d patterns, found %d" % (a.expect, len(pats)))
    if len(set(pats)) != len(pats): sys.exit("duplicate SMARTS text in the subset (selection by text would be ambiguous)")
    root = os.path.abspath(os.path.join(a.configs, "..", "..", ".."))   # the bundle root (resolve_patterns joins a list path that is not data_relative with it)
    lp = os.path.abspath(os.path.join(a.out, "fuzz_audit_subset.txt")); open(lp, "w").write("".join(p + "\n" for p in pats))
    rel = os.path.relpath(lp, root); assert os.path.samefile(os.path.join(root, rel), lp), "relative list path does not lead to the list"
    # in_targeted is true for the 2,935 exp-004 disagreeing ids (300 of them are also in the uniform draw)
    dis = set(read_ids(os.path.join(HERE, "disagreeing_ids.txt")))
    with open(os.path.join(a.out, "row_flags.csv"), "w", newline="") as f:
        w = csv.writer(f); w.writerow(["row", "exp004_id", "in_uniform", "in_targeted"]); [w.writerow([k, i, int(i in uni), int(i in dis)]) for k, i in enumerate(order)]
    sha = sha_lines(pats); dt = open(os.path.join(a.configs, "datasets.json")).read(); st = open(os.path.join(a.configs, "stages.json")).read()
    d2, s2 = overlay(dt, st, rel, len(pats), sha)
    jd, js = json.loads(d2), json.loads(s2); od, os_ = json.loads(dt), json.loads(st)
    added = jd["pattern_sets"].pop("fuzz_audit_subset")
    assert jd == od, "datasets.json differs beyond the added pattern set"
    def audit(x):
        found = []
        def walk(o):
            if isinstance(o, dict):
                if o.get("id") == "audit_fuzz": found.append(o)
                [walk(v) for v in o.values()]
            elif isinstance(o, list): [walk(v) for v in o]
        walk(x); assert len(found) == 1; return found[0]
    ca = audit(js); assert ca["patterns"] == "fuzz_audit_subset"; ca["patterns"] = "fuzz_100k"; assert js == os_, "stages.json differs beyond audit_fuzz.patterns"
    open(os.path.join(a.out, "datasets.json"), "w").write(d2); open(os.path.join(a.out, "stages.json"), "w").write(s2)
    diff = "".join(list(difflib.unified_diff(dt.splitlines(True), d2.splitlines(True), "bundle/datasets.json", "overlay/datasets.json")) + list(difflib.unified_diff(st.splitlines(True), s2.splitlines(True), "bundle/stages.json", "overlay/stages.json")))
    open(os.path.join(a.out, "overlay.diff"), "w").write(diff)
    info = dict(list_path_in_config=rel, bundle_root_of_the_run=root, list_file=lp, n=len(pats), n_uniform_rows=sum(1 for i in order if i in uni), n_targeted=sum(1 for i in order if i in dis), n_targeted_only=sum(1 for i in order if i not in uni), list_sha256=sha, datasets_sha256=sha_file(os.path.join(a.out, "datasets.json")),
                stages_sha256=sha_file(os.path.join(a.out, "stages.json")), bundle_datasets_sha256=hashlib.sha256(dt.encode()).hexdigest(), bundle_stages_sha256=hashlib.sha256(st.encode()).hexdigest(), manifest_sha256=man)
    json.dump(info, open(os.path.join(a.out, "overlay_info.json"), "w"), indent=1); print(json.dumps(info, indent=1))
    if a.selftest: selftest(root, a.out, a.data_dir, sha, len(pats), a.dry_run_stage)


def selftest(root, out, data_dir, sha, n, dry):
    """the bundle's own resolve_patterns on the copy returns n patterns with the recorded SHA-256; optionally the stage's dry run with both copies"""
    import subprocess
    sys.path.insert(0, os.path.join(root, "experiments", "runpod_suite")); import common as C
    ps = json.load(open(os.path.join(out, "datasets.json")))["pattern_sets"]["fuzz_audit_subset"]
    pats = C.resolve_patterns(ps, data_dir); assert len(pats) == n and C.lines_sha256(pats) == sha, "resolve_patterns on the copy does not return the recorded list"
    res = dict(resolved=len(pats), sha256=sha, ok=True)
    if dry:
        d = os.path.join(out, "dryrun"); os.makedirs(d, exist_ok=True)
        r = subprocess.run([sys.executable, os.path.join(root, "experiments", "runpod_suite", "run_stage.py"), "--dry-run", "--stage", "R8", "--cells", "audit_fuzz", "--out", d,
                            "--stages-config", os.path.join(out, "stages.json"), "--datasets-config", os.path.join(out, "datasets.json"), "--data-dir", data_dir], capture_output=True, text=True)
        open(os.path.join(d, "dryrun.log"), "w").write(r.stdout + "\n--- stderr ---\n" + r.stderr); res["dry_run_exit"] = r.returncode; res["ok"] = res["ok"] and r.returncode == 0
    json.dump(res, open(os.path.join(out, "selftest.json"), "w"), indent=1); print("selftest:", json.dumps(res))
    if not res["ok"]: sys.exit("selftest failed (see %s)" % out)


if __name__ == "__main__":
    main()
