#!/usr/bin/env python
"""Make the RDKit ground truth once, on the CPU pod, and check that every cell of the stages is covered by it.
  make_truth.py --out TRUTH_DIR --data-dir DATA [--jobs name,name] [--max-mols N --max-patterns M]    run the jobs of configs/truth_jobs.json (ground_truth.py: resumable parts)
  make_truth.py --out TRUTH_DIR --data-dir DATA --cover [--stages R1,...]                              check every cell of the stages against the stored truth; exit 1 with the list of cells that are not covered
  make_truth.py --out TRUTH_DIR --data-dir DATA --check-selection                                      a direct run of ground_truth.py on 2,000 molecules for every column and row selection must equal the selection
--max-mols / --max-patterns cap every dataset and pattern list (a rehearsal on the first rows of the real files; the same caps go to run_stage.py)."""
import argparse, json, os, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import common as C, run_stage as RS, truth_store as T  # noqa: E402


def cells(stages_cfg, only=None):
    for st, v in stages_cfg.items():
        if st.startswith("_") or (only and st not in only): continue
        for c in v.get("cells", []):
            if not c.get("harness"): yield st, c      # the R4 harness cells compare digests among arms and need no truth


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--out", required=True); ap.add_argument("--data-dir", default=C.DATA); ap.add_argument("--jobs", default=""); ap.add_argument("--cover", action="store_true")
    ap.add_argument("--check-selection", action="store_true"); ap.add_argument("--stages", default=""); ap.add_argument("--max-mols", type=int, default=0); ap.add_argument("--max-patterns", type=int, default=0)
    ap.add_argument("--processes", type=int, default=0); ap.add_argument("--part-size", type=int, default=100_000)
    ap.add_argument("--datasets-config", default=os.path.join(HERE, "configs", "datasets.json")); ap.add_argument("--stages-config", default=os.path.join(HERE, "configs", "stages.json")); a = ap.parse_args()
    C.CAP_MOLS, C.CAP_PATS = a.max_mols, a.max_patterns; os.makedirs(a.out, exist_ok=True); C.OUT = a.out
    dcfg = json.load(open(a.datasets_config)); scfg = json.load(open(a.stages_config)); rc = 0
    if a.cover or a.check_selection:
        only = set(a.stages.split(",")) if a.stages else None; seen = set(); bad = []
        for st, c in cells(scfg, only):
            key = (c["dataset"], c["patterns"], c.get("n_mols"))
            if key in seen: continue
            seen.add(key); smi, pats, _, _ = RS.load_inputs(c, dcfg, False, a.data_dir)
            try:
                r, cc, info = T.find_truth(a.out, smi, pats, cache=False)
                print("covered %-9s %-26s %-12s by %s (%d pairs)" % (st, c["dataset"] + " x " + c["patterns"], c.get("n_mols") or "all", info["folder"], len(r)))
                if a.check_selection:
                    n = min(2000, len(smi)); tmp = os.path.join(a.out, "_check", "%s__%s" % (c["dataset"], c["patterns"])); os.makedirs(tmp, exist_ok=True)
                    open(os.path.join(tmp, "m.smi"), "w").write("\n".join(smi[:n]) + "\n"); pp = os.path.join(tmp, "p.csv")
                    import csv
                    with open(pp, "w", newline="") as f:
                        w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
                    env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}
                    subprocess.run([sys.executable, os.path.join(HERE, "ground_truth.py"), "--smiles", os.path.join(tmp, "m.smi"), "--patterns", pp, "--out", os.path.join(tmp, "direct")], check=True, env=env, capture_output=True)
                    z = np.load(os.path.join(tmp, "direct", "pairs.npz")); k = r < n
                    if not (np.array_equal(z["rows"].astype(np.int64), r[k]) and np.array_equal(z["cols"].astype(np.int64), cc[k])): bad.append("selection differs from a direct run: %s" % (key,)); print("  SELECTION DIFFERS")
                    else: print("  selection equals a direct run on the first %d molecules" % n)
            except T.TruthMissing as e:
                bad.append("%s %s: %s" % (st, key, str(e)[:300])); print("NOT COVERED", st, key)
        sys.exit(1 if bad else 0)
    names = a.jobs.split(",") if a.jobs else None
    for j in json.load(open(os.path.join(HERE, "configs", "truth_jobs.json")))["jobs"]:
        if names and j["name"] not in names: continue
        smi, pats, _, _ = RS.load_inputs(dict(dataset=j["dataset"], patterns=j["patterns"]), dcfg, False, a.data_dir)
        d = os.path.join(a.out, j["name"])
        if os.path.exists(os.path.join(d, "pairs.npz")): print("%s: done" % j["name"]); continue
        os.makedirs(d, exist_ok=True); open(os.path.join(d, "mols.smi"), "w").write("\n".join(smi) + "\n")
        pp = os.path.join(d, "patterns_in.csv")
        import csv
        with open(pp, "w", newline="") as f:
            w = csv.writer(f); w.writerow(["smarts"]); [w.writerow([x]) for x in pats]
        cmd = [sys.executable, os.path.join(HERE, "ground_truth.py"), "--smiles", os.path.join(d, "mols.smi"), "--patterns", pp, "--out", d, "--part-size", str(a.part_size)] + (["--processes", str(a.processes)] if a.processes else [])
        env = {k: v for k, v in os.environ.items() if k != "PYTHONPATH"}; print("+", j["name"], len(smi), "molecules x", len(pats), "patterns", flush=True)
        r = subprocess.run(cmd, env=env)
        if r.returncode: print("ground truth failed: %s" % j["name"]); rc = 1; continue
        os.remove(os.path.join(d, "mols.smi")); os.remove(pp)      # the molecules are in the data files; the truth folder keeps their keys and its pattern list
    sys.exit(rc)


if __name__ == "__main__":
    main()
