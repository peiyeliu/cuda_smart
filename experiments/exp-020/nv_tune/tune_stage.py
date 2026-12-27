"""nvMolKit tuning wrapper (exp-020, review 2026-12-21): runs experiments/runpod_suite/tune.py (untouched) on a chosen subset of NV_GRID and records, for every check,
{arm, config, stage, rep, n_pairs, fingerprint, fp, fn} in nv_fingerprints.jsonl beside the output (after the timed run, outside the clock).

usage: tune_stage.py --stage N ALGS BATCHES APIS -- <tune.py arguments>      e.g.  --stage 1 dfs,gsi 4096 raw,lib -- --out DIR/tuned.json --arms nvmolkit_0.7.0 ...
The suite folder is CS_SUITE_DIR (default: ../../runpod_suite of this file). It also writes DIR/STAGE.txt (stage, grid, wrapper commit if CS_WRAPPER_COMMIT is set, sha256 of this file, molecule-cache setting).
Rep numbering: 0 = the warm-up run of a configuration, 1.. = timed repeats. tune.py checks every run (also the warm-up) against the truth by SHA-256 (rep 0 path of Checker.check); the fingerprint is taken here from the same parts."""
import hashlib, json, os, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
SUITE = os.environ.get("CS_SUITE_DIR") or os.path.normpath(os.path.join(HERE, "..", "..", "runpod_suite"))


def main(argv):
    if len(argv) < 6 or argv[0] != "--stage" or argv[5] != "--":
        sys.exit(__doc__)
    stage = int(argv[1]); algs, bats, apis = [x.split(",") for x in argv[2:5]]; rest = argv[6:]
    sys.path.insert(0, SUITE)
    import tune
    import common as C
    out = os.path.abspath(rest[rest.index("--out") + 1]); outdir = os.path.dirname(out); os.makedirs(outdir, exist_ok=True)
    tune.NV_GRID = dict(algorithm=tuple(algs), batch=tuple(int(b) for b in bats), api=tuple(apis))
    cur = dict(arm=None, cfg=None, rep=0); fpf = os.path.join(outdir, "nv_fingerprints.jsonl")
    orig_make, orig_check, orig_jsonl = tune.A.make_arm, tune.Checker.check, C.jsonl_append

    def make_arm(arm, ctx):   # a new configuration: the repeat counter starts at the warm-up
        cur.update(arm=arm, cfg=dict((ctx.get("tuned") or {}).get(arm) or {}), rep=0); return orig_make(arm, ctx)

    def check(self, parts, rep, answered):
        res = orig_check(self, parts, rep, answered)
        fp = C.combine_fingerprints([C.pairs_fingerprint(r, c) for r, c in parts]); d = self.diff(parts, answered)
        C.jsonl_append(fpf, dict(arm=cur["arm"], config=cur["cfg"], stage=stage, rep=cur["rep"], n_pairs=int(fp[0]), fingerprint=[int(x) for x in fp],
                                 fp=int(d["false_positives"]), fn=int(d["false_negatives"]), at=time.strftime("%H:%M:%S", time.gmtime())))
        cur["rep"] += 1; return res

    def jsonl_append(path, obj):   # the stage number and the molecule-cache setting go into every tune_config row
        if isinstance(obj, dict) and obj.get("kind") == "tune_config": obj = dict(obj, stage=stage, mol_cache=os.environ.get("CS_NVMK_MOL_CACHE", "on (unset)"))
        return orig_jsonl(path, obj)

    tune.A.make_arm, tune.Checker.check, C.jsonl_append = make_arm, check, jsonl_append
    open(os.path.join(outdir, "STAGE.txt"), "w").write("stage=%d algorithms=%s batches=%s apis=%s mol_cache=%s\nwrapper_commit=%s\nwrapper_sha256=%s\nsuite_dir=%s\nargs=%s\n" % (
        stage, ",".join(algs), ",".join(bats), ",".join(apis), os.environ.get("CS_NVMK_MOL_CACHE", "on (unset)"), os.environ.get("CS_WRAPPER_COMMIT", "unset"),
        hashlib.sha256(open(__file__, "rb").read()).hexdigest(), os.path.basename(SUITE), " ".join(rest)))
    sys.argv = ["tune.py"] + rest
    tune.main()


if __name__ == "__main__":
    main(sys.argv[1:])
