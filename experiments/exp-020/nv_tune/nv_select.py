"""nvMolKit tuning choice by rule (exp-020 review 2026-12-21, "what replaces exact"): reads the tuning outputs of one version and writes its tuned.json entry.

A configuration (algorithm, api, batch) is ELIGIBLE if (a) its pair-set fingerprint is identical in all its recorded runs (nv_fingerprints.jsonl) and (b) equals the MODAL fingerprint
among the version's consistent configurations (a tie for the most frequent value, or all different with more than one configuration: no mode, no choice, exit 3).
Among eligible configurations: fastest median_s (tuning rows of results.jsonl), then within 2 % of the fastest the smaller batch, then raw before lib, then dfs before gsi.
usage: nv_select.py --arm nvmolkit_0.7.0 --dirs DIR [DIR ...] --out-json nv_selection_0.7.0.json [--tuned tuned.json] [--commit HASH]
 The median of a configuration is taken from the first directory that has it (a re-run for fingerprints only has no median); fingerprints are pooled over all directories."""
import argparse, collections, json, os, sys


def key(cfg):
    return (cfg["algorithm"], cfg["api"], int(cfg["batch"]))


def load(dirs):
    med, stage, fps, fpinfo = {}, {}, collections.defaultdict(list), collections.defaultdict(list)
    for d in dirs:
        rf = os.path.join(d, "results.jsonl")
        if os.path.exists(rf):
            for l in open(rf):
                r = json.loads(l)
                if r.get("kind") == "tune_config" and r.get("median_s") not in (None, "") and float(r["median_s"]) == float(r["median_s"]):   # not NaN (a fingerprint-only re-run has no repeats)
                    k = key(r)
                    if k not in med: med[k] = float(r["median_s"]); stage[k] = r.get("stage")
        ff = os.path.join(d, "nv_fingerprints.jsonl")
        if os.path.exists(ff):
            for l in open(ff):
                r = json.loads(l)
                if r.get("config"): fps[key(r["config"])].append(tuple(r["fingerprint"])); fpinfo[key(r["config"])].append((r.get("fp"), r.get("fn")))
    return med, stage, fps, fpinfo


def select(med, fps, within=0.02):
    """returns dict(consistent, mode, mode_count, eligible, excluded, choice, reason)"""
    cons = {k: v[0] for k, v in fps.items() if v and len(set(v)) == 1}
    incons = sorted(k for k, v in fps.items() if v and len(set(v)) > 1)
    out = dict(consistent={"/".join(map(str, k)): list(v) for k, v in cons.items()}, inconsistent=["/".join(map(str, k)) for k in incons], mode=None, eligible=[], excluded=[], choice=None, reason="")
    if not cons: out["reason"] = "no configuration has a consistent fingerprint"; return out
    cnt = collections.Counter(cons.values()); top = cnt.most_common(); best = top[0][1]
    modes = [v for v, c in top if c == best]
    if len(modes) > 1 or (best == 1 and len(cons) > 1): out["reason"] = "no mode (tie or all different): %d consistent configurations, most frequent fingerprint count %d" % (len(cons), best); return out
    mode = modes[0]; out["mode"] = list(mode); out["mode_count"] = best
    el = [k for k in cons if cons[k] == mode and k in med]
    out["eligible"] = ["/".join(map(str, k)) for k in sorted(el)]
    out["excluded"] = [dict(config="/".join(map(str, k)), why=("fingerprint differs from the mode" if cons[k] != mode else "no timing")) for k in sorted(cons) if k not in el] + [dict(config="/".join(map(str, k)), why="runs disagree with each other") for k in incons]
    if not el: out["reason"] = "no eligible configuration with a timing"; return out
    fastest = min(med[k] for k in el)
    near = [k for k in el if med[k] <= fastest * (1 + within)]
    choice = min(near, key=lambda k: (k[2], 0 if k[1] == "raw" else 1, 0 if k[0] == "dfs" else 1))
    out["choice"] = dict(algorithm=choice[0], api=choice[1], batch=choice[2]); out["reason"] = "fastest median %.3f s; %d configuration(s) within %.0f %%; smallest batch, then raw before lib, then dfs" % (fastest, len(near), within * 100)
    return out


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--arm", required=True); ap.add_argument("--dirs", nargs="+", required=True); ap.add_argument("--out-json", required=True)
    ap.add_argument("--tuned", default=None); ap.add_argument("--commit", default="unset"); a = ap.parse_args()
    med, stage, fps, fpinfo = load(a.dirs)
    res = select(med, fps)
    res.update(arm=a.arm, dirs=[os.path.abspath(d) for d in a.dirs], commit=a.commit,
               table=[dict(config="/".join(map(str, k)), stage=stage.get(k), median_s=med.get(k), runs=len(fps.get(k, [])), fingerprint=list(fps[k][0]) if fps.get(k) else None,
                           fp_fn_per_run=fpinfo.get(k)) for k in sorted(set(med) | set(fps))])
    json.dump(res, open(a.out_json, "w"), indent=1)
    print(json.dumps({k: res[k] for k in ("arm", "mode", "choice", "reason", "excluded", "inconsistent")}, indent=1))
    if res["choice"] is None: sys.exit(3)
    if a.tuned:
        t = json.load(open(a.tuned)) if os.path.exists(a.tuned) else dict(tuned={})
        t.setdefault("tuned", {})[a.arm] = dict(res["choice"], selected_by="nv_select (consistency rule, review 2026-12-21)", stages=sorted({s for s in stage.values() if s}), commit=a.commit)
        json.dump(t, open(a.tuned, "w"), indent=1)


if __name__ == "__main__":
    main()
