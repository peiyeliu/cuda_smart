#!/usr/bin/env python
"""exp-010: tables from one or more session output directories (runs.jsonl). Per workload and arm: median (min-max) fresh wall over timed digest-correct runs,
CPU-s, peak PSS/RSS; S = min(L, P) / G, L/G, P/G, GPU/CE = best CE / G, matching share = 1 - F / min(L, P) (plan Metrics), per-repeat ratios; G stage counters.
usage: analyze.py <job dir> [...] [--json out.json]"""
import collections, glob, json, os, statistics as st, sys
ARMS = ["L", "P", "P-ee", "F", "CE_d2", "CE_c2", "G", "T", "Gw", "Pw"]
def verdict(S, thr):
    v = "supported" if S >= thr else ("partial" if S >= 1.2 else "refuted")
    return v + (" (within 6% of the threshold: no difference)" if abs(S / thr - 1) <= 0.06 else "")
def main():
    args = sys.argv[1:]; out = None
    if "--json" in args: i = args.index("--json"); out = args[i + 1]; args = args[:i] + args[i + 2:]
    res = {}
    for d in args:
        job = os.path.basename(d.rstrip("/"))
        rows = []
        for f in sorted(glob.glob(d + "/runs.jsonl")): rows += [json.loads(l) for l in open(f)]
        for s in glob.glob(d + "/session*.json"):
            j = json.load(open(s)); print(job, os.path.basename(s), "quiet", j["quiet"], "failed", j["failed"], "extra_reps", j["extra_reps"], "once_extra", j["once_extra"])
        by = collections.defaultdict(list)
        for r in rows:
            if not r["warmup"] and r["exit"] == 0 and (r.get("digest_ok") is not False or r["arm"] == "T"): by[(r["tag"], r["workload"], r["arm"])].append(r)
        for tag, w in sorted({k[:2] for k in by}):
            e = res.setdefault(job + tag + ":" + w, dict(job=job, workload=w, tag=tag, arms={}))
            print("\n== %s %s%s" % (job, w, tag))
            print("| arm | n | wall s median | min-max | in-process s | CPU-s | cores | peak PSS GB | peak RSS-sum GB |\n|---|---|---|---|---|---|---|---|---|")
            for a in ARMS:
                q = by.get((tag, w, a))
                if not q: continue
                t = [r["wall_s"] for r in q]; ip = [r["in_process_wall_s"] for r in q if r.get("in_process_wall_s") is not None]
                m = dict(n=len(t), wall=st.median(t), lo=min(t), hi=max(t), in_process=st.median(ip) if ip else None, cpu=st.median(r["cpu_s"] for r in q),
                         cores=st.median(r["cores_used"] for r in q), pss=max(r["peak_pss_gb"] for r in q), rss=max(r["peak_rss_gb"] for r in q), reps={r["rep"]: r["wall_s"] for r in q},
                         digest_ok=all(r.get("digest_ok") is not False for r in q))
                e["arms"][a] = m
                print("| %s | %d | %.1f | %.1f-%.1f | %s | %.0f | %.1f | %.1f | %.1f |" % (a, m["n"], m["wall"], m["lo"], m["hi"], "%.2f" % m["in_process"] if ip else "-", m["cpu"], m["cores"], m["pss"], m["rss"]))
            n_bad = sum(r["cores_used"] > 24.05 for a in ARMS for r in by.get((tag, w, a), []))
            if n_bad: print("WARNING: CPU-s / cores invalid in %d runs (more than 24 busy cores: sampler double count); wall times are unaffected" % n_bad); e["cpu_invalid_runs"] = n_bad
            A = e["arms"]; cpu = {a: A[a]["wall"] for a in ("L", "P", "P-ee") if a in A}
            if "G" in A and cpu:
                base = min(cpu, key=cpu.get); G = A["G"]["wall"]; e["baseline"] = base; e["S"] = cpu[base] / G
                line = "baseline %s; S = %.2f" % (base, e["S"]) + "".join("; %s/G = %.2f" % (a, v / G) for a, v in cpu.items())
                per = [A[base]["reps"][k] / A["G"]["reps"][k] for k in A["G"]["reps"] if k in A[base]["reps"]]
                if per: e["S_reps"] = per; line += "; per-repeat S %s" % ", ".join("%.2f" % x for x in per)
                ce = [A[a]["wall"] for a in ("CE_d2", "CE_c2") if a in A]
                if ce: e["ce_over_g"] = min(ce) / G; line += "; best CE / G = %.2f (H6f %s 1.5)" % (e["ce_over_g"], ">=" if e["ce_over_g"] >= 1.5 else "<")
                if "F" in A: e["F"] = A["F"]["wall"]; e["match_share"] = 1 - A["F"]["wall"] / cpu[base]; e["S_max"] = cpu[base] / A["F"]["wall"]; line += "; matching share %.3f, S_max %.1f" % (e["match_share"], e["S_max"])
                if "P-ee" in A: line += "; session with P-ee (plan C4): S above = S_ee; P-ee/L = %s; best CE / min(L, P-ee) = %.2f" % ("%.2f" % (A["P-ee"]["wall"] / A["L"]["wall"]) if "L" in A else "-", min(A[x]["wall"] for x in ("CE_d2", "CE_c2") if x in A) / cpu[base])
                if "T" in A: e["T_over_G"] = A["T"]["wall"] / G; line += "; talus/G = %.2f" % e["T_over_G"]
                print(line)
                s = [r["calls"][0] for r in by[(tag, w, "G")]]
                keys = ["parse_s", "pack_s", "extra_s", "engine_s", "rdkit_s", "wait_s", "decode_s", "gpu_busy_s", "h2d_ms", "kernel_ms", "d2h_ms", "sub_catalog_passes", "relaunch_esc", "relaunch_coo", "escaped_pairs", "rdkit_pairs", "rdkit_mols"]
                stg = {k: st.median(c["stats"].get(k, 0) for c in s) for k in keys}; stg.update(consume_s=st.median(c["consume_s"] for c in s), call_wall_s=st.median(c["wall_s"] for c in s),
                       setup_s=st.median(r["setup_s"] for r in by[(tag, w, "G")]), import_s=st.median(r["import_s"] for r in by[(tag, w, "G")]))
                stg["gpu_idle_frac"] = 1 - stg["gpu_busy_s"] / stg["call_wall_s"]; e["G_stages"] = stg
                print("G stages (median; *_s of workers are summed over 22 processes): " + ", ".join("%s %.3g" % (k, v) for k, v in stg.items()))
    for e in res.values():          # plan C4: the post-hoc early-exit session; drift check of L/G against X1a (pass both job directories)
        A = e["arms"]
        if "P-ee" not in A or "G" not in A or "L" not in A: continue
        base = min(A["L"]["wall"], A["P-ee"]["wall"]); G = A["G"]["wall"]
        e.update(S_ee=base / G, pee_over_L=A["P-ee"]["wall"] / A["L"]["wall"], L_over_G=A["L"]["wall"] / G, ce_c2_over_g=A["CE_c2"]["wall"] / G, base_over_ce_c2=base / A["CE_c2"]["wall"])
        ref = [x for x in res.values() if x["workload"] == "w1b" and "P-ee" not in x["arms"] and "L" in x["arms"] and "G" in x["arms"]]
        if ref: r = ref[0]["arms"]["L"]["wall"] / ref[0]["arms"]["G"]["wall"]; e.update(x1a_L_over_G=r, drift=e["L_over_G"] / r - 1, drift_flag=abs(e["L_over_G"] / r - 1) > 0.06)
        print("\nC4 (%s): " % e["job"] + ", ".join("%s %.3f" % (k, e[k]) for k in ("S_ee", "pee_over_L", "L_over_G", "base_over_ce_c2", "x1a_L_over_G", "drift") if k in e) + (" DRIFT > 6%" if e.get("drift_flag") else ""))
        print("verdict wording (C4): S_ee %s" % verdict(e["S_ee"], 3.0))
    if out: json.dump(res, open(out, "w"), indent=1)
if __name__ == "__main__": main()
