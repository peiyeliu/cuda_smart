"""exp-010 X0: write gate/coverage.md from one or more gate job outputs (later jobs override earlier ones for the same workload x file x arm).
usage: python experiments/exp-010/x0_coverage.py research/results/exp-010/<job-id> [<job-id dir> ...] [--out research/results/exp-010/gate]"""
import argparse, collections, json, os


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("jobs", nargs="+"); ap.add_argument("--out", default="research/results/exp-010/gate"); a = ap.parse_args()
    rows, info = {}, {}
    for d in a.jobs:
        job = os.path.basename(d.rstrip("/"))
        for k, v in json.load(open(d + "/gate/info.json")).items():
            info[k] = dict(v, job=job)
        for line in open(d + "/gate/runs.jsonl"):
            r = json.loads(line); rows[(r["workload"], r["corpus"], r["file"], r["arm"])] = dict(r, job=job)
    agg = collections.OrderedDict()
    for (w, c, _, arm), r in rows.items():
        g = agg.setdefault((w, c, arm), collections.Counter(jobs_=0)); g["files"] += 1; g["n"] += r["n"]; g["excluded"] += r["n_excluded"]
        g["diff"] += r["n_diff"]; g["bad"] += int(r["digest"] != r["ref_digest"])
        for k in ("n_invalid", "rdkit_mols", "rdkit_pairs", "escaped_pairs", "sub_catalog_passes", "relaunch_coo", "relaunch_esc", "gpu_launch_parts"):
            g[k] += r["stats"].get(k, 0)
        g.__dict__.setdefault("jobs", set()).add(r["job"])
    os.makedirs(a.out, exist_ok=True)
    L = ["# exp-010 X0 gate (H6a): exactness and coverage", "",
         "Reference = the library as shipped (arm L; medchem with its `batch_size` option, plan C2). `diff` = molecules whose output differs.",
         "", "## Result", "", "| workload | corpus | arm | files | molecules | excluded | diff | digest mismatches | job(s) |", "|---|---|---|---|---|---|---|---|---|"]
    for (w, c, arm), g in agg.items():
        L.append("| %s | %s | %s | %d | %d | %d | %d | %d | %s |" % (w, c, arm, g["files"], g["n"], g["excluded"], g["diff"], g["bad"], ", ".join(sorted(g.jobs))))
    L += ["", "## Coverage: what RDKit answers", "",
          "`RDKit patterns` are evaluated by RDKit on every molecule; `RDKit molecules` (> 256 atoms, isotope > 255 or no atoms) get every pattern from RDKit;",
          "`escapes` are (molecule, pattern) pairs over the step budget. `RDKit pair share` = pairs answered by RDKit (escapes included) / (molecules x patterns).", "",
          "| workload | corpus | arm | patterns | RDKit patterns | sub-catalogs | RDKit molecules | invalid | escapes | RDKit pair share | re-launches (hits, escapes) |",
          "|---|---|---|---|---|---|---|---|---|---|---|"]
    for (w, c, arm), g in agg.items():
        if arm == "Gw":
            m = info[w]["arms"]["G"]
        else:
            m = info[w]["arms"][arm]
        share = (g["rdkit_pairs"] + (g["escaped_pairs"] if arm.startswith("CE") else 0)) / max(1, g["n"] * m["patterns"])
        L.append("| %s | %s | %s | %d | %d | %s | %d | %d | %d | %.2e | %d, %d |" % (w, c, arm, m["patterns"], m["rdkit_patterns"], m["sub_catalogs"] if m["backend"] == "cuda" else "-",
                 g["rdkit_mols"], g["n_invalid"], g["escaped_pairs"], share, g["relaunch_coo"], g["relaunch_esc"]))
    L += ["", "## Patterns routed to RDKit", ""]
    for w, v in info.items():
        reasons = collections.Counter(v["compiler_rejected"].values())
        ids = v["arms"]["G"]["rdkit_pattern_ids"]
        other = [i for i in ids if str(i) not in v["compiler_rejected"]]
        L.append("- **%s** (%d patterns): %d patterns answered by RDKit (GPU and CPU engine): %s%s" % (w, v["patterns"], len(ids),
                 "; ".join("%s: %d" % kv for kv in reasons.most_common()) or "no compiler rejections",
                 ("; more than 32 pattern atoms (match steps) or too deeply nested atom expression: %d" % len(other)) if other else ""))
        if "default_vs_batched" in v:
            L.append("  - medchem reference check: default batching vs `batch_size` on %(n)d molecules: %(differences)d differences" % v["default_vs_batched"])
    open(a.out + "/coverage.md", "w").write("\n".join(L) + "\n")
    print("\n".join(L))


if __name__ == "__main__":
    main()
