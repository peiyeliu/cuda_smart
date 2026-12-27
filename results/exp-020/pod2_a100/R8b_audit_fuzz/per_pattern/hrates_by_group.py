"""Share of patterns with FN / FP among the patterns that use the h primitive and among the others, per group and interface (nvMolKit 0.8.0, answered patterns).
usage: python hrates_by_group.py per_pattern.csv FUZZ_PATTERNS_CSV OUT_JSON   (the h test is r8_classify.has_h; run from the repository root)"""
import sys, csv, json, os
sys.path.insert(0, os.path.join("experiments", "splits", "fuzz_audit_subset"))
import r8_classify as C
rows, fz, out = sys.argv[1:4]
smarts = {int(r["exp004_id"]): r["smarts"] for r in csv.DictReader(open(fz))}
by = {}
for r in csv.DictReader(open(rows)): by.setdefault((r["version"], int(r["row"])), {})[r["api"]] = r
res = {}
for (ver, k), d in by.items():
    for api, t in d.items():
        if t["answered"] != "1": continue
        h = C.has_h(smarts[int(t["exp004_id"])])
        for g in ("uniform", "targeted"):
            if t["in_" + g] != "1": continue
            c = res.setdefault(ver, {}).setdefault(g, {}).setdefault(api, {"h": dict(n=0, fn=0, fp=0), "other": dict(n=0, fn=0, fp=0)})["h" if h else "other"]
            c["n"] += 1; c["fn"] += int(t["fn"]) > 0; c["fp"] += int(t["fp"]) > 0
for ver in res:
    for g in res[ver]:
        for api in res[ver][g]:
            for part, c in res[ver][g][api].items(): c["fn_rate"] = c["fn"] / c["n"] if c["n"] else None; c["fp_rate"] = c["fp"] / c["n"] if c["n"] else None
json.dump(res, open(out, "w"), indent=1); print(json.dumps(res, indent=1))
