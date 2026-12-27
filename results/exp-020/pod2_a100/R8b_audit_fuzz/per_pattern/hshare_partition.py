"""<coordinator> follow-ups (a) share of the `h` primitive and (b) a partition of the FN patterns. Local, from per_pattern.csv and the fuzz list.
usage: python hshare_partition.py FUZZ_PATTERNS_CSV [per_pattern.csv]"""
import csv, json, re, sys
fz = {int(r["exp004_id"]): r["smarts"] for r in csv.DictReader(open(sys.argv[1]))}
P = sys.argv[2] if len(sys.argv) > 2 else "per_pattern.csv"
def has_h(s):
    """True if an `h` primitive occurs inside brackets: bracket depth > 0 and the character before `h` is not a letter (so not Rh, Th, Sh, ...); regex of the test: (?<![A-Za-z])h"""
    d = 0
    for i, c in enumerate(s):
        if c == "[": d += 1
        elif c == "]": d -= 1
        elif c == "h" and d > 0 and not re.match(r"[A-Za-z]", s[i - 1]): return True
    return False
L, R = {}, {}
for x in csv.DictReader(open(P)): (L if x["api"] == "lib" else R)[int(x["row"])] = x
out = {}
for g in ("targeted", "uniform", "all"):
    rows = [r for r, l in L.items() if l["answered"] == "1" and (g == "all" or l["in_" + g] == "1")]
    a = dict(n_answered=len(rows), fn_patterns=0, fp_patterns=0, fn_pairs=0, fp_pairs=0, h_n_answered=0, h_fn_patterns=0, h_fp_patterns=0, h_fn_pairs=0, h_fp_pairs=0,
             total_loss=0, partial=0, matcher=0)
    for r in rows:
        l, w = L[r], R[r]; h = has_h(fz[int(l["exp004_id"])]); fn, fp = int(l["fn"]), int(l["fp"]); t = int(l["truth_hits"])
        a["h_n_answered"] += h; a["fn_pairs"] += fn; a["fp_pairs"] += fp; a["h_fn_pairs"] += h * fn; a["h_fp_pairs"] += h * fp
        if fn > 0:
            a["fn_patterns"] += 1; a["h_fn_patterns"] += h
            lib_ret, raw_ret = t - fn + fp, t - int(w["fn"]) + int(w["fp"])
            if lib_ret == 0 and raw_ret > 0: a["total_loss"] += 1
            elif fn > int(w["fn"]): a["partial"] += 1
            else: a["matcher"] += 1
        if fp > 0: a["fp_patterns"] += 1; a["h_fp_patterns"] += h
    out[g] = a
print(json.dumps(out, indent=1))
