"""R8: classify the false negatives (FN) of the timed nvMolKit configuration from per_pattern.csv (written by r8_per_pattern.py), no extra pass.
Per pattern (row) and version, answered patterns only, from the separate fn and fp counts of the timed interface (lib) and the other one (raw):
  fn_any               : lib fn > 0
  prescreen loss       : fn_lib - fn_raw > 0 (pairs the timed interface loses that raw returns), split into
    prescreen_total_loss : lib returns 0 pairs (truth_hits - fn + fp == 0) and raw more
    prescreen_partial    : the other patterns with fn_lib > fn_raw
  matcher_fn           : all other patterns with fn_lib > 0 (the loss is the matcher's own: raw misses as many)
The three classes PARTITION the FN patterns (asserted). The tool asserts fn_lib >= fn_raw per pattern and reports violations (they are kept in the class they fall in, not hidden).
FP patterns (fp > 0) are counted on their own, per interface. Pair totals: fn_pairs, fp_pairs (lib and raw), prescreen_fn_pairs_by_counts = sum of (fn_lib - fn_raw) and its share of the lib FN pairs.
Groups uniform (in_uniform == 1) and targeted (in_targeted == 1) are reported separately, never pooled, with Wilson 95% intervals for the pattern rates; "union_unique_patterns" gives only pair totals over the distinct answered patterns of both groups.
Without the raw interface of a version (e.g. 0.7.0 raw was not run) the split is not computed and the output says so (raw_available false, note).
Optional --smarts FUZZ_CSV (columns smarts, exp004_id): adds an `h` block: share of patterns, FN/FP patterns and pairs whose SMARTS uses the implicit-H-count primitive h
(h at bracket depth > 0 with no letter before it, regex (?<![A-Za-z])h inside brackets; element symbols such as Rh, Th are excluded).
usage: r8_classify.py per_pattern.csv --out classify.json [--timed-api lib] [--smarts fuzz_patterns.csv]"""
import argparse, csv, json, math, re, sys
from collections import defaultdict


def wilson(k, n, z=1.959964):
    if n == 0: return (None, None)
    p = k / n; d = 1 + z * z / n; c = p + z * z / (2 * n); h = z * math.sqrt(p * (1 - p) / n + z * z / (4 * n * n))
    return ((c - h) / d, (c + h) / d)


def has_h(s):
    """True if the h primitive occurs inside brackets (depth > 0, preceded by no letter)."""
    d = 0
    for i, c in enumerate(s):
        if c == "[": d += 1
        elif c == "]": d -= 1
        elif c == "h" and d > 0 and not re.match(r"[A-Za-z]", s[i - 1]): return True
    return False


def _rate(k, n):
    lo, hi = wilson(k, n); return dict(count=k, rate=(k / n if n else None), wilson95=[lo, hi])


def _summarize(cs, raw_available, h):
    n = len(cs); e = dict(n_answered_patterns=n, raw_available=raw_available, fn_pairs=sum(c["fn"] for c in cs), fp_pairs=sum(c["fp"] for c in cs))
    e["fn_any"] = _rate(sum(c["fn"] > 0 for c in cs), n); e["fp_any"] = _rate(sum(c["fp"] > 0 for c in cs), n)
    if raw_available:
        for key, name in (("total", "prescreen_total_loss"), ("partial", "prescreen_partial"), ("matcher", "matcher_fn")): e[name] = _rate(sum(c["cls"] == key for c in cs), n)
        assert sum(e[k]["count"] for k in ("prescreen_total_loss", "prescreen_partial", "matcher_fn")) == e["fn_any"]["count"], "the classes do not partition the FN patterns"
        pre = sum(c["fn"] - c["fn_raw"] for c in cs); e["prescreen_fn_pairs_by_counts"] = pre; e["prescreen_share_of_fn_pairs"] = pre / e["fn_pairs"] if e["fn_pairs"] else None
        e["raw"] = dict(fn_pairs=sum(c["fn_raw"] for c in cs), fp_pairs=sum(c["fp_raw"] for c in cs), fn_any=_rate(sum(c["fn_raw"] > 0 for c in cs), n), fp_any=_rate(sum(c["fp_raw"] > 0 for c in cs), n))
        bad = [c["row"] for c in cs if c["fn"] < c["fn_raw"]]; e["violations_fn_lib_lt_fn_raw"] = dict(count=len(bad), rows=bad[:20])
    else:
        e["note"] = "raw interface not run for this version: the prescreen/matcher split is not computed"
    if h is not None:
        hs = [c for c in cs if c["h"]]; fnp = sum(c["fn"] for c in cs); fpp = sum(c["fp"] for c in cs)
        e["h"] = dict(patterns_with_h=_rate(len(hs), n), fn_patterns_with_h=_rate(sum(c["fn"] > 0 for c in hs), sum(c["fn"] > 0 for c in cs)), fp_patterns_with_h=_rate(sum(c["fp"] > 0 for c in hs), sum(c["fp"] > 0 for c in cs)),
                      fn_pairs_with_h=sum(c["fn"] for c in hs), fn_pairs_share=(sum(c["fn"] for c in hs) / fnp if fnp else None), fp_pairs_with_h=sum(c["fp"] for c in hs), fp_pairs_share=(sum(c["fp"] for c in hs) / fpp if fpp else None))
    return e


def classify(rows, timed_api="lib", smarts=None):
    """rows: dicts of per_pattern.csv; smarts: optional {exp004_id: smarts}. returns {version: {group: {...}}}"""
    by = defaultdict(dict)
    for r in rows: by[(r["version"], int(r["row"]))][r["api"]] = r
    other = "raw" if timed_api == "lib" else "lib"; out = {}; rawv = defaultdict(lambda: False); uni = defaultdict(dict)
    for (ver, k), d in by.items():
        t, o = d.get(timed_api), d.get(other)
        if t is None or not int(t["answered"]): continue
        fn, fp = int(t["fn"]), int(t["fp"]); truth = int(t["truth_hits"])
        c = dict(row=k, fn=fn, fp=fp, cls=None, h=(has_h(smarts[int(t["exp004_id"])]) if smarts is not None else False))
        if o is not None:
            rawv[ver] = True; fo, po = int(o["fn"]), int(o["fp"]); c.update(fn_raw=fo, fp_raw=po)
            if fn > 0: c["cls"] = ("total" if fn > fo and truth - fn + fp == 0 and truth - fo + po > 0 else "partial" if fn > fo else "matcher")
        for g in ("uniform", "targeted"):
            if int(t["in_" + g]): out.setdefault(ver, {}).setdefault(g, []).append(c)
        if int(t["in_uniform"]) or int(t["in_targeted"]): uni[ver][k] = c
    res = {}
    for ver, gs in out.items():
        for g, cs in gs.items(): res.setdefault(ver, {})[g] = _summarize(cs, rawv[ver], smarts)
        u = list(uni[ver].values())
        res[ver]["union_unique_patterns"] = dict(n_answered_patterns=len(u), fn_pairs=sum(c["fn"] for c in u), fp_pairs=sum(c["fp"] for c in u),
                                                 **({"prescreen_fn_pairs_by_counts": sum(c["fn"] - c["fn_raw"] for c in u)} if rawv[ver] else {}))
    return res


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("csv"); ap.add_argument("--out", required=True); ap.add_argument("--timed-api", default="lib"); ap.add_argument("--smarts"); a = ap.parse_args()
    sm = None if not a.smarts else {int(r["exp004_id"]): r["smarts"] for r in csv.DictReader(open(a.smarts))}
    res = classify(list(csv.DictReader(open(a.csv))), a.timed_api, sm); json.dump(res, open(a.out, "w"), indent=1); print(json.dumps(res, indent=1))


if __name__ == "__main__":
    main()
