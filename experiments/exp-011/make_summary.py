#!/usr/bin/env python
"""exp-011: builds research/results/exp-011/{summary.md, metrics.json} from the cited jobs' runs.jsonl and timeline*.jsonl. Every number in
summary.md comes from here. usage (repo root): python experiments/exp-011/make_summary.py"""
import collections, json, statistics as st

R = "research/results/exp-011/"
J = dict(M0="exp-011-20261129-021413-6ifx", X1a="exp-011-20261129-101516-9dl2", X1b="exp-011-20261129-172934-h8ld")
NCH = 2854800
OLD = json.load(open("research/results/exp-010/metrics.json"))
OLDJOB = dict(X1a="exp-010-20261126-230011-cfod", X1b="exp-010-20261127-122006-3r83")
C2_JOB, C2_S = "exp-007-20261124-191157-4b2w", 102.2
CFG = json.load(open("experiments/exp-011/step0_config.json"))
# workload -> (session, label, anchor = the faster of L and P in exp-010)
W = [("w1a", "X1a", "W1a medchem 2458", "P"), ("w1b", "X1a", "W1b rd_filters 1251", "L"), ("w2", "X1b", "W2 Klekota-Roth 4860", "L"),
     ("u1155", "M0", "matching benchmark, 1155 union", "P"), ("w1b_default", "X1a", "W1b default 91 (not counted)", "P"), ("nc", "X1a", "NC fr_ 85 (not counted)", "P")]
COUNTED = ("w1a", "w1b", "w2", "u1155")
OURS = ("G_old", "G_new", "CE_old", "CE_new")


def jl(p): return [json.loads(l) for l in open(p)]


rows = {s: jl(R + j + "/runs.jsonl") for s, j in J.items()}
sess = {s: [json.load(open(R + j + "/" + f)) for f in (("session_full.json", "session_100k.json", "session_r3.json") if s == "M0" else ("session.json",))] for s, j in J.items()}
G = collections.defaultdict(list)          # (session, tag, workload, arm) -> timed rows
for s, rr in rows.items():
    for r in rr:
        if not r["warmup"] and r["exit"] == 0 and r.get("digest_ok") is not False and not r.get("low_memory_abort"):
            G[(s, r.get("tag", ""), r["workload"], r["arm"])].append(r)


def key(s, w, arm):
    tag = "" if s != "M0" else ("_r3" if arm == "P" else "_full")
    return (s, tag, w, arm)


def q(s, w, arm): return G.get(key(s, w, arm), [])
def wall(x): return st.median(r["wall_s"] for r in x) if x else None
def f(x, d=1): return "-" if x is None else ("%." + str(d) + "f") % x


out = []
def p(*a): out.append(" ".join(str(x) for x in a))
def table(head, body):
    p("| " + " | ".join(head) + " |"); p("|" + "---|" * len(head))
    for r in body: p("| " + " | ".join(str(x) for x in r) + " |")
    p("")


M = dict(jobs=J, runs={}, R={}, bridge=[], S={}, stages={}, pains={}, sessions={})
for (s, tag, w, a), x in sorted(G.items()):
    M["runs"]["%s%s|%s|%s" % (s, tag, w, a)] = dict(n=len(x), wall_s=wall(x), walls=[r["wall_s"] for r in x], lo=min(r["wall_s"] for r in x), hi=max(r["wall_s"] for r in x),
        cpu_s=st.median(r["cpu_s"] for r in x), peak_rss_gb=max(r["peak_rss_gb"] for r in x), peak_pss_gb=max(r["peak_pss_gb"] for r in x),
        gpu_idle_frac=st.median(r["gpu_idle_frac"] for r in x) if x[0].get("gpu_idle_frac") is not None else None)
for s, ss in sess.items():
    M["sessions"][s] = dict(runs=len(rows[s]), quiet=all(z["quiet"] for z in ss), failed=sum((z["failed"] for z in ss), []), extra_reps=sum((z["extra_reps"] for z in ss), []))


def rule(r):
    if abs(r / 1.5 - 1) <= 0.06: return "at but not above 1.5x (within +-6%)"
    if r >= 1.5: return ">= 1.5: end-to-end GPU gain (post-hoc, corrected packer)"
    return "< 1.5 (%s): our CPU engine is still enough" % ("1.1-1.5" if r >= 1.1 else "< 1.1")


# ---- R
for w, s, name, anchor in W:
    gn, cn, go, co, an = (wall(q(s, w, a)) for a in ("G_new", "CE_new", "G_old", "CE_old", anchor))
    per = [c["wall_s"] / g["wall_s"] for c in q(s, w, "CE_new") for g in q(s, w, "G_new") if c["rep"] == g["rep"]]
    M["R"][w] = dict(session=s, job=J[s], n=len(per), G_new=gn, CE_new=cn, G_old=go, CE_old=co, R=cn / gn, R_per_rep=[min(per), max(per)], R_old=co / go,
                     rule=rule(cn / gn), anchor=anchor, anchor_s=an, anchor_n=len(q(s, w, anchor)), S_new=an / gn, counted=w in COUNTED)
b = q("X1a", "w1b", "L"), q("X1a", "w1b", "P-ee")
M["S"]["w1b_ee"] = dict(L=wall(b[0]), Pee=wall(b[1]), S_ee_new=min(wall(b[0]), wall(b[1])) / M["R"]["w1b"]["G_new"])
for w in ("w1a", "w1b", "w2", "nc", "w1b_default"):
    M["S"][w] = dict(S_new=M["R"][w]["S_new"], S_old_exp010=OLD["S_chembl"][w]["S"], anchor=M["R"][w]["anchor"])
# ---- bridge
for w, s, name, anchor in W:
    if s == "M0": continue
    ce = CFG["cpu_arms"][w].replace("cpu-", "CE_")
    for arm, oldarm, kind in (("G_old", "G", "bridge"), ("CE_old", ce, "bridge"), (anchor, anchor, "anchor (informative)")):
        o = OLD["sessions"][s]["|%s|%s" % (w, oldarm)]; new = wall(q(s, w, arm)); d = new / o["wall_s"] - 1
        M["bridge"].append(dict(workload=w, arm=arm, kind=kind, new_s=new, old_s=o["wall_s"], old_job=OLDJOB[s], diff=d, ok=abs(d) <= 0.06))
bb = q("M0", "u1155", "B")
M["bridge"].append(dict(workload="u1155", arm="B", kind="bridge", new_s=wall(bb), old_s=C2_S, old_job=C2_JOB, diff=wall(bb) / C2_S - 1, ok=abs(wall(bb) / C2_S - 1) <= 0.06))


# ---- stages from the timelines
GROUPS = [("read", ("read",)), ("parse", ("parse",)), ("pack", ("pack",)), ("extra", ("extra",)), ("engine", ("engine",)), ("gpu", ("gpu_call", "h2d", "kernel", "d2h")),
          ("fallback", ("fallback",)), ("decode", ("decode",)), ("consume", ("consume",)), ("free", ("free",))]
GOF = {s: g for g, ss in GROUPS for s in ss}


def union(iv):
    n = 0.0; end = None
    for a, b in sorted(iv):
        if end is None or a > end: n += b - a; end = b
        elif b > end: n += b - end; end = b
    return n


def sweep(events):
    """per group: seconds with at least one interval of the group open (busy) and seconds in which it is the only open group (alone);
    seconds with >= 2 groups open; the digest intervals (validation, not part of the wall time) are cut out"""
    pts = []
    for e in events:
        g = GOF.get(e["stage"]) or ("digest" if e["stage"] == "digest" else None)
        if g: pts += [(e["t0"], 1, g), (e["t1"], -1, g)]
    pts.sort(key=lambda x: (x[0], x[1]))
    n = collections.Counter(); busy = collections.Counter(); alone = collections.Counter(); over = covered = 0.0; last = None
    for t, d, g in pts:
        if last is not None and not n["digest"]:
            act = [k for k, v in n.items() if v > 0]; dt = t - last
            if act:
                covered += dt
                for k in act: busy[k] += dt
                if len(act) == 1: alone[act[0]] += dt
                else: over += dt
        n[g] += d; last = t
    prep = union([(e["t0"], e["t1"]) for e in events if e["stage"] in ("parse", "pack")])
    return dict(busy=dict(busy), alone=dict(alone), overlap=over, covered=covered, prep=prep)


for s, j in J.items():
    for tag in (("_full",) if s == "M0" else ("",)):
        acc = collections.defaultdict(list)
        for line in open(R + j + "/timeline%s.jsonl" % tag):
            t = json.loads(line)
            if t["warmup"] or t["arm"] not in OURS: continue
            x = sweep(t["events"])
            run = [r for r in q(s, t["workload"], t["arm"]) if r["rep"] == t["rep"]]
            if not run: continue
            x["wall"] = run[0]["wall_s"]; acc[(t["workload"], t["arm"])].append(x)
        for (w, a), xs in acc.items():
            med = lambda fn: st.median(fn(x) for x in xs)
            M["stages"]["%s|%s|%s" % (s, w, a)] = dict(n=len(xs), wall_s=med(lambda x: x["wall"]), overlap_s=med(lambda x: x["overlap"]), prep_s=med(lambda x: x["prep"]),
                outside_s=med(lambda x: x["wall"] - x["covered"]), busy_s={g: med(lambda x: x["busy"].get(g, 0)) for g, _ in GROUPS},
                alone_s={g: med(lambda x: x["alone"].get(g, 0)) for g, _ in GROUPS})
# ---- PAINS-only
for a in ("G_new", "CE_new"):
    x = q("M0", "pains", a); st_ = M["stages"]["M0|pains|%s" % a]; Mp = x[0]["M"]; match = st_["busy_s"]["engine" if a.startswith("CE") else "gpu"]
    M["pains"][a] = dict(patterns=Mp, rdkit_patterns=x[0]["info"]["rdkit_patterns"], n=len(x), wall_s=wall(x), stage=("engine" if a.startswith("CE") else "gpu"), match_stage_s=match,
        fallback_stage_s=st_["busy_s"]["fallback"], mols_per_s_end_to_end=NCH / wall(x), mols_per_s_match_stage=NCH / match,
        mols_per_core_s_match_stage=(NCH / (match * CFG["threads"])) if a.startswith("CE") else None, mols_per_core_s_end_to_end=NCH / (wall(x) * CFG["threads"]))

# ================= text
p("# exp-011 results: native C++ packer, cold end-to-end retest (post-hoc; no verdict changes)")
p("**Status: bridge failed for 4 arms; <worker-P> ruled the sessions count, see exp-011-review.md §B**\n")
p("Generated by `experiments/exp-011/make_summary.py`. RTX 5090 Laptop GPU, 24 logical CPUs (22 used by every arm), 31 GB RAM, WSL2, env `cs_v5`. Cold = fresh process, SMILES file to library output;")
p("wall excludes output digesting. Medians over timed repeats; ratios only within one session (job). H6a-H6f of exp-010 stay as pre-registered.\n")
table(["session", "job", "content", "runs", "failed / mismatch", "quiet", "> 6% rule extra reps"],
      [[s, J[s], d, M["sessions"][s]["runs"], len(M["sessions"][s]["failed"]), M["sessions"][s]["quiet"], ", ".join(M["sessions"][s]["extra_reps"]) or "none"]
       for s, d in (("M0", "matching benchmark, PAINS-only"), ("X1a", "W1a, W1b, W1b-default, NC"), ("X1b", "W2"))])
p("## R = CE_new / G_new (full ChEMBL 36, native packer in both arms)")
table(["workload", "G_new s", "CE_new s", "R", "R range over rep pairs", "R old packer (CE_old / G_old)", "n (G_new)", "rule outcome", "job"],
      [[name, f(r["G_new"]), f(r["CE_new"]), "**%s**" % f(r["R"], 2), "%s-%s" % (f(r["R_per_rep"][0], 2), f(r["R_per_rep"][1], 2)), f(r["R_old"], 2), len(q(s, w, "G_new")), r["rule"], J[s][-4:]]
       for w, s, name, _ in W for r in [M["R"][w]]])
nc = sum(M["R"][w]["R"] >= 1.5 for w in COUNTED)
p("Counted workloads for the design 12.5 \"at least half\" rule (cold): W1a, W1b, W2, matching benchmark: **%d of %d reach R >= 1.5**.\n" % (nc, len(COUNTED)))
m100 = {a: G[("M0", "_100k", "u1155", a)] for a in ("P", "G_old", "G_new", "CE_old", "CE_new")}
p("Matching benchmark, seed-0 100k (job 6ifx): " + ", ".join("%s %s s" % (a, f(wall(x))) for a, x in m100.items()) + "; R = %s.\n" % f(wall(m100["CE_new"]) / wall(m100["G_new"]), 2))
M["R"]["u1155_100k"] = dict(R=wall(m100["CE_new"]) / wall(m100["G_new"]), **{a: wall(x) for a, x in m100.items()})
p("## All arms (median wall s [min-max]; n timed)")
table(["session", "workload", "arm", "wall s", "range", "n", "CPU s", "peak RSS GiB", "peak PSS GiB", "GPU idle"],
      [[s, w, a, f(v["wall_s"]), "%s-%s" % (f(v["lo"]), f(v["hi"])), v["n"], "%.0f" % v["cpu_s"], f(v["peak_rss_gb"]), f(v["peak_pss_gb"]), f(v["gpu_idle_frac"], 2)]
       for k, v in M["runs"].items() for s, w, a in [k.split("|")]])
p("## Anchor speed-ups with the native packer (\"native packer, post-hoc\"; the pre-registered S of exp-010 stands)")
table(["workload", "anchor", "anchor s", "G_new s", "S_new", "S (exp-010, Python packer)"],
      [[w, M["R"][w]["anchor"], f(M["R"][w]["anchor_s"]), f(M["R"][w]["G_new"]), f(M["R"][w]["S_new"], 2), f(M["S"][w]["S_old_exp010"], 2)] for w in ("w1a", "w1b", "w2", "w1b_default", "nc")])
e = M["S"]["w1b_ee"]
p("S_ee new (W1b, min(L %s s, P-ee %s s) / G_new) = **%s**. The anchor of the matching benchmark (RDKit pool, R3) is one timed run: %s s, S_new = %s.\n"
  % (f(e["L"]), f(e["Pee"]), f(e["S_ee_new"], 2), f(M["R"]["u1155"]["anchor_s"]), f(M["R"]["u1155"]["S_new"], 1)))
p("## Bridge check (old-packer arms vs earlier jobs, limit +-6%)")
table(["workload", "arm", "kind", "this plan s", "earlier s", "earlier job", "difference", "within 6%"],
      [[b["workload"], b["arm"], b["kind"], f(b["new_s"]), f(b["old_s"]), b["old_job"][-4:], "%+.1f%%" % (100 * b["diff"]), "yes" if b["ok"] else "**NO**"] for b in M["bridge"]])
p("## Stages and measured overlap (from `timeline*.jsonl`; median seconds over timed repeats)")
p("`busy` = time in which at least one process or thread was in the stage; `alone` = time in which it was the only active stage (the measured critical-path share);")
p("`overlap` = time with two or more stages active; `outside` = wall time outside all recorded stages (process start, imports, pattern compilation, pool and CUDA set-up, waits not recorded). Digest intervals are cut out.\n")
body = []
for k, v in M["stages"].items():
    s, w, a = k.split("|")
    body.append([w, a, f(v["wall_s"])] + ["%s / %s" % (f(v["busy_s"][g]), f(v["alone_s"][g])) for g, _ in GROUPS] + [f(v["overlap_s"]), f(v["outside_s"])])
table(["workload", "arm", "wall"] + [g + " busy/alone" for g, _ in GROUPS] + ["overlap", "outside"], body)
body = []
M["prep_speedup"] = {}
for w, s, name, _ in W:
    for k in ("G", "CE"):
        o, n = (M["stages"]["%s|%s|%s_%s" % (s, w, k, v)]["prep_s"] for v in ("old", "new"))
        M["prep_speedup"]["%s|%s" % (w, k)] = dict(old_s=o, new_s=n, speedup=o / n); body.append([w, k, f(o), f(n), f(o / n, 2)])
p("## Preparation stage (time with parse or pack active)")
table(["workload", "arm", "old packer s", "native packer s", "speed-up"], body)
p("## PAINS-only (PAINS_A/B/C of the 1155 union, full ChEMBL, job 6ifx; for the P1-4 table)")
table(["arm", "patterns (to RDKit)", "end-to-end wall s", "matching stage s", "delegated RDKit stage s", "mol/s end to end", "mol/s in matching stage", "mol/(core s) in matching stage", "mol/(core s) end to end"],
      [[a, "%d (%d)" % (v["patterns"], v["rdkit_patterns"]), f(v["wall_s"]), "%s (%s)" % (f(v["match_stage_s"], 2), v["stage"]), f(v["fallback_stage_s"], 2), "%.0f" % v["mols_per_s_end_to_end"],
        "%.0f" % v["mols_per_s_match_stage"], "-" if v["mols_per_core_s_match_stage"] is None else "%.0f" % v["mols_per_core_s_match_stage"], "%.0f" % v["mols_per_core_s_end_to_end"]] for a, v in M["pains"].items()])
p("Per-core figures divide by the 22 threads the stage was given; they are not single-thread measurements.\n")

try:
    notes = open("experiments/exp-011/summary_notes.md").read()
except FileNotFoundError:
    notes = ""
open(R + "summary.md", "w").write("\n".join(out) + "\n" + notes)
json.dump(M, open(R + "metrics.json", "w"), indent=1)
print("wrote", R + "summary.md", R + "metrics.json")
