"""X2: compiler coverage + predicate-table + trie-sharing statistics on the union catalog. Writes catalog/ (npz+json), research/results/exp-002/{coverage.md,trie_stats.json}"""
import sys, csv, json, os, collections, numpy as np
sys.path.insert(0, "src")
from rdkit import Chem
from cspk.compile import compile_catalog, serialize, Compiler
pats = list(csv.DictReader(open("experiments/exp-001/catalogs/union.csv")))
freq = {r["predicate"]: float(r["frac_atoms_100k"]) for r in csv.DictReader(open("research/results/exp-001/e7_predicates.csv"))}
S = [p["smarts"] for p in pats]
C, cp, reasons = compile_catalog(S, freq); Z = serialize(C, cp, reasons, len(S))
os.makedirs("experiments/exp-002/catalog", exist_ok=True); os.makedirs("research/results/exp-002", exist_ok=True)
np.savez("experiments/exp-002/catalog/catalog.npz", **Z)
nsup = int(Z["supported"].sum())
# ---- trie sharing on the fixed (selectivity) order: nodes keyed by step tuple
steps, back = Z["steps"], Z["back"]; po = Z["pat_step_off"]
def keys_for(p):
    out = []
    for k in range(int(po[p]), int(po[p + 1])):
        st = steps[k]; kk = k - int(po[p])
        bk = tuple((int(b["other"]), int(b["bond"])) for b in back[int(st["back_off"]):int(st["back_off"]) + int(st["n_back"])])
        out.append((int(st["pred"]), int(st["parent"]), int(st["bond"]), bk))
    return out
trie = {}; total_steps = 0; nodes = 0
for p in range(len(S)):
    if not Z["supported"][p]: continue
    node = trie
    for key in keys_for(p):
        total_steps += 1
        if key not in node: node[key] = {}; nodes += 1
        node = node[key]
fixed = dict(steps_total=total_steps, trie_nodes=nodes, saved_fraction=1 - nodes / total_steps, roots=len(trie))
# ---- greedy reordering variant: choose, at every step, a candidate that continues an existing trie path (else the rarest atom)
comp = Compiler(freq); comp.preds, comp.pred_ids = list(C.preds), dict(C.pred_ids); comp.pred_key = list(C.pred_key); comp.rec_ids = dict(C.rec_ids)
def build_order_greedy(q, root_node):
    pid, keys, bmask = comp.graph_of(q); n = q.GetNumAtoms()
    adj = {i: [j for (a, j) in bmask if a == i] for i in range(n)}
    fr = lambda i: freq.get(keys[i], 0.5)
    placed, idx, seq, node = [], {}, [], root_node
    def key_of(a):
        earlier = sorted([b for b in adj[a] if b in idx], key=lambda b: idx[b])
        par = idx[earlier[0]] if earlier else -1; bm = bmask[(a, earlier[0])] if earlier else 0
        return (pid[a], par, bm, tuple((idx[b], bmask[(a, b)]) for b in earlier[1:]))
    while len(placed) < n:
        cand = [a for a in range(n) if a not in idx and (not placed or any(b in idx for b in adj[a]))] or [a for a in range(n) if a not in idx]
        ks = {a: key_of(a) for a in cand}
        hit = [a for a in cand if ks[a] in node]
        a = max(hit, key=lambda a: (len(node[ks[a]]), -fr(a))) if hit else min(cand, key=lambda a: (fr(a), -len(adj[a]), a))
        k = ks[a]; seq.append(k); idx[a] = len(placed); placed.append(a)
        if k not in node: node[k] = {}
        node = node[k]
    return seq
gtrie = {}; gtot = 0
for p in range(len(S)):
    if not Z["supported"][p]: continue
    q = Chem.MolFromSmarts(S[p]); seq = build_order_greedy(q, gtrie); gtot += len(seq)
def count(n): return sum(1 + count(c) for c in n.values())
gn = count(gtrie)
greedy = dict(steps_total=gtot, trie_nodes=gn, saved_fraction=1 - gn / gtot, roots=len(gtrie))
by_len = collections.Counter(int(po[p + 1] - po[p]) for p in range(len(S)) if Z["supported"][p])
stats = dict(patterns=len(S), supported=nsup, supported_fraction=nsup / len(S), unsupported={int(k): v for k, v in reasons.items()}, atom_predicates_unique=len(C.preds),
             recursive_envs_unique=len(C.rec_ids), bond_masks_unique=len({int(x) for x in steps["bond"]} | {int(x) for x in back["bond"]}),
             trie_fixed_order=fixed, trie_greedy=greedy, pattern_size_hist={str(k): v for k, v in sorted(by_len.items())})
json.dump(stats, open("research/results/exp-002/trie_stats.json", "w"), indent=1); json.dump(stats, open("experiments/exp-002/catalog/catalog.json", "w"), indent=1)
with open("research/results/exp-002/coverage.md", "w") as f:
    f.write(f"# Compiler coverage (union catalog)\nSupported {nsup}/{len(S)} ({100*nsup/len(S):.2f}%). Unsupported -> RDKit CPU path:\n\n| id | families | reason | SMARTS |\n|---|---|---|---|\n")
    for p, r in sorted(reasons.items()): f.write(f"| {p} | {pats[p]['families']} | {r} | `{S[p][:80]}` |\n")
print(json.dumps({k: v for k, v in stats.items() if k not in ("pattern_size_hist", "unsupported")}, indent=1)); print(reasons)
