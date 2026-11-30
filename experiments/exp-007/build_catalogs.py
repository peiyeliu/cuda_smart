"""exp-007 B: build the large public SMARTS catalog pool and the nested K series.
usage: python experiments/exp-007/build_catalogs.py   (needs the raw CDK files in research/results/exp-007/catalogs/raw, see catalogs/README.md; data/er/query.smarts)
Sources (public, versions/licences in catalogs/README.md): C1k (experiments/exp-001/catalogs/union.csv, 1155), Klekota-Roth, PubChem, InteLigand/Laggner functional groups (CDK),
MACCS (RDKit MACCSkeys), E&R query.smarts (SIGMo pinned commit), RDKit FilterCatalog sets not in C1k.
Dedup key: Chem.MolToSmarts of the RDKit-parsed query (exact string after RDKit normalisation); unparseable and duplicate entries are dropped and listed in drops.tsv.
Order: C1k (ids 0..1154, unchanged) then the remainder shuffled with numpy default_rng(0). Nested series = prefixes of that order."""
import csv, json, os, re, sys, collections, numpy as np
from rdkit import Chem, RDLogger; RDLogger.DisableLog("rdApp.*")
from rdkit.Chem import MACCSkeys
OUT = "research/results/exp-007/catalogs"; RAW = OUT + "/raw"; os.makedirs(OUT, exist_ok=True)
entries = []   # (source, name, smarts)
for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv")): entries.append(("C1k", r["id"], r["smarts"]))
txt = open(RAW + "/KlekotaRothFingerprinter.java").read(); a_ = txt.index("new String[]"); kr = re.findall(r'"((?:[^"\\]|\\.)*)"', txt[a_:txt.index("}", a_)])   # 4,860 literals (several per line)
entries += [("KlekotaRoth", str(i), s) for i, s in enumerate(kr)]
pc = re.findall(r'countSubstructure\("((?:[^"\\]|\\.)*)"\)', open(RAW + "/PubchemFingerprinter.java").read())
entries += [("PubChem", str(i), s) for i, s in enumerate(pc)]
for l in open(RAW + "/SMARTS_InteLigand.txt"):
    l = l.rstrip("\n")
    if not l.strip() or l.lstrip().startswith("#"): continue
    name, _, sm = l.partition(":"); entries.append(("InteLigand", name.strip(), sm.strip()))
for k, (sm, cnt) in sorted(MACCSkeys.smartsPatts.items()):
    if sm != "?": entries.append(("MACCS", str(k), sm))
entries += [("E&R", str(i), l.strip()) for i, l in enumerate(open("data/er/query.smarts")) if l.strip()]
# RDKit FilterCatalog: the 13 families of C1k already cover every FilterCatalog set the installed RDKit offers (BRENK, CHEMBL_*, NIH, PAINS_A/B/C, ZINC; aggregates are unions of these), so nothing is added here.
n_in = collections.Counter(e[0] for e in entries)
seen, pool, drops = {}, [], []
for src, name, sm in entries:
    m = Chem.MolFromSmarts(sm)
    if m is None: drops.append((src, name, sm, "unparseable")); continue
    key = Chem.MolToSmarts(m)
    if key in seen: drops.append((src, name, sm, "duplicate of pool id %d (%s)" % (seen[key], pool[seen[key]][1]))); pool[seen[key]][4].append(src); continue
    seen[key] = len(pool); pool.append([len(pool), src, name, key, [src]])
c1k = [p for p in pool if p[1] == "C1k"]; rest = [p for p in pool if p[1] != "C1k"]
perm = np.random.default_rng(0).permutation(len(rest)); ordered = c1k + [rest[i] for i in perm]
with open(OUT + "/pool.tsv", "w") as f:
    f.write("pool_id\tfirst_source\tsource_name\tall_sources\tsmarts\n")
    for i, p in enumerate(ordered): f.write("%d\t%s\t%s\t%s\t%s\n" % (i, p[1], p[2], "|".join(sorted(set(p[4]))), p[3]))
with open(OUT + "/drops.tsv", "w") as f:
    f.write("source\tname\tsmarts\treason\n")
    for d in drops: f.write("\t".join(d) + "\n")
N = len(ordered); Ks = sorted({k for k in (1155, 2000, 3000, 5000, 8000, N) if k <= N})
for K in Ks: open(OUT + "/catalog_K%d.smarts" % K, "w").write("\n".join(p[3] for p in ordered[:K]) + "\n")
st = dict(entries_by_source=dict(n_in), unique_pool=N, c1k=len(c1k), new_beyond_c1k=len(rest), drops=len(drops), drops_by_reason=dict(collections.Counter(d[3].split(" of")[0] for d in drops)),
          unique_by_first_source=dict(collections.Counter(p[1] for p in ordered)), K_series=Ks)
json.dump(st, open(OUT + "/stats.json", "w"), indent=1); print(json.dumps(st))
