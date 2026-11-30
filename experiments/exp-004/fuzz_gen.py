"""E3 SMARTS fuzzer: grammar-generated patterns (primitives stratified; h/H/bracket-H oversampled x5) + mutations of catalog patterns. Deterministic given --seed.
usage: fuzz_gen.py --n 100000 --seed 0 --out research/results/exp-004/fuzz  -> patterns.tsv.gz (id, kind, smarts), coverage.json (primitive-token counts)"""
import argparse, csv, gzip, json, os, re, collections, numpy as np
from rdkit import Chem, RDLogger
RDLogger.DisableLog("rdApp.*")
ap = argparse.ArgumentParser(); ap.add_argument("--n", type=int, default=100000); ap.add_argument("--seed", type=int, default=0); ap.add_argument("--out", default="research/results/exp-004/fuzz")
ap.add_argument("--mut-frac", type=float, default=0.3); a = ap.parse_args()
rng = np.random.default_rng(a.seed); R = lambda n: int(rng.integers(n)); ch = lambda L: L[R(len(L))]
ELEMS = ["C", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si", "Se"]; AROM = ["c", "n", "o", "s", "p"]
def prim(depth=0):
    """returns (token, family)"""
    fam = ch(["elem", "arom", "atomic#", "a", "A", "*", "D", "X", "H", "h", "R", "r", "v", "x", "z", "Z", "charge", "isotope", "hyb", "rec"] + ["H", "h", "H", "h"] * 2)   # H/h oversampled ~x5 total
    if fam == "elem": return ch(ELEMS), fam
    if fam == "arom": return ch(AROM), fam
    if fam == "atomic#": return "#" + str(ch([1, 5, 6, 7, 8, 9, 14, 15, 16, 17, 34, 35, 53])), fam
    if fam in ("a", "A", "*"): return fam, fam
    if fam in ("D", "X", "R", "r", "v", "x", "z", "Z"):
        return fam + ("" if R(6) == 0 else str(R(7) if fam != "r" else ch([3, 4, 5, 6, 7, 8]))), fam
    if fam == "H": return ch(["H", "H0", "H1", "H2", "H3", "H4"]), fam
    if fam == "h": return ch(["h", "h0", "h1", "h2", "h3"]), fam
    if fam == "charge": return ch(["+", "-", "+0", "+1", "-1", "+2", "-2", "++", "--"]), fam
    if fam == "isotope": return str(ch([2, 12, 13, 14, 15, 18])) + ch(["C", "N", "O", "H", ""]) if R(2) else str(ch([13, 15])), fam
    if fam == "hyb": return "^" + str(R(4)), fam
    if fam == "rec" and depth < 2: return "$(" + smarts_graph(depth + 1, max_atoms=4) + ")", fam
    return "C", "elem"
def expr(depth=0):
    n = 1 + R(3); toks = []; fams = []
    for i in range(n):
        t, f = prim(depth); fams.append(f)
        if R(5) == 0: t = "!" + t
        toks.append(t)
    out = toks[0]
    for t in toks[1:]: out += ch(["&", ";", ",", "", "&", ";"]) + t
    return out, fams
def atom(depth=0):
    if R(6) == 0: return ch(["C", "N", "O", "c", "n", "S", "[#6]", "[#7]", "[#8]", "*", "a", "A"]), []
    e, f = expr(depth); return "[" + e + "]", f
BONDS = ["", "-", "=", "#", ":", "~", "@", "!@", "-,=", "-;!@", "=,#", ":,-", "!:", "!-", "-;@", "=;@"]
def smarts_graph(depth=0, max_atoms=8, fams=None):
    n = 1 + R(max_atoms); atoms = [atom(depth) for _ in range(n)]
    if fams is not None:
        for _, f in atoms: fams += f
    par = [-1] + [R(i) for i in range(1, n)]; kids = collections.defaultdict(list)
    for i in range(1, n): kids[par[i]].append(i)
    ring = {}
    if n >= 3 and R(3) == 0:
        u = R(n); v = R(n)
        if u != v and par[u] != v and par[v] != u and u != v: ring = {u: (1, ch(BONDS)), v: (1, "")}
    def emit(i):
        s = atoms[i][0]
        if i in ring: s += ring[i][1] + "1"
        ks = kids[i]; bs = [ch(BONDS) for _ in ks]
        for k, b in list(zip(ks, bs))[:-1]: s += "(" + b + emit(k) + ")"
        if ks: s += bs[-1] + emit(ks[-1])
        return s
    s = emit(0)
    if R(20) == 0: s += "." + smarts_graph(depth, 3)
    return s
TOK = re.compile(r"\$\(|\^\d|[A-Z][a-z]?|[a-z]|#\d+|[DXHhRrvxzZ]\d*|[+-]\d*|\d+")
def mutate(s):
    """one random token-level mutation inside a bracket atom or a bond symbol"""
    spans = [m.span() for m in re.finditer(r"\[[^\[\]]*\]", s)]
    k = R(6)
    if k == 0 and spans:   # numeric +-1
        for _ in range(5):
            b, e = ch(spans); body = s[b:e]; ms = list(re.finditer(r"(?<=[DXHhRrvxzZ])\d|(?<=[+-])\d", body))
            if ms:
                m = ch(ms); v = max(0, int(m.group()) + ch([-1, 1])); return s[:b] + body[:m.start()] + str(v) + body[m.end():] + s[e:]
    if k == 1 and spans:   # append H/h condition
        b, e = ch(spans); return s[:e - 1] + ch(["&H0", "&H1", ";h1", ";h0", "&H2", ",h2", "&!H0", ";H1"]) + s[e - 1:]
    if k == 2 and spans:   # negate a primitive
        b, e = ch(spans); return s[:b + 1] + "!" + s[b + 1:]
    if k == 3:   # bond symbol swap
        ms = list(re.finditer(r"(?<=[\]\)A-Za-z0-9*])[-=#:~@](?=[\[A-Za-z(*])", s))
        if ms: m = ch(ms); return s[:m.start()] + ch(["-", "=", "#", ":", "~", "@"]) + s[m.end():]
    if k == 4 and spans:   # element swap
        b, e = ch(spans); body = s[b:e]; body2 = re.sub(r"#?\b(Cl|Br|C|N|O|S|P|F|I|c|n|o|s)\b", lambda m: ch(ELEMS + AROM), body, count=1); return s[:b] + body2 + s[e:]
    if k == 5 and spans:   # replace one atom expression by a fresh one
        b, e = ch(spans); return s[:b] + "[" + expr()[0] + "]" + s[e:]
    return s
base = [r["smarts"] for r in csv.DictReader(open("experiments/exp-001/catalogs/union.csv"))]
os.makedirs(a.out, exist_ok=True); out = []; seen = set(); cov = collections.Counter(); kinds = collections.Counter(); tries = 0
while len(out) < a.n:
    tries += 1; fams = []
    if R(100) < a.mut_frac * 100: s = mutate(ch(base)); kind = "mutation"
    else: s = smarts_graph(fams=fams); kind = "grammar"
    if s in seen or Chem.MolFromSmarts(s) is None: continue
    seen.add(s); out.append((len(out), kind, s)); kinds[kind] += 1
    for t in TOK.findall(re.sub(r"\$\(.*\)", "$()", s)): cov[re.sub(r"\d+", "n", t) if t[0] not in "#^" else t[0] + "n"] += 1
with gzip.open(f"{a.out}/patterns.tsv.gz", "wt") as f:
    f.write("id\tkind\tsmarts\n"); [f.write(f"{i}\t{k}\t{s}\n") for i, k, s in out]
json.dump(dict(n=len(out), seed=a.seed, attempts=tries, kinds=dict(kinds), primitive_token_counts=dict(cov.most_common())), open(f"{a.out}/coverage.json", "w"), indent=1)
print(len(out), tries, dict(kinds))
