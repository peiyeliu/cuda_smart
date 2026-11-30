"""Catalog compiler: RDKit SMARTS query trees -> predicate bytecode + match steps (INTERFACE.md section 2).
We walk RDKit's own parsed query (atom.DescribeQuery()); recursive $() environments are taken from the regenerated SMARTS of the atom
(same traversal order). Unsupported features -> pattern flagged CPU with a reason."""
import re, struct, json, csv, numpy as np
from rdkit import Chem

INSTR = np.dtype([("op", "u1"), ("prim", "u1"), ("lo", "<i2"), ("hi", "<i2"), ("pad", "<u2")])
OP_END, OP_PRIM, OP_AND, OP_OR, OP_NOT, OP_TRUE, OP_REC = 0, 1, 2, 3, 4, 5, 6
PRIM = dict(Z=1, arom=2, total_H=3, implicit_H=4, h_atom=5, degree=6, total_degree=7, ring_count=8, min_ring=9, charge=10, isotope=11,
            total_valence=12, ring_bonds=13, hybrid=14, hetero_nbrs=15, aliph_hetero_nbrs=16, in_ring=17)
LEAF = {"AtomAtomicNum": "Z", "AtomHCount": "total_H", "AtomImplicitHCount": "h_atom", "AtomTotalDegree": "total_degree", "AtomExplicitDegree": "degree",
        "AtomInNRings": "ring_count", "AtomMinRingSize": "min_ring", "AtomFormalCharge": "charge", "AtomIsotope": "isotope", "AtomTotalValence": "total_valence",
        "AtomRingBondCount": "ring_bonds", "AtomHybridization": "hybrid", "AtomIsAromatic": "arom"}
ANYRING = {"ring_count", "min_ring", "ring_bonds"}   # val -1 = "any" (ring_count>=1)
class Unsupported(Exception): pass

def parse_tree(desc):
    """DescribeQuery text -> nested tuples. node = (name, [children]) or (name, text) for leaves."""
    lines = [l for l in desc.split("\n") if l.strip()]
    pos = 0
    def node(depth):
        nonlocal pos
        l = lines[pos]; d = (len(l) - len(l.lstrip())) // 2; assert d == depth, (desc, l)
        pos += 1; name = l.strip(); neg = False
        if name in ("not AtomAnd", "not AtomOr", "not AtomXor", "not BondAnd", "not BondOr", "not BondXor"): neg = True; name = name[4:]
        if neg:
            ch = []
            while pos < len(lines) and (len(lines[pos]) - len(lines[pos].lstrip())) // 2 == depth + 1: ch.append(node(depth + 1))
            return ("AtomNot" if name.startswith("Atom") else "BondNot", (name, ch))
        if name in ("AtomAnd", "AtomOr", "AtomXor", "BondAnd", "BondOr", "BondXor"):
            ch = []
            while pos < len(lines) and (len(lines[pos]) - len(lines[pos].lstrip())) // 2 == depth + 1: ch.append(node(depth + 1))
            return (name, ch)
        return ("leaf", name)
    t = node(0); assert pos == len(lines), desc; return t

def top_level_recursives(smarts):
    out, i = [], 0; depth = 0; k = 0
    while k < len(smarts):
        if smarts.startswith("$(", k):
            d, j = 0, k + 1
            while True:
                d += smarts[j] == "("; d -= smarts[j] == ")"
                if d == 0: break
                j += 1
            out.append(smarts[k + 2:j]); k = j + 1
        else: k += 1
    return out

class Compiler:
    def __init__(self, freq=None, dedup=True):
        self.dedup = dedup   # False (exp-005 S0): one predicate column per pattern-atom occurrence, one environment per occurrence (nested ones duplicated too)
        self.preds, self.pred_ids, self.pred_key = [], {}, []   # code arrays, code-bytes -> id, representative atom key
        self.recs, self.rec_ids = [], {}                         # rec smarts -> id ; per rec: steps
        self.rec_steps, self.rec_back, self.rec_order = {}, {}, []
        self.freq = freq or {}

    # ---- atom predicate bytecode
    def atom_code(self, desc, smarts_atom):
        tree = parse_tree(desc); recs = top_level_recursives(smarts_atom); it = iter(recs); code = []
        def emit(op, prim=0, lo=0, hi=0): code.append((op, prim, lo, hi, 0))
        def walk(n):
            if n[0] in ("AtomAnd", "AtomOr"):
                walk(n[1][0])
                for c in n[1][1:]: walk(c); emit(OP_AND if n[0] == "AtomAnd" else OP_OR)
                return
            if n[0] == "AtomXor": raise Unsupported("atom XOR")
            if n[0] == "AtomNot": walk(n[1]); emit(OP_NOT); return
            l = n[1]
            if l == "AtomNull": emit(OP_TRUE); return
            if l == "not AtomNull": emit(OP_TRUE); emit(OP_NOT); return
            if l.startswith("RecursiveStructure"):
                neg = "not in" in l; rid = self.rec_id(next(it)); emit(OP_REC, 0, rid, 0)
                if neg: emit(OP_NOT)
                return
            m = re.fullmatch(r"(\w+) (-?\d+) (=|!=) val", l)
            if not m: raise Unsupported("atom leaf format: " + l)
            name, v, op = m.group(1), int(m.group(2)), m.group(3)
            if name == "AtomType":
                z = v % 1000; ar = 1 if v >= 1000 else 0
                emit(OP_PRIM, PRIM["Z"], z, z); emit(OP_PRIM, PRIM["arom"], ar, ar); emit(OP_AND)
            elif name == "AtomHasImplicitH":
                emit(OP_PRIM, PRIM["h_atom"], 1, 255)
            elif name == "AtomInRing": emit(OP_PRIM, PRIM["in_ring"], v, v)
            elif name == "AtomHasRingBond": emit(OP_PRIM, PRIM["ring_bonds"], 1, 255)
            elif name == "AtomHasHeteroatomNeighbors": emit(OP_PRIM, PRIM["hetero_nbrs"], 1, 255)
            elif name == "AtomHasAliphaticHeteroatomNeighbors": emit(OP_PRIM, PRIM["aliph_hetero_nbrs"], 1, 255)
            elif name == "AtomNumHeteroatomNeighbors": emit(OP_PRIM, PRIM["hetero_nbrs"], v, v)
            elif name == "AtomNumAliphaticHeteroatomNeighbors": emit(OP_PRIM, PRIM["aliph_hetero_nbrs"], v, v)
            elif name == "AtomIsAliphatic":
                emit(OP_PRIM, PRIM["arom"], 1 - v, 1 - v)
            elif name in LEAF:
                f = LEAF[name]
                if f in ANYRING and v == -1: emit(OP_PRIM, PRIM[f], 1, 255)
                else:
                    if v < -128 or v > 32767: raise Unsupported("value range " + l)
                    emit(OP_PRIM, PRIM[f], v, v)
            else: raise Unsupported("atom primitive " + name)
            if op == "!=": emit(OP_NOT)
        walk(tree); emit(OP_END)
        return np.array(code, INSTR) if False else np.array([tuple(c) for c in code], INSTR)

    def pred_id(self, code, key):
        b = code.tobytes()
        if not self.dedup:
            self.preds.append(code); self.pred_key.append(key); return len(self.preds) - 1
        if b not in self.pred_ids:
            self.pred_ids[b] = len(self.preds); self.preds.append(code); self.pred_key.append(key)
        return self.pred_ids[b]

    def rec_id(self, smarts):
        if self.dedup and smarts in self.rec_ids: return self.rec_ids[smarts]
        q = Chem.MolFromSmarts(smarts)
        if q is None: raise Unsupported("recursive smarts parse: " + smarts)
        steps, back = self.compile_graph(q, root=0)     # may register nested envs first
        rid = len(self.rec_steps); self.rec_ids[smarts] = rid
        self.rec_steps[rid] = steps; self.rec_back[rid] = back; self.rec_order.append(rid)   # nested envs were appended earlier => dependency order
        return rid

    # ---- bond predicate: 10-class mask
    def bond_mask(self, desc):
        tree = parse_tree(desc)
        T = {0: 1, 1: 2, 2: 3, 3: 12}  # class type -> RDKit BondType int; type 4 = other
        def ev(n, t, ring):
            if n[0] in ("BondAnd", "BondOr"):
                r = [ev(c, t, ring) for c in n[1]]; return all(r) if n[0] == "BondAnd" else any(r)
            if n[0] == "BondXor": raise Unsupported("bond XOR")
            if n[0] == "BondNot":
                nm, chs = n[1]
                if nm == "BondXor": raise Unsupported("bond XOR")
                r = [ev(c, t, ring) for c in chs]; return not (all(r) if nm == "BondAnd" else any(r))
            l = n[1]
            if l == "BondNull": return True
            m = re.fullmatch(r"(\w+) (-?\d+) (=|!=) val", l)
            if not m: raise Unsupported("bond leaf: " + l)
            name, v, op = m.group(1), int(m.group(2)), m.group(3)
            if name == "BondOrder":
                if v not in (1, 2, 3, 12): raise Unsupported(f"bond order {v}")
                r = (T.get(t) == v)
            elif name == "SingleOrAromaticBond": r = t in (0, 3)
            elif name == "BondInRing": r = bool(ring) == bool(v)
            else: raise Unsupported("bond primitive " + name)
            return r if op == "=" else not r
        mask = 0
        for c in range(10):
            if ev(tree, c % 5, c // 5): mask |= 1 << c
        return mask

    # ---- pattern graph -> steps
    def graph_of(self, q):
        n = q.GetNumAtoms()
        if n > 64: raise Unsupported("more than 64 pattern atoms")
        if any(a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED for a in q.GetAtoms()): raise Unsupported("chirality")
        if any(b.GetStereo() != Chem.BondStereo.STEREONONE for b in q.GetBonds()): raise Unsupported("bond stereo")
        pid, keys = [], []
        for a in q.GetAtoms():
            key = Chem.MolFragmentToSmarts(q, atomsToUse=[a.GetIdx()])
            code = self.atom_code(a.DescribeQuery(), key); pid.append(self.pred_id(code, key)); keys.append(key)
        bmask = {}
        for b in q.GetBonds():
            m = self.bond_mask(b.DescribeQuery()); bmask[(b.GetBeginAtomIdx(), b.GetEndAtomIdx())] = bmask[(b.GetEndAtomIdx(), b.GetBeginAtomIdx())] = m
        return pid, keys, bmask

    def compile_graph(self, q, root=None):
        pid, keys, bmask = self.graph_of(q); n = q.GetNumAtoms()
        adjl = {i: [] for i in range(n)}
        for (i, j) in bmask: adjl[i].append(j)
        fr = lambda i: self.freq.get(keys[i], 0.5)
        placed, order = set(), []
        def start(cands):
            return min(cands, key=lambda i: (fr(i), -len(adjl[i]), i))
        remaining = set(range(n)); first = True
        while remaining:
            s = root if (first and root is not None) else start(remaining); first = False
            order.append(s); placed.add(s); remaining.discard(s)
            while True:
                fro = [j for i in placed for j in adjl[i] if j not in placed]
                if not fro: break
                nxt = min(set(fro), key=lambda j: (fr(j), -sum(1 for x in adjl[j] if x in placed), j))
                order.append(nxt); placed.add(nxt); remaining.discard(nxt)
        idx = {a: k for k, a in enumerate(order)}
        steps, back = [], []
        for k, a in enumerate(order):
            earlier = sorted([b for b in adjl[a] if idx[b] < k], key=lambda b: idx[b])
            parent = idx[earlier[0]] if earlier else -1; bm = bmask[(a, earlier[0])] if earlier else 0
            bks = [(idx[b], bmask[(a, b)]) for b in earlier[1:]]
            steps.append((pid[a], parent, len(bks), bm, len(back))); back += bks
        return steps, back

def compile_catalog(smarts_list, freq=None, dedup=True):
    C = Compiler(freq, dedup); P = len(smarts_list); pats, reasons = [], {}
    snap = None
    for p, s in enumerate(smarts_list):
        # snapshot compiler state so a failed pattern leaves no orphan predicates/recs (keeps dedup stats clean)
        state = (len(C.preds), dict(C.pred_ids), list(C.pred_key), dict(C.rec_ids), list(C.rec_order), dict(C.rec_steps), dict(C.rec_back))
        try:
            q = Chem.MolFromSmarts(s)
            if q is None: raise Unsupported("smarts parse")
            pats.append(C.compile_graph(q))
        except (Unsupported, Exception) as e:   # any compiler failure (incl. unexpected query-tree shapes) => pattern goes to the RDKit path, reason recorded
            reasons[p] = str(e) if isinstance(e, Unsupported) else "internal:" + type(e).__name__ + ":" + str(e)[:60]; pats.append(None)
            n, C.pred_ids, C.pred_key, C.rec_ids, C.rec_order, C.rec_steps, C.rec_back = state[0], state[1], state[2], state[3], state[4], state[5], state[6]
            C.preds = C.preds[:n]
    return C, pats, reasons

def serialize(C, pats, reasons, P):
    pred_off = np.zeros(len(C.preds) + 1, np.uint32); pred_off[1:] = np.cumsum([len(c) for c in C.preds])
    pred_code = np.concatenate(C.preds) if C.preds else np.zeros(0, INSTR)
    STEP = np.dtype([("pred", "<u2"), ("parent", "i1"), ("n_back", "u1"), ("bond", "<u2"), ("back_off", "<u2")]); BACK = np.dtype([("other", "u1"), ("pad", "u1"), ("bond", "<u2")])
    steps, back, rsteps, rback, rec_step_off = [], [], [], [], [0]
    def add(sb, S, B):
        s, b = sb; base = len(B)
        S.extend((p, par, nb, bm, base + bo) for (p, par, nb, bm, bo) in s); B.extend(b)
    # recursive envs (own arrays rec_steps/rec_back; env k only references envs < k), then patterns (steps/back)
    for rid in C.rec_order: add((C.rec_steps[rid], C.rec_back[rid]), rsteps, rback); rec_step_off.append(len(rsteps))
    pat_step_off = [0]
    for p in range(P):
        if pats[p] is not None: add(pats[p], steps, back)
        pat_step_off.append(len(steps))
    assert list(C.rec_order) == list(range(len(C.rec_order)))
    mk = lambda a, dt: np.array([tuple(x) for x in a], dt) if len(a) else np.zeros(0, dt)
    return dict(n_patterns=np.array(P), supported=np.array([0 if pats[p] is None else 1 for p in range(P)], np.uint8), pred_off=pred_off, pred_code=pred_code,
                rec_step_off=np.array(rec_step_off, np.uint32), rec_order=np.arange(len(C.rec_order), dtype=np.uint32),
                pat_step_off=np.array(pat_step_off, np.uint32), steps=mk(steps, STEP), back=mk([(o, 0, bm) for (o, bm) in back], BACK),
                rec_steps=mk(rsteps, STEP), rec_back=mk([(o, 0, bm) for (o, bm) in rback], BACK))
