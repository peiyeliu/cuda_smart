"""CPU reference of arms b (shared P), c (+count filter), d (+trie) over catalog_v2 (INTERFACE_v2.md). Oracle for the GPU arms."""
import numpy as np
from .compile import OP_END, OP_PRIM, OP_AND, OP_OR, OP_NOT, OP_TRUE, OP_REC, PRIM
from .refmatch import Catalog, MolView, match_steps, FIELD

class Catalog2(Catalog):
    def __init__(self, z):
        super().__init__(z); self.K = int(z["n_pred"]); self.sched = z["sched"].tolist()
        self.natoms = z["pat_natoms"]; self.nrb = z["pat_nring_bonds"]; self.cf_off = z["cf_off"]; self.cf_pred = z["cf_pred"]; self.cf_cnt = z["cf_cnt"]
        self.tn_step = z["tn_step"].tolist(); self.tn_back = z["tn_back"].tolist(); self.tn_first = z["tn_first_child"]; self.tn_nch = z["tn_n_child"]
        self.tn_child = z["tn_child_idx"]; self.tn_end_off = z["tn_end_off"]; self.tn_end_pat = z["tn_end_pat"]
        self.tn_lo = z["tn_sub_lo"]; self.tn_hi = z["tn_sub_hi"]; self.tn_order = z["tn_pat_order"]
        self.root_first = int(z["trie_root_first"]); self.root_n = int(z["trie_root_n"])

def vec_pred(code, F, flags, rec, n):
    st = []
    for (op, prim, lo, hi, _) in code:
        if op == OP_END: break
        if op == OP_PRIM:
            if prim == PRIM["arom"]: v = flags & 1
            elif prim == PRIM["in_ring"]: v = (flags >> 1) & 1
            else: v = F[prim]
            st.append((v >= lo) & (v <= hi))
        elif op == OP_AND: y = st.pop(); st[-1] = st[-1] & y
        elif op == OP_OR: y = st.pop(); st[-1] = st[-1] | y
        elif op == OP_NOT: st[-1] = ~st[-1]
        elif op == OP_TRUE: st.append(np.ones(n, bool))
        elif op == OP_REC: st.append(rec[lo])
    return st[-1]

def compute_P(cat, mv):
    """returns Pcol[k] (bool array over atoms) for all K preds and rec[r] (bool arrays) via the schedule."""
    n = mv.n; F = {k: np.array(v, np.int16) for k, v in mv._f.items()}; F[10] = np.array([x - 256 if x > 127 else x for x in mv._f[10]], np.int16)
    flags = np.array(mv.flags); Pcol = [None] * cat.K; rec = [None] * cat.R
    for e in cat.sched:
        if e & 0x8000:
            r = e & 0x7FFF; s0, s1 = cat.rec_range[r]; ok = [[bool(Pcol[cat.rsteps[s][0]][a]) for a in range(n)] for s in range(s0, s1)]
            out = np.zeros(n, bool)
            for a in range(n):
                if ok[0][a] and match_steps(cat, s0, s1, mv, ok, first=a, steps=cat.rsteps, back=cat.rback): out[a] = True
            rec[r] = out
        else: Pcol[e] = vec_pred(cat.pred[e], F, flags, rec, n)
    return Pcol, rec

def filter_alive(cat, mv, Pcol, nrb_mol):
    cnt = np.array([int(c.sum()) for c in Pcol]); alive = np.zeros(cat.P, bool)
    for p in range(cat.P):
        if not cat.supported[p] or mv.n < cat.natoms[p] or nrb_mol < cat.nrb[p]: continue
        lo, hi = int(cat.cf_off[p]), int(cat.cf_off[p + 1])
        alive[p] = bool(np.all(cnt[cat.cf_pred[lo:hi]] >= cat.cf_cnt[lo:hi]))
    return alive

def ring_bonds(mv): return sum(bin(r[5]).count("1") for r in mv.rows) // 2

def match_b(cat, mv, Pcol=None, alive=None):
    Pcol = Pcol or compute_P(cat, mv)[0]; hits = []
    for p in range(cat.P):
        if not cat.supported[p] or (alive is not None and not alive[p]): continue
        s0, s1 = cat.pat_range[p]; ok = [Pcol[cat.steps[s][0]].tolist() for s in range(s0, s1)]
        if match_steps(cat, s0, s1, mv, ok): hits.append(p)
    return hits

def match_c(cat, mv):
    Pcol, _ = compute_P(cat, mv); return match_b(cat, mv, Pcol, filter_alive(cat, mv, Pcol, ring_bonds(mv)))

def match_d(cat, mv, use_filter=True):
    Pcol, _ = compute_P(cat, mv); alive = filter_alive(cat, mv, Pcol, ring_bonds(mv)) if use_filter else cat.supported.astype(bool)
    hit = np.zeros(cat.P, bool); img = [0] * 64; Pl = [c.tolist() for c in Pcol]
    def pending(i):
        return any(alive[q] and not hit[q] for q in cat.tn_order[cat.tn_lo[i]:cat.tn_hi[i]])
    def dfs(i, d, used):
        if not pending(i): return
        pred, par, nb, bm, bo = cat.tn_step[i]
        cand = mv.full & ~used if par < 0 else mv.bondrow(img[par], bm) & ~used
        for (oth, _, bmask) in cat.tn_back[bo:bo + nb]: cand &= mv.bondrow(img[oth], bmask)
        col = Pl[pred]
        while cand:
            low = cand & -cand; a = low.bit_length() - 1; cand ^= low
            if not col[a]: continue
            img[d] = a
            for q in cat.tn_end_pat[cat.tn_end_off[i]:cat.tn_end_off[i + 1]]:
                if alive[q]: hit[q] = True
            for c in cat.tn_child[cat.tn_first[i]:cat.tn_first[i] + cat.tn_nch[i]]:
                dfs(int(c), d + 1, used | low)
            if not pending(i): return
    for c in cat.tn_child[cat.root_first:cat.root_first + cat.root_n]: dfs(int(c), 0, 0)
    return np.nonzero(hit)[0].tolist()
