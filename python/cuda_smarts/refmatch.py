"""Pure-python reference matcher over the packed format + compiled catalog (INTERFACE.md semantics). For testing the packer/compiler
independently of any GPU code; also the oracle for kernel debugging."""
import numpy as np
from .compile import OP_END, OP_PRIM, OP_AND, OP_OR, OP_NOT, OP_TRUE, OP_REC, PRIM

FIELD = {1: "Z", 3: "total_H", 4: "implicit_H", 5: "h_atom", 6: "degree", 7: "total_degree", 8: "ring_count", 9: "min_ring", 10: "charge", 11: "isotope",
         12: "total_valence", 13: "ring_bonds", 14: "hybrid", 15: "hetero_nbrs", 16: "aliph_hetero_nbrs"}

class Catalog:
    def __init__(self, z):
        self.z = z; self.pred = [z["pred_code"][z["pred_off"][i]:z["pred_off"][i + 1]].tolist() for i in range(len(z["pred_off"]) - 1)]
        self.steps = z["steps"].tolist(); self.back = z["back"].tolist(); self.rsteps = z["rec_steps"].tolist(); self.rback = z["rec_back"].tolist()
        self.R = len(z["rec_step_off"]) - 1; self.P = int(z["n_patterns"])
        self.rec_range = [(int(z["rec_step_off"][r]), int(z["rec_step_off"][r + 1])) for r in range(self.R)]
        self.pat_range = [(int(z["pat_step_off"][p]), int(z["pat_step_off"][p + 1])) for p in range(self.P)]
        self.supported = z["supported"]

class MolView:
    def __init__(self, atoms, adj):
        n = len(atoms); W = adj.shape[2]; self.n = n; self.atoms = atoms
        self.rows = [[sum(int(adj[a, r, w]) << (64 * w) for w in range(W)) for r in range(6)] for a in range(n)]
        self.full = (1 << n) - 1
        self.flags = [int(x) for x in atoms["flags"]]
        self._f = {k: [int(x) for x in atoms[v]] for k, v in FIELD.items()}
    def bondrow(self, a, mask):
        R = self.rows[a]; out = 0
        for c in range(10):
            if mask >> c & 1:
                t = R[c % 5]; out |= (t & R[5]) if c >= 5 else (t & ~R[5])
        return out

def eval_pred(code, mv, a, rec):
    st = []
    for (op, prim, lo, hi, _) in code:
        if op == OP_END: break
        if op == OP_PRIM:
            if prim == PRIM["arom"]: v = mv.flags[a] & 1
            elif prim == PRIM["in_ring"]: v = (mv.flags[a] >> 1) & 1
            else: v = mv._f[prim][a]
            if prim == PRIM["charge"] and v > 127: v -= 256
            st.append(lo <= v <= hi)
        elif op == OP_AND: y = st.pop(); st[-1] = st[-1] and y
        elif op == OP_OR: y = st.pop(); st[-1] = st[-1] or y
        elif op == OP_NOT: st[-1] = not st[-1]
        elif op == OP_TRUE: st.append(True)
        elif op == OP_REC: st.append(bool(rec[a] >> lo & 1))
    return st[-1]

def match_steps(cat, s0, s1, mv, ok, first=None, steps=None, back=None):
    """ok[step][atom]: precomputed predicate truth. first: force step 0 -> atom `first`."""
    steps = steps or cat.steps; back = back if back is not None else cat.back; n = s1 - s0; img = [0] * n
    def rec(k, used):
        if k == n: return True
        (pred, par, nb, bm, bo) = steps[s0 + k]
        if par < 0:
            cand = mv.full & ~used
            if k == 0 and first is not None: cand &= 1 << first
        else: cand = mv.bondrow(img[par], bm) & ~used
        for (oth, _, bmask) in back[bo:bo + nb]:
            cand &= mv.bondrow(img[oth], bmask)
        while cand:
            lowbit = cand & -cand; a = lowbit.bit_length() - 1; cand ^= lowbit
            if not ok[k][a]: continue
            img[k] = a
            if rec(k + 1, used | lowbit): return True
        return False
    return rec(0, 0)

def match_mol(cat, mv, pats=None):
    rec = [0] * mv.n
    for r in range(cat.R):
        s0, s1 = cat.rec_range[r]
        ok = [[eval_pred(cat.pred[cat.rsteps[s][0]], mv, a, rec) for a in range(mv.n)] for s in range(s0, s1)]
        for a in range(mv.n):
            if ok[0][a] and match_steps(cat, s0, s1, mv, ok, first=a, steps=cat.rsteps, back=cat.rback): rec[a] |= 1 << r
    hits = []
    for p in (range(cat.P) if pats is None else pats):
        if not cat.supported[p]: continue
        s0, s1 = cat.pat_range[p]
        ok = [[eval_pred(cat.pred[cat.steps[s][0]], mv, a, rec) for a in range(mv.n)] for s in range(s0, s1)]
        if match_steps(cat, s0, s1, mv, ok): hits.append(p)
    return hits
