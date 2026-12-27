// CPU engine (exp-004 F1): arms cpu-a (pair-local lazy predicates, no sharing), cpu-b2 (shared eager predicate/env bit-columns),
// cpu-c2 (+count filter), cpu-d2 (+trie, Tier C), cpu-d2-nofilter. Same compiled catalog_v2 as the GPU arms. OpenMP over molecules.
// Semantics = INTERFACE.md v1.2 / INTERFACE_v2.md. Escapes: pair step budget exceeded -> (mol, pattern) returned for RDKit; env budget exceeded -> whole molecule escapes.
#include "common/types.hpp"
#include "cuda_smarts/cpu_c_api.h"

#include <omp.h>

#include <algorithm>
#include <array>
#include <cstdint>
#include <cstring>
#include <map>
#include <vector>

namespace cuda_smarts {
namespace cpu {

using u32 = std::uint32_t;
using u16 = std::uint16_t;
using u8 = std::uint8_t;
using i8 = std::int8_t;
using i16 = std::int16_t;

/// Per-atom record as packed by python/cuda_smarts/pack.py (ATOM_DTYPE); Instr, Step and Back come from common/types.hpp.
#pragma pack(push, 1)
struct Atom {
  u8 Z, degree, total_degree, total_H, implicit_H, h_atom;
  i8 charge;
  u8 total_valence, flags, ring_count, min_ring, ring_bonds, hybrid, hetero_nbrs, aliph_hetero_nbrs,
      isotope;
};
#pragma pack(pop)
static_assert(sizeof(Atom) == kAtomBytes, "Atom is the 16-byte packed atom record");

struct Cat {
  int P, K, R, HW;
  const u32* pred_off;
  const Instr* code;
  const Step *steps, *rsteps;
  const Back *back, *rback;
  const u32 *pat_step_off, *rec_step_off;
  const u8* supported;
  std::vector<u16> sched;
  // filter
  const u8 *natoms, *nrb, *cf_cnt;
  const u32* cf_off;
  const u16* cf_pred;
  bool has_filter = false;
  // trie
  const Step* tn_step = nullptr;
  const Back* tn_back = nullptr;
  const u32 *tn_first, *tn_child, *tn_end_off, *tn_sub_lo, *tn_sub_hi;
  const u16 *tn_nch, *tn_end_pat, *tn_pat_order, *tn_pat_pos;
  u32 root_first = 0, root_n = 0;
  int n_sup = 0;
  std::vector<Instr> lcode;
  std::vector<std::array<int, 3>>
      leaves; // PRIM instrs rewritten: lo = leaf id (unique (prim,lo,hi) triples)
};
static int g_debug =
    0; // 1: stop after predicate/env evaluation; 2: stop after env evaluation skipped (preds only)
static inline int popc(u64 x) { return __builtin_popcountll(x); }

template <int W> struct Mol {
  int n;
  const Atom* at;
  const u64* adj; // adj[(a*6+r)*W + w]
  inline const u64* row(int a, int r) const { return adj + ((size_t)a * 6 + r) * W; }
};

template <int W> struct Ctx {
  const Cat& C;
  Mol<W> m;
  int mode;
  long budget;
  bool lazy;
  std::vector<u64> col, rcol, lcol;
  std::vector<u32> pst, rst, lst;
  u32 cur = 1; // predicate / env columns (+ validity stamps for lazy mode)
  long nodes = 0;
  bool over = false;
  bool env_over = false;
  int img[64];
  u64 used[W];
  u64 full[W];
  Ctx(const Cat& c, int mode_, long b)
      : C(c), mode(mode_), budget(b), lazy(mode_ == 0), col((size_t)c.K * W), rcol((size_t)c.R * W),
        lcol((size_t)c.leaves.size() * W), pst(c.K, 0), rst(c.R, 0), lst(c.leaves.size(), 0) {}
  void set_mol(const Mol<W>& mm) {
    m = mm;
    memset(full, 0, sizeof full);
    for (int a = 0; a < m.n; a++)
      full[a >> 6] |= 1ULL << (a & 63);
    cur++;
    env_over = false;
  }
  inline const u64* Pcol(int k) {
    if (lazy && pst[k] != cur)
      eval_pred_col(k);
    return &col[(size_t)k * W];
  }
  inline const u64* Rcol(int r) {
    if (lazy && rst[r] != cur)
      eval_env(r);
    return &rcol[(size_t)r * W];
  }
  inline void bondrow(int a, unsigned mask, u64* out) {
    for (int w = 0; w < W; w++)
      out[w] = 0;
    const u64* rg = m.row(a, 5);
    for (int c = 0; c < 10; c++)
      if (mask >> c & 1) {
        const u64* t = m.row(a, c % 5);
        for (int w = 0; w < W; w++)
          out[w] |= (c >= 5) ? (t[w] & rg[w]) : (t[w] & ~rg[w]);
      }
  }
  inline int field(const Atom& A, int prim) const {
    switch (prim) {
    case 1:
      return A.Z;
    case 2:
      return A.flags & 1;
    case 3:
      return A.total_H;
    case 4:
      return A.implicit_H;
    case 5:
      return A.h_atom;
    case 6:
      return A.degree;
    case 7:
      return A.total_degree;
    case 8:
      return A.ring_count;
    case 9:
      return A.min_ring;
    case 10:
      return A.charge;
    case 11:
      return A.isotope;
    case 12:
      return A.total_valence;
    case 13:
      return A.ring_bonds;
    case 14:
      return A.hybrid;
    case 15:
      return A.hetero_nbrs;
    case 16:
      return A.aliph_hetero_nbrs;
    case 17:
      return (A.flags >> 1) & 1;
    default:
      return 0;
    }
  }
  inline const u64* Leaf(int l) {
    u64* o = &lcol[(size_t)l * W];
    if (lst[l] != cur) {
      auto& d = C.leaves[l];
      for (int w = 0; w < W; w++)
        o[w] = 0;
      for (int a = 0; a < m.n; a++) {
        int v = field(m.at[a], d[0]);
        if (v >= d[1] && v <= d[2])
          o[a >> 6] |= 1ULL << (a & 63);
      }
      lst[l] = cur;
    }
    return o;
  }
  void eval_pred_col(int k) {
    // pre-evaluate referenced environments (nested eval_env must not run while we hold bitset state) -- envs reachable via REC ops
    const Instr* p = C.lcode.data() + C.pred_off[k];
    for (const Instr* q = p; q->op != OP_END; q++)
      if (q->op == OP_REC)
        Rcol(q->lo);
    u64 st[8][W];
    int sp = 0;
    u64* o = &col[(size_t)k * W];
    for (;; p++) {
      switch (p->op) {
      case OP_END:
        for (int w = 0; w < W; w++)
          o[w] = st[sp - 1][w];
        pst[k] = cur;
        return;
      case OP_PRIM: {
        const u64* l = Leaf(p->lo);
        for (int w = 0; w < W; w++)
          st[sp][w] = l[w];
        sp++;
        break;
      }
      case OP_AND:
        sp--;
        for (int w = 0; w < W; w++)
          st[sp - 1][w] &= st[sp][w];
        break;
      case OP_OR:
        sp--;
        for (int w = 0; w < W; w++)
          st[sp - 1][w] |= st[sp][w];
        break;
      case OP_NOT:
        for (int w = 0; w < W; w++)
          st[sp - 1][w] = ~st[sp - 1][w] & full[w];
        break;
      case OP_TRUE:
        for (int w = 0; w < W; w++)
          st[sp][w] = full[w];
        sp++;
        break;
      case OP_REC: {
        const u64* rc = Rcol(p->lo);
        for (int w = 0; w < W; w++)
          st[sp][w] = rc[w];
        sp++;
        break;
      }
      }
    }
  }
  // generic DFS over steps S[s0..s1) with back list B; forced>=0 fixes the image of step 0
  bool dfs(const Step* S, const Back* B, int s0, int n, int k, int forced) {
    if (k == n)
      return true;
    const Step& s = S[s0 + k];
    u64 cand[W], tmp[W];
    const u64* pc = Pcol(s.pred);
    if (s.parent < 0) {
      for (int w = 0; w < W; w++)
        cand[w] = full[w];
      if (k == 0 && forced >= 0) {
        for (int w = 0; w < W; w++)
          cand[w] = 0;
        cand[forced >> 6] = 1ULL << (forced & 63);
      }
    } else
      bondrow(img[s.parent], s.bond, cand);
    for (int b = 0; b < s.n_back; b++) {
      const Back& bk = B[s.back_off + b];
      bondrow(img[bk.other], bk.bond, tmp);
      for (int w = 0; w < W; w++)
        cand[w] &= tmp[w];
    }
    for (int w = 0; w < W; w++)
      cand[w] &= pc[w] & ~used[w];
    for (int w = 0; w < W; w++)
      while (cand[w]) {
        u64 low = cand[w] & -cand[w];
        int a = w * 64 + __builtin_ctzll(low);
        cand[w] ^= low;
        if (++nodes > budget) {
          over = true;
          return false;
        }
        img[k] = a;
        used[w] |= low;
        bool r = dfs(S, B, s0, n, k + 1, forced);
        used[w] &= ~low;
        if (r)
          return true;
        if (over)
          return false;
      }
    return false;
  }
  void eval_env(int r) {
    // preds needed by this env's steps
    int s0 = C.rec_step_off[r], s1 = C.rec_step_off[r + 1], n = s1 - s0;
    u64* o = &rcol[(size_t)r * W];
    for (int w = 0; w < W; w++)
      o[w] = 0;
    rst[r] = cur; // set before recursion is fine: dependencies are acyclic
    // evaluate every predicate (and thereby nested envs) BEFORE any DFS state is live (nested eval_env reuses used/img/nodes)
    for (int i = 0; i < n; i++)
      Pcol(C.rsteps[s0 + i].pred);
    const u64* a0 = Pcol(C.rsteps[s0].pred);
    u64 anchors[W];
    for (int w = 0; w < W; w++)
      anchors[w] = a0[w];
    for (int w = 0; w < W; w++) {
      u64 x = anchors[w];
      while (x) {
        u64 low = x & -x;
        int a = w * 64 + __builtin_ctzll(low);
        x ^= low;
        memset(used, 0, sizeof used);
        nodes = 0;
        over = false;
        used[a >> 6] |= 1ULL << (a & 63);
        img[0] = a;
        bool ok = dfs(C.rsteps, C.rback, s0, n, 1, -1);
        if (over) {
          env_over = true;
          over = false;
        } else if (ok)
          o[w] |= low;
      }
    }
  }
  void eval_all_shared() {
    for (u16 e : C.sched) {
      if (e & 0x8000) {
        if (g_debug != 2)
          eval_env(e & 0x7fff);
      } else
        eval_pred_col(e);
    }
    // mark valid (not needed: non-lazy)
  }
  bool match_pattern(int p) { // true / false; sets over on budget
    int s0 = C.pat_step_off[p], n = C.pat_step_off[p + 1] - s0;
    if (lazy)
      for (int i = 0; i < n; i++)
        Pcol(C.steps[s0 + i].pred); // pair-local evaluation before the DFS starts (see eval_env)
    memset(used, 0, sizeof used);
    nodes = 0;
    over = false;
    return dfs(C.steps, C.back, s0, n, 0, -1);
  }
  bool alive(int p, const int* cnt, int nbonds) {
    if (m.n < C.natoms[p] || nbonds < C.nrb[p])
      return false;
    for (u32 j = C.cf_off[p]; j < C.cf_off[p + 1]; j++)
      if (cnt[C.cf_pred[j]] < C.cf_cnt[j])
        return false;
    return true;
  }
  // ---- trie (d2)
  std::vector<u64> pend;
  std::vector<u8> aliveb;
  int HWp = 0;
  inline bool pending_range(u32 lo, u32 hi) {
    if (lo >= hi)
      return false;
    u32 wl = lo >> 6, wh = (hi - 1) >> 6;
    for (u32 w = wl; w <= wh; w++) {
      u64 x = pend[w];
      if (w == wl)
        x &= ~0ULL << (lo & 63);
      if (w == wh && (hi & 63))
        x &= (1ULL << (hi & 63)) - 1;
      if (x)
        return true;
    }
    return false;
  }
  void tdfs(int i, int d, u64* hits) {
    if (!pending_range(C.tn_sub_lo[i], C.tn_sub_hi[i]))
      return;
    const Step& s = C.tn_step[i];
    u64 cand[W], tmp[W];
    const u64* pc = Pcol(s.pred);
    if (s.parent < 0)
      for (int w = 0; w < W; w++)
        cand[w] = full[w];
    else
      bondrow(img[s.parent], s.bond, cand);
    for (int b = 0; b < s.n_back; b++) {
      const Back& bk = C.tn_back[s.back_off + b];
      bondrow(img[bk.other], bk.bond, tmp);
      for (int w = 0; w < W; w++)
        cand[w] &= tmp[w];
    }
    for (int w = 0; w < W; w++)
      cand[w] &= pc[w] & ~used[w];
    for (int w = 0; w < W; w++)
      while (cand[w]) {
        u64 low = cand[w] & -cand[w];
        int a = w * 64 + __builtin_ctzll(low);
        cand[w] ^= low;
        if (++nodes > budget) {
          over = true;
          return;
        }
        img[d] = a;
        used[w] |= low;
        for (u32 j = C.tn_end_off[i]; j < C.tn_end_off[i + 1]; j++) {
          int q = C.tn_end_pat[j];
          if (aliveb[q]) {
            hits[q >> 6] |= 1ULL << (q & 63);
            u32 pos = C.tn_pat_pos[q];
            pend[pos >> 6] &= ~(1ULL << (pos & 63));
          }
        }
        for (u32 c = 0; c < C.tn_nch[i]; c++) {
          tdfs(C.tn_child[C.tn_first[i] + c], d + 1, hits);
          if (over) {
            used[w] &= ~low;
            return;
          }
        }
        used[w] &= ~low;
        if (!pending_range(C.tn_sub_lo[i], C.tn_sub_hi[i]))
          return;
      }
  }
};

template <int W>
static void run_chunk(const Cat& C, int mode, long budget, int n_mols, const u32* atom_off,
                      const Atom* atoms, const u64* adj, u64* hits, int nthreads, long* esc,
                      long esc_cap, long* esc_n, long* stats) {
  *esc_n = 0;
  long total_nodes = 0, mol_esc = 0, pair_esc = 0, alive_pairs = 0;
#pragma omp parallel num_threads(nthreads)                                                         \
    reduction(+ : total_nodes, mol_esc, pair_esc, alive_pairs)
  {
    Ctx<W> X(C, mode, budget);
    std::vector<int> cnt(C.K);
    std::vector<long> myesc;
    X.pend.assign((C.n_sup + 63) / 64 + 1, 0);
    X.aliveb.assign(C.P, 0);
#pragma omp for schedule(dynamic, 32)
    for (int mi = 0; mi < n_mols; mi++) {
      u32 o = atom_off[mi];
      Mol<W> mm;
      mm.n = atom_off[mi + 1] - o;
      mm.at = atoms + o;
      mm.adj = adj + (size_t)o * 6 * W;
      u64* h = hits + (size_t)mi * C.HW;
      X.set_mol(mm);
      bool mesc = false;
      if (mode == 0) { // cpu-a: pair-local lazy evaluation, no sharing across patterns
        for (int p = 0; p < C.P; p++) {
          if (!C.supported[p])
            continue;
          X.cur++;
          X.env_over = false;
          bool r = X.match_pattern(p);
          if (X.over || X.env_over) {
            myesc.push_back(mi);
            myesc.push_back(p);
            pair_esc++;
          } else if (r)
            h[p >> 6] |= 1ULL << (p & 63);
          total_nodes += X.nodes;
        }
        continue;
      }
      X.eval_all_shared();
      if (X.env_over) {
        mesc = true;
      }
      if (g_debug == 1 || g_debug == 2)
        continue;
      if (mesc) {
        for (int p = 0; p < C.P; p++)
          if (C.supported[p]) {
            myesc.push_back(mi);
            myesc.push_back(p);
          }
        mol_esc++;
        continue;
      }
      int nb = 0;
      for (int a = 0; a < mm.n; a++)
        for (int w = 0; w < W; w++)
          nb += popc(mm.adj[((size_t)a * 6 + 5) * W + w]);
      nb /= 2;
      bool filt = (mode == 2 || mode == 3);
      if (filt)
        for (int k = 0; k < C.K; k++) {
          int c = 0;
          const u64* cc = &X.col[(size_t)k * W];
          for (int w = 0; w < W; w++)
            c += popc(cc[w]);
          cnt[k] = c;
        }
      if (mode == 1 || mode == 2) {
        for (int p = 0; p < C.P; p++) {
          if (!C.supported[p])
            continue;
          if (filt) {
            bool al = X.alive(p, cnt.data(), nb);
            if (!al)
              continue;
            alive_pairs++;
          }
          bool r = X.match_pattern(p);
          total_nodes += X.nodes;
          if (X.over) {
            myesc.push_back(mi);
            myesc.push_back(p);
            pair_esc++;
          } else if (r)
            h[p >> 6] |= 1ULL << (p & 63);
        }
      } else { // 3 = d2, 4 = d2 without filter
        std::fill(X.pend.begin(), X.pend.end(), 0);
        std::fill(X.aliveb.begin(), X.aliveb.end(), 0);
        for (int p = 0; p < C.P; p++) {
          if (!C.supported[p])
            continue;
          bool al = (mode == 4) ? true : X.alive(p, cnt.data(), nb);
          X.aliveb[p] = al;
          if (al) {
            u32 pos = C.tn_pat_pos[p];
            X.pend[pos >> 6] |= 1ULL << (pos & 63);
            alive_pairs++;
          }
        }
        for (u32 c = 0; c < C.root_n; c++) {
          int ci = C.tn_child[C.root_first + c];
          memset(X.used, 0, sizeof X.used);
          X.nodes = 0;
          X.over = false;
          X.tdfs(ci, 0, h);
          total_nodes += X.nodes;
          if (X.over) {
            for (u32 j = C.tn_sub_lo[ci]; j < C.tn_sub_hi[ci]; j++) {
              u32 pos = j;
              if (X.pend[pos >> 6] >> (pos & 63) & 1) {
                myesc.push_back(mi);
                myesc.push_back(C.tn_pat_order[j]);
                pair_esc++;
              }
            }
          }
        }
      }
    }
#pragma omp critical
    {
      for (size_t i = 0; i + 1 < myesc.size(); i += 2) {
        if (*esc_n < esc_cap) {
          esc[2 * *esc_n] = myesc[i];
          esc[2 * *esc_n + 1] = myesc[i + 1];
        }
        (*esc_n)++;
      }
    }
  }
  stats[0] = total_nodes;
  stats[1] = mol_esc;
  stats[2] = pair_esc;
  stats[3] = alive_pairs;
}

} // namespace cpu
} // namespace cuda_smarts

using namespace cuda_smarts::cpu;
using namespace cuda_smarts;

extern "C" {
void* cpu_catalog_create(int P, int K, int R, const u32* pred_off, const void* code,
                         const void* steps, const void* back, const u32* pat_step_off,
                         const u8* supported, const void* rsteps, const void* rback,
                         const u32* rec_step_off, int nsched, const u16* sched) {
  Cat* c = new Cat();
  c->P = P;
  c->K = K;
  c->R = R;
  c->HW = (P + 63) / 64;
  c->pred_off = pred_off;
  c->code = (const Instr*)code;
  c->steps = (const Step*)steps;
  c->back = (const Back*)back;
  c->pat_step_off = pat_step_off;
  c->supported = supported;
  c->rsteps = (const Step*)rsteps;
  c->rback = (const Back*)rback;
  c->rec_step_off = rec_step_off;
  c->sched.assign(sched, sched + nsched);
  for (int p = 0; p < P; p++)
    c->n_sup += supported[p] ? 1 : 0;
  {
    std::map<std::array<int, 3>, int> id;
    u32 ncode = pred_off[K];
    c->lcode.assign(c->code, c->code + ncode);
    for (u32 i = 0; i < ncode; i++)
      if (c->lcode[i].op == OP_PRIM) {
        std::array<int, 3> key = {c->code[i].prim, c->code[i].lo, c->code[i].hi};
        auto it = id.find(key);
        if (it == id.end()) {
          it = id.emplace(key, (int)c->leaves.size()).first;
          c->leaves.push_back(key);
        }
        c->lcode[i].lo = (i16)it->second;
      }
  }
  return c;
}
void cpu_set_filter(void* h, const u8* natoms, const u8* nrb, const u32* cf_off, const u16* cf_pred,
                    const u8* cf_cnt) {
  Cat* c = (Cat*)h;
  c->natoms = natoms;
  c->nrb = nrb;
  c->cf_off = cf_off;
  c->cf_pred = cf_pred;
  c->cf_cnt = cf_cnt;
  c->has_filter = true;
}
void cpu_set_trie(void* h, const void* tn_step, const void* tn_back, const u32* first,
                  const u16* nch, const u32* child, const u32* end_off, const u16* end_pat,
                  const u32* lo, const u32* hi, const u16* order, const u16* pos, u32 root_first,
                  u32 root_n) {
  Cat* c = (Cat*)h;
  c->tn_step = (const Step*)tn_step;
  c->tn_back = (const Back*)tn_back;
  c->tn_first = first;
  c->tn_nch = nch;
  c->tn_child = child;
  c->tn_end_off = end_off;
  c->tn_end_pat = end_pat;
  c->tn_sub_lo = lo;
  c->tn_sub_hi = hi;
  c->tn_pat_order = order;
  c->tn_pat_pos = pos;
  c->root_first = root_first;
  c->root_n = root_n;
}
void cpu_set_debug(int d) { g_debug = d; }
// exp-005 bound: give every PRIM instruction occurrence its own leaf bitset (no leaf sharing across columns), so that the no-dedup arm has no sharing at all
void cpu_leaves_per_occurrence(void* h) {
  Cat* c = (Cat*)h;
  c->leaves.clear();
  u32 ncode = c->pred_off[c->K];
  c->lcode.assign(c->code, c->code + ncode);
  for (u32 i = 0; i < ncode; i++)
    if (c->lcode[i].op == OP_PRIM) {
      c->leaves.push_back({c->code[i].prim, c->code[i].lo, c->code[i].hi});
      c->lcode[i].lo = (i16)(c->leaves.size() - 1);
    }
}
void cpu_catalog_free(void* h) { delete (Cat*)h; }
// mode: 0 cpu-a, 1 cpu-b2, 2 cpu-c2, 3 cpu-d2, 4 cpu-d2-nofilter. hits: u64[n_mols][HW] zeroed by caller. esc: pairs (mol,pat) as long[2*cap].
int cpu_match(void* h, int W, int mode, long budget, int nthreads, int n_mols, const u32* atom_off,
              const void* atoms, const u64* adj, u64* hits, long* esc, long esc_cap, long* esc_n,
              long* stats) {
  const Cat& C = *(Cat*)h;
  const Atom* a = (const Atom*)atoms;
  switch (W) {
  case 1:
    run_chunk<1>(C, mode, budget, n_mols, atom_off, a, adj, hits, nthreads, esc, esc_cap, esc_n,
                 stats);
    break;
  case 2:
    run_chunk<2>(C, mode, budget, n_mols, atom_off, a, adj, hits, nthreads, esc, esc_cap, esc_n,
                 stats);
    break;
  case 4:
    run_chunk<4>(C, mode, budget, n_mols, atom_off, a, adj, hits, nthreads, esc, esc_cap, esc_n,
                 stats);
    break;
  default:
    return -1;
  }
  return 0;
}
}

// ---- decoding of hit bits (OpenMP, on the engine's own threads): sorted (row, column) pairs and dense rows, the same for any thread count
namespace {
constexpr int kDecodeBlock = 256; // rows per block
inline uint64_t last_word_mask(int n_cols) {
  const int r = n_cols & 63;
  return r ? ((uint64_t(1) << r) - 1) : ~uint64_t(0);
}
int64_t row_count(const unsigned long long* row, int hw, int n_cols) {
  int64_t c = 0;
  for (int w = 0; w < hw; ++w) {
    uint64_t x = row[w];
    if (w == hw - 1 && n_cols > 0)
      x &= last_word_mask(n_cols);
    c += __builtin_popcountll(x);
  }
  return c;
}
} // namespace

extern "C" {
// NOLINTBEGIN(bugprone-easily-swappable-parameters): C ABI, the argument order is fixed by the Python wrappers
// number of hit bits among the first n_cols columns of n_rows rows of hw words
int64_t cpu_decode_count(const unsigned long long* hits, int n_rows, int hw, int n_cols,
                         int nthreads) {
  int64_t total = 0;
#pragma omp parallel for num_threads(nthreads) schedule(static) reduction(+ : total)
  for (int i = 0; i < n_rows; ++i)
    total += row_count(hits + (size_t)i * hw, hw, n_cols);
  return total;
}

// (row_offset + row, column) of every hit bit, ordered by (row, column); rows int64[total], cols int32[total] (total from cpu_decode_count)
int64_t cpu_decode_fill(const unsigned long long* hits, int n_rows, int hw, int n_cols,
                        int64_t row_offset, int nthreads, int64_t* rows, int32_t* cols) {
  const int nb = (n_rows + kDecodeBlock - 1) / kDecodeBlock;
  std::vector<int64_t> start(nb + 1, 0);
#pragma omp parallel for num_threads(nthreads) schedule(static)
  for (int b = 0; b < nb; ++b) {
    int64_t c = 0;
    for (int i = b * kDecodeBlock; i < std::min(n_rows, (b + 1) * kDecodeBlock); ++i)
      c += row_count(hits + (size_t)i * hw, hw, n_cols);
    start[b + 1] = c;
  }
  for (int b = 0; b < nb; ++b)
    start[b + 1] += start[b];
#pragma omp parallel for num_threads(nthreads) schedule(dynamic, 1)
  for (int b = 0; b < nb; ++b) {
    int64_t k = start[b];
    for (int i = b * kDecodeBlock; i < std::min(n_rows, (b + 1) * kDecodeBlock); ++i) {
      const unsigned long long* row = hits + (size_t)i * hw;
      for (int w = 0; w < hw; ++w) {
        uint64_t x = row[w];
        if (w == hw - 1 && n_cols > 0)
          x &= last_word_mask(n_cols);
        while (x) {
          rows[k] = row_offset + i;
          cols[k++] = (int32_t)(w * 64 + __builtin_ctzll(x));
          x &= x - 1;
        }
      }
    }
  }
  return start[nb];
}

// dense rows: out[row_map[i] * stride + column] = 1 for every hit bit (row_map == nullptr: row i); out is zeroed by the caller
void cpu_decode_dense(const unsigned long long* hits, int n_rows, int hw, int n_cols,
                      const int64_t* row_map, unsigned char* out, int64_t stride, int nthreads) {
#pragma omp parallel for num_threads(nthreads) schedule(static)
  for (int i = 0; i < n_rows; ++i) {
    const unsigned long long* row = hits + (size_t)i * hw;
    unsigned char* o = out + (row_map ? row_map[i] : i) * stride;
    for (int w = 0; w < hw; ++w) {
      uint64_t x = row[w];
      if (w == hw - 1 && n_cols > 0)
        x &= last_word_mask(n_cols);
      while (x) {
        o[w * 64 + __builtin_ctzll(x)] = 1;
        x &= x - 1;
      }
    }
  }
}
// NOLINTEND(bugprone-easily-swappable-parameters)
}
