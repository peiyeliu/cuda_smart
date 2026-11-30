// exp-002 arm (a1): per-molecule block, one thread per (molecule, pattern) pair, no cross-pattern sharing.
// Block = 4 warps handles one molecule: molecule staged once in shared memory; warp w takes patterns
// 32*(w + 4k) .. +31 (one pattern per lane), lanes ballot their has-match bits into one 32-bit hit word.
// Recursive environments are evaluated per pair, only those the pattern references (no reuse across patterns).
// Layout: experiments/exp-002/INTERFACE.md (v1.1). Exactness-first: step budget exceeded -> escape queue.
#include <cuda_runtime.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <type_traits>
#include <algorithm>

#define CK(x) do { cudaError_t e_ = (x); if (e_ != cudaSuccess) { fprintf(stderr, "CUDA %s:%d %s\n", __FILE__, __LINE__, cudaGetErrorString(e_)); return -1; } } while (0)

typedef unsigned long long u64;
struct Instr { uint8_t op, prim; int16_t lo, hi; uint16_t pad; };            // 8 B
struct Step { uint16_t pred; int8_t parent; uint8_t n_back; uint16_t bond; uint16_t back_off; };  // 8 B
struct Back { uint8_t other, pad; uint16_t bond; };                          // 4 B
struct DevCatalog {
  const int* pred_off; const Instr* pred_code;
  const Step* steps; const Back* back; const int* pat_step_off; const uint8_t* pat_ok;
  const Step* rec_steps; const Back* rec_back; const int* rec_step_off;
  u64* gP; size_t gPw;   // b2-global: per-block global scratch for the predicate matrix (gPw words per block)
  const int* lvl_off; const uint16_t* lvl_entry; int n_lvl, nbw, K, R;   // arms b/c/d: level-ordered schedule (entry<0x8000: predicate, else 0x8000|env)
  const int* cf_off; const uint16_t* cf_pred; const uint8_t* cf_cnt; const uint8_t* pat_natoms; const uint8_t* pat_nring;   // count filter (arm c)
  const Step* tn_step; const Back* tn_back; const uint8_t* tn_depth; const uint32_t* tn_first; const uint16_t* tn_nchild; const uint32_t* tn_end_off; const uint16_t* tn_end_pat;
  const uint32_t* tn_lo; const uint32_t* tn_hi; const uint16_t* tn_order; const uint16_t* tn_pos; const uint32_t* tn_child; const int* rq_rc; const int* rq_k; int n_rq; int root_first, root_n, n_sup;   // trie (arm d)
  unsigned long long* stats; int phase, f1;   // diagnostics: stats[0]=pattern DFS steps [1]=env steps [2]=pairs pruned by filter [3]=pairs considered; phase 1=P only,2=+filter,0=full; f1=budget semantics (per root atom)
  const int* perm;                                   // scheduling order of patterns (position -> pattern id)
  const int* pat_rec_off; const int* pat_rec;      // per pattern: environments needed, dependency order
  const uint8_t* leaf_prim; const int16_t* leaf_lo; const int16_t* leaf_hi; int n_leaf;   // b2-nodedup-sl: unique (prim, lo, hi) leaves; Instr.pad = leaf id
  int M;
};
enum { OP_END = 0, OP_PRIM = 1, OP_AND = 2, OP_OR = 3, OP_NOT = 4, OP_TRUE = 5, OP_REC = 6 };
constexpr int kMaxSteps = 32, kMaxRec = 64;

template <int W> struct Mol { const uint8_t* atoms; const u64* adj; int n; };   // shared memory; adj = [atom][6][W]

__device__ __forceinline__ int prim_val(const uint8_t* r, int prim) {            // AtomRec byte order = ATOM_DTYPE in src/cspk/pack.py
  switch (prim) {
    case 1: return r[0];  case 2: return r[8] & 1; case 3: return r[3];  case 4: return r[4];  case 5: return r[5];
    case 6: return r[1];  case 7: return r[2];     case 8: return r[9];  case 9: return r[10]; case 10: return (int)(int8_t)r[6];
    case 11: return r[15]; case 12: return r[7];   case 13: return r[11]; case 14: return r[12]; case 15: return r[13];
    case 16: return r[14]; case 17: return (r[8] >> 1) & 1;
    case 18: return r[3 + 0] * 0 + r[4] + r[5];     // reserved: implicit+explicit (until the packer has a dedicated H_atom field)
  }
  return 0;
}

template <int W, bool PT = false, bool LF = false>
__device__ __forceinline__ bool eval_pred(const DevCatalog& C, int pred, const uint8_t* rec, int t, const u64 (*rb)[W], const int* rl, int nr, const u64* Pp = nullptr) {
  const Instr* ins = C.pred_code + C.pred_off[pred];
  const Instr* end = C.pred_code + C.pred_off[pred + 1];
  uint32_t st = 0;
  for (; ins < end; ++ins) {
    const int op = ins->op;
    if (op == OP_END) break;
    if (op == OP_TRUE) st = (st << 1) | 1u;
    else if (op == OP_PRIM) {
      if (LF) { const int b = C.K + C.R + ins->pad; st = (st << 1) | (uint32_t)((Pp[(size_t)b * W + (t >> 6)] >> (t & 63)) & 1ull); }   // shared leaf scan: read the leaf bitset
      else { const int v = prim_val(rec, ins->prim); st = (st << 1) | (uint32_t)(v >= ins->lo && v <= ins->hi); }
    }
    else if (op == OP_REC) {
      uint32_t bit = 0;
      if (PT) { const int b = C.K + ins->lo; bit = (uint32_t)((Pp[(size_t)b * W + (t >> 6)] >> (t & 63)) & 1ull); }
      else if (Pp) { const int b = C.K + ins->lo; bit = (uint32_t)((Pp[(size_t)t * C.nbw + (b >> 6)] >> (b & 63)) & 1ull); }
      else for (int k = 0; k < nr; ++k) if (rl[k] == ins->lo) { bit = (uint32_t)((rb[k][t >> 6] >> (t & 63)) & 1ull); break; }
      st = (st << 1) | bit;                          // env id in `lo`
    } else if (op == OP_NOT) st ^= 1u;
    else { uint32_t a = st & 1u, b = (st >> 1) & 1u; st >>= 2; st = (st << 1) | (op == OP_AND ? (a & b) : (a | b)); }
  }
  return st & 1u;
}

// neighbours of atom t over bonds whose class (c = type + 5*ring) is in mask
template <int W>
__device__ __forceinline__ void nbr_set(const Mol<W>& m, int t, int mask, u64* out) {
  const u64* b = m.adj + (size_t)t * 6 * W;
#pragma unroll
  for (int w = 0; w < W; ++w) out[w] = 0;
#pragma unroll
  for (int ty = 0; ty < 5; ++ty) {
    const int nr = (mask >> ty) & 1, rr = (mask >> (ty + 5)) & 1;
    if (!(nr | rr)) continue;
#pragma unroll
    for (int w = 0; w < W; ++w) {
      const u64 a = b[ty * W + w], r = b[5 * W + w];
      out[w] |= (nr ? (a & ~r) : 0ull) | (rr ? (a & r) : 0ull);
    }
  }
}

// returns 1 match, 0 no match, -1 step budget exceeded. root<0: free root; else step 0 is fixed to `root`.
template <int W, bool USEP = false>
__device__ int dfs_unit(const DevCatalog& C, const Step* st, const Back* bk, int ns, const Mol<W>& m, int root,
                        const u64 (*rb)[W], const int* rl, int nr, long long& budget, const u64* P = nullptr) {
  const int n = m.n;
  if (ns > n) return 0;
  u64 all[W], used[W];
#pragma unroll
  for (int w = 0; w < W; ++w) {
    const int lo = w * 64; all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull); used[w] = 0;
  }
  u64 cand[kMaxSteps][W];
  uint8_t mp[kMaxSteps];
#pragma unroll
  for (int w = 0; w < W; ++w) cand[0][w] = (root < 0) ? all[w] : ((root >> 6) == w ? (1ull << (root & 63)) : 0ull);
  int d = 0;
  while (true) {
    int c = -1;
#pragma unroll
    for (int w = 0; w < W; ++w) if (c < 0 && cand[d][w]) { c = w * 64 + __ffsll((long long)cand[d][w]) - 1; cand[d][w] &= cand[d][w] - 1; }
    if (c < 0) {
      if (d == 0) return 0;
      --d;
#pragma unroll
      for (int w = 0; w < W; ++w) if ((mp[d] >> 6) == w) used[w] &= ~(1ull << (mp[d] & 63));
      continue;
    }
    if (--budget < 0) return -1;
    if (USEP) { if (!((P[(size_t)c * C.nbw + (st[d].pred >> 6)] >> (st[d].pred & 63)) & 1ull)) continue; }
    else if (!eval_pred<W>(C, st[d].pred, m.atoms + 16 * c, c, rb, rl, nr)) continue;
    mp[d] = (uint8_t)c;
    if (d == ns - 1) return 1;
#pragma unroll
    for (int w = 0; w < W; ++w) if ((c >> 6) == w) used[w] |= 1ull << (c & 63);
    ++d;
    u64 cs[W];
#pragma unroll
    for (int w = 0; w < W; ++w) cs[w] = all[w];
    if (st[d].parent >= 0) {
      u64 ns_[W]; nbr_set<W>(m, mp[st[d].parent], st[d].bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w) cs[w] &= ns_[w];
    }
    for (int k = 0; k < st[d].n_back; ++k) {
      const Back bb = bk[st[d].back_off + k];
      u64 ns_[W]; nbr_set<W>(m, mp[bb.other], bb.bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w) cs[w] &= ns_[w];
    }
#pragma unroll
    for (int w = 0; w < W; ++w) cand[d][w] = cs[w] & ~used[w];
  }
}


// DFS over a step list using the transposed predicate matrix PT[bit][W] (atom bitsets): candidate sets are intersected with PT[pred], so only predicate-true atoms are ever stepped.
template <int W, bool BYSTEP = false, typename MP = uint8_t>   // MP: type of the matched-atom stack (uint16_t for molecules with more than 256 atoms)
__device__ int dfs_unit2(const DevCatalog& C, const Step* st, const Back* bk, int ns, const Mol<W>& m, int root, long long& budget, const u64* PT) {
  const int n = m.n;
  if (ns > n) return 0;
  u64 all[W], used[W];
#pragma unroll
  for (int w = 0; w < W; ++w) { const int lo = w * 64; all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull); used[w] = 0; }
  u64 cand[kMaxSteps][W]; MP mp[kMaxSteps];
#pragma unroll
  for (int w = 0; w < W; ++w) cand[0][w] = ((root < 0) ? all[w] : ((root >> 6) == w ? (1ull << (root & 63)) : 0ull)) & PT[(size_t)(BYSTEP ? 0 : st[0].pred) * W + w];
  int d = 0;
  while (true) {
    int c = -1;
#pragma unroll
    for (int w = 0; w < W; ++w) if (c < 0 && cand[d][w]) { c = w * 64 + __ffsll((long long)cand[d][w]) - 1; cand[d][w] &= cand[d][w] - 1; }
    if (c < 0) {
      if (d == 0) return 0;
      --d;
#pragma unroll
      for (int w = 0; w < W; ++w) if ((mp[d] >> 6) == w) used[w] &= ~(1ull << (mp[d] & 63));
      continue;
    }
    if (--budget < 0) return -1;
    mp[d] = (MP)c;
    if (d == ns - 1) return 1;
#pragma unroll
    for (int w = 0; w < W; ++w) if ((c >> 6) == w) used[w] |= 1ull << (c & 63);
    ++d;
    u64 cs[W];
#pragma unroll
    for (int w = 0; w < W; ++w) cs[w] = all[w] & PT[(size_t)(BYSTEP ? d : st[d].pred) * W + w];
    if (st[d].parent >= 0) { u64 ns_[W]; nbr_set<W>(m, mp[st[d].parent], st[d].bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w) cs[w] &= ns_[w]; }
    for (int k = 0; k < st[d].n_back; ++k) { const Back bb = bk[st[d].back_off + k]; u64 ns_[W]; nbr_set<W>(m, mp[bb.other], bb.bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w) cs[w] &= ns_[w]; }
#pragma unroll
    for (int w = 0; w < W; ++w) cand[d][w] = cs[w] & ~used[w];
  }
}

// 1 / 0 / -1 (budget exceeded somewhere)
template <int W>
__device__ int match_pattern(const DevCatalog& C, int p, const Mol<W>& m, long long& budget) {
  const int* rl = C.pat_rec + C.pat_rec_off[p];
  const int nr = C.pat_rec_off[p + 1] - C.pat_rec_off[p];
  u64 rb[kMaxRec][W];
  for (int k = 0; k < nr; ++k) {
    const int r = rl[k], s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
#pragma unroll
    for (int w = 0; w < W; ++w) rb[k][w] = 0;
    for (int t = 0; t < m.n; ++t) {
      const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, (const u64(*)[W])rb, rl, k, budget);
      if (res < 0) return -1;
      if (res) rb[k][t >> 6] |= 1ull << (t & 63);
    }
  }
  const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
  if (ns == 0) return 0;
  return dfs_unit<W>(C, C.steps + s0, C.back, ns, m, -1, (const u64(*)[W])rb, rl, nr, budget);
}

template <int W, int NW>
__global__ void __launch_bounds__(NW * 32) match_kernel(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pb = warp * 32; pb < C.M; pb += NW * 32) {
      const int pos = pb + lane;
      const int p = pos < C.M ? C.perm[pos] : 0;
      int res = 0;
      if (pos < C.M && C.pat_ok[p]) {
        long long bud = C.f1 ? budget * (long long)n : budget; const long long b0 = bud;
        res = match_pattern<W>(C, p, m, bud);
        if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
        if (res < 0) {
          const int k = atomicAdd(esc_n, 1);
          if (k < esc_cap) esc[k] = make_int2(mol, p);
          res = 0;
        }
      }
      if (res == 1) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
    }
  }
}


// arm (a0): one WARP per (molecule, pattern) pair; lanes split the root atoms (environment evaluation and pattern step 0).
// Block = NW warps per molecule, warps take patterns round-robin (in scheduling order). rb lives in per-warp shared memory.
template <int W, int NW>
__global__ void __launch_bounds__(NW * 32) match_kernel_a0(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                          uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64 (*s_rb)[kMaxRec][W] = (u64 (*)[kMaxRec][W])(s_atoms + (size_t)kMaxAtoms * 16);
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p]) continue;
      const int* rl = C.pat_rec + C.pat_rec_off[p];
      const int nr = C.pat_rec_off[p + 1] - C.pat_rec_off[p];
      long long bud = budget; bool over = false, env_over = false;
      for (int k = 0; k < nr; ++k) {
        const int r = rl[k], s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
        if (lane == 0) {
#pragma unroll
          for (int w = 0; w < W; ++w) s_rb[warp][k][w] = 0;
        }
        __syncwarp();
        for (int t = lane; t < n; t += 32) {
          const long long b0 = bud; const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, (const u64(*)[W])s_rb[warp], rl, k, bud);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
          if (res < 0) env_over = true;
          else if (res) atomicOr(&s_rb[warp][k][t >> 6], 1ull << (t & 63));
        }
        __syncwarp();
      }
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud; const int res = dfs_unit<W>(C, C.steps + s0, C.back, ns, m, t, (const u64(*)[W])s_rb[warp], rl, nr, bud);
          if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
          if (res < 0) over = true; else if (res) hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit);
      const bool any_over = __any_sync(0xffffffffu, over | env_over);
      const bool any_envo = __any_sync(0xffffffffu, env_over);   // incomplete environment results make hits untrustworthy (NOT $())
      if (lane == 0) {
        if (any_hit && !any_envo) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
      }
      __syncwarp();
    }
  }
}

template <int W, int NW>
__global__ void __launch_bounds__(NW * 32) match_kernel_a0p(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                          uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64 (*s_rb)[kMaxRec][W] = (u64 (*)[kMaxRec][W])(s_atoms + (size_t)kMaxAtoms * 16);
  u64 (*s_pm)[kMaxSteps][W] = (u64 (*)[kMaxSteps][W])((uint8_t*)s_rb + (size_t)NW * kMaxRec * W * 8);   // per-warp, per-pair predicate bitsets by step (no sharing across pairs)
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p]) continue;
      const int* rl = C.pat_rec + C.pat_rec_off[p];
      const int nr = C.pat_rec_off[p + 1] - C.pat_rec_off[p];
      long long bud = budget; bool over = false, env_over = false;
      for (int k = 0; k < nr; ++k) {
        const int r = rl[k], s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
        if (lane == 0) {
#pragma unroll
          for (int w = 0; w < W; ++w) s_rb[warp][k][w] = 0;
        }
        __syncwarp();
        for (int t = lane; t < n; t += 32) {
          const long long b0 = bud; const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, (const u64(*)[W])s_rb[warp], rl, k, bud);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
          if (res < 0) env_over = true;
          else if (res) atomicOr(&s_rb[warp][k][t >> 6], 1ull << (t & 63));
        }
        __syncwarp();
      }
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0;
      if (ns > 0 && ns <= n) {
        const Step* st = C.steps + s0; bool alive = true;
        for (int j = 0; j < ns && alive; ++j) {
          for (int base = 0; base < 64 * W; base += 32) {
            const int t = base + lane;
            const bool bit = t < n && eval_pred<W>(C, st[j].pred, m.atoms + 16 * t, t, (const u64(*)[W])s_rb[warp], rl, nr);
            const uint32_t wd = __ballot_sync(0xffffffffu, bit);
            if (lane == 0) ((uint32_t*)s_pm[warp][j])[base >> 5] = wd;
          }
          __syncwarp();
          if (j == 0) { uint32_t any = 0; for (int w = 0; w < 2 * W; ++w) any |= ((const uint32_t*)s_pm[warp][0])[w]; alive = any != 0; }
        }
        if (alive) {
          for (int t = lane; t < n && !hit; t += 32) {
            if (!((s_pm[warp][0][t >> 6] >> (t & 63)) & 1ull)) continue;
            const long long b0 = bud; const int res = dfs_unit2<W, true>(C, st, C.back, ns, m, t, bud, &s_pm[warp][0][0]);
            if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
            if (res < 0) over = true; else if (res) hit = 1;
          }
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit);
      const bool any_over = __any_sync(0xffffffffu, over | env_over);
      const bool any_envo = __any_sync(0xffffffffu, env_over);   // incomplete environment results make hits untrustworthy (NOT $())
      if (lane == 0) {
        if (any_hit && !any_envo) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
      }
      __syncwarp();
    }
  }
}

// ---- arm (b): a0 + shared predicate bitmatrix P (and shared recursive environments), computed once per molecule.
// Phase 1 (whole block): for each dependency level, threads take (entry, atom) items: predicate bytecode or env DFS anchored at the atom; P bits via smem atomicOr.
// Phase 2: warp per pattern, lanes split root atoms, predicate checks are P bit tests.
template <int W, int NW, bool FILT>
__global__ void __launch_bounds__(NW * 32) match_kernel_b(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64* s_P = (u64*)(s_atoms + (size_t)kMaxAtoms * 16);
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[1024];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    for (int i = threadIdx.x; i < n * C.nbw; i += blockDim.x) s_P[i] = 0;
    if (threadIdx.x == 0) { s_over = 0; s_ringb = 0; }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W>(C, e, m.atoms + 16 * t, t, nullptr, nullptr, 0, s_P)) atomicOr(&s_P[(size_t)t * C.nbw + (e >> 6)], 1ull << (e & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0; long long bud = budget;
          const int res = dfs_unit<W, true>(C, C.rec_steps + s0, C.rec_back, ns, m, t, nullptr, nullptr, 0, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) s_over = 1;
          else if (res) { const int bit = C.K + r; atomicOr(&s_P[(size_t)t * C.nbw + (bit >> 6)], 1ull << (bit & 63)); }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) { int c = 0; for (int t = 0; t < n; ++t) c += (int)((s_P[(size_t)t * C.nbw + (k >> 6)] >> (k & 63)) & 1ull); s_cnt[k] = (uint16_t)c; }
      for (int t = threadIdx.x; t < n; t += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c); }
      __syncthreads();
    }
    if (C.phase == 1 || (FILT && C.phase == 2 && false)) continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p]) continue;
      if (FILT) {
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32) ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (C.stats && lane == 0) { atomicAdd(&C.stats[3], 1ull); }
        if (!__all_sync(0xffffffffu, ok)) { if (C.stats && lane == 0) atomicAdd(&C.stats[2], 1ull); continue; }
      } else if (C.stats && lane == 0) atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2) continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over; long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud; const int res = dfs_unit<W, true>(C, C.steps + s0, C.back, ns, m, t, nullptr, nullptr, 0, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0) over = 1; else if (res) hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
      }
      __syncwarp();
    }
  }
}

template <int W, int NW, bool FILT, bool GP = false>
__global__ void __launch_bounds__(NW * 32) match_kernel_b2(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64* s_P = GP ? (C.gP + (size_t)blockIdx.x * C.gPw) : (u64*)(s_atoms + (size_t)kMaxAtoms * 16);
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[1024];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    for (int i = threadIdx.x; i < (C.K + C.R) * W; i += blockDim.x) s_P[i] = 0;
    if (threadIdx.x == 0) { s_over = 0; s_ringb = 0; }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W, true>(C, e, m.atoms + 16 * t, t, nullptr, nullptr, 0, s_P)) atomicOr(&s_P[(size_t)e * W + (t >> 6)], 1ull << (t & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0; long long bud = budget;
          const int res = dfs_unit2<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) s_over = 1;
          else if (res) { const int bit = C.K + r; atomicOr(&s_P[(size_t)bit * W + (t >> 6)], 1ull << (t & 63)); }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_P[(size_t)k * W + w]); s_cnt[k] = (uint16_t)c; }
      for (int t = threadIdx.x; t < n; t += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c); }
      __syncthreads();
    }
    if (C.phase == 1 || (FILT && C.phase == 2 && false)) continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p]) continue;
      if (FILT) {
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32) ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (C.stats && lane == 0) { atomicAdd(&C.stats[3], 1ull); }
        if (!__all_sync(0xffffffffu, ok)) { if (C.stats && lane == 0) atomicAdd(&C.stats[2], 1ull); continue; }
      } else if (C.stats && lane == 0) atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2) continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over; long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud; const int res = dfs_unit2<W>(C, C.steps + s0, C.back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0) over = 1; else if (res) hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
      }
      __syncwarp();
    }
  }
}

// ---- arm (d) = Tier C: b/c + shared-prefix trie. Block per molecule; thread items = (root child, root atom with P bit); iterative trie DFS with an explicit stack.
// Bitsets live in "trie position" space (tn_pos[p]); res = hit | dead (count filter); subtrees whose position range is fully resolved are skipped.
template <int W, int NW>
__global__ void __launch_bounds__(NW * 32) match_kernel_b2big(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  // exp-007 C1: molecules of up to 64*W atoms (W = 8, 16 for 257-1024 atoms) do not fit the shared-memory tile: atoms/adjacency are read from global memory (L2), P lives in the per-block global scratch
  u64* s_P = C.gP + (size_t)blockIdx.x * C.gPw;
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[1024];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    const uint8_t* s_atoms = atoms + (size_t)a_lo * 16; const u64* s_adj = adj + (size_t)a_lo * 6 * W;
    for (int i = threadIdx.x; i < (C.K + C.R) * W; i += blockDim.x) s_P[i] = 0;
    if (threadIdx.x == 0) { s_over = 0; s_ringb = 0; }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W, true>(C, e, m.atoms + 16 * t, t, nullptr, nullptr, 0, s_P)) atomicOr(&s_P[(size_t)e * W + (t >> 6)], 1ull << (t & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0; long long bud = budget;
          const int res = dfs_unit2<W, false, uint16_t>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) s_over = 1;
          else if (res) { const int bit = C.K + r; atomicOr(&s_P[(size_t)bit * W + (t >> 6)], 1ull << (t & 63)); }
        }
      }
      __syncthreads();
    }
    if (false) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_P[(size_t)k * W + w]); s_cnt[k] = (uint16_t)c; }
      for (int t = threadIdx.x; t < n; t += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c); }
      __syncthreads();
    }
    if (C.phase == 1 || false) continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p]) continue;
      if (false) {
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32) ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (C.stats && lane == 0) { atomicAdd(&C.stats[3], 1ull); }
        if (!__all_sync(0xffffffffu, ok)) { if (C.stats && lane == 0) atomicAdd(&C.stats[2], 1ull); continue; }
      } else if (C.stats && lane == 0) atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2) continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over; long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud; const int res = dfs_unit2<W, false, uint16_t>(C, C.steps + s0, C.back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0) over = 1; else if (res) hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
      }
      __syncwarp();
    }
  }
}

// ---- arm (d) = Tier C: b/c + shared-prefix trie. Block per molecule; thread items = (root child, root atom with P bit); iterative trie DFS with an explicit stack.
// Bitsets live in "trie position" space (tn_pos[p]); res = hit | dead (count filter); subtrees whose position range is fully resolved are skipped.
template <int W, int NW, bool FILT, bool GP = true>
__global__ void __launch_bounds__(NW * 32) match_kernel_b2sl(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64* s_P = GP ? (C.gP + (size_t)blockIdx.x * C.gPw) : (u64*)(s_atoms + (size_t)kMaxAtoms * 16);
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[1024];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    for (int i = threadIdx.x; i < (C.K + C.R + C.n_leaf) * W; i += blockDim.x) s_P[i] = 0;
    if (threadIdx.x == 0) { s_over = 0; s_ringb = 0; }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int idx = threadIdx.x; idx < C.n_leaf * n; idx += blockDim.x) {      // shared leaf scans: one evaluation per unique (field, lo, hi) per atom
      const int l = idx / n, t = idx % n; const int v = prim_val(m.atoms + 16 * t, C.leaf_prim[l]);
      if (v >= C.leaf_lo[l] && v <= C.leaf_hi[l]) atomicOr(&s_P[(size_t)(C.K + C.R + l) * W + (t >> 6)], 1ull << (t & 63));
    }
    __syncthreads();
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W, true, true>(C, e, m.atoms + 16 * t, t, nullptr, nullptr, 0, s_P)) atomicOr(&s_P[(size_t)e * W + (t >> 6)], 1ull << (t & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0; long long bud = budget;
          const int res = dfs_unit2<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) s_over = 1;
          else if (res) { const int bit = C.K + r; atomicOr(&s_P[(size_t)bit * W + (t >> 6)], 1ull << (t & 63)); }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_P[(size_t)k * W + w]); s_cnt[k] = (uint16_t)c; }
      for (int t = threadIdx.x; t < n; t += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c); }
      __syncthreads();
    }
    if (C.phase == 1 || (FILT && C.phase == 2 && false)) continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p]) continue;
      if (FILT) {
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32) ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (C.stats && lane == 0) { atomicAdd(&C.stats[3], 1ull); }
        if (!__all_sync(0xffffffffu, ok)) { if (C.stats && lane == 0) atomicAdd(&C.stats[2], 1ull); continue; }
      } else if (C.stats && lane == 0) atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2) continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over; long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud; const int res = dfs_unit2<W>(C, C.steps + s0, C.back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0) over = 1; else if (res) hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
      }
      __syncwarp();
    }
  }
}

// ---- arm (d) = Tier C: b/c + shared-prefix trie. Block per molecule; thread items = (root child, root atom with P bit); iterative trie DFS with an explicit stack.
// Bitsets live in "trie position" space (tn_pos[p]); res = hit | dead (count filter); subtrees whose position range is fully resolved are skipped.
template <int W, int NW, bool FILT>
__global__ void __launch_bounds__(NW * 32) match_kernel_d(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W, kBW = 40;     // bitset words (>= ceil(n_sup / 32))
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64* s_P = (u64*)(s_atoms + (size_t)kMaxAtoms * 16);
  __shared__ int s_ringb, s_envover;
  __shared__ uint16_t s_cnt[1024];
  __shared__ uint32_t s_res[kBW], s_hit[kBW], s_over[kBW];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    for (int i = threadIdx.x; i < n * C.nbw; i += blockDim.x) s_P[i] = 0;
    for (int i = threadIdx.x; i < kBW; i += blockDim.x) { s_res[i] = 0; s_hit[i] = 0; s_over[i] = 0; }
    if (threadIdx.x == 0) { s_ringb = 0; s_envover = 0; }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W>(C, e, m.atoms + 16 * t, t, nullptr, nullptr, 0, s_P)) atomicOr(&s_P[(size_t)t * C.nbw + (e >> 6)], 1ull << (e & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0; long long bud = budget;
          const int res = dfs_unit<W, true>(C, C.rec_steps + s0, C.rec_back, ns, m, t, nullptr, nullptr, 0, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) { s_envover = 1; for (int q = 0; q < kBW; ++q) atomicOr(&s_over[q], 0xffffffffu); }
          else if (res) { const int bit = C.K + r; atomicOr(&s_P[(size_t)t * C.nbw + (bit >> 6)], 1ull << (bit & 63)); }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) { int c = 0; for (int t = 0; t < n; ++t) c += (int)((s_P[(size_t)t * C.nbw + (k >> 6)] >> (k & 63)) & 1ull); s_cnt[k] = (uint16_t)c; }
      for (int t = threadIdx.x; t < n; t += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c); }
      __syncthreads();
      for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
        const int p = C.tn_order[pos];
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p]; ok && j < C.cf_off[p + 1]; ++j) ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (!ok) { atomicOr(&s_res[pos >> 5], 1u << (pos & 31)); if (C.stats) atomicAdd(&C.stats[2], 1ull); }
      }
      __syncthreads();
    }
    if (C.stats && threadIdx.x == 0) atomicAdd(&C.stats[3], (unsigned long long)C.n_sup);
    if (C.phase == 1 || C.phase == 2) continue;
    // trie DFS: items = (root child, atom)
    const int total = C.root_n * n;
    for (int item = threadIdx.x; item < total; item += blockDim.x) {
      const int rc = (int)C.tn_child[C.root_first + item / n], root_atom = item % n;
      if (!((s_P[(size_t)root_atom * C.nbw + (C.tn_step[rc].pred >> 6)] >> (C.tn_step[rc].pred & 63)) & 1ull)) continue;
      auto resolved = [&](int node) {
        const int lo = C.tn_lo[node], hi = C.tn_hi[node];
        for (int w = lo >> 5; w <= (hi - 1) >> 5; ++w) {
          uint32_t mask = 0xffffffffu; if (w == (lo >> 5)) mask &= ~0u << (lo & 31); if (w == ((hi - 1) >> 5) && ((hi & 31) != 0)) mask &= (1u << (hi & 31)) - 1u;
          if ((s_res[w] & mask) != mask) return false;
        }
        return true;
      };
      if (resolved(rc)) continue;
      long long bud = budget;
      if (C.f1) { int live = 0; const int lo = C.tn_lo[rc], hi = C.tn_hi[rc]; for (int q = lo; q < hi; ++q) live += !((s_res[q >> 5] >> (q & 31)) & 1u); bud = budget * (long long)(live > 0 ? live : 1); }
      const long long bud0 = bud;
      int nodev[64]; uint8_t img[64]; int child[64]; u64 cand[64][W]; u64 used[W]; u64 all[W];
#pragma unroll
      for (int w = 0; w < W; ++w) { const int lo = w * 64; all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull); used[w] = 0; cand[0][w] = ((root_atom >> 6) == w) ? (1ull << (root_atom & 63)) : 0ull; }
      nodev[0] = rc; int d = 0; bool overflow = false; child[0] = -1;
      while (true) {
        // pick next candidate atom at depth d (child[d] == -1 means "no atom placed yet / need new atom")
        if (child[d] < 0) {
          int c = -1;
#pragma unroll
          for (int w = 0; w < W; ++w) if (c < 0 && cand[d][w]) { c = w * 64 + __ffsll((long long)cand[d][w]) - 1; cand[d][w] &= cand[d][w] - 1; }
          if (c < 0) { if (d == 0) break; --d; continue; }     // atom at depth d stays placed; try its next child
          if (--bud < 0) { overflow = true; break; }
          const int pr = C.tn_step[nodev[d]].pred;
          if (!((s_P[(size_t)c * C.nbw + (pr >> 6)] >> (pr & 63)) & 1ull)) continue;
          img[d] = (uint8_t)c;
          for (uint32_t e = C.tn_end_off[nodev[d]]; e < C.tn_end_off[nodev[d] + 1]; ++e) { const int pos = C.tn_pos[C.tn_end_pat[e]]; atomicOr(&s_hit[pos >> 5], 1u << (pos & 31)); atomicOr(&s_res[pos >> 5], 1u << (pos & 31)); }
#pragma unroll
          for (int w = 0; w < W; ++w) if ((c >> 6) == w) used[w] |= 1ull << (c & 63);
          child[d] = 0;
        }
        // try the next child of nodev[d]
        const int nc = C.tn_nchild[nodev[d]];
        int cn = -1;
        while (child[d] < nc) { const int x = (int)C.tn_child[C.tn_first[nodev[d]] + child[d]++]; if (!resolved(x)) { cn = x; break; } }
        if (cn < 0) {            // all children done: unplace the atom, take the next candidate
          child[d] = -1;
#pragma unroll
          for (int w = 0; w < W; ++w) if ((img[d] >> 6) == w) used[w] &= ~(1ull << (img[d] & 63));
          continue;
        }
        ++d; nodev[d] = cn; child[d] = -1;
        const Step st = C.tn_step[cn]; u64 cs[W];
#pragma unroll
        for (int w = 0; w < W; ++w) cs[w] = all[w];
        if (st.parent >= 0) { u64 ns_[W]; nbr_set<W>(m, img[st.parent], st.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w) cs[w] &= ns_[w]; }
        for (int k = 0; k < st.n_back; ++k) { const Back bb = C.tn_back[st.back_off + k]; u64 ns_[W]; nbr_set<W>(m, img[bb.other], bb.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w) cs[w] &= ns_[w]; }
#pragma unroll
        for (int w = 0; w < W; ++w) cand[d][w] = cs[w] & ~used[w];
      }
      if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(bud0 - (bud < 0 ? 0 : bud)));
      if (overflow) { const int lo = C.tn_lo[rc], hi = C.tn_hi[rc]; for (int q = lo; q < hi; ++q) atomicOr(&s_over[q >> 5], 1u << (q & 31)); }
    }
    __syncthreads();
    for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
      const int p = C.tn_order[pos]; const bool h = (s_hit[pos >> 5] >> (pos & 31)) & 1u;
      if (h && !s_envover) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
      else if (s_envover || ((s_over[pos >> 5] >> (pos & 31)) & 1u)) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
    }
  }
}

// ---- arm (d v2) = Tier C v2: b/c + shared-prefix trie. Block per molecule; thread items = (root child, root atom with P bit); iterative trie DFS with an explicit stack.
// Bitsets live in "trie position" space (tn_pos[p]); res = hit | dead (count filter); subtrees whose position range is fully resolved are skipped.
template <int W, int NW, bool FILT>
__global__ void __launch_bounds__(NW * 32) match_kernel_d2(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                         uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W, kBW = 40;     // bitset words (>= ceil(n_sup / 32))
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem; uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64* s_P = (u64*)(s_atoms + (size_t)kMaxAtoms * 16);
  __shared__ int s_ringb, s_next, s_envover;
  __shared__ uint16_t s_cnt[1024];
  __shared__ uint32_t s_res[kBW], s_hit[kBW], s_over[kBW];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x) ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x) s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    for (int i = threadIdx.x; i < (C.K + C.R) * W; i += blockDim.x) s_P[i] = 0;
    for (int i = threadIdx.x; i < kBW; i += blockDim.x) { s_res[i] = 0; s_hit[i] = 0; s_over[i] = 0; }
    if (threadIdx.x == 0) { s_ringb = 0; s_envover = 0; }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W, true>(C, e, m.atoms + 16 * t, t, nullptr, nullptr, 0, s_P)) atomicOr(&s_P[(size_t)e * W + (t >> 6)], 1ull << (t & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0; long long bud = budget;
          const int res = dfs_unit2<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats) atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) { s_envover = 1; for (int q = 0; q < kBW; ++q) atomicOr(&s_over[q], 0xffffffffu); }
          else if (res) { const int bit = C.K + r; atomicOr(&s_P[(size_t)bit * W + (t >> 6)], 1ull << (t & 63)); }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_P[(size_t)k * W + w]); s_cnt[k] = (uint16_t)c; }
      for (int t = threadIdx.x; t < n; t += blockDim.x) { int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w) c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c); }
      __syncthreads();
      for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
        const int p = C.tn_order[pos];
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p]; ok && j < C.cf_off[p + 1]; ++j) ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (!ok) { atomicOr(&s_res[pos >> 5], 1u << (pos & 31)); if (C.stats) atomicAdd(&C.stats[2], 1ull); }
      }
      __syncthreads();
    }
    if (C.stats && threadIdx.x == 0) atomicAdd(&C.stats[3], (unsigned long long)C.n_sup);
    if (C.phase == 1 || C.phase == 2) continue;
    // trie DFS: items = (root child, atom)
    const int total = C.n_rq * n;
    if (threadIdx.x == 0) s_next = 0;
    __syncthreads();
    for (int item = atomicAdd(&s_next, 1); item < total; item = atomicAdd(&s_next, 1)) {
      const int q = item / n, root_atom = item % n; const int rc = C.rq_rc[q], k0 = C.rq_k[q];
      const int sub = (k0 >= 0) ? (int)C.tn_child[C.tn_first[rc] + k0] : rc;      // k0 = -2: only the end patterns of rc itself, k0 = -1: leaf
      if (!((s_P[(size_t)C.tn_step[rc].pred * W + (root_atom >> 6)] >> (root_atom & 63)) & 1ull)) continue;
      auto resolved = [&](int node) {
        const int lo = C.tn_lo[node], hi = C.tn_hi[node];
        if ((lo >> 5) == ((hi - 1) >> 5)) { const uint32_t mk = (hi - lo >= 32) ? 0xffffffffu : (((1u << (hi - lo)) - 1u) << (lo & 31)); return (s_res[lo >> 5] & mk) == mk; }
        for (int w = lo >> 5; w <= (hi - 1) >> 5; ++w) {
          uint32_t mask = 0xffffffffu; if (w == (lo >> 5)) mask &= ~0u << (lo & 31); if (w == ((hi - 1) >> 5) && ((hi & 31) != 0)) mask &= (1u << (hi & 31)) - 1u;
          if ((s_res[w] & mask) != mask) return false;
        }
        return true;
      };
      if (resolved(sub)) continue;
      long long bud = budget;
      if (C.f1) { int live = 0; const int lo = C.tn_lo[sub], hi = C.tn_hi[sub]; for (int w = lo >> 5; w <= (hi - 1) >> 5; ++w) { uint32_t mask = 0xffffffffu; if (w == (lo >> 5)) mask &= ~0u << (lo & 31); if (w == ((hi - 1) >> 5) && ((hi & 31) != 0)) mask &= (1u << (hi & 31)) - 1u; live += __popc(~s_res[w] & mask); } bud = budget * (long long)(live > 0 ? live : 1); }
      const long long bud0 = bud;
      int nodev[32]; uint8_t img[32]; int16_t child[32]; u64 cand[32][W]; u64 used[W]; u64 all[W];
#pragma unroll
      for (int w = 0; w < W; ++w) { const int lo = w * 64; all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull); used[w] = 0; cand[0][w] = ((root_atom >> 6) == w) ? (1ull << (root_atom & 63)) : 0ull; }
      nodev[0] = rc; int d = 0; bool overflow = false; child[0] = -1;
      while (true) {
        // pick next candidate atom at depth d (child[d] == -1 means "no atom placed yet / need new atom")
        if (child[d] < 0) {
          int c = -1;
#pragma unroll
          for (int w = 0; w < W; ++w) if (c < 0 && cand[d][w]) { c = w * 64 + __ffsll((long long)cand[d][w]) - 1; cand[d][w] &= cand[d][w] - 1; }
          if (c < 0) { if (d == 0) break; --d; continue; }     // atom at depth d stays placed; try its next child
          if (--bud < 0) { overflow = true; break; }
          img[d] = (uint8_t)c;
          for (uint32_t e = C.tn_end_off[nodev[d]]; e < C.tn_end_off[nodev[d] + 1]; ++e) { const int pos = C.tn_pos[C.tn_end_pat[e]]; atomicOr(&s_hit[pos >> 5], 1u << (pos & 31)); atomicOr(&s_res[pos >> 5], 1u << (pos & 31)); }
#pragma unroll
          for (int w = 0; w < W; ++w) if ((c >> 6) == w) used[w] |= 1ull << (c & 63);
          child[d] = (d == 0 && k0 >= 0) ? k0 : 0;
        }
        // try the next child of nodev[d]
        const int nc = (d == 0 && k0 >= 0) ? k0 + 1 : ((d == 0 && k0 == -2) ? 0 : (int)C.tn_nchild[nodev[d]]);
        int cn = -1;
        while (child[d] < nc) { const int x = (int)C.tn_child[C.tn_first[nodev[d]] + child[d]++]; if (!resolved(x)) { cn = x; break; } }
        if (cn < 0) {            // all children done: unplace the atom, take the next candidate
          child[d] = -1;
#pragma unroll
          for (int w = 0; w < W; ++w) if ((img[d] >> 6) == w) used[w] &= ~(1ull << (img[d] & 63));
          continue;
        }
        ++d; nodev[d] = cn; child[d] = -1;
        const Step st = C.tn_step[cn]; u64 cs[W];
#pragma unroll
        for (int w = 0; w < W; ++w) cs[w] = all[w] & s_P[(size_t)st.pred * W + w];
        if (st.parent >= 0) { u64 ns_[W]; nbr_set<W>(m, img[st.parent], st.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w) cs[w] &= ns_[w]; }
        for (int k = 0; k < st.n_back; ++k) { const Back bb = C.tn_back[st.back_off + k]; u64 ns_[W]; nbr_set<W>(m, img[bb.other], bb.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w) cs[w] &= ns_[w]; }
#pragma unroll
        for (int w = 0; w < W; ++w) cand[d][w] = cs[w] & ~used[w];
      }
      if (C.stats) atomicAdd(&C.stats[0], (unsigned long long)(bud0 - (bud < 0 ? 0 : bud)));
      if (overflow) { const int lo = C.tn_lo[sub], hi = C.tn_hi[sub]; for (int q = lo; q < hi; ++q) atomicOr(&s_over[q >> 5], 1u << (q & 31)); }
    }
    __syncthreads();
    for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
      const int p = C.tn_order[pos]; const bool h = (s_hit[pos >> 5] >> (pos & 31)) & 1u;
      if (h && !s_envover) atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
      else if (s_envover || ((s_over[pos >> 5] >> (pos & 31)) & 1u)) { const int k = atomicAdd(esc_n, 1); if (k < esc_cap) esc[k] = make_int2(mol, p); }
    }
  }
}

// ------------------------------------------------------------------ host C API (ctypes)
struct Catalog { DevCatalog d; void* bufs[48]; int nb; };
static int g_warps = 4, g_mode = 1;
struct Chunk { int W, n, n_atoms; int* atom_off; uint8_t* atoms; u64* bits; float h2d_ms; };

static void* dup_dev(const void* h, size_t bytes) {
  void* d = nullptr; if (bytes == 0) bytes = 4;
  if (cudaMalloc(&d, bytes) != cudaSuccess) return nullptr;
  if (h) cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice);
  return d;
}

extern "C" {
int cs_set_warps(int w) { g_warps = w; return 0; }
int cs_set_filter(void* p, const int* cf_off, int n_cf, const uint16_t* cf_pred, const uint8_t* cf_cnt, const uint8_t* natoms, const uint8_t* nring) {
  Catalog* c = (Catalog*)p; int M = c->d.M;
  c->d.cf_off = (const int*)dup_dev(cf_off, (size_t)(M + 1) * 4); c->d.cf_pred = (const uint16_t*)dup_dev(cf_pred, (size_t)n_cf * 2 + 2); c->d.cf_cnt = (const uint8_t*)dup_dev(cf_cnt, (size_t)n_cf + 1);
  c->d.pat_natoms = (const uint8_t*)dup_dev(natoms, M); c->d.pat_nring = (const uint8_t*)dup_dev(nring, M);
  c->bufs[c->nb++] = (void*)c->d.cf_off; c->bufs[c->nb++] = (void*)c->d.cf_pred; c->bufs[c->nb++] = (void*)c->d.cf_cnt; c->bufs[c->nb++] = (void*)c->d.pat_natoms; c->bufs[c->nb++] = (void*)c->d.pat_nring; return 0;
}
int cs_set_trie(void* p, int N, int root_first, int root_n, int n_sup, const void* step, int n_back, const void* back, const uint8_t* depth, const uint32_t* first, const uint16_t* nchild,
                const uint32_t* end_off, int n_end, const uint16_t* end_pat, const uint32_t* lo, const uint32_t* hi, const uint16_t* order, const uint16_t* pos, int M, const uint32_t* child, int n_child) {
  Catalog* c = (Catalog*)p; DevCatalog& d = c->d; d.root_first = root_first; d.root_n = root_n; d.n_sup = n_sup; void** b = c->bufs + c->nb;
  b[0] = dup_dev(step, (size_t)N * 8); b[1] = dup_dev(back, (size_t)n_back * 4 + 4); b[2] = dup_dev(depth, N); b[3] = dup_dev(first, (size_t)N * 4); b[4] = dup_dev(nchild, (size_t)N * 2);
  b[5] = dup_dev(end_off, (size_t)(N + 1) * 4); b[6] = dup_dev(end_pat, (size_t)n_end * 2 + 2); b[7] = dup_dev(lo, (size_t)N * 4); b[8] = dup_dev(hi, (size_t)N * 4);
  b[9] = dup_dev(order, (size_t)n_sup * 2); b[10] = dup_dev(pos, (size_t)M * 2); b[11] = dup_dev(child, (size_t)n_child * 4); c->nb += 12; d.tn_child = (const uint32_t*)b[11];
  d.tn_step = (const Step*)b[0]; d.tn_back = (const Back*)b[1]; d.tn_depth = (const uint8_t*)b[2]; d.tn_first = (const uint32_t*)b[3]; d.tn_nchild = (const uint16_t*)b[4]; d.tn_end_off = (const uint32_t*)b[5];
  d.tn_end_pat = (const uint16_t*)b[6]; d.tn_lo = (const uint32_t*)b[7]; d.tn_hi = (const uint32_t*)b[8]; d.tn_order = (const uint16_t*)b[9]; d.tn_pos = (const uint16_t*)b[10]; return 0;
}
int cs_set_debug(void* p, int phase, int f1, int stats_on) {
  Catalog* c = (Catalog*)p; c->d.phase = phase; c->d.f1 = f1;
  if (stats_on && !c->d.stats) { void* b = nullptr; cudaMalloc(&b, 32); cudaMemset(b, 0, 32); c->d.stats = (unsigned long long*)b; c->bufs[c->nb++] = b; }
  if (!stats_on) c->d.stats = nullptr;
  if (c->d.stats) cudaMemset(c->d.stats, 0, 32); return 0;
}
int cs_get_stats(void* p, unsigned long long* out) { Catalog* c = (Catalog*)p; if (!c->d.stats) return -1; cudaMemcpy(out, c->d.stats, 32, cudaMemcpyDeviceToHost); return 0; }
int cs_set_rq(void* p, int n, const int* rc, const int* k) {
  Catalog* c = (Catalog*)p; c->d.n_rq = n; c->d.rq_rc = (const int*)dup_dev(rc, (size_t)n * 4); c->d.rq_k = (const int*)dup_dev(k, (size_t)n * 4);
  c->bufs[c->nb++] = (void*)c->d.rq_rc; c->bufs[c->nb++] = (void*)c->d.rq_k; return 0;
}
int cs_set_mode(int m) { g_mode = m; return 0; }
int cs_set_leaves(void* p, int n, const uint8_t* prim, const int16_t* lo, const int16_t* hi) {
  Catalog* c = (Catalog*)p; c->d.n_leaf = n;
  c->d.leaf_prim = (const uint8_t*)(c->bufs[c->nb++] = dup_dev(prim, (size_t)n)); c->d.leaf_lo = (const int16_t*)(c->bufs[c->nb++] = dup_dev(lo, (size_t)n * 2)); c->d.leaf_hi = (const int16_t*)(c->bufs[c->nb++] = dup_dev(hi, (size_t)n * 2));
  return 0;
}
int cs_set_sched(void* p, int K, int R, int n_lvl, const int* lvl_off, const uint16_t* lvl_entry) {
  Catalog* c = (Catalog*)p; c->d.K = K; c->d.R = R; c->d.n_lvl = n_lvl; c->d.nbw = (K + R + 63) / 64;
  c->d.lvl_off = (const int*)dup_dev(lvl_off, (size_t)(n_lvl + 1) * 4); c->d.lvl_entry = (const uint16_t*)dup_dev(lvl_entry, (size_t)lvl_off[n_lvl] * 2);
  c->bufs[c->nb++] = (void*)c->d.lvl_off; c->bufs[c->nb++] = (void*)c->d.lvl_entry; return 0;
}
int cs_set_perm(void* p, const int* perm) { Catalog* c = (Catalog*)p; cudaMemcpy((void*)c->d.perm, perm, (size_t)c->d.M * 4, cudaMemcpyHostToDevice); return 0; }
int cs_set_device(int dev) { return cudaSetDevice(dev) == cudaSuccess ? 0 : -1; }

// sizes: counts of elements. See INTERFACE.md.
void* cs_catalog_create(int M, int K, int n_code, const int* pred_off, const void* pred_code, int n_steps, const void* steps, int n_back, const void* back,
                        const int* pat_step_off, const uint8_t* pat_ok, int R, int n_rsteps, const void* rec_steps, int n_rback, const void* rec_back,
                        const int* rec_step_off, int n_prec, const int* pat_rec_off, const int* pat_rec) {
  Catalog* c = new Catalog(); memset(&c->d, 0, sizeof(c->d)); c->d.M = M; c->d.f1 = 1; int i = 0;
  c->d.pred_off = (const int*)(c->bufs[i++] = dup_dev(pred_off, (size_t)(K + 1) * 4));
  c->d.pred_code = (const Instr*)(c->bufs[i++] = dup_dev(pred_code, (size_t)n_code * 8));
  c->d.steps = (const Step*)(c->bufs[i++] = dup_dev(steps, (size_t)n_steps * 8));
  c->d.back = (const Back*)(c->bufs[i++] = dup_dev(back, (size_t)n_back * 4));
  c->d.pat_step_off = (const int*)(c->bufs[i++] = dup_dev(pat_step_off, (size_t)(M + 1) * 4));
  c->d.pat_ok = (const uint8_t*)(c->bufs[i++] = dup_dev(pat_ok, (size_t)M));
  c->d.rec_steps = (const Step*)(c->bufs[i++] = dup_dev(rec_steps, (size_t)n_rsteps * 8));
  c->d.rec_back = (const Back*)(c->bufs[i++] = dup_dev(rec_back, (size_t)n_rback * 4));
  c->d.rec_step_off = (const int*)(c->bufs[i++] = dup_dev(rec_step_off, (size_t)(R + 1) * 4));
  c->d.pat_rec_off = (const int*)(c->bufs[i++] = dup_dev(pat_rec_off, (size_t)(M + 1) * 4));
  c->d.pat_rec = (const int*)(c->bufs[i++] = dup_dev(pat_rec, (size_t)n_prec * 4));
  { std::vector<int> id(M); for (int j = 0; j < M; ++j) id[j] = j; c->d.perm = (const int*)(c->bufs[i++] = dup_dev(id.data(), (size_t)M * 4)); }
  c->nb = i;
  for (int j = 0; j < i; ++j) if (!c->bufs[j]) return nullptr;
  return c;
}
void cs_catalog_destroy(void* p) { Catalog* c = (Catalog*)p; for (int i = 0; i < c->nb; ++i) cudaFree(c->bufs[i]); delete c; }


} // extern "C" (host API part 1)

// ---- device buffer pool: power-of-two size classes, never cudaFree after warm-up (cudaFree synchronises the device)
#include <map>
#include <mutex>
static std::multimap<size_t, void*> g_pool; static std::mutex g_pool_mu;
static size_t cls(size_t b) { size_t c = 1 << 16; while (c < b) c <<= 1; return c; }
static void* pool_alloc(size_t bytes) {
  const size_t c = cls(bytes); { std::lock_guard<std::mutex> l(g_pool_mu); auto it = g_pool.find(c); if (it != g_pool.end()) { void* p = it->second; g_pool.erase(it); return p; } }
  void* p = nullptr; if (cudaMalloc(&p, c) != cudaSuccess) return nullptr; return p;
}
static void pool_free(void* p, size_t bytes) { if (!p) return; std::lock_guard<std::mutex> l(g_pool_mu); g_pool.emplace(cls(bytes), p); }
static void* pool_dup(const void* h, size_t bytes) { void* d = pool_alloc(bytes ? bytes : 4); if (d && h && bytes) cudaMemcpy(d, h, bytes, cudaMemcpyHostToDevice); return d; }

extern "C" {
void* cs_chunk_create(int W, int n, int n_atoms, const int* atom_off, const uint8_t* atoms, const u64* bits) {
  Chunk* k = new Chunk(); k->W = W; k->n = n; k->n_atoms = n_atoms;
  cudaEvent_t e0, e1; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventRecord(e0);
  k->atom_off = (int*)pool_dup(atom_off, (size_t)(n + 1) * 4);
  k->atoms = (uint8_t*)pool_dup(atoms, (size_t)n_atoms * 16);
  k->bits = (u64*)pool_dup(bits, (size_t)n_atoms * 6 * W * 8);
  cudaEventRecord(e1); cudaEventSynchronize(e1); cudaEventElapsedTime(&k->h2d_ms, e0, e1);
  cudaEventDestroy(e0); cudaEventDestroy(e1);
  if (!k->atom_off || !k->atoms || !k->bits) return nullptr;
  return k;
}
float cs_chunk_h2d_ms(void* p) { return ((Chunk*)p)->h2d_ms; }
void cs_chunk_destroy(void* p) { Chunk* k = (Chunk*)p; pool_free(k->atom_off, (size_t)(k->n + 1) * 4); pool_free(k->atoms, (size_t)k->n_atoms * 16); pool_free(k->bits, (size_t)k->n_atoms * 6 * k->W * 8); delete k; }
}

static thread_local void* tl_scratch = nullptr; static thread_local size_t tl_scratch_bytes = 0;
static int launch_match(Catalog* cat, Chunk* ch, long long budget, int blocks, uint32_t* d_hits, int2* d_esc, int* d_n, int esc_cap) {
  DevCatalog dcat = cat->d;
  const int hw = 2 * ((cat->d.M + 63) / 64);
  const int g = blocks > 0 ? blocks : (ch->n < 65535 * 4 ? ch->n : 65535 * 4);
  const size_t base = (size_t)64 * ch->W * (6 * ch->W * 8 + 16);
  // static per-block tables of the count-filter / trie kernels: s_cnt[1024] (predicate ids) and s_hit/s_over/s_res[kBW=40] (<= 1280 trie patterns)
  if ((g_mode == 3 || g_mode == 4 || g_mode == 6 || g_mode == 9) && cat->d.K > 1024) { fprintf(stderr, "cuda_smarts: catalog has %d predicate bits; the count-filter kernels hold at most 1024 (split the catalog into sub-catalogs or use a non-filter mode)\n", cat->d.K); return -1; }
  if ((g_mode == 4 || g_mode == 5 || g_mode == 6 || g_mode == 7) && cat->d.n_sup > 1280) { fprintf(stderr, "cuda_smarts: trie arms hold at most 1280 patterns per catalog (%d given); split the catalog\n", cat->d.n_sup); return -1; }
  bool too_big = false;   // requested dynamic shared memory exceeds this device's per-block opt-in limit
  auto go = [&](auto kern, size_t sm, int nw) {
    int dev = 0, optin = 0; cudaGetDevice(&dev); cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev);
    if ((long long)sm > (long long)optin) {
      fprintf(stderr, "cuda_smarts: launch needs %zu B dynamic shared memory but device %d allows %d B per block (opt-in); "
              "use fewer warps, a smaller word width W, a deduplicated catalog, or the global-memory predicate matrix (mode b2-global)\n", sm, dev, optin);
      too_big = true; return;
    }
    cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)sm);
    kern<<<g, nw * 32, sm>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
  };
  const int nw = g_warps;
  if (g_mode == 13) {   // b2-big: global-memory molecule tile, any W in {1,2,4,8,16}; no count filter, no trie
    auto big = [&](auto wtag) {
      constexpr int WW = decltype(wtag)::value;
      auto gp = [&](auto kern, int nwk) {
        int occ = 0, nsm = 0; cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, nwk * 32, 0); cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
        const int gg = std::min(ch->n, nsm * (occ > 0 ? occ : 1)); const size_t pw = (size_t)(cat->d.K + cat->d.R) * WW; tl_scratch_bytes = (size_t)gg * pw * 8; tl_scratch = pool_alloc(tl_scratch_bytes);
        dcat.gP = (u64*)tl_scratch; dcat.gPw = pw; kern<<<gg, nwk * 32, 0>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
      };
      if (nw == 4) gp(match_kernel_b2big<WW, 4>, 4); else if (nw == 16) gp(match_kernel_b2big<WW, 16>, 16); else gp(match_kernel_b2big<WW, 8>, 8);
    };
    switch (ch->W) {
      case 1: big(std::integral_constant<int, 1>()); break; case 2: big(std::integral_constant<int, 2>()); break; case 4: big(std::integral_constant<int, 4>()); break;
      case 8: big(std::integral_constant<int, 8>()); break; case 16: big(std::integral_constant<int, 16>()); break;
      default: fprintf(stderr, "cuda_smarts: mode b2-big supports W in {1,2,4,8,16}, got %d\n", ch->W); return -1;
    }
    CK(cudaGetLastError());
    return 0;
  }
  const size_t rbs = (size_t)kMaxRec * ch->W * 8;
  const size_t pbs = (size_t)64 * ch->W * cat->d.nbw * 8, pbs2 = (size_t)(cat->d.K + cat->d.R) * ch->W * 8;
  auto sel = [&](auto wtag) {
    constexpr int WW = decltype(wtag)::value;
    if (g_mode == 11) {      // b2-global: persistent blocks, predicate matrix in per-block global scratch (same transposed layout as b2)
      auto gp = [&](auto kern, int nwk) {
        cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)base);
        int occ = 0, nsm = 0; cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, nwk * 32, base); cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
        const int gg = std::min(ch->n, nsm * (occ > 0 ? occ : 1)); const size_t pw = (size_t)(cat->d.K + cat->d.R) * WW; tl_scratch_bytes = (size_t)gg * pw * 8; tl_scratch = pool_alloc(tl_scratch_bytes);
        dcat.gP = (u64*)tl_scratch; dcat.gPw = pw; kern<<<gg, nwk * 32, base>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
      };
      if (nw == 4) gp(match_kernel_b2<WW, 4, false, true>, 4); else if (nw == 16) gp(match_kernel_b2<WW, 16, false, true>, 16); else gp(match_kernel_b2<WW, 8, false, true>, 8);
    }
    else if (g_mode == 12) {   // b2-nodedup-sl: per-occurrence predicates/environments (no-dedup catalog) reading shared leaf bitsets; same global-memory P layout as b2-global
      auto gp = [&](auto kern, int nwk) {
        cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)base);
        int occ = 0, nsm = 0; cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, nwk * 32, base); cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
        const int gg = std::min(ch->n, nsm * (occ > 0 ? occ : 1)); const size_t pw = (size_t)(cat->d.K + cat->d.R + cat->d.n_leaf) * WW; tl_scratch_bytes = (size_t)gg * pw * 8; tl_scratch = pool_alloc(tl_scratch_bytes);
        dcat.gP = (u64*)tl_scratch; dcat.gPw = pw; kern<<<gg, nwk * 32, base>>>(dcat, ch->n, ch->atom_off, ch->atoms, ch->bits, d_hits, hw, budget, d_esc, d_n, esc_cap);
      };
      if (nw == 4) gp(match_kernel_b2sl<WW, 4, false, true>, 4); else if (nw == 16) gp(match_kernel_b2sl<WW, 16, false, true>, 16); else gp(match_kernel_b2sl<WW, 8, false, true>, 8);
    }
    else if (g_mode == 2) { if (nw == 4) go(match_kernel_b<WW, 4, false>, base + pbs, 4); else if (nw == 16) go(match_kernel_b<WW, 16, false>, base + pbs, 16); else go(match_kernel_b<WW, 8, false>, base + pbs, 8); }
    else if (g_mode == 4) { if (nw == 4) go(match_kernel_d<WW, 4, true>, base + pbs, 4); else if (nw == 16) go(match_kernel_d<WW, 16, true>, base + pbs, 16); else go(match_kernel_d<WW, 8, true>, base + pbs, 8); }
    else if (g_mode == 8) { if (nw == 4) go(match_kernel_b2<WW, 4, false>, base + pbs2, 4); else if (nw == 16) go(match_kernel_b2<WW, 16, false>, base + pbs2, 16); else go(match_kernel_b2<WW, 8, false>, base + pbs2, 8); }
    else if (g_mode == 9) { if (nw == 4) go(match_kernel_b2<WW, 4, true>, base + pbs2, 4); else if (nw == 16) go(match_kernel_b2<WW, 16, true>, base + pbs2, 16); else go(match_kernel_b2<WW, 8, true>, base + pbs2, 8); }
    else if (g_mode == 6) { if (nw == 4) go(match_kernel_d2<WW, 4, true>, base + pbs2, 4); else if (nw == 16) go(match_kernel_d2<WW, 16, true>, base + pbs2, 16); else go(match_kernel_d2<WW, 8, true>, base + pbs2, 8); }
    else if (g_mode == 7) { if (nw == 4) go(match_kernel_d2<WW, 4, false>, base + pbs2, 4); else if (nw == 16) go(match_kernel_d2<WW, 16, false>, base + pbs2, 16); else go(match_kernel_d2<WW, 8, false>, base + pbs2, 8); }
    else if (g_mode == 5) { if (nw == 4) go(match_kernel_d<WW, 4, false>, base + pbs, 4); else if (nw == 16) go(match_kernel_d<WW, 16, false>, base + pbs, 16); else go(match_kernel_d<WW, 8, false>, base + pbs, 8); }
    else if (g_mode == 3) { if (nw == 4) go(match_kernel_b<WW, 4, true>, base + pbs, 4); else if (nw == 16) go(match_kernel_b<WW, 16, true>, base + pbs, 16); else go(match_kernel_b<WW, 8, true>, base + pbs, 8); }
    else if (g_mode == 10) { const size_t pm = (size_t)nw * kMaxSteps * ch->W * 8; if (nw == 4) go(match_kernel_a0p<WW, 4>, base + 4 * rbs + pm, 4); else if (nw == 16) go(match_kernel_a0p<WW, 16>, base + 16 * rbs + pm, 16); else go(match_kernel_a0p<WW, 8>, base + 8 * rbs + pm, 8); }
    else if (g_mode == 0) { if (nw == 4) go(match_kernel_a0<WW, 4>, base + 4 * rbs, 4); else if (nw == 16) go(match_kernel_a0<WW, 16>, base + 16 * rbs, 16); else go(match_kernel_a0<WW, 8>, base + 8 * rbs, 8); }
    else { if (nw == 1) go(match_kernel<WW, 1>, base, 1); else if (nw == 2) go(match_kernel<WW, 2>, base, 2); else if (nw == 8) go(match_kernel<WW, 8>, base, 8); else go(match_kernel<WW, 4>, base, 4); }
  };
  if (ch->W == 1) sel(std::integral_constant<int, 1>()); else if (ch->W == 2) sel(std::integral_constant<int, 2>()); else sel(std::integral_constant<int, 4>());
  if (too_big) return -2;
  CK(cudaGetLastError());
  return 0;
}

// hits -> COO on the device: one thread per (molecule, word), atomic append of (mol, pattern)
__global__ void compact_hits(const uint32_t* hits, int n, int hw, int M, uint32_t* coo_mol, uint16_t* coo_pat, int* cnt, int cap) {
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < (size_t)n * hw; i += (size_t)gridDim.x * blockDim.x) {
    uint32_t w = hits[i]; const int base = (int)(i % hw) * 32, mol = (int)(i / hw);
    while (w) { const int b = __ffs(w) - 1; w &= w - 1; const int p = base + b; if (p < M) { const int k = atomicAdd(cnt, 1); if (k < cap) { coo_mol[k] = mol; coo_pat[k] = (uint16_t)p; } } }
  }
}

extern "C" {
// sync match; hits_host: uint32[n * 2*ceil(M/64)]; escapes_host: int32[esc_cap*2]. timings_ms[0]=kernel,[1]=d2h. returns #escapes (or -1)
int cs_match(void* catp, void* chp, long long budget, int blocks, uint32_t* hits_host, int* esc_host, int esc_cap, float* timings_ms) {
  Catalog* cat = (Catalog*)catp; Chunk* ch = (Chunk*)chp;
  const int M = cat->d.M, hw = 2 * ((M + 63) / 64);
  const size_t hb = (size_t)ch->n * hw * 4;
  uint32_t* d_hits = (uint32_t*)pool_alloc(hb); int2* d_esc = (int2*)pool_alloc((size_t)esc_cap * 8); int* d_n = (int*)pool_alloc(4);
  if (!d_hits || !d_esc || !d_n) return -1;
  CK(cudaMemset(d_n, 0, 4)); CK(cudaMemset(d_hits, 0, hb));
  cudaEvent_t e0, e1, e2; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventCreate(&e2);
  cudaEventRecord(e0);
  if (launch_match(cat, ch, budget, blocks, d_hits, d_esc, d_n, esc_cap)) return -1;
  cudaEventRecord(e1);
  int nesc = 0;
  CK(cudaMemcpy(&nesc, d_n, 4, cudaMemcpyDeviceToHost));
  CK(cudaMemcpy(hits_host, d_hits, hb, cudaMemcpyDeviceToHost));
  const int ncp = nesc < esc_cap ? nesc : esc_cap;
  if (ncp > 0) CK(cudaMemcpy(esc_host, d_esc, (size_t)ncp * 8, cudaMemcpyDeviceToHost));
  cudaEventRecord(e2); cudaEventSynchronize(e2);
  float k = 0, t = 0; cudaEventElapsedTime(&k, e0, e1); cudaEventElapsedTime(&t, e1, e2);
  if (timings_ms) { timings_ms[0] = k; timings_ms[1] = t; }
  if (tl_scratch) { pool_free(tl_scratch, tl_scratch_bytes); tl_scratch = nullptr; }
  pool_free(d_hits, hb); pool_free(d_esc, (size_t)esc_cap * 8); pool_free(d_n, 4); cudaEventDestroy(e0); cudaEventDestroy(e1); cudaEventDestroy(e2);
  return nesc;
}

// H0 path: hits compacted to COO on the device (only hit pairs cross PCIe). out[0]=#coo (may exceed coo_cap -> caller retries with a larger cap), out[1]=#escapes. returns 0 / -1.
int cs_match_coo(void* catp, void* chp, long long budget, int blocks, uint32_t* coo_mol_host, uint16_t* coo_pat_host, int coo_cap, int* esc_host, int esc_cap, float* timings_ms, int* out) {
  Catalog* cat = (Catalog*)catp; Chunk* ch = (Chunk*)chp;
  const int M = cat->d.M, hw = 2 * ((M + 63) / 64);
  const size_t hb = (size_t)ch->n * hw * 4;
  uint32_t* d_hits = (uint32_t*)pool_alloc(hb); int2* d_esc = (int2*)pool_alloc((size_t)esc_cap * 8); int* d_cnt = (int*)pool_alloc(8);
  uint32_t* d_cm = (uint32_t*)pool_alloc((size_t)coo_cap * 4); uint16_t* d_cp = (uint16_t*)pool_alloc((size_t)coo_cap * 2);
  if (!d_hits || !d_esc || !d_cnt || !d_cm || !d_cp) return -1;
  CK(cudaMemset(d_cnt, 0, 8)); CK(cudaMemset(d_hits, 0, hb));
  cudaEvent_t e0, e1, e2; cudaEventCreate(&e0); cudaEventCreate(&e1); cudaEventCreate(&e2);
  cudaEventRecord(e0);
  if (launch_match(cat, ch, budget, blocks, d_hits, d_esc, d_cnt, esc_cap)) return -1;
  compact_hits<<<512, 256>>>(d_hits, ch->n, hw, M, d_cm, d_cp, d_cnt + 1, coo_cap);
  CK(cudaGetLastError());
  cudaEventRecord(e1);
  int cn[2] = {0, 0};
  CK(cudaMemcpy(cn, d_cnt, 8, cudaMemcpyDeviceToHost));          // [0] escapes, [1] coo count
  const int nc = cn[1] < coo_cap ? cn[1] : coo_cap, ne = cn[0] < esc_cap ? cn[0] : esc_cap;
  if (nc > 0) { CK(cudaMemcpy(coo_mol_host, d_cm, (size_t)nc * 4, cudaMemcpyDeviceToHost)); CK(cudaMemcpy(coo_pat_host, d_cp, (size_t)nc * 2, cudaMemcpyDeviceToHost)); }
  if (ne > 0) CK(cudaMemcpy(esc_host, d_esc, (size_t)ne * 8, cudaMemcpyDeviceToHost));
  cudaEventRecord(e2); cudaEventSynchronize(e2);
  float k = 0, t = 0; cudaEventElapsedTime(&k, e0, e1); cudaEventElapsedTime(&t, e1, e2);
  if (timings_ms) { timings_ms[0] = k; timings_ms[1] = t; }
  out[0] = cn[1]; out[1] = cn[0];
  if (tl_scratch) { pool_free(tl_scratch, tl_scratch_bytes); tl_scratch = nullptr; }
  pool_free(d_hits, hb); pool_free(d_esc, (size_t)esc_cap * 8); pool_free(d_cnt, 8); pool_free(d_cm, (size_t)coo_cap * 4); pool_free(d_cp, (size_t)coo_cap * 2);
  cudaEventDestroy(e0); cudaEventDestroy(e1); cudaEventDestroy(e2);
  return 0;
}
}
