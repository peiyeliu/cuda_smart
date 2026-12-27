// Device functions shared by all kernel families: predicate evaluation, neighbour sets and the per-unit
// depth-first searches (experiments/exp-002/INTERFACE.md v1.1). Exactness first: a unit that exceeds its step
// budget reports -1 and the pair goes to the escape queue.
#pragma once

#include "cuda/internal/device_types.cuh"

#include <cuda_runtime.h>

#include <cstdint>

namespace cuda_smarts {
namespace cuda {

__device__ __forceinline__ int
prim_val(const uint8_t* r, int prim) { // AtomRec byte order = ATOM_DTYPE in src/cspk/pack.py
  switch (prim) {
  case 1:
    return r[0];
  case 2:
    return r[8] & 1;
  case 3:
    return r[3];
  case 4:
    return r[4];
  case 5:
    return r[5];
  case 6:
    return r[1];
  case 7:
    return r[2];
  case 8:
    return r[9];
  case 9:
    return r[10];
  case 10:
    return (int)(int8_t)r[6];
  case 11:
    return r[15];
  case 12:
    return r[7];
  case 13:
    return r[11];
  case 14:
    return r[12];
  case 15:
    return r[13];
  case 16:
    return r[14];
  case 17:
    return (r[8] >> 1) & 1;
  case 18:
    return r[3 + 0] * 0 + r[4] +
           r[5]; // reserved: implicit+explicit (until the packer has a dedicated H_atom field)
  }
  return 0;
}

template <int W, bool PT = false, bool LF = false>
__device__ __forceinline__ bool eval_pred(const DevCatalog& C, int pred, const uint8_t* rec, int t,
                                          const u64 (*rb)[W], const int* rl, int nr,
                                          const u64* Pp = nullptr) {
  const Instr* ins = C.pred_code + C.pred_off[pred];
  const Instr* end = C.pred_code + C.pred_off[pred + 1];
  uint32_t st = 0;
  for (; ins < end; ++ins) {
    const int op = ins->op;
    if (op == OP_END)
      break;
    if (op == OP_TRUE)
      st = (st << 1) | 1u;
    else if (op == OP_PRIM) {
      if (LF) {
        const int b = C.K + C.R + ins->pad;
        st = (st << 1) | (uint32_t)((Pp[(size_t)b * W + (t >> 6)] >> (t & 63)) & 1ull);
      } // shared leaf scan: read the leaf bitset
      else {
        const int v = prim_val(rec, ins->prim);
        st = (st << 1) | (uint32_t)(v >= ins->lo && v <= ins->hi);
      }
    } else if (op == OP_REC) {
      uint32_t bit = 0;
      if (PT) {
        const int b = C.K + ins->lo;
        bit = (uint32_t)((Pp[(size_t)b * W + (t >> 6)] >> (t & 63)) & 1ull);
      } else if (Pp) {
        const int b = C.K + ins->lo;
        bit = (uint32_t)((Pp[(size_t)t * C.nbw + (b >> 6)] >> (b & 63)) & 1ull);
      } else
        for (int k = 0; k < nr; ++k)
          if (rl[k] == ins->lo) {
            bit = (uint32_t)((rb[k][t >> 6] >> (t & 63)) & 1ull);
            break;
          }
      st = (st << 1) | bit; // env id in `lo`
    } else if (op == OP_NOT)
      st ^= 1u;
    else {
      uint32_t a = st & 1u, b = (st >> 1) & 1u;
      st >>= 2;
      st = (st << 1) | (op == OP_AND ? (a & b) : (a | b));
    }
  }
  return st & 1u;
}

// neighbours of atom t over bonds whose class (c = type + 5*ring) is in mask
template <int W>
__device__ __forceinline__ void nbr_set(const Mol<W>& m, int t, int mask, u64* out) {
  const u64* b = m.adj + (size_t)t * 6 * W;
#pragma unroll
  for (int w = 0; w < W; ++w)
    out[w] = 0;
#pragma unroll
  for (int ty = 0; ty < 5; ++ty) {
    const int nr = (mask >> ty) & 1, rr = (mask >> (ty + 5)) & 1;
    if (!(nr | rr))
      continue;
#pragma unroll
    for (int w = 0; w < W; ++w) {
      const u64 a = b[ty * W + w], r = b[5 * W + w];
      out[w] |= (nr ? (a & ~r) : 0ull) | (rr ? (a & r) : 0ull);
    }
  }
}

// returns 1 match, 0 no match, -1 step budget exceeded. root<0: free root; else step 0 is fixed to `root`.
template <int W, bool USEP = false>
__device__ int dfs_unit(const DevCatalog& C, const Step* st, const Back* bk, int ns,
                        const Mol<W>& m, int root, const u64 (*rb)[W], const int* rl, int nr,
                        long long& budget, const u64* P = nullptr) {
  const int n = m.n;
  if (ns > n)
    return 0;
  u64 all[W], used[W];
#pragma unroll
  for (int w = 0; w < W; ++w) {
    const int lo = w * 64;
    all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull);
    used[w] = 0;
  }
  u64 cand[kMaxSteps][W];
  uint8_t mp[kMaxSteps];
#pragma unroll
  for (int w = 0; w < W; ++w)
    cand[0][w] = (root < 0) ? all[w] : ((root >> 6) == w ? (1ull << (root & 63)) : 0ull);
  int d = 0;
  while (true) {
    int c = -1;
#pragma unroll
    for (int w = 0; w < W; ++w)
      if (c < 0 && cand[d][w]) {
        c = w * 64 + __ffsll((long long)cand[d][w]) - 1;
        cand[d][w] &= cand[d][w] - 1;
      }
    if (c < 0) {
      if (d == 0)
        return 0;
      --d;
#pragma unroll
      for (int w = 0; w < W; ++w)
        if ((mp[d] >> 6) == w)
          used[w] &= ~(1ull << (mp[d] & 63));
      continue;
    }
    if (--budget < 0)
      return -1;
    if (USEP) {
      if (!((P[(size_t)c * C.nbw + (st[d].pred >> 6)] >> (st[d].pred & 63)) & 1ull))
        continue;
    } else if (!eval_pred<W>(C, st[d].pred, m.atoms + 16 * c, c, rb, rl, nr))
      continue;
    mp[d] = (uint8_t)c;
    if (d == ns - 1)
      return 1;
#pragma unroll
    for (int w = 0; w < W; ++w)
      if ((c >> 6) == w)
        used[w] |= 1ull << (c & 63);
    ++d;
    u64 cs[W];
#pragma unroll
    for (int w = 0; w < W; ++w)
      cs[w] = all[w];
    if (st[d].parent >= 0) {
      u64 ns_[W];
      nbr_set<W>(m, mp[st[d].parent], st[d].bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w)
        cs[w] &= ns_[w];
    }
    for (int k = 0; k < st[d].n_back; ++k) {
      const Back bb = bk[st[d].back_off + k];
      u64 ns_[W];
      nbr_set<W>(m, mp[bb.other], bb.bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w)
        cs[w] &= ns_[w];
    }
#pragma unroll
    for (int w = 0; w < W; ++w)
      cand[d][w] = cs[w] & ~used[w];
  }
}

// DFS over a step list using the transposed predicate matrix PT[bit][W] (atom bitsets): candidate sets are intersected with PT[pred], so only predicate-true atoms are ever stepped.
template <
    int W, bool BYSTEP = false,
    typename MP =
        uint8_t> // MP: type of the matched-atom stack (uint16_t for molecules with more than 256 atoms)
__device__ int dfs_unit2(const DevCatalog& C, const Step* st, const Back* bk, int ns,
                         const Mol<W>& m, int root, long long& budget, const u64* PT) {
  const int n = m.n;
  if (ns > n)
    return 0;
  u64 all[W], used[W];
#pragma unroll
  for (int w = 0; w < W; ++w) {
    const int lo = w * 64;
    all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull);
    used[w] = 0;
  }
  u64 cand[kMaxSteps][W];
  MP mp[kMaxSteps];
#pragma unroll
  for (int w = 0; w < W; ++w)
    cand[0][w] = ((root < 0) ? all[w] : ((root >> 6) == w ? (1ull << (root & 63)) : 0ull)) &
                 PT[(size_t)(BYSTEP ? 0 : st[0].pred) * W + w];
  int d = 0;
  while (true) {
    int c = -1;
#pragma unroll
    for (int w = 0; w < W; ++w)
      if (c < 0 && cand[d][w]) {
        c = w * 64 + __ffsll((long long)cand[d][w]) - 1;
        cand[d][w] &= cand[d][w] - 1;
      }
    if (c < 0) {
      if (d == 0)
        return 0;
      --d;
#pragma unroll
      for (int w = 0; w < W; ++w)
        if ((mp[d] >> 6) == w)
          used[w] &= ~(1ull << (mp[d] & 63));
      continue;
    }
    if (--budget < 0)
      return -1;
    mp[d] = (MP)c;
    if (d == ns - 1)
      return 1;
#pragma unroll
    for (int w = 0; w < W; ++w)
      if ((c >> 6) == w)
        used[w] |= 1ull << (c & 63);
    ++d;
    u64 cs[W];
#pragma unroll
    for (int w = 0; w < W; ++w)
      cs[w] = all[w] & PT[(size_t)(BYSTEP ? d : st[d].pred) * W + w];
    if (st[d].parent >= 0) {
      u64 ns_[W];
      nbr_set<W>(m, mp[st[d].parent], st[d].bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w)
        cs[w] &= ns_[w];
    }
    for (int k = 0; k < st[d].n_back; ++k) {
      const Back bb = bk[st[d].back_off + k];
      u64 ns_[W];
      nbr_set<W>(m, mp[bb.other], bb.bond, ns_);
#pragma unroll
      for (int w = 0; w < W; ++w)
        cs[w] &= ns_[w];
    }
#pragma unroll
    for (int w = 0; w < W; ++w)
      cand[d][w] = cs[w] & ~used[w];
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
    for (int w = 0; w < W; ++w)
      rb[k][w] = 0;
    for (int t = 0; t < m.n; ++t) {
      const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, (const u64(*)[W])rb,
                                  rl, k, budget);
      if (res < 0)
        return -1;
      if (res)
        rb[k][t >> 6] |= 1ull << (t & 63);
    }
  }
  const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
  if (ns == 0)
    return 0;
  return dfs_unit<W>(C, C.steps + s0, C.back, ns, m, -1, (const u64(*)[W])rb, rl, nr, budget);
}

/// exp-019 T3: the next pattern position for a warp that has finished its pattern: lane 0 takes the next number of the block's counter and broadcasts it.
__device__ __forceinline__ int next_pos(int* s_next, int lane) {
  int v = 0;
  if (lane == 0)
    v = atomicAdd(s_next, 1);
  return __shfl_sync(0xffffffffu, v, 0);
}

} // namespace cuda
} // namespace cuda_smarts
