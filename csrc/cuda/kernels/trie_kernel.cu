// Shared-prefix trie kernels (research arms d, d_nofilter, d2, d2_nofilter; modes 4-7). d2 on top of the b2 predicate matrix is the library default (mode 6).

#include "cuda/internal/device_ops.cuh"
#include "cuda/internal/kernel_launch.cuh"
#include "cuda/internal/launch_util.cuh"

#include <cuda_runtime.h>

#include <cstdint>

namespace cuda_smarts {
namespace cuda {

// ---- arm (d) = Tier C: b/c + shared-prefix trie. Block per molecule; thread items = (root child, root atom with P bit); iterative trie DFS with an explicit stack.
// Bitsets live in "trie position" space (tn_pos[p]); res = hit | dead (count filter); subtrees whose position range is fully resolved are skipped.
/**
 * @brief Shared-prefix trie kernel (arm d, modes 4 and 5): bit-matrix P plus a shared-prefix trie of the patterns; FILT adds the count filter.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: Block per molecule at a time; thread items are (root child, root atom with a P bit); an iterative trie search with an explicit stack walks the shared prefixes. Bit sets live in trie-position space (`tn_pos[p]`); res = hit | dead; fully resolved subtrees are skipped.
 * Dynamic shared memory: SharedMemLayout::region_offset(W) + SharedMemLayout::pred_matrix_bytes(W, nbw).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. n_sup <= kMaxTriePatterns and K <= kMaxCountFilterBits (the bit sets have kTrieBitsetWords words).
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool FILT>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_d(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                   const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                   int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  constexpr int kBW = kTrieBitsetWords; // bitset words (>= ceil(n_sup / 32))
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64* s_P = (u64*)(smem + SharedMemLayout::region_offset(W));
  __shared__ int s_ringb, s_envover;
  __shared__ uint16_t s_cnt[kMaxCountFilterBits];
  __shared__ uint32_t s_res[kBW], s_hit[kBW], s_over[kBW];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    for (int i = threadIdx.x; i < n * C.nbw; i += blockDim.x)
      s_P[i] = 0;
    for (int i = threadIdx.x; i < kBW; i += blockDim.x) {
      s_res[i] = 0;
      s_hit[i] = 0;
      s_over[i] = 0;
    }
    if (threadIdx.x == 0) {
      s_ringb = 0;
      s_envover = 0;
    }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W>(C, e, m.atoms + kAtomBytes * t, t, nullptr, nullptr, 0, s_P))
            atomicOr(&s_P[(size_t)t * C.nbw + (e >> 6)], 1ull << (e & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
          long long bud = budget;
          const int res = dfs_unit<W, true>(C, C.rec_steps + s0, C.rec_back, ns, m, t, nullptr,
                                            nullptr, 0, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) {
            s_envover = 1;
            for (int q = 0; q < kBW; ++q)
              atomicOr(&s_over[q], 0xffffffffu);
          } else if (res) {
            const int bit = C.K + r;
            atomicOr(&s_P[(size_t)t * C.nbw + (bit >> 6)], 1ull << (bit & 63));
          }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) {
        int c = 0;
        for (int t = 0; t < n; ++t)
          c += (int)((s_P[(size_t)t * C.nbw + (k >> 6)] >> (k & 63)) & 1ull);
        s_cnt[k] = (uint16_t)c;
      }
      for (int t = threadIdx.x; t < n; t += blockDim.x) {
        int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w)
          c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c);
      }
      __syncthreads();
      for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
        const int p = C.tn_order[pos];
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p]; ok && j < C.cf_off[p + 1]; ++j)
          ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (!ok) {
          atomicOr(&s_res[pos >> 5], 1u << (pos & 31));
          if (C.stats)
            atomicAdd(&C.stats[2], 1ull);
        }
      }
      __syncthreads();
    }
    if (C.stats && threadIdx.x == 0)
      atomicAdd(&C.stats[3], (unsigned long long)C.n_sup);
    if (C.phase == 1 || C.phase == 2)
      continue;
    // trie DFS: items = (root child, atom)
    const int total = C.root_n * n;
    for (int item = threadIdx.x; item < total; item += blockDim.x) {
      const int rc = (int)C.tn_child[C.root_first + item / n], root_atom = item % n;
      if (!((s_P[(size_t)root_atom * C.nbw + (C.tn_step[rc].pred >> 6)] >>
             (C.tn_step[rc].pred & 63)) &
            1ull))
        continue;
      auto resolved = [&](int node) {
        const int lo = C.tn_lo[node], hi = C.tn_hi[node];
        for (int w = lo >> 5; w <= (hi - 1) >> 5; ++w) {
          uint32_t mask = 0xffffffffu;
          if (w == (lo >> 5))
            mask &= ~0u << (lo & 31);
          if (w == ((hi - 1) >> 5) && ((hi & 31) != 0))
            mask &= (1u << (hi & 31)) - 1u;
          if ((s_res[w] & mask) != mask)
            return false;
        }
        return true;
      };
      if (resolved(rc))
        continue;
      long long bud = budget;
      if (C.f1) {
        int live = 0;
        const int lo = C.tn_lo[rc], hi = C.tn_hi[rc];
        for (int q = lo; q < hi; ++q)
          live += !((s_res[q >> 5] >> (q & 31)) & 1u);
        bud = budget * (long long)(live > 0 ? live : 1);
      }
      const long long bud0 = bud;
      int nodev[64];
      uint8_t img[64];
      int child[64];
      u64 cand[64][W];
      u64 used[W];
      u64 all[W];
#pragma unroll
      for (int w = 0; w < W; ++w) {
        const int lo = w * 64;
        all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull);
        used[w] = 0;
        cand[0][w] = ((root_atom >> 6) == w) ? (1ull << (root_atom & 63)) : 0ull;
      }
      nodev[0] = rc;
      int d = 0;
      bool overflow = false;
      child[0] = -1;
      while (true) {
        // pick next candidate atom at depth d (child[d] == -1 means "no atom placed yet / need new atom")
        if (child[d] < 0) {
          int c = -1;
#pragma unroll
          for (int w = 0; w < W; ++w)
            if (c < 0 && cand[d][w]) {
              c = w * 64 + __ffsll((long long)cand[d][w]) - 1;
              cand[d][w] &= cand[d][w] - 1;
            }
          if (c < 0) {
            if (d == 0)
              break;
            --d;
            continue;
          } // atom at depth d stays placed; try its next child
          if (--bud < 0) {
            overflow = true;
            break;
          }
          const int pr = C.tn_step[nodev[d]].pred;
          if (!((s_P[(size_t)c * C.nbw + (pr >> 6)] >> (pr & 63)) & 1ull))
            continue;
          img[d] = (uint8_t)c;
          for (uint32_t e = C.tn_end_off[nodev[d]]; e < C.tn_end_off[nodev[d] + 1]; ++e) {
            const int pos = C.tn_pos[C.tn_end_pat[e]];
            atomicOr(&s_hit[pos >> 5], 1u << (pos & 31));
            atomicOr(&s_res[pos >> 5], 1u << (pos & 31));
          }
#pragma unroll
          for (int w = 0; w < W; ++w)
            if ((c >> 6) == w)
              used[w] |= 1ull << (c & 63);
          child[d] = 0;
        }
        // try the next child of nodev[d]
        const int nc = C.tn_nchild[nodev[d]];
        int cn = -1;
        while (child[d] < nc) {
          const int x = (int)C.tn_child[C.tn_first[nodev[d]] + child[d]++];
          if (!resolved(x)) {
            cn = x;
            break;
          }
        }
        if (cn < 0) { // all children done: unplace the atom, take the next candidate
          child[d] = -1;
#pragma unroll
          for (int w = 0; w < W; ++w)
            if ((img[d] >> 6) == w)
              used[w] &= ~(1ull << (img[d] & 63));
          continue;
        }
        ++d;
        nodev[d] = cn;
        child[d] = -1;
        const Step st = C.tn_step[cn];
        u64 cs[W];
#pragma unroll
        for (int w = 0; w < W; ++w)
          cs[w] = all[w];
        if (st.parent >= 0) {
          u64 ns_[W];
          nbr_set<W>(m, img[st.parent], st.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w)
            cs[w] &= ns_[w];
        }
        for (int k = 0; k < st.n_back; ++k) {
          const Back bb = C.tn_back[st.back_off + k];
          u64 ns_[W];
          nbr_set<W>(m, img[bb.other], bb.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w)
            cs[w] &= ns_[w];
        }
#pragma unroll
        for (int w = 0; w < W; ++w)
          cand[d][w] = cs[w] & ~used[w];
      }
      if (C.stats)
        atomicAdd(&C.stats[0], (unsigned long long)(bud0 - (bud < 0 ? 0 : bud)));
      if (overflow) {
        const int lo = C.tn_lo[rc], hi = C.tn_hi[rc];
        for (int q = lo; q < hi; ++q)
          atomicOr(&s_over[q >> 5], 1u << (q & 31));
      }
    }
    __syncthreads();
    for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
      const int p = C.tn_order[pos];
      const bool h = (s_hit[pos >> 5] >> (pos & 31)) & 1u;
      if (h && !s_envover)
        atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
      else if (s_envover || ((s_over[pos >> 5] >> (pos & 31)) & 1u)) {
        const int k = atomicAdd(esc_n, 1);
        if (k < esc_cap)
          esc[k] = make_int2(mol, p);
      }
    }
  }
}

// ---- arm (d v2) = Tier C v2: b/c + shared-prefix trie. Block per molecule; thread items = (root child, root atom with P bit); iterative trie DFS with an explicit stack.
// Bitsets live in "trie position" space (tn_pos[p]); res = hit | dead (count filter); subtrees whose position range is fully resolved are skipped.
/**
 * @brief Shared-prefix trie kernel on the transposed predicate matrix (arm d2, modes 6 and 7; mode 6 is the library default).
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: Block per molecule at a time; thread items are (root child, root atom with a P bit); an iterative trie search with an explicit stack; candidate sets are intersected with rows of P. Bit sets live in trie-position space; fully resolved subtrees are skipped.
 * Dynamic shared memory: SharedMemLayout::region_offset(W) + SharedMemLayout::pred_matrix_t_bytes(W, K, R).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. n_sup <= kMaxTriePatterns and K <= kMaxCountFilterBits.
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool FILT>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_d2(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                    const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                    int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  constexpr int kBW = kTrieBitsetWords; // bitset words (>= ceil(n_sup / 32))
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64* s_P = (u64*)(smem + SharedMemLayout::region_offset(W));
  __shared__ int s_ringb, s_next, s_envover;
  __shared__ uint16_t s_cnt[kMaxCountFilterBits];
  __shared__ uint32_t s_res[kBW], s_hit[kBW], s_over[kBW];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    for (int i = threadIdx.x; i < (C.K + C.R) * W; i += blockDim.x)
      s_P[i] = 0;
    for (int i = threadIdx.x; i < kBW; i += blockDim.x) {
      s_res[i] = 0;
      s_hit[i] = 0;
      s_over[i] = 0;
    }
    if (threadIdx.x == 0) {
      s_ringb = 0;
      s_envover = 0;
    }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W, true>(C, e, m.atoms + kAtomBytes * t, t, nullptr, nullptr, 0, s_P))
            atomicOr(&s_P[(size_t)e * W + (t >> 6)], 1ull << (t & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
          long long bud = budget;
          const int res = dfs_unit2<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0) {
            s_envover = 1;
            for (int q = 0; q < kBW; ++q)
              atomicOr(&s_over[q], 0xffffffffu);
          } else if (res) {
            const int bit = C.K + r;
            atomicOr(&s_P[(size_t)bit * W + (t >> 6)], 1ull << (t & 63));
          }
        }
      }
      __syncthreads();
    }
    if (FILT) {
      for (int k = threadIdx.x; k < C.K; k += blockDim.x) {
        int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w)
          c += __popcll(s_P[(size_t)k * W + w]);
        s_cnt[k] = (uint16_t)c;
      }
      for (int t = threadIdx.x; t < n; t += blockDim.x) {
        int c = 0;
#pragma unroll
        for (int w = 0; w < W; ++w)
          c += __popcll(s_adj[((size_t)t * 6 + 5) * W + w]);
        atomicAdd(&s_ringb, c);
      }
      __syncthreads();
      for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
        const int p = C.tn_order[pos];
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p]; ok && j < C.cf_off[p + 1]; ++j)
          ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (!ok) {
          atomicOr(&s_res[pos >> 5], 1u << (pos & 31));
          if (C.stats)
            atomicAdd(&C.stats[2], 1ull);
        }
      }
      __syncthreads();
    }
    if (C.stats && threadIdx.x == 0)
      atomicAdd(&C.stats[3], (unsigned long long)C.n_sup);
    if (C.phase == 1 || C.phase == 2)
      continue;
    // trie DFS: items = (root child, atom)
    const int total = C.n_rq * n;
    if (threadIdx.x == 0)
      s_next = 0;
    __syncthreads();
    for (int item = atomicAdd(&s_next, 1); item < total; item = atomicAdd(&s_next, 1)) {
      const int q = item / n, root_atom = item % n;
      const int rc = C.rq_rc[q], k0 = C.rq_k[q];
      const int sub = (k0 >= 0) ? (int)C.tn_child[C.tn_first[rc] + k0]
                                : rc; // k0 = -2: only the end patterns of rc itself, k0 = -1: leaf
      if (!((s_P[(size_t)C.tn_step[rc].pred * W + (root_atom >> 6)] >> (root_atom & 63)) & 1ull))
        continue;
      auto resolved = [&](int node) {
        const int lo = C.tn_lo[node], hi = C.tn_hi[node];
        if ((lo >> 5) == ((hi - 1) >> 5)) {
          const uint32_t mk =
              (hi - lo >= 32) ? 0xffffffffu : (((1u << (hi - lo)) - 1u) << (lo & 31));
          return (s_res[lo >> 5] & mk) == mk;
        }
        for (int w = lo >> 5; w <= (hi - 1) >> 5; ++w) {
          uint32_t mask = 0xffffffffu;
          if (w == (lo >> 5))
            mask &= ~0u << (lo & 31);
          if (w == ((hi - 1) >> 5) && ((hi & 31) != 0))
            mask &= (1u << (hi & 31)) - 1u;
          if ((s_res[w] & mask) != mask)
            return false;
        }
        return true;
      };
      if (resolved(sub))
        continue;
      long long bud = budget;
      if (C.f1) {
        int live = 0;
        const int lo = C.tn_lo[sub], hi = C.tn_hi[sub];
        for (int w = lo >> 5; w <= (hi - 1) >> 5; ++w) {
          uint32_t mask = 0xffffffffu;
          if (w == (lo >> 5))
            mask &= ~0u << (lo & 31);
          if (w == ((hi - 1) >> 5) && ((hi & 31) != 0))
            mask &= (1u << (hi & 31)) - 1u;
          live += __popc(~s_res[w] & mask);
        }
        bud = budget * (long long)(live > 0 ? live : 1);
      }
      const long long bud0 = bud;
      int nodev[32];
      uint8_t img[32];
      int16_t child[32];
      u64 cand[32][W];
      u64 used[W];
      u64 all[W];
#pragma unroll
      for (int w = 0; w < W; ++w) {
        const int lo = w * 64;
        all[w] = (n >= lo + 64) ? ~0ull : (n > lo ? ((1ull << (n - lo)) - 1ull) : 0ull);
        used[w] = 0;
        cand[0][w] = ((root_atom >> 6) == w) ? (1ull << (root_atom & 63)) : 0ull;
      }
      nodev[0] = rc;
      int d = 0;
      bool overflow = false;
      child[0] = -1;
      while (true) {
        // pick next candidate atom at depth d (child[d] == -1 means "no atom placed yet / need new atom")
        if (child[d] < 0) {
          int c = -1;
#pragma unroll
          for (int w = 0; w < W; ++w)
            if (c < 0 && cand[d][w]) {
              c = w * 64 + __ffsll((long long)cand[d][w]) - 1;
              cand[d][w] &= cand[d][w] - 1;
            }
          if (c < 0) {
            if (d == 0)
              break;
            --d;
            continue;
          } // atom at depth d stays placed; try its next child
          if (--bud < 0) {
            overflow = true;
            break;
          }
          img[d] = (uint8_t)c;
          for (uint32_t e = C.tn_end_off[nodev[d]]; e < C.tn_end_off[nodev[d] + 1]; ++e) {
            const int pos = C.tn_pos[C.tn_end_pat[e]];
            atomicOr(&s_hit[pos >> 5], 1u << (pos & 31));
            atomicOr(&s_res[pos >> 5], 1u << (pos & 31));
          }
#pragma unroll
          for (int w = 0; w < W; ++w)
            if ((c >> 6) == w)
              used[w] |= 1ull << (c & 63);
          child[d] = (d == 0 && k0 >= 0) ? k0 : 0;
        }
        // try the next child of nodev[d]
        const int nc =
            (d == 0 && k0 >= 0) ? k0 + 1 : ((d == 0 && k0 == -2) ? 0 : (int)C.tn_nchild[nodev[d]]);
        int cn = -1;
        while (child[d] < nc) {
          const int x = (int)C.tn_child[C.tn_first[nodev[d]] + child[d]++];
          if (!resolved(x)) {
            cn = x;
            break;
          }
        }
        if (cn < 0) { // all children done: unplace the atom, take the next candidate
          child[d] = -1;
#pragma unroll
          for (int w = 0; w < W; ++w)
            if ((img[d] >> 6) == w)
              used[w] &= ~(1ull << (img[d] & 63));
          continue;
        }
        ++d;
        nodev[d] = cn;
        child[d] = -1;
        const Step st = C.tn_step[cn];
        u64 cs[W];
#pragma unroll
        for (int w = 0; w < W; ++w)
          cs[w] = all[w] & s_P[(size_t)st.pred * W + w];
        if (st.parent >= 0) {
          u64 ns_[W];
          nbr_set<W>(m, img[st.parent], st.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w)
            cs[w] &= ns_[w];
        }
        for (int k = 0; k < st.n_back; ++k) {
          const Back bb = C.tn_back[st.back_off + k];
          u64 ns_[W];
          nbr_set<W>(m, img[bb.other], bb.bond, ns_);
#pragma unroll
          for (int w = 0; w < W; ++w)
            cs[w] &= ns_[w];
        }
#pragma unroll
        for (int w = 0; w < W; ++w)
          cand[d][w] = cs[w] & ~used[w];
      }
      if (C.stats)
        atomicAdd(&C.stats[0], (unsigned long long)(bud0 - (bud < 0 ? 0 : bud)));
      if (overflow) {
        const int lo = C.tn_lo[sub], hi = C.tn_hi[sub];
        for (int q = lo; q < hi; ++q)
          atomicOr(&s_over[q >> 5], 1u << (q & 31));
      }
    }
    __syncthreads();
    for (int pos = threadIdx.x; pos < C.n_sup; pos += blockDim.x) {
      const int p = C.tn_order[pos];
      const bool h = (s_hit[pos >> 5] >> (pos & 31)) & 1u;
      if (h && !s_envover)
        atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
      else if (s_envover || ((s_over[pos >> 5] >> (pos & 31)) & 1u)) {
        const int k = atomicAdd(esc_n, 1);
        if (k < esc_cap)
          esc[k] = make_int2(mol, p);
      }
    }
  }
}

void launch_trie_kernels(LaunchParams& p) {
  return with_word_width(p.W, [&](auto wtag) {
    constexpr int W = decltype(wtag)::value;
    const std::size_t base = SharedMemLayout::base_bytes(W);
    const std::size_t pbs = SharedMemLayout::pred_matrix_bytes(W, p.catalog.nbw);
    const std::size_t pbs2 = SharedMemLayout::pred_matrix_t_bytes(W, p.catalog.K, p.catalog.R);
    return with_warps(p.warps, [&](auto nwtag) {
      constexpr int NW = decltype(nwtag)::value;
      switch (p.mode) {
      case 4:
        return launch_blocks(p, match_kernel_d<W, NW, true>, base + pbs, NW);
      case 5:
        return launch_blocks(p, match_kernel_d<W, NW, false>, base + pbs, NW);
      case 6:
        return launch_blocks(p, match_kernel_d2<W, NW, true>, base + pbs2, NW);
      default: // 7
        return launch_blocks(p, match_kernel_d2<W, NW, false>, base + pbs2, NW);
      }
    });
  });
}

} // namespace cuda
} // namespace cuda_smarts
