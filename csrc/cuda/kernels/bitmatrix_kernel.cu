// Bit-matrix kernels (research arms b, c, b2, c2, b2g, b2-nodedup-sl, b2-big; modes 2, 3, 8, 9, 11, 12, 13): a predicate bit matrix and the recursive
// environments are computed once per molecule and shared by all patterns. FILT: with the count filter (arms c, c2).

#include "cuda/internal/device_ops.cuh"
#include "cuda/internal/kernel_launch.cuh"
#include "cuda/internal/launch_util.cuh"

#include <cuda_runtime.h>

#include <cstdint>
#include <string>

namespace cuda_smarts {
namespace cuda {

// ---- arm (b): a0 + shared predicate bitmatrix P (and shared recursive environments), computed once per molecule.
// Phase 1 (whole block): for each dependency level, threads take (entry, atom) items: predicate bytecode or env DFS anchored at the atom; P bits via smem atomicOr.
// Phase 2: warp per pattern, lanes split root atoms, predicate checks are P bit tests.
/**
 * @brief Bit-matrix kernel (arms b and c, modes 2 and 3): the predicate bit matrix and the recursive environments are computed once per molecule and shared by all patterns; FILT adds the count filter.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: Phase 1 (whole block): for each dependency level the threads take (entry, atom) items; predicate bytecode or an environment search anchored at the atom; P bits are set with shared-memory atomicOr. Phase 2: one warp per pattern, the lanes split the root atoms and test P bits.
 * Dynamic shared memory: SharedMemLayout::region_offset(W) + SharedMemLayout::pred_matrix_bytes(W, nbw) (tile + P as [atom][nbw] words).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. The catalog has K <= kMaxCountFilterBits predicate bits when FILT is set.
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool FILT>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_b(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                   const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                   int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64* s_P = (u64*)(smem + SharedMemLayout::region_offset(W));
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[kMaxCountFilterBits];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    for (int i = threadIdx.x; i < n * C.nbw; i += blockDim.x)
      s_P[i] = 0;
    if (threadIdx.x == 0) {
      s_over = 0;
      s_ringb = 0;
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
          if (res < 0)
            s_over = 1;
          else if (res) {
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
    }
    if (C.phase == 1 || (FILT && C.phase == 2 && false))
      continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p])
        continue;
      if (FILT) {
        // After an environment overflow the predicate counts are incomplete, so the filter must not reject the pattern:
        // it goes to the search below and, with s_over set, is escaped (the same decision for all 32 lanes).
        bool ok = true;
        if (!s_over) {
          ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
          for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32)
            ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        }
        if (C.stats && lane == 0) {
          atomicAdd(&C.stats[3], 1ull);
        }
        if (!__all_sync(0xffffffffu, ok)) {
          if (C.stats && lane == 0)
            atomicAdd(&C.stats[2], 1ull);
          continue;
        }
      } else if (C.stats && lane == 0)
        atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2)
        continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over;
      long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud;
          const int res =
              dfs_unit<W, true>(C, C.steps + s0, C.back, ns, m, t, nullptr, nullptr, 0, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0)
            over = 1;
          else if (res)
            hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over)
          atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) {
          const int k = atomicAdd(esc_n, 1);
          if (k < esc_cap)
            esc[k] = make_int2(mol, p);
        }
      }
      __syncwarp();
    }
  }
}

/**
 * @brief Bit-matrix kernel with the transposed predicate matrix (arms b2 and c2, modes 8, 9 and, with GP, 11): P is [bit][W] atom bit sets, so a candidate set is intersected with a row instead of testing atoms one by one.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: Phase 1 builds P with the whole block (levels in dependency order); phase 2 gives one warp per pattern, lanes splitting the root atoms. With GP the matrix lives in per-block global scratch (`C.gP`) and the grid is persistent (one block per resident slot).
 * Dynamic shared memory: SharedMemLayout::region_offset(W) + SharedMemLayout::pred_matrix_t_bytes(W, K, R); with GP only SharedMemLayout::base_bytes(W).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. FILT adds the count filter (K <= kMaxCountFilterBits).
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool FILT, bool GP = false>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_b2(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                    const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                    int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64* s_P =
      GP ? (C.gP + (size_t)blockIdx.x * C.gPw) : (u64*)(smem + SharedMemLayout::region_offset(W));
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[kMaxCountFilterBits];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    for (int i = threadIdx.x; i < (C.K + C.R) * W; i += blockDim.x)
      s_P[i] = 0;
    if (threadIdx.x == 0) {
      s_over = 0;
      s_ringb = 0;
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
          if (res < 0)
            s_over = 1;
          else if (res) {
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
    }
    if (C.phase == 1 || (FILT && C.phase == 2 && false))
      continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p])
        continue;
      if (FILT) {
        // After an environment overflow the predicate counts are incomplete, so the filter must not reject the pattern:
        // it goes to the search below and, with s_over set, is escaped (the same decision for all 32 lanes).
        bool ok = true;
        if (!s_over) {
          ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
          for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32)
            ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        }
        if (C.stats && lane == 0) {
          atomicAdd(&C.stats[3], 1ull);
        }
        if (!__all_sync(0xffffffffu, ok)) {
          if (C.stats && lane == 0)
            atomicAdd(&C.stats[2], 1ull);
          continue;
        }
      } else if (C.stats && lane == 0)
        atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2)
        continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over;
      long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud;
          const int res = dfs_unit2<W>(C, C.steps + s0, C.back, ns, m, t, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0)
            over = 1;
          else if (res)
            hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over)
          atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) {
          const int k = atomicAdd(esc_n, 1);
          if (k < esc_cap)
            esc[k] = make_int2(mol, p);
        }
      }
      __syncwarp();
    }
  }
}

// ---- b2-big (mode 13): b2 with the molecule tile and the predicate matrix in global memory, any word width W in {1,2,4,8,16} (molecules above 256 atoms);
// no count filter, no trie.
/**
 * @brief Bit-matrix kernel for large molecules (arm b2-big, mode 13): b2 with the molecule tile and the predicate matrix in global memory, any W in {1,2,4,8,16}; no count filter, no trie.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: Persistent grid (one block per resident slot, see launch); atoms and adjacency are read from global memory (L2) and P lives in per-block global scratch `C.gP` with `C.gPw` words per block.
 * Dynamic shared memory: none (no dynamic shared memory); static shared memory only.
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. Used for molecules of 257-1024 atoms.
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_b2big(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                       const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                       int* esc_n, int esc_cap) {
  // exp-007 C1: molecules of up to 64*W atoms (W = 8, 16 for 257-1024 atoms) do not fit the shared-memory tile: atoms/adjacency are read from global memory (L2), P lives in the per-block global scratch
  u64* s_P = C.gP + (size_t)blockIdx.x * C.gPw;
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[kMaxCountFilterBits];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    const uint8_t* s_atoms = atoms + (size_t)a_lo * kAtomBytes;
    const u64* s_adj = adj + (size_t)a_lo * kAdjRows * W;
    for (int i = threadIdx.x; i < (C.K + C.R) * W; i += blockDim.x)
      s_P[i] = 0;
    if (threadIdx.x == 0) {
      s_over = 0;
      s_ringb = 0;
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
          const int res =
              dfs_unit2<W, false, uint16_t>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0)
            s_over = 1;
          else if (res) {
            const int bit = C.K + r;
            atomicOr(&s_P[(size_t)bit * W + (t >> 6)], 1ull << (t & 63));
          }
        }
      }
      __syncthreads();
    }
    if (false) {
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
    }
    if (C.phase == 1 || false)
      continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p])
        continue;
      if (false) {
        bool ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
        for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32)
          ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        if (C.stats && lane == 0) {
          atomicAdd(&C.stats[3], 1ull);
        }
        if (!__all_sync(0xffffffffu, ok)) {
          if (C.stats && lane == 0)
            atomicAdd(&C.stats[2], 1ull);
          continue;
        }
      } else if (C.stats && lane == 0)
        atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2)
        continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over;
      long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud;
          const int res =
              dfs_unit2<W, false, uint16_t>(C, C.steps + s0, C.back, ns, m, t, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0)
            over = 1;
          else if (res)
            hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over)
          atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) {
          const int k = atomicAdd(esc_n, 1);
          if (k < esc_cap)
            esc[k] = make_int2(mol, p);
        }
      }
      __syncwarp();
    }
  }
}

// ---- b2 with shared leaf bitsets (mode 12, b2-nodedup-sl): per-occurrence predicates and environments of a no-dedup catalog read shared leaf bitsets;
// global-memory predicate matrix as in b2-global.
/**
 * @brief Bit-matrix kernel with shared leaf bitsets (arm b2-nodedup-sl, mode 12): per-occurrence predicates and environments of a no-dedup catalog read shared leaf bitsets.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: As match_kernel_b2 with GP: persistent grid, P in per-block global scratch holding K + R + n_leaf bit sets of W words.
 * Dynamic shared memory: SharedMemLayout::base_bytes(W) (tile only; P is in global memory).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. The catalog is the no-dedup catalog (experiments/exp-005).
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool FILT, bool GP = true>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_b2sl(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                      const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                      int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64* s_P =
      GP ? (C.gP + (size_t)blockIdx.x * C.gPw) : (u64*)(smem + SharedMemLayout::region_offset(W));
  __shared__ int s_over, s_ringb;
  __shared__ uint16_t s_cnt[kMaxCountFilterBits];
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    for (int i = threadIdx.x; i < (C.K + C.R + C.n_leaf) * W; i += blockDim.x)
      s_P[i] = 0;
    if (threadIdx.x == 0) {
      s_over = 0;
      s_ringb = 0;
    }
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    for (int idx = threadIdx.x; idx < C.n_leaf * n;
         idx +=
         blockDim.x) { // shared leaf scans: one evaluation per unique (field, lo, hi) per atom
      const int l = idx / n, t = idx % n;
      const int v = prim_val(m.atoms + kAtomBytes * t, C.leaf_prim[l]);
      if (v >= C.leaf_lo[l] && v <= C.leaf_hi[l])
        atomicOr(&s_P[(size_t)(C.K + C.R + l) * W + (t >> 6)], 1ull << (t & 63));
    }
    __syncthreads();
    for (int L = 0; L < C.n_lvl; ++L) {
      const int e0 = C.lvl_off[L], ne = C.lvl_off[L + 1] - e0;
      for (int idx = threadIdx.x; idx < ne * n; idx += blockDim.x) {
        const int e = C.lvl_entry[e0 + idx / n], t = idx % n;
        if (e < 0x8000) {
          if (eval_pred<W, true, true>(C, e, m.atoms + kAtomBytes * t, t, nullptr, nullptr, 0, s_P))
            atomicOr(&s_P[(size_t)e * W + (t >> 6)], 1ull << (t & 63));
        } else {
          const int r = e & 0x7fff, s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
          long long bud = budget;
          const int res = dfs_unit2<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[1], (unsigned long long)(budget - bud));
          if (res < 0)
            s_over = 1;
          else if (res) {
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
    }
    if (C.phase == 1 || (FILT && C.phase == 2 && false))
      continue;
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p])
        continue;
      if (FILT) {
        // After an environment overflow the predicate counts are incomplete, so the filter must not reject the pattern:
        // it goes to the search below and, with s_over set, is escaped (the same decision for all 32 lanes).
        bool ok = true;
        if (!s_over) {
          ok = (n >= C.pat_natoms[p]) && (s_ringb / 2 >= C.pat_nring[p]);
          for (int j = C.cf_off[p] + lane; ok && j < C.cf_off[p + 1]; j += 32)
            ok = s_cnt[C.cf_pred[j]] >= C.cf_cnt[j];
        }
        if (C.stats && lane == 0) {
          atomicAdd(&C.stats[3], 1ull);
        }
        if (!__all_sync(0xffffffffu, ok)) {
          if (C.stats && lane == 0)
            atomicAdd(&C.stats[2], 1ull);
          continue;
        }
      } else if (C.stats && lane == 0)
        atomicAdd(&C.stats[3], 1ull);
      if (C.phase == 2)
        continue;
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0, over = s_over;
      long long bud = budget;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud;
          const int res = dfs_unit2<W>(C, C.steps + s0, C.back, ns, m, t, bud, s_P);
          if (C.stats)
            atomicAdd(&C.stats[0], (unsigned long long)(b0 - bud));
          if (res < 0)
            over = 1;
          else if (res)
            hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit), any_over = __any_sync(0xffffffffu, over);
      if (lane == 0) {
        if (any_hit && !s_over)
          atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
        else if (any_over) {
          const int k = atomicAdd(esc_n, 1);
          if (k < esc_cap)
            esc[k] = make_int2(mol, p);
        }
      }
      __syncwarp();
    }
  }
}

namespace {

// Mode 13: molecule tile and predicate matrix in global memory, any W in {1, 2, 4, 8, 16}.
template <int W> void launch_big(LaunchParams& p) {
  return with_warps(p.warps, [&](auto nwtag) {
    constexpr int NW = decltype(nwtag)::value;
    const std::size_t pw = (std::size_t)(p.catalog.K + p.catalog.R) * W;
    return launch_persistent(p, match_kernel_b2big<W, NW>, NW, 0, false, pw);
  });
}

// Modes 2, 3, 8, 9, 11, 12 (W in {1, 2, 4}).
template <int W> void launch_shared_tile(LaunchParams& p) {
  const std::size_t base = SharedMemLayout::base_bytes(W);
  const std::size_t pbs = SharedMemLayout::pred_matrix_bytes(W, p.catalog.nbw);
  const std::size_t pbs2 = SharedMemLayout::pred_matrix_t_bytes(W, p.catalog.K, p.catalog.R);
  return with_warps(p.warps, [&](auto nwtag) {
    constexpr int NW = decltype(nwtag)::value;
    switch (p.mode) {
    case 11: // b2-global: persistent blocks, predicate matrix in per-block global scratch
      return launch_persistent(p, match_kernel_b2<W, NW, false, true>, NW, base, true,
                               (std::size_t)(p.catalog.K + p.catalog.R) * W);
    case 12: // b2-nodedup-sl: per-occurrence predicates read shared leaf bitsets
      return launch_persistent(p, match_kernel_b2sl<W, NW, false, true>, NW, base, true,
                               (std::size_t)(p.catalog.K + p.catalog.R + p.catalog.n_leaf) * W);
    case 2:
      return launch_blocks(p, match_kernel_b<W, NW, false>, base + pbs, NW);
    case 3:
      return launch_blocks(p, match_kernel_b<W, NW, true>, base + pbs, NW);
    case 8:
      return launch_blocks(p, match_kernel_b2<W, NW, false>, base + pbs2, NW);
    default: // 9
      return launch_blocks(p, match_kernel_b2<W, NW, true>, base + pbs2, NW);
    }
  });
}

} // namespace

void launch_bitmatrix_kernels(LaunchParams& p) {
  if (p.mode == 13) {
    switch (p.W) {
    case 1:
      return launch_big<1>(p);
    case 2:
      return launch_big<2>(p);
    case 4:
      return launch_big<4>(p);
    case 8:
      return launch_big<8>(p);
    case 16:
      return launch_big<16>(p);
    default:
      throw Error(kStatusError, "cuda_smarts: mode b2-big supports W in {1,2,4,8,16}, got " +
                                    std::to_string(p.W));
    }
  }
  return with_word_width(p.W,
                         [&](auto wtag) { return launch_shared_tile<decltype(wtag)::value>(p); });
}

} // namespace cuda
} // namespace cuda_smarts
