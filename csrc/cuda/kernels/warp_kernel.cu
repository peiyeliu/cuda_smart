// Warp kernels (research arms a0, a0p; modes 0 and 10): one warp per (molecule, pattern) pair.

#include "cuda/internal/device_ops.cuh"
#include "cuda/internal/kernel_launch.cuh"
#include "cuda/internal/launch_util.cuh"

#include <cuda_runtime.h>

#include <cstdint>

namespace cuda_smarts {
namespace cuda {

// arm (a0): one WARP per (molecule, pattern) pair; lanes split the root atoms (environment evaluation and pattern step 0).
// Block = NW warps per molecule, warps take patterns round-robin (in scheduling order). rb lives in per-warp shared memory.
/**
 * @brief Warp kernel (arm a0, mode 0): one warp per (molecule, pattern) pair, no sharing across patterns.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: One block per molecule at a time (grid-stride loop); NW warps take patterns round-robin in scheduling order (`perm`); the lanes of a warp split the root atoms and the environment evaluation.
 * Dynamic shared memory: SharedMemLayout::region_offset(W) + NW * SharedMemLayout::env_bytes(W) (tile + one environment set per warp).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. Each warp keeps its recursive environments (`rb`) in its own shared-memory slice.
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool T3 = false>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_a0(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                    const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                    int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64(*s_rb)[kMaxRec][W] = (u64(*)[kMaxRec][W])(smem + SharedMemLayout::region_offset(W));
  __shared__ int s_next; // T3: next pattern position to fetch
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    if (T3 && threadIdx.x == 0)
      s_next = NW;
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos = T3 ? next_pos(&s_next, lane) : pos + NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p])
        continue;
      const int* rl = C.pat_rec + C.pat_rec_off[p];
      const int nr = C.pat_rec_off[p + 1] - C.pat_rec_off[p];
      long long bud = budget;
      bool over = false, env_over = false;
      for (int k = 0; k < nr; ++k) {
        const int r = rl[k], s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
        if (lane == 0) {
#pragma unroll
          for (int w = 0; w < W; ++w)
            s_rb[warp][k][w] = 0;
        }
        __syncwarp();
        for (int t = lane; t < n; t += 32) {
          const long long b0 = bud;
          const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t,
                                      (const u64(*)[W])s_rb[warp], rl, k, bud);
          if (C.stats)
            atomicAdd(&C.stats[1], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
          if (res < 0)
            env_over = true;
          else if (res)
            atomicOr(&s_rb[warp][k][t >> 6], 1ull << (t & 63));
        }
        __syncwarp();
      }
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0;
      if (ns > 0 && ns <= n) {
        for (int t = lane; t < n && !hit; t += 32) {
          const long long b0 = bud;
          const int res = dfs_unit<W>(C, C.steps + s0, C.back, ns, m, t,
                                      (const u64(*)[W])s_rb[warp], rl, nr, bud);
          if (C.stats)
            atomicAdd(&C.stats[0], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
          if (res < 0)
            over = true;
          else if (res)
            hit = 1;
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit);
      const bool any_over = __any_sync(0xffffffffu, over | env_over);
      const bool any_envo =
          __any_sync(0xffffffffu,
                     env_over); // incomplete environment results make hits untrustworthy (NOT $())
      if (lane == 0) {
        if (any_hit && !any_envo)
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
 * @brief Warp kernel with per-pair predicate bit sets (arm a0p, mode 10): a0 plus one predicate bit set per step, not shared across pairs.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: As match_kernel_a0: block per molecule, warps take patterns round-robin, lanes split the root atoms.
 * Dynamic shared memory: SharedMemLayout::step_sets_offset(W, NW) + SharedMemLayout::step_sets_bytes(W, NW) (a0 plus kMaxSteps bit sets of W words per warp).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. Used as the unshared reference for the predicate bit sets.
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW, bool T3 = false>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_a0p(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                     const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                     int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  u64(*s_rb)[kMaxRec][W] = (u64(*)[kMaxRec][W])(smem + SharedMemLayout::region_offset(W));
  u64(*s_pm)[kMaxSteps][W] = (u64(*)[kMaxSteps][W])(
      smem + SharedMemLayout::step_sets_offset(
                 W, NW)); // per-warp, per-pair predicate bitsets by step (no sharing across pairs)
  __shared__ int s_next;  // T3: next pattern position to fetch
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
    if (T3 && threadIdx.x == 0)
      s_next = NW;
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos = T3 ? next_pos(&s_next, lane) : pos + NW) {
      const int p = C.perm[pos];
      if (!C.pat_ok[p])
        continue;
      const int* rl = C.pat_rec + C.pat_rec_off[p];
      const int nr = C.pat_rec_off[p + 1] - C.pat_rec_off[p];
      long long bud = budget;
      bool over = false, env_over = false;
      for (int k = 0; k < nr; ++k) {
        const int r = rl[k], s0 = C.rec_step_off[r], ns = C.rec_step_off[r + 1] - s0;
        if (lane == 0) {
#pragma unroll
          for (int w = 0; w < W; ++w)
            s_rb[warp][k][w] = 0;
        }
        __syncwarp();
        for (int t = lane; t < n; t += 32) {
          const long long b0 = bud;
          const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t,
                                      (const u64(*)[W])s_rb[warp], rl, k, bud);
          if (C.stats)
            atomicAdd(&C.stats[1], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
          if (res < 0)
            env_over = true;
          else if (res)
            atomicOr(&s_rb[warp][k][t >> 6], 1ull << (t & 63));
        }
        __syncwarp();
      }
      const int s0 = C.pat_step_off[p], ns = C.pat_step_off[p + 1] - s0;
      int hit = 0;
      if (ns > 0 && ns <= n) {
        const Step* st = C.steps + s0;
        bool alive = true;
        for (int j = 0; j < ns && alive; ++j) {
          for (int base = 0; base < kAtomsPerWord * W; base += 32) {
            const int t = base + lane;
            const bool bit = t < n && eval_pred<W>(C, st[j].pred, m.atoms + kAtomBytes * t, t,
                                                   (const u64(*)[W])s_rb[warp], rl, nr);
            const uint32_t wd = __ballot_sync(0xffffffffu, bit);
            if (lane == 0)
              ((uint32_t*)s_pm[warp][j])[base >> 5] = wd;
          }
          __syncwarp();
          if (j == 0) {
            uint32_t any = 0;
            for (int w = 0; w < 2 * W; ++w)
              any |= ((const uint32_t*)s_pm[warp][0])[w];
            alive = any != 0;
          }
        }
        if (alive) {
          for (int t = lane; t < n && !hit; t += 32) {
            if (!((s_pm[warp][0][t >> 6] >> (t & 63)) & 1ull))
              continue;
            const long long b0 = bud;
            const int res = dfs_unit2<W, true>(C, st, C.back, ns, m, t, bud, &s_pm[warp][0][0]);
            if (C.stats)
              atomicAdd(&C.stats[0], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
            if (res < 0)
              over = true;
            else if (res)
              hit = 1;
          }
        }
      }
      const bool any_hit = __any_sync(0xffffffffu, hit);
      const bool any_over = __any_sync(0xffffffffu, over | env_over);
      const bool any_envo =
          __any_sync(0xffffffffu,
                     env_over); // incomplete environment results make hits untrustworthy (NOT $())
      if (lane == 0) {
        if (any_hit && !any_envo)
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

void launch_warp_kernels(LaunchParams& p) {
  return with_word_width(p.W, [&](auto wtag) {
    constexpr int W = decltype(wtag)::value;
    return with_warps(p.warps, [&](auto nwtag) {
      constexpr int NW = decltype(nwtag)::value;
      const std::size_t envs =
          SharedMemLayout::region_offset(W) + NW * SharedMemLayout::env_bytes(W);
      if (p.mode == 10)
        return launch_blocks(p,
                             (p.variant & kVariantT3) ? match_kernel_a0p<W, NW, true>
                                                      : match_kernel_a0p<W, NW, false>,
                             envs + SharedMemLayout::step_sets_bytes(W, NW), NW);
      return launch_blocks(p,
                           (p.variant & kVariantT3) ? match_kernel_a0<W, NW, true>
                                                    : match_kernel_a0<W, NW, false>,
                           envs, NW);
    });
  });
}

} // namespace cuda
} // namespace cuda_smarts
