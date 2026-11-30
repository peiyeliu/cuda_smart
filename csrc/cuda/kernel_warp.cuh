// Warp kernels (research arms a0, a0p; modes 0 and 10): one warp per (molecule, pattern) pair.
#pragma once
#include "kernel_common.cuh"

// arm (a0): one WARP per (molecule, pattern) pair; lanes split the root atoms (environment evaluation and pattern step 0).
// Block = NW warps per molecule, warps take patterns round-robin (in scheduling order). rb lives in per-warp shared memory.
template <int W, int NW>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_a0(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj, uint32_t* hits, int hwords,
                    long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64(*s_rb)[kMaxRec][W] = (u64(*)[kMaxRec][W])(s_atoms + (size_t)kMaxAtoms * 16);
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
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
          const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, (const u64(*)[W])s_rb[warp], rl, k, bud);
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
          const int res = dfs_unit<W>(C, C.steps + s0, C.back, ns, m, t, (const u64(*)[W])s_rb[warp], rl, nr, bud);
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
      const bool any_envo = __any_sync(0xffffffffu, env_over); // incomplete environment results make hits untrustworthy (NOT $())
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

template <int W, int NW>
__global__ void __launch_bounds__(NW * 32)
    match_kernel_a0p(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj, uint32_t* hits, int hwords,
                     long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
  u64(*s_rb)[kMaxRec][W] = (u64(*)[kMaxRec][W])(s_atoms + (size_t)kMaxAtoms * 16);
  u64(*s_pm)[kMaxSteps][W] = (u64(*)[kMaxSteps][W])(
      (uint8_t*)s_rb + (size_t)NW * kMaxRec * W * 8); // per-warp, per-pair predicate bitsets by step (no sharing across pairs)
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * 16 / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * 16))[i];
    for (int i = threadIdx.x; i < n * 6 * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * 6 * W + i];
    __syncthreads();
    Mol<W> m{s_atoms, s_adj, n};
    const int warp = threadIdx.x >> 5, lane = threadIdx.x & 31;
    for (int pos = warp; pos < C.M; pos += NW) {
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
          const int res = dfs_unit<W>(C, C.rec_steps + s0, C.rec_back, ns, m, t, (const u64(*)[W])s_rb[warp], rl, k, bud);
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
          for (int base = 0; base < 64 * W; base += 32) {
            const int t = base + lane;
            const bool bit = t < n && eval_pred<W>(C, st[j].pred, m.atoms + 16 * t, t, (const u64(*)[W])s_rb[warp], rl, nr);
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
      const bool any_envo = __any_sync(0xffffffffu, env_over); // incomplete environment results make hits untrustworthy (NOT $())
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
