// Pair kernel (research arm a1, mode 1): one thread per (molecule, pattern) pair, no sharing across patterns.
// Block = NW warps per molecule: the molecule is staged once in shared memory; warp w takes patterns 32*(w + NW k) .. +31 (one pattern per lane),
// lanes ballot their has-match bits into one 32-bit hit word. Recursive environments are evaluated per pair, only those the pattern references.
#pragma once
#include "kernel_common.cuh"

template <int W, int NW>
__global__ void __launch_bounds__(NW * 32) match_kernel(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms, const u64* adj,
                                                        uint32_t* hits, int hwords, long long budget, int2* esc, int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = 64 * W;
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + (size_t)kMaxAtoms * 6 * W * 8;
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
    for (int pb = warp * 32; pb < C.M; pb += NW * 32) {
      const int pos = pb + lane;
      const int p = pos < C.M ? C.perm[pos] : 0;
      int res = 0;
      if (pos < C.M && C.pat_ok[p]) {
        long long bud = C.f1 ? budget * (long long)n : budget;
        const long long b0 = bud;
        res = match_pattern<W>(C, p, m, bud);
        if (C.stats)
          atomicAdd(&C.stats[0], (unsigned long long)(b0 - (bud < 0 ? 0 : bud)));
        if (res < 0) {
          const int k = atomicAdd(esc_n, 1);
          if (k < esc_cap)
            esc[k] = make_int2(mol, p);
          res = 0;
        }
      }
      if (res == 1)
        atomicOr(&hits[(size_t)mol * hwords + (p >> 5)], 1u << (p & 31));
    }
  }
}
