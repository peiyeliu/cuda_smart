// Pair kernel (research arm a1, mode 1): one thread per (molecule, pattern) pair, no sharing across patterns.
// Block = NW warps per molecule: the molecule is staged once in shared memory; warp w takes patterns 32*(w + NW k) .. +31 (one pattern per lane),
// lanes ballot their has-match bits into one 32-bit hit word. Recursive environments are evaluated per pair, only those the pattern references.

#include "cuda/internal/device_ops.cuh"
#include "cuda/internal/kernel_launch.cuh"
#include "cuda/internal/launch_util.cuh"

#include <cuda_runtime.h>

#include <cstdint>

namespace cuda_smarts {
namespace cuda {

/**
 * @brief Pair kernel (arm a1, mode 1): one thread per (molecule, pattern) pair, no sharing across patterns.
 *
 * @tparam W   words of the per-molecule bit sets (molecules of up to 64 * W atoms)
 * @tparam NW  warps per block (block size NW * 32)
 *
 * Thread mapping: One block handles one molecule at a time (grid-stride loop over molecules); the NW warps stage the molecule in shared memory, then warp w takes patterns 32 * (w + NW * k) .. +31, one pattern per lane; the lanes ballot their results into one 32-bit hit word.
 * Dynamic shared memory: SharedMemLayout::base_bytes(W) (adjacency tile + atom records).
 * Preconditions: n_atoms <= SharedMemLayout::max_atoms(W) per molecule (larger molecules use mode 13 or the CPU); the grid is at most kMaxGridBlocks. Recursive environments are evaluated per pair, only those the pattern references.
 * Launch bounds: __launch_bounds__(NW * 32) fixes the block at NW * 32 threads, so the compiler may use up to 65536 / (NW * 32) registers per thread and the launch needs no register guess.
 * Outputs: bit p of `hits[mol * hwords ..]` for each matching pair; a pair whose step budget runs out is appended to `esc` (at most `esc_cap`, count in `esc_n`).
 */
template <int W, int NW>
__global__ void __launch_bounds__(NW * 32)
    match_kernel(DevCatalog C, int n_mols, const int* atom_off, const uint8_t* atoms,
                 const u64* adj, uint32_t* hits, int hwords, long long budget, int2* esc,
                 int* esc_n, int esc_cap) {
  constexpr int kMaxAtoms = SharedMemLayout::max_atoms(W);
  extern __shared__ __align__(16) uint8_t smem[];
  u64* s_adj = (u64*)smem;
  uint8_t* s_atoms = smem + SharedMemLayout::atoms_offset(W);
  for (int mol = blockIdx.x; mol < n_mols; mol += gridDim.x) {
    const int a_lo = atom_off[mol], n = atom_off[mol + 1] - a_lo;
    __syncthreads();
    for (int i = threadIdx.x; i < n * kAtomBytes / 4; i += blockDim.x)
      ((uint32_t*)s_atoms)[i] = ((const uint32_t*)(atoms + (size_t)a_lo * kAtomBytes))[i];
    for (int i = threadIdx.x; i < n * kAdjRows * W; i += blockDim.x)
      s_adj[i] = adj[(size_t)a_lo * kAdjRows * W + i];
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

void launch_pair_kernel(LaunchParams& p) {
  const std::size_t smem = SharedMemLayout::base_bytes(p.W);
  return with_word_width(p.W, [&](auto wtag) {
    constexpr int W = decltype(wtag)::value;
    if (p.warps == 1)
      return launch_blocks(p, match_kernel<W, 1>, smem, 1);
    if (p.warps == 2)
      return launch_blocks(p, match_kernel<W, 2>, smem, 2);
    if (p.warps == 8)
      return launch_blocks(p, match_kernel<W, 8>, smem, 8);
    return launch_blocks(p, match_kernel<W, 4>, smem, 4);
  });
}

} // namespace cuda
} // namespace cuda_smarts
