// Hit compaction (H0 path): hits bit matrix -> COO list of (molecule, pattern) on the device.
#include "cuda/internal/kernel_launch.cuh"

#include <cuda_runtime.h>

#include <cstdint>

namespace cuda_smarts {
namespace cuda {

/**
 * @brief Compacts the hit bit matrix to COO: atomic append of (molecule, pattern) per set bit.
 *
 * Thread mapping: one thread per (molecule, 32-bit word), grid-stride loop; launched as 512 blocks of 256 threads.
 * Dynamic shared memory: none.
 * Preconditions: `cnt` points to one device int (zeroed); `coo_mol` / `coo_pat` hold `cap` entries; pairs beyond `cap` are counted but not stored.
 * Launch bounds: none (memory-bound, no register pressure).
 */
__global__ void compact_hits(const uint32_t* hits, int n, int hw, int M, uint32_t* coo_mol,
                             uint16_t* coo_pat, int* cnt, int cap) {
  for (size_t i = blockIdx.x * (size_t)blockDim.x + threadIdx.x; i < (size_t)n * hw;
       i += (size_t)gridDim.x * blockDim.x) {
    uint32_t w = hits[i];
    const int base = (int)(i % hw) * 32, mol = (int)(i / hw);
    while (w) {
      const int b = __ffs(w) - 1;
      w &= w - 1;
      const int p = base + b;
      if (p < M) {
        const int k = atomicAdd(cnt, 1);
        if (k < cap) {
          coo_mol[k] = mol;
          coo_pat[k] = (uint16_t)p;
        }
      }
    }
  }
}

void launch_compact_hits(const std::uint32_t* hits, int n, int hwords, int M,
                         std::uint32_t* coo_mol, std::uint16_t* coo_pat, int* cnt, int cap) {
  compact_hits<<<512, 256>>>(hits, n, hwords, M, coo_mol, coo_pat, cnt, cap);
}

} // namespace cuda
} // namespace cuda_smarts
