// Launch interface of the kernel families. Every kernel is launched from the .cu file that defines it, through
// one plain function per family declared here; no kernel template pointer crosses a file boundary.
#pragma once

#include "cuda/internal/device_types.cuh"

#include <cuda_runtime.h>

#include <cstddef>
#include <cstdint>

namespace cuda_smarts {
namespace cuda {

/// Allocates device scratch of at least `bytes` (the buffer pool); returns nullptr on failure.
using ScratchAllocator = void* (*)(std::size_t bytes);

/// Everything one kernel launch needs. The launch functions may modify `catalog` (scratch pointer) and set
/// `scratch` / `scratch_bytes`; the caller returns that scratch to the pool after the call.
struct LaunchParams {
  DevCatalog catalog;
  int n_mols = 0;
  const int* atom_off = nullptr;
  const std::uint8_t* atoms = nullptr;
  const u64* adj = nullptr;
  std::uint32_t* hits = nullptr;
  int hwords = 0;
  long long budget = 0;
  int2* esc = nullptr;
  int* esc_n = nullptr;
  int esc_cap = 0;
  int variant = 0; ///< bit 0: T3 (dynamic pattern fetch), see kVariantT3
  int mode = 0;    ///< kernel mode, 0..kMaxMode (already validated)
  int warps = 0;   ///< warps per block (already validated for the mode)
  int W = 0;       ///< words per molecule bit set (already validated for the mode)
  int grid = 0;    ///< blocks of the shared-memory launches
  ScratchAllocator alloc_scratch = nullptr;
  void* scratch = nullptr;       ///< out: global scratch of the persistent kernels
  std::size_t scratch_bytes = 0; ///< out: its size
};

/// The launch functions throw Error (kStatusTooLarge when the dynamic shared memory does not fit the device).
/// Mode 1 (pair kernel). Defined in kernels/pair_kernel.cu.
void launch_pair_kernel(LaunchParams& p);
/// Modes 0 and 10 (warp kernels). Defined in kernels/warp_kernel.cu.
void launch_warp_kernels(LaunchParams& p);
/// Modes 2, 3, 8, 9, 11, 12, 13 (bit-matrix kernels). Defined in kernels/bitmatrix_kernel.cu.
void launch_bitmatrix_kernels(LaunchParams& p);
/// Modes 4, 5, 6, 7 (trie kernels). Defined in kernels/trie_kernel.cu.
void launch_trie_kernels(LaunchParams& p);
/// Hits to COO on the device. Defined in kernels/compact_kernel.cu.
void launch_compact_hits(const std::uint32_t* hits, int n, int hwords, int M,
                         std::uint32_t* coo_mol, std::uint16_t* coo_pat, int* cnt, int cap);

} // namespace cuda
} // namespace cuda_smarts
