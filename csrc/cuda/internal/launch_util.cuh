// Launch helpers shared by the kernel families. Included only from kernels/*.cu; the kernel pointers they take
// never leave the translation unit that defines the kernel.
#pragma once

#include "common/status.hpp"
#include "cuda/internal/kernel_launch.cuh"

#include <cuda_runtime.h>

#include <algorithm>
#include <cstdio>
#include <string>
#include <type_traits>

namespace cuda_smarts {
namespace cuda {

/// Calls `f(std::integral_constant<int, NW>)` for the warps-per-block value of `nw`: 4, 16 or (else) 8.
template <typename F> void with_warps(int nw, F&& f) {
  if (nw == 4)
    f(std::integral_constant<int, 4>());
  else if (nw == 16)
    f(std::integral_constant<int, 16>());
  else
    f(std::integral_constant<int, 8>());
}

/// Launches `kern` on p.grid blocks with `smem` bytes of dynamic shared memory, after checking the request
/// against the device's per-block opt-in limit (Error with kStatusTooLarge when it does not fit).
template <typename Kernel>
void launch_blocks(const LaunchParams& p, Kernel kern, std::size_t smem, int warps) {
  int dev = 0, optin = 0;
  cudaGetDevice(&dev);
  cudaDeviceGetAttribute(&optin, cudaDevAttrMaxSharedMemoryPerBlockOptin, dev);
  if ((long long)smem > (long long)optin) {
    char msg[512];
    std::snprintf(
        msg, sizeof msg,
        "cuda_smarts: launch needs %zu B dynamic shared memory but device %d allows %d B per block (opt-in); "
        "use fewer warps, a smaller word width W, a deduplicated catalog, or the global-memory predicate matrix (mode b2-global)",
        smem, dev, optin);
    throw Error(kStatusTooLarge, msg);
  }
  cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem);
  kern<<<p.grid, warps * 32, smem>>>(p.catalog, p.n_mols, p.atom_off, p.atoms, p.adj, p.hits,
                                     p.hwords, p.budget, p.esc, p.esc_n, p.esc_cap);
}

/// Launches a persistent kernel (one block per resident slot of device 0) whose predicate matrix lives in
/// global scratch of `words_per_block` 64-bit words per block. `set_attr` raises the dynamic shared-memory
/// limit of the kernel to `smem` first.
template <typename Kernel>
void launch_persistent(LaunchParams& p, Kernel kern, int warps, std::size_t smem, bool set_attr,
                       std::size_t words_per_block) {
  if (set_attr)
    cudaFuncSetAttribute((const void*)kern, cudaFuncAttributeMaxDynamicSharedMemorySize, (int)smem);
  int occ = 0, nsm = 0;
  cudaOccupancyMaxActiveBlocksPerMultiprocessor(&occ, kern, warps * 32, smem);
  cudaDeviceGetAttribute(&nsm, cudaDevAttrMultiProcessorCount, 0);
  const int blocks = std::min(p.n_mols, nsm * (occ > 0 ? occ : 1));
  p.scratch_bytes = (std::size_t)blocks * words_per_block * 8;
  p.scratch = p.alloc_scratch(p.scratch_bytes);
  if (!p.scratch)
    throw Error(kStatusError, "cuda_smarts: cannot allocate " + std::to_string(p.scratch_bytes) +
                                  " B of global scratch for the predicate matrix");
  p.catalog.gP = (u64*)p.scratch;
  p.catalog.gPw = words_per_block;
  kern<<<blocks, warps * 32, smem>>>(p.catalog, p.n_mols, p.atom_off, p.atoms, p.adj, p.hits,
                                     p.hwords, p.budget, p.esc, p.esc_n, p.esc_cap);
}

/// Calls `f(std::integral_constant<int, W>)` for W in {1, 2, 4} (the shared-memory kernels).
template <typename F> void with_word_width(int W, F&& f) {
  if (W == 1)
    f(std::integral_constant<int, 1>());
  else if (W == 2)
    f(std::integral_constant<int, 2>());
  else if (W == 4)
    f(std::integral_constant<int, 4>());
  else
    throw Error(kStatusError,
                "cuda_smarts: unsupported word width W=" + std::to_string(W) + " for this kernel");
}

} // namespace cuda
} // namespace cuda_smarts
