// Device-side state behind the opaque handles of host_api.hpp. Included by the host .cu files only.
#pragma once

#include "cuda/internal/device_buffer.cuh"
#include "cuda/internal/device_types.cuh"

#include <cstdint>
#include <vector>

namespace cuda_smarts {
namespace cuda {

/// A compiled catalog: the DevCatalog view plus the owning device arrays it points into.
class CatalogStore {
public:
  DevCatalog d{};
  /// Copies `count` elements of T to a new owning device array that lives as long as the catalog. The array has
  /// room for `alloc_count` elements (at least `count`); the elements after the copy are zeroed.
  template <typename T>
  const T* keep(const T* host, std::size_t count, std::size_t alloc_count = 0) {
    if (alloc_count < count)
      alloc_count = count;
    auto buf = DeviceBuffer<std::uint8_t>::owned(alloc_count * sizeof(T));
    if (alloc_count > count)
      CUDA_CHECK(cudaMemset(buf.get(), 0, buf.bytes()));
    if (host && count)
      CUDA_CHECK(cudaMemcpy(buf.get(), host, count * sizeof(T), cudaMemcpyHostToDevice));
    return static_cast<const T*>(adopt(std::move(buf)));
  }
  /// Adds an owning array and returns its device pointer.
  void* adopt(DeviceBuffer<std::uint8_t>&& buf) {
    bufs_.push_back(std::move(buf));
    return bufs_.back().get();
  }
  DeviceBuffer<std::uint8_t> stats; ///< 32 bytes, present while statistics are on

  // What has been uploaded, so that a launch can refuse a mode whose tables are missing (they would be read as
  // null pointers on the device).
  int variant = 0;         ///< kernel variant bits (kVariantT3), set with cs_set_variant
  bool has_sched = false;  ///< cs_set_sched: level schedule, K, R (modes 2-9, 11-13)
  bool has_filter = false; ///< cs_set_filter: count-filter tables (modes 3, 4, 6, 9)
  bool has_trie = false;   ///< cs_set_trie: trie tables (modes 4-7)
  bool has_leaves = false; ///< cs_set_leaves: shared leaf tables (mode 12)
  /// Most recursive environments one supported pattern needs; the per-pair kernels (modes 0, 1, 10) hold at most kMaxRec.
  int max_envs_per_pattern = 0;

private:
  std::vector<DeviceBuffer<std::uint8_t>> bufs_;
};

/// A packed chunk: atom offsets, atom records, adjacency bit sets (pooled buffers).
struct ChunkStore {
  int W = 0, n = 0, n_atoms = 0;
  DeviceBuffer<int> atom_off;
  DeviceBuffer<std::uint8_t> atoms;
  DeviceBuffer<u64> bits;
  float h2d_ms = 0;
};

} // namespace cuda
} // namespace cuda_smarts
