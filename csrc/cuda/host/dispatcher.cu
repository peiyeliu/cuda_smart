// Host layer, matching side: validates a request, chooses the kernel family by mode, launches it and copies the
// results back. Every failure throws cuda_smarts::Error (see cuda_check.cuh).
#include "common/status.hpp"
#include "common/types.hpp"
#include "cuda/internal/cuda_check.cuh"
#include "cuda/internal/device_buffer.cuh"
#include "cuda/internal/host_api.hpp"
#include "cuda/internal/host_state.cuh"
#include "cuda/internal/kernel_launch.cuh"

#include <cuda_runtime.h>

#include <cstdint>
#include <cstdio>
#include <exception>
#include <string>

namespace cuda_smarts {
namespace cuda {

namespace {

/// Words of hit bits per molecule as 32-bit words: two per 64 patterns.
int hit_words(int M) { return 2 * ((M + 63) / 64); }

[[noreturn]] void fail(const std::string& message, Status status = kStatusError) {
  throw Error(status, message);
}

/// Checks the request against what the kernels support; the messages are the ones users see.
void validate_launch(const CatalogStore& cat, const ChunkStore& ch, int mode, int warps) {
  const DevCatalog& d = cat.d;
  if ((cat.variant & kVariantMask) && mode != 10 && mode != 0)
    fail("cuda_smarts: kernel variant T3 exists for modes 0 and 10 only, got mode " +
         std::to_string(mode));
  // static per-block tables of the count-filter / trie kernels: s_cnt[kMaxCountFilterBits] and
  // s_hit/s_over/s_res[kTrieBitsetWords] (<= kMaxTriePatterns trie patterns)
  if ((mode == 3 || mode == 4 || mode == 6 || mode == 9) && d.K > kMaxCountFilterBits)
    fail("cuda_smarts: catalog has " + std::to_string(d.K) +
         " predicate bits; the count-filter kernels hold at most " +
         std::to_string(kMaxCountFilterBits) +
         " (split the catalog into sub-catalogs or use a non-filter mode)");
  if ((mode == 4 || mode == 5 || mode == 6 || mode == 7) && d.n_sup > kMaxTriePatterns)
    fail("cuda_smarts: trie arms hold at most " + std::to_string(kMaxTriePatterns) +
         " patterns per catalog (" + std::to_string(d.n_sup) + " given); split the catalog");
  // an unknown mode, or an unsupported warps value or word width, is an error (it used to run silently with
  // another kernel instantiation)
  if (mode < 0 || mode > kMaxMode)
    fail("cuda_smarts: unknown kernel mode " + std::to_string(mode) + " (known modes: 0-" +
         std::to_string(kMaxMode) + ")");
  const bool pair = mode == 1; // the pair kernel
  if (pair ? !(warps == 1 || warps == 2 || warps == 4 || warps == 8)
           : !(warps == 4 || warps == 8 || warps == 16))
    fail("cuda_smarts: mode " + std::to_string(mode) + " supports warps per block in {" +
         (pair ? "1,2,4,8" : "4,8,16") + "}, got " + std::to_string(warps));
  // tables the mode reads must have been uploaded; otherwise the kernel would dereference null device pointers
  const char* missing = nullptr;
  if (mode >= 2 && !cat.has_sched)
    missing = "the level schedule (cs_set_sched)";
  else if ((mode == 3 || mode == 4 || mode == 6 || mode == 9) && !cat.has_filter)
    missing = "the count-filter tables (cs_set_filter)";
  else if (mode >= 4 && mode <= 7 && !cat.has_trie)
    missing = "the trie tables (cs_set_trie)";
  else if (mode == 12 && !cat.has_leaves)
    missing = "the shared leaf tables (cs_set_leaves)";
  if (missing)
    fail("cuda_smarts: mode " + std::to_string(mode) + " needs " + missing +
         ", which this catalog does not have (a no-dedup catalog has no filter or trie)");
  // the per-pair kernels keep the environments of a pattern in fixed arrays
  if ((mode == 0 || mode == 1 || mode == 10) && cat.max_envs_per_pattern > kMaxRec)
    fail("cuda_smarts: mode " + std::to_string(mode) + " holds at most " + std::to_string(kMaxRec) +
         " recursive environments per pattern, this catalog has a pattern with " +
         std::to_string(cat.max_envs_per_pattern) +
         " (build it with limit_envs=True or use a shared-matrix mode)");
  if (mode != 13 && !(ch.W == 1 || ch.W == 2 || ch.W == 4))
    fail("cuda_smarts: mode " + std::to_string(mode) + " supports word widths W in {1,2,4}, got " +
         std::to_string(ch.W) + " (mode 13 takes W up to 16)");
}

/// Launches the kernel of `mode`; returns the global scratch of the persistent kernels (empty otherwise).
DeviceBuffer<std::uint8_t> launch_match(const CatalogStore& cat, const ChunkStore& ch,
                                        long long budget, int blocks, int mode, int warps,
                                        std::uint32_t* d_hits, int2* d_esc, int* d_n, int esc_cap) {
  validate_launch(cat, ch, mode, warps);
  LaunchParams p;
  p.catalog = cat.d;
  p.n_mols = ch.n;
  p.atom_off = ch.atom_off.get();
  p.atoms = ch.atoms.get();
  p.adj = ch.bits.get();
  p.hits = d_hits;
  p.hwords = hit_words(cat.d.M);
  p.budget = budget;
  p.esc = d_esc;
  p.esc_n = d_n;
  p.esc_cap = esc_cap;
  p.variant = cat.variant;
  p.mode = mode;
  p.warps = warps;
  p.W = ch.W;
  p.grid = blocks > 0 ? blocks : (ch.n < kMaxGridBlocks ? ch.n : kMaxGridBlocks);
  p.alloc_scratch = [](std::size_t bytes) { return BufferPool::instance().acquire(bytes); };
  // The launch functions throw on failure; the scratch of the persistent kernels is returned to the pool either way.
  std::exception_ptr failure;
  try {
    switch (mode) {
    case 1:
      launch_pair_kernel(p);
      break;
    case 0:
    case 10:
      launch_warp_kernels(p);
      break;
    case 4:
    case 5:
    case 6:
    case 7:
      launch_trie_kernels(p);
      break;
    default: // 2, 3, 8, 9, 11, 12, 13
      launch_bitmatrix_kernels(p);
      break;
    }
  } catch (...) {
    failure = std::current_exception();
  }
  auto scratch = DeviceBuffer<std::uint8_t>::adopt_pooled(p.scratch, p.scratch_bytes);
  if (failure)
    std::rethrow_exception(failure);
  CUDA_CHECK_LAST();
  return scratch;
}

} // namespace

int match(CatalogStore& cat, ChunkStore& ch, long long budget, int blocks, int mode, int warps,
          std::uint32_t* hits_host, int* esc_host, int esc_cap, float* timings_ms) {
  const std::size_t hb = std::size_t(ch.n) * hit_words(cat.d.M) * 4;
  auto d_hits = DeviceBuffer<std::uint32_t>::pooled(hb / 4);
  auto d_esc = DeviceBuffer<int2>::pooled(esc_cap);
  auto d_n = DeviceBuffer<int>::pooled(1);
  CUDA_CHECK(cudaMemset(d_n.get(), 0, 4));
  CUDA_CHECK(cudaMemset(d_hits.get(), 0, hb));
  DeviceEvent e0, e1, e2;
  e0.record();
  auto scratch = launch_match(cat, ch, budget, blocks, mode, warps, d_hits.get(), d_esc.get(),
                              d_n.get(), esc_cap);
  e1.record();
  int nesc = 0;
  CUDA_CHECK(cudaMemcpy(&nesc, d_n.get(), 4, cudaMemcpyDeviceToHost));
  CUDA_CHECK(cudaMemcpy(hits_host, d_hits.get(), hb, cudaMemcpyDeviceToHost));
  const int ncp = nesc < esc_cap ? nesc : esc_cap;
  if (ncp > 0)
    CUDA_CHECK(cudaMemcpy(esc_host, d_esc.get(), std::size_t(ncp) * 8, cudaMemcpyDeviceToHost));
  e2.record();
  e2.synchronize();
  if (timings_ms) {
    timings_ms[0] = DeviceEvent::elapsed_ms(e0, e1);
    timings_ms[1] = DeviceEvent::elapsed_ms(e1, e2);
  }
  scratch.reset(); // return the buffers in the order the pool has always received them
  d_hits.reset();
  d_esc.reset();
  d_n.reset();
  return nesc;
}

void match_coo(CatalogStore& cat, ChunkStore& ch, long long budget, int blocks, int mode, int warps,
               std::uint32_t* coo_mol_host, std::uint16_t* coo_pat_host, int coo_cap, int* esc_host,
               int esc_cap, float* timings_ms, int* out) {
  const int M = cat.d.M, hw = hit_words(M);
  const std::size_t hb = std::size_t(ch.n) * hw * 4;
  auto d_hits = DeviceBuffer<std::uint32_t>::pooled(hb / 4);
  auto d_esc = DeviceBuffer<int2>::pooled(esc_cap);
  auto d_cnt = DeviceBuffer<int>::pooled(2);
  auto d_cm = DeviceBuffer<std::uint32_t>::pooled(coo_cap);
  auto d_cp = DeviceBuffer<std::uint16_t>::pooled(coo_cap);
  CUDA_CHECK(cudaMemset(d_cnt.get(), 0, 8));
  CUDA_CHECK(cudaMemset(d_hits.get(), 0, hb));
  DeviceEvent e0, e1, e2;
  e0.record();
  auto scratch = launch_match(cat, ch, budget, blocks, mode, warps, d_hits.get(), d_esc.get(),
                              d_cnt.get(), esc_cap);
  launch_compact_hits(d_hits.get(), ch.n, hw, M, d_cm.get(), d_cp.get(), d_cnt.get() + 1, coo_cap);
  CUDA_CHECK_LAST();
  e1.record();
  int cn[2] = {0, 0};
  CUDA_CHECK(cudaMemcpy(cn, d_cnt.get(), 8, cudaMemcpyDeviceToHost)); // [0] escapes, [1] coo count
  const int nc = cn[1] < coo_cap ? cn[1] : coo_cap, ne = cn[0] < esc_cap ? cn[0] : esc_cap;
  if (nc > 0) {
    CUDA_CHECK(cudaMemcpy(coo_mol_host, d_cm.get(), std::size_t(nc) * 4, cudaMemcpyDeviceToHost));
    CUDA_CHECK(cudaMemcpy(coo_pat_host, d_cp.get(), std::size_t(nc) * 2, cudaMemcpyDeviceToHost));
  }
  if (ne > 0)
    CUDA_CHECK(cudaMemcpy(esc_host, d_esc.get(), std::size_t(ne) * 8, cudaMemcpyDeviceToHost));
  e2.record();
  e2.synchronize();
  if (timings_ms) {
    timings_ms[0] = DeviceEvent::elapsed_ms(e0, e1);
    timings_ms[1] = DeviceEvent::elapsed_ms(e1, e2);
  }
  out[0] = cn[1];
  out[1] = cn[0];
  scratch.reset();
  d_hits.reset();
  d_esc.reset();
  d_cnt.reset();
  d_cm.reset();
  d_cp.reset();
}

} // namespace cuda
} // namespace cuda_smarts
