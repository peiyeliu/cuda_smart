// Host-side interface of the CUDA matcher, in plain C++ (no CUDA headers): the C interface (host/c_api.cpp) calls
// these functions and turns the cuda_smarts::Error they throw into status codes. Sizes are element counts, see
// experiments/exp-002/INTERFACE.md.
#pragma once

#include "common/types.hpp"

#include <cstdint>

namespace cuda_smarts {
namespace cuda {

class CatalogStore; ///< a compiled catalog on the device
struct ChunkStore;  ///< a packed chunk of molecules on the device

/// Selects the CUDA device used by this thread.
void set_device(int device);

// ---- catalog
CatalogStore* catalog_create(int M, int K, int n_code, const int* pred_off, const void* pred_code,
                             int n_steps, const void* steps, int n_back, const void* back,
                             const int* pat_step_off, const std::uint8_t* pat_ok, int R,
                             int n_rsteps, const void* rec_steps, int n_rback, const void* rec_back,
                             const int* rec_step_off, int n_prec, const int* pat_rec_off,
                             const int* pat_rec);
void catalog_destroy(CatalogStore* catalog) noexcept;
void catalog_set_filter(CatalogStore& c, const int* cf_off, int n_cf, const std::uint16_t* cf_pred,
                        const std::uint8_t* cf_cnt, const std::uint8_t* natoms,
                        const std::uint8_t* nring);
void catalog_set_trie(CatalogStore& c, int N, int root_first, int root_n, int n_sup,
                      const void* step, int n_back, const void* back, const std::uint8_t* depth,
                      const std::uint32_t* first, const std::uint16_t* nchild,
                      const std::uint32_t* end_off, int n_end, const std::uint16_t* end_pat,
                      const std::uint32_t* lo, const std::uint32_t* hi, const std::uint16_t* order,
                      const std::uint16_t* pos, int M, const std::uint32_t* child, int n_child);
void catalog_set_debug(CatalogStore& c, int phase, int f1, int stats_on);
/// Copies the four diagnostic counters; returns false when statistics are not enabled.
bool catalog_get_stats(const CatalogStore& c, unsigned long long* out);
void catalog_set_rq(CatalogStore& c, int n, const int* rc, const int* k);
/// Selects the kernel variant of later launches (bit 0: exp-019 T3, modes 0 and 10 only); 0 = the kernels of the paper's ladder.
void catalog_set_variant(CatalogStore& c, int variant);
void catalog_set_leaves(CatalogStore& c, int n, const std::uint8_t* prim, const std::int16_t* lo,
                        const std::int16_t* hi);
void catalog_set_sched(CatalogStore& c, int K, int R, int n_lvl, const int* lvl_off,
                       const std::uint16_t* lvl_entry);
void catalog_set_perm(CatalogStore& c, const int* perm);

// ---- chunk
ChunkStore* chunk_create(int W, int n, int n_atoms, const int* atom_off, const std::uint8_t* atoms,
                         const u64* bits);
float chunk_h2d_ms(const ChunkStore& chunk);
void chunk_destroy(ChunkStore* chunk) noexcept;

// ---- matching
/// Synchronous match. hits_host: uint32[n * 2*ceil(M/64)]; esc_host: int32[esc_cap*2]; timings_ms[0] = kernel,
/// [1] = device-to-host. Returns the number of escapes (it may exceed esc_cap).
int match(CatalogStore& catalog, ChunkStore& chunk, long long budget, int blocks, int mode,
          int warps, std::uint32_t* hits_host, int* esc_host, int esc_cap, float* timings_ms);
/// Hits compacted to COO on the device (only hit pairs cross PCIe). out[0] = number of COO entries (it may
/// exceed coo_cap: the caller retries with a larger capacity), out[1] = number of escapes.
void match_coo(CatalogStore& catalog, ChunkStore& chunk, long long budget, int blocks, int mode,
               int warps, std::uint32_t* coo_mol_host, std::uint16_t* coo_pat_host, int coo_cap,
               int* esc_host, int esc_cap, float* timings_ms, int* out);

} // namespace cuda
} // namespace cuda_smarts
