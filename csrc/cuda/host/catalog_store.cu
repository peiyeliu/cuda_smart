// Host layer, catalog and chunk side: uploads of the compiled catalog and of packed chunks, with RAII ownership and
// checked CUDA calls. Every function either completes or throws cuda_smarts::Error; a partly built catalog is
// released by its destructor.
#include "common/status.hpp"
#include "cuda/internal/cuda_check.cuh"
#include "cuda/internal/device_buffer.cuh"
#include "cuda/internal/host_api.hpp"
#include "cuda/internal/host_state.cuh"

#include <cuda_runtime.h>

#include <cstdint>
#include <memory>
#include <vector>

namespace cuda_smarts {
namespace cuda {

namespace {
constexpr std::size_t kStatsBytes = 32; // four 64-bit diagnostic counters
} // namespace

void set_device(int device) { CUDA_CHECK(cudaSetDevice(device)); }

CatalogStore* catalog_create(int M, int K, int n_code, const int* pred_off, const void* pred_code,
                             int n_steps, const void* steps, int n_back, const void* back,
                             const int* pat_step_off, const std::uint8_t* pat_ok, int R,
                             int n_rsteps, const void* rec_steps, int n_rback, const void* rec_back,
                             const int* rec_step_off, int n_prec, const int* pat_rec_off,
                             const int* pat_rec) {
  auto c = std::make_unique<CatalogStore>();
  DevCatalog& d = c->d;
  d.M = M;
  d.f1 = 1;
  d.pred_off = c->keep(pred_off, std::size_t(K) + 1);
  d.pred_code = c->keep(static_cast<const Instr*>(pred_code), n_code);
  d.steps = c->keep(static_cast<const Step*>(steps), n_steps);
  d.back = c->keep(static_cast<const Back*>(back), n_back);
  d.pat_step_off = c->keep(pat_step_off, std::size_t(M) + 1);
  d.pat_ok = c->keep(pat_ok, M);
  d.rec_steps = c->keep(static_cast<const Step*>(rec_steps), n_rsteps);
  d.rec_back = c->keep(static_cast<const Back*>(rec_back), n_rback);
  d.rec_step_off = c->keep(rec_step_off, std::size_t(R) + 1);
  d.pat_rec_off = c->keep(pat_rec_off, std::size_t(M) + 1);
  d.pat_rec = c->keep(pat_rec, n_prec);
  std::vector<int> identity(M);
  for (int j = 0; j < M; ++j)
    identity[j] = j;
  d.perm = c->keep(identity.data(), identity.size());
  for (int j = 0; j < M; ++j)
    if (pat_ok[j] && pat_rec_off[j + 1] - pat_rec_off[j] > c->max_envs_per_pattern)
      c->max_envs_per_pattern = pat_rec_off[j + 1] - pat_rec_off[j];
  return c.release();
}

void catalog_destroy(CatalogStore* catalog) noexcept { delete catalog; }

void catalog_set_filter(CatalogStore& c, const int* cf_off, int n_cf, const std::uint16_t* cf_pred,
                        const std::uint8_t* cf_cnt, const std::uint8_t* natoms,
                        const std::uint8_t* nring) {
  const int M = c.d.M;
  // All uploads first, so a failure leaves the catalog as it was.
  const int* off = c.keep(cf_off, std::size_t(M) + 1);
  const std::uint16_t* pred = c.keep(cf_pred, n_cf, std::size_t(n_cf) + 1);
  const std::uint8_t* cnt = c.keep(cf_cnt, n_cf, std::size_t(n_cf) + 1);
  const std::uint8_t* nat = c.keep(natoms, M);
  const std::uint8_t* nrg = c.keep(nring, M);
  c.has_filter = true;
  c.d.cf_off = off;
  c.d.cf_pred = pred;
  c.d.cf_cnt = cnt;
  c.d.pat_natoms = nat;
  c.d.pat_nring = nrg;
}

void catalog_set_trie(CatalogStore& c, int N, int root_first, int root_n, int n_sup,
                      const void* step, int n_back, const void* back, const std::uint8_t* depth,
                      const std::uint32_t* first, const std::uint16_t* nchild,
                      const std::uint32_t* end_off, int n_end, const std::uint16_t* end_pat,
                      const std::uint32_t* lo, const std::uint32_t* hi, const std::uint16_t* order,
                      const std::uint16_t* pos, int M, const std::uint32_t* child, int n_child) {
  const std::size_t n = N;
  const Step* tn_step = c.keep(static_cast<const Step*>(step), n);
  const Back* tn_back = c.keep(static_cast<const Back*>(back), n_back, std::size_t(n_back) + 1);
  const std::uint8_t* tn_depth = c.keep(depth, n);
  const std::uint32_t* tn_first = c.keep(first, n);
  const std::uint16_t* tn_nchild = c.keep(nchild, n);
  const std::uint32_t* tn_end_off = c.keep(end_off, n + 1);
  const std::uint16_t* tn_end_pat = c.keep(end_pat, n_end, std::size_t(n_end) + 1);
  const std::uint32_t* tn_lo = c.keep(lo, n);
  const std::uint32_t* tn_hi = c.keep(hi, n);
  const std::uint16_t* tn_order = c.keep(order, n_sup);
  const std::uint16_t* tn_pos = c.keep(pos, M);
  const std::uint32_t* tn_child = c.keep(child, n_child);
  DevCatalog& d = c.d;
  c.has_trie = true;
  d.root_first = root_first;
  d.root_n = root_n;
  d.n_sup = n_sup;
  d.tn_step = tn_step;
  d.tn_back = tn_back;
  d.tn_depth = tn_depth;
  d.tn_first = tn_first;
  d.tn_nchild = tn_nchild;
  d.tn_end_off = tn_end_off;
  d.tn_end_pat = tn_end_pat;
  d.tn_lo = tn_lo;
  d.tn_hi = tn_hi;
  d.tn_order = tn_order;
  d.tn_pos = tn_pos;
  d.tn_child = tn_child;
}

void catalog_set_debug(CatalogStore& c, int phase, int f1, int stats_on) {
  if (stats_on && !c.stats)
    c.stats = DeviceBuffer<std::uint8_t>::owned(kStatsBytes);
  c.d.phase = phase;
  c.d.f1 = f1;
  c.d.stats = stats_on ? reinterpret_cast<unsigned long long*>(c.stats.get()) : nullptr;
  if (c.d.stats)
    CUDA_CHECK(cudaMemset(c.d.stats, 0, kStatsBytes));
}

bool catalog_get_stats(const CatalogStore& c, unsigned long long* out) {
  if (!c.d.stats)
    return false;
  CUDA_CHECK(cudaMemcpy(out, c.d.stats, kStatsBytes, cudaMemcpyDeviceToHost));
  return true;
}

void catalog_set_variant(CatalogStore& c, int variant) {
  if (variant < 0 || (variant & ~kVariantMask) != 0)
    throw Error(kStatusError, "cuda_smarts: unknown kernel variant " + std::to_string(variant));
  c.variant = variant;
}

void catalog_set_rq(CatalogStore& c, int n, const int* rc, const int* k) {
  const int* d_rc = c.keep(rc, n);
  const int* d_k = c.keep(k, n);
  c.d.n_rq = n;
  c.d.rq_rc = d_rc;
  c.d.rq_k = d_k;
}

void catalog_set_leaves(CatalogStore& c, int n, const std::uint8_t* prim, const std::int16_t* lo,
                        const std::int16_t* hi) {
  const std::uint8_t* d_prim = c.keep(prim, n);
  const std::int16_t* d_lo = c.keep(lo, n);
  const std::int16_t* d_hi = c.keep(hi, n);
  c.has_leaves = true;
  c.d.n_leaf = n;
  c.d.leaf_prim = d_prim;
  c.d.leaf_lo = d_lo;
  c.d.leaf_hi = d_hi;
}

void catalog_set_sched(CatalogStore& c, int K, int R, int n_lvl, const int* lvl_off,
                       const std::uint16_t* lvl_entry) {
  const int* d_off = c.keep(lvl_off, std::size_t(n_lvl) + 1);
  const std::uint16_t* d_entry = c.keep(lvl_entry, lvl_off[n_lvl]);
  c.has_sched = true;
  c.d.K = K;
  c.d.R = R;
  c.d.n_lvl = n_lvl;
  c.d.nbw = (K + R + 63) / 64;
  c.d.lvl_off = d_off;
  c.d.lvl_entry = d_entry;
}

void catalog_set_perm(CatalogStore& c, const int* perm) {
  CUDA_CHECK(cudaMemcpy(const_cast<int*>(c.d.perm), perm, std::size_t(c.d.M) * sizeof(int),
                        cudaMemcpyHostToDevice));
}

ChunkStore* chunk_create(int W, int n, int n_atoms, const int* atom_off, const std::uint8_t* atoms,
                         const u64* bits) {
  auto k = std::make_unique<ChunkStore>();
  k->W = W;
  k->n = n;
  k->n_atoms = n_atoms;
  DeviceEvent e0, e1;
  e0.record();
  k->atom_off = DeviceBuffer<int>::pooled_from_host(atom_off, std::size_t(n) + 1);
  k->atoms = DeviceBuffer<std::uint8_t>::pooled_from_host(atoms, std::size_t(n_atoms) * kAtomBytes);
  k->bits = DeviceBuffer<u64>::pooled_from_host(bits, std::size_t(n_atoms) * kAdjRows * W);
  e1.record();
  e1.synchronize();
  k->h2d_ms = DeviceEvent::elapsed_ms(e0, e1);
  return k.release();
}

float chunk_h2d_ms(const ChunkStore& chunk) { return chunk.h2d_ms; }

void chunk_destroy(ChunkStore* chunk) noexcept { delete chunk; }

} // namespace cuda
} // namespace cuda_smarts
